#!/usr/bin/env bash
#
# Package the built reference panels for hosting, so other people can skip
# steps 2 and 10 entirely.
#
#   bash scripts/package_panels.sh
#
# Writes dist/ with one archive per chromosome plus a SHA256 manifest. Upload
# that directory somewhere public, then anyone can run:
#
#   bash scripts/fetch_prebuilt.sh -u https://where/you/put/it
#
# and go straight to analysing their genome.
#
# Why this is worth doing: the panels are the expensive part of this pipeline
# and they are identical for everybody. Building them costs a 29 GB download
# and about thirteen hours, almost all of it phasing. The result is 1.2 GB.
#
# Redistribution is allowed. The HGDP+1kGP genotypes come from gnomAD, which
# releases its primary data under the Creative Commons Zero Public Domain
# Dedication: "you can use it for any purpose without legally having to give
# attribution" (gnomad.broadinstitute.org/policies). Two things still apply,
# and fetch_prebuilt.sh repeats both to whoever downloads:
#
#   1. gnomAD asks to be acknowledged even though CC0 does not require it.
#   2. All users of gnomAD data agree not to attempt to reidentify
#      participants. This is individual-level genotype data, not allele
#      frequencies, so that condition travels with every copy.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
cd "$REPO_DIR"

LOCAL_REF="reference/local_ancestry"
GLOBAL_REF="reference/hgdp1kgp/prepared"
OUT="dist"

usage() {
  cat <<EOF
Usage: bash scripts/package_panels.sh [options]

  -l DIR    Phased local-ancestry panel (default: reference/local_ancestry)
  -g DIR    Prepared global panel (default: reference/hgdp1kgp/prepared)
  -o DIR    Where to write the archives (default: dist)
  -h        This message
EOF
}

while getopts ":l:g:o:h" opt; do
  case $opt in
    l) LOCAL_REF=$OPTARG ;;
    g) GLOBAL_REF=$OPTARG ;;
    o) OUT=$OPTARG ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

sha() { if command -v shasum >/dev/null; then shasum -a 256 "$@"; else sha256sum "$@"; fi; }

[[ -n ${OUT:-} ]] || die "-o cannot be empty"
[[ -d $LOCAL_REF ]] || die "no phased panel at $LOCAL_REF -- run step 10 first"
[[ -d $GLOBAL_REF ]] || die "no prepared panel at $GLOBAL_REF -- run step 2 first"
command -v zstd >/dev/null || die "zstd not found (it is in environment.yml)"

mkdir -p "${OUT:?}"
# ${OUT:?} makes the shell refuse rather than expand to / if OUT is ever empty.
find "${OUT:?}" -maxdepth 1 -type f \
  \( -name '*.tar.zst' -o -name 'MANIFEST.sha256' -o -name 'PANELS.md' \) -delete

# ---- the global panel: steps 3 and 7 need only these five files -----------
log "packing the global panel"
tar -cf - -C "$GLOBAL_REF" ref.bed ref.bim ref.fam labels.tsv panel_info.tsv \
  | zstd -q -19 -o "$OUT/hgdp1kgp_prepared.tar.zst"

# ---- the phased panel, one archive per chromosome -------------------------
# Per chromosome rather than one big file so a failed download resumes cheaply
# and every piece stays well under any host's per-file limit.
PACKED=0
for c in $(seq 1 22); do
  bcf="$LOCAL_REF/chr${c}.phased.bcf"
  if [[ ! -s $bcf ]]; then log "chr${c}: missing, skipped"; continue; fi
  log "packing chr${c}"
  tar -cf - -C "$LOCAL_REF" \
      "chr${c}.phased.bcf" "chr${c}.phased.bcf.csi" "chr${c}.gmap" \
    | zstd -q -19 -o "$OUT/local_ancestry_chr${c}.tar.zst"
  PACKED=$((PACKED + 1))
done
[[ $PACKED -gt 0 ]] || die "no phased chromosomes found in $LOCAL_REF"

# ---- the bits shared across chromosomes ------------------------------------
log "packing the sample map"
tar -cf - -C "$LOCAL_REF" sample_map.tsv \
  | zstd -q -19 -o "$OUT/local_ancestry_common.tar.zst"

# ---- manifest ---------------------------------------------------------------
log "checksumming"
( cd "$OUT" && sha ./*.tar.zst > MANIFEST.sha256 )

{
  echo "# Prebuilt reference panels"
  echo
  echo "Built $(date -u +%Y-%m-%d) by \`scripts/package_panels.sh\`, covering"
  echo "$PACKED of 22 chromosomes."
  echo
  echo "Download and verify with:"
  echo
  echo "    bash scripts/fetch_prebuilt.sh -u <the URL these files are served from>"
  echo
  echo "| Archive | Replaces | Unpacks to |"
  echo "|---|---|---|"
  echo "| hgdp1kgp_prepared.tar.zst | step 2 (29 GB download) | reference/hgdp1kgp/prepared/ |"
  echo "| local_ancestry_chrN.tar.zst (x$PACKED) | step 10 (~10 h phasing) | reference/local_ancestry/ |"
  echo "| local_ancestry_common.tar.zst | step 10 | reference/local_ancestry/ |"
  echo
  echo "## Provenance: the global panel (steps 3, 7)"
  echo
  sed 's/^/    /' "$GLOBAL_REF/panel_info.tsv" 2>/dev/null || true
  echo
  echo "## Provenance: the phased panel (step 11)"
  echo
  printf '    %-12s %s\n' "individuals" "$(wc -l < "$LOCAL_REF/sample_map.tsv" | tr -d ' ')"
  printf '    %-12s %s\n' "groups" "$(awk -F'\t' '{print $2}' "$LOCAL_REF/sample_map.tsv" | sort -u | tr '\n' ' ')"
  awk -F'\t' '{c[$2]++} END {for (g in c) printf "    %-12s %d\n", g, c[g]}' \
      "$LOCAL_REF/sample_map.tsv" | sort -k2 -rn
  if command -v bcftools >/dev/null; then
    printf '    %-12s chr1 %s, chr22 %s\n' "variants" "$(bcftools index -n "$LOCAL_REF/chr1.phased.bcf" 2>/dev/null)" "$(bcftools index -n "$LOCAL_REF/chr22.phased.bcf" 2>/dev/null)"
  fi
  printf '    %-12s %s\n' "phased with" "$(grep -m1 -oE 'Version[^/]*: *[0-9.]+' "$LOCAL_REF/chr22.phase.log" 2>/dev/null | tr -s ' ' | sed 's/Version *: *//' | xargs -I{} echo 'SHAPEIT5 {}')"
  printf '    %-12s %s\n' "groups from" "resources/rfmix/regional.tsv"
  echo
  echo "Accuracy was measured on this panel, not claimed: per-label recall is in"
  echo "resources/rfmix/accuracy.tsv, and anything below 70% is marked unreliable"
  echo "in the report. Indus is 43%. Read that file before trusting a label."
  echo
  echo "## Terms"
  echo
  echo "The genotypes are HGDP + 1000 Genomes as harmonised and released by"
  echo "gnomAD, under the Creative Commons Zero Public Domain Dedication"
  echo "(https://gnomad.broadinstitute.org/policies). Attribution is not legally"
  echo "required; gnomAD asks for it anyway, and so do we."
  echo
  echo "**All users of gnomAD data agree not to attempt to reidentify"
  echo "participants.** These archives hold individual-level genotypes, not"
  echo "allele frequencies, so that condition applies to every copy of them."
  echo
  echo "Cite Koenig et al., Genome Research 34:796-809 (2024), and the original"
  echo "HGDP and 1000 Genomes papers. The repository README lists them all."
} > "$OUT/PANELS.md"

echo
du -ch "$OUT"/*.tar.zst | tail -1 | awk '{print "  total to upload: "$1}'
echo "  archives:        $(find "$OUT" -maxdepth 1 -name '*.tar.zst' | wc -l | tr -d ' ')"
echo "  largest:         $(ls -S "$OUT"/*.tar.zst | head -1 | xargs ls -lh | awk '{print $5}')"
echo "  manifest:        $OUT/MANIFEST.sha256"
echo "  readme:          $OUT/PANELS.md"
