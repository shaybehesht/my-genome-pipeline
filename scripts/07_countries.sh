#!/usr/bin/env bash
#
# Step 7: ancestry grouped by country, and by individual population.
#
# Step 3 answers at continental resolution (MID, CSA, EUR). This asks the same
# question of the same panel with the reference people grouped by the country
# they were sampled in, and then one population at a time.
#
# It reuses the calls file step 3 or 4 already wrote, so it does not re-read
# your VCF. Give -i only if no such file exists yet.
#
# Usage:
#   bash scripts/07_countries.sh -n NAME
#   bash scripts/07_countries.sh -n NAME -r reference/aadr_iran/prepared \
#        -c results/NAME/04_regional/work/calls_at_reference_sites.tsv \
#        -o results/NAME/07_countries_regional

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") [-n NAME] [options]

  -n NAME   Results folder name under results/
  -r DIR    Prepared panel (default: reference/hgdp1kgp/prepared)
  -c FILE   Calls file from step 3 or 4 (default: found under results/NAME/)
  -i FILE   Your VCF, if no calls file exists yet
  -s ID     Sample, if the VCF has several
  -C FILE   population -> country map (default: picked from resources/countries/
            by panel name; AADR panels use their own selection.tsv instead)
  -o DIR    Output folder (default: results/NAME/07_countries)
  -b N      Bootstrap replicates (default: 100)
  -M N      Minimum reference samples per source (default: 8)
  -t N      Threads for bcftools, only used with -i (default: 4)
  -h        Show this help
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

NAME=""; REF=""; CALLS=""; INPUT=""; SAMPLE=""; CMAP=""; OUTDIR=""
BOOT=100; MINS=8; THREADS=4
while getopts ":n:r:c:i:s:C:o:b:M:t:h" opt; do
  case $opt in
    n) NAME=$OPTARG ;;
    r) REF=$OPTARG ;;
    c) CALLS=$OPTARG ;;
    i) INPUT=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    C) CMAP=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    b) BOOT=$OPTARG ;;
    M) MINS=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done

"$PYTHON" -c "import numpy, pandas" 2>/dev/null \
  || die "$PYTHON needs numpy and pandas. Run: conda activate genome-pipeline"

# ------------------------------------------------------------------ the panel
if [[ -z $REF ]]; then
  for cand in "$REPO_DIR/reference/hgdp1kgp/prepared" \
              "$REPO_DIR/reference/1kgp/prepared"; do
    [[ -s $cand/ref.bed ]] && { REF=$cand; break; }
  done
fi
[[ -n $REF && -s $REF/ref.bed ]] \
  || die "no prepared panel. Run step 2 first, or give -r DIR."
[[ -s $REF/labels.tsv ]] || die "no labels.tsv in $REF"
log "Panel: $REF"

# --------------------------------------------------------- the country mapping
# An AADR panel records a country per individual, so it needs no mapping file.
if [[ -z $CMAP ]] && [[ ! -s $REF/selection.tsv ]]; then
  PANEL_NAME=$(basename "$(dirname "$REF")")
  for cand in "$REPO_DIR/resources/countries/$PANEL_NAME.tsv" \
              "$REPO_DIR/resources/countries/hgdp1kgp.tsv"; do
    [[ -s $cand ]] && { CMAP=$cand; break; }
  done
  [[ -n $CMAP ]] || die "no country map for panel '$PANEL_NAME'. Write one in \
resources/countries/$PANEL_NAME.tsv (see hgdp1kgp.tsv for the format), or pass -C."
fi
[[ -n $CMAP ]] && log "Country map: $CMAP" || log "Country map: $REF/selection.tsv"

# ------------------------------------------------------------- the calls file
if [[ -z $CALLS && -n $NAME ]]; then
  for cand in "$REPO_DIR/results/$NAME"/*/work/calls_at_reference_sites.tsv \
              "$REPO_DIR/results/$NAME"/*/work/calls.tsv; do
    [[ -s $cand ]] || continue
    # Only a calls file taken at THIS panel's sites can be reused.
    if [[ -s ${cand%/*}/sites.tsv ]] \
       && [[ $(wc -l < "${cand%/*}/sites.tsv") -eq $(wc -l < "$REF/ref.bim") ]]; then
      CALLS=$cand; break
    fi
  done
fi

if [[ -z $CALLS ]]; then
  [[ -n $INPUT ]] || die "no calls file found for this panel. Run step 3 against \
it first, or pass -i YOUR.vcf.gz and this script will read the genotypes itself."
  [[ -f $INPUT ]] || die "file not found: $INPUT"
  command -v bcftools >/dev/null || die "bcftools not found"
  [[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/${NAME:-$(basename "${INPUT%%.*}")}/07_countries"
  mkdir -p "$OUTDIR/work"
  if [[ -z $SAMPLE ]]; then
    SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
    [[ -n $SAMPLE ]] || die "no samples in $INPUT"
  fi
  CHR_STYLE=$(bcftools view -h "$INPUT" \
    | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
  PREFIX=""
  [[ $CHR_STYLE == chr* ]] && PREFIX="chr"
  log "Reading your genotypes at the panel's sites (sample: $SAMPLE)"
  awk -v p="$PREFIX" 'BEGIN {OFS="\t"} {print p$1, $4}' "$REF/ref.bim" \
    | sort -k1,1 -k2,2n > "$OUTDIR/work/sites.tsv"
  bcftools query --threads "$THREADS" -s "$SAMPLE" -T "$OUTDIR/work/sites.tsv" \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\n' "$INPUT" \
    > "$OUTDIR/work/calls_at_reference_sites.tsv"
  CALLS="$OUTDIR/work/calls_at_reference_sites.tsv"
  log "  $(wc -l < "$CALLS" | tr -d ' ') records read"
else
  log "Reusing the genotypes read by an earlier step: $CALLS"
fi

[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/${NAME:-genome}/07_countries"
mkdir -p "$OUTDIR"
LABEL=${NAME:-$SAMPLE}

"$PYTHON" -I "$SCRIPT_DIR/lib/country_ancestry.py" \
  --ref "$REF" --calls "$CALLS" --out "$OUTDIR" \
  ${CMAP:+--countries "$CMAP"} ${LABEL:+--sample "$LABEL"} \
  --bootstrap "$BOOT" --min-samples "$MINS"

log "Done: $OUTDIR"
