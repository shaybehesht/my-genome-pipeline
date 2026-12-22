#!/usr/bin/env bash
#
# Download prebuilt reference panels instead of building them.
#
#   bash scripts/fetch_prebuilt.sh -u https://where/the/panels/are
#
# This replaces step 2 (a 29 GB download) and step 10 (about ten hours of
# phasing) with roughly 1.2 GB of transfer. The panels are identical for
# everybody, so there is no reason for each person to rebuild them.
#
# Every archive is checked against the SHA256 manifest before it is unpacked.
# A file that does not match is left alone and reported, not installed.
#
# Terms you are agreeing to by downloading these:
#
#   The genotypes are HGDP + 1000 Genomes as harmonised and released by gnomAD,
#   under the Creative Commons Zero Public Domain Dedication. Attribution is
#   not legally required, but gnomAD asks for it and it costs nothing to give.
#
#   ALL USERS OF gnomAD DATA AGREE NOT TO ATTEMPT TO REIDENTIFY PARTICIPANTS.
#   These archives hold individual-level genotypes of real people who consented
#   to population-genetics research, not allele frequencies. That condition
#   travels with every copy, including this one.
#
# If you would rather build the panels yourself, skip this script and run
# steps 2 and 10. Nothing else changes.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
cd "$REPO_DIR"

BASE_URL=""
WHAT="all"
KEEP=0
CACHE="reference/.prebuilt"

usage() {
  cat <<EOF
Usage: bash scripts/fetch_prebuilt.sh -u BASE_URL [options]

  -u URL    Where the archives are served from (required). The directory
            holding hgdp1kgp_prepared.tar.zst, local_ancestry_chrN.tar.zst
            and MANIFEST.sha256.
  -w WHAT   all (default), global (step 2 only), or local (step 10 only)
  -c DIR    Where to cache downloads (default: reference/.prebuilt)
  -k        Keep the archives after unpacking (default: delete them)
  -h        This message

Example:

  bash scripts/fetch_prebuilt.sh -u https://zenodo.org/records/1234567/files

Downloads resume, so re-running after an interruption picks up where it
stopped. Already-verified archives are not fetched again.
EOF
}

while getopts ":u:w:c:kh" opt; do
  case $opt in
    u) BASE_URL=${OPTARG%/} ;;
    w) WHAT=$OPTARG ;;
    c) CACHE=$OPTARG ;;
    k) KEEP=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

[[ -n $BASE_URL ]] || { usage >&2; exit 1; }
[[ -n ${CACHE:-} ]] || die "-c cannot be empty"
case "$WHAT" in all|global|local) ;; *) die "-w must be all, global or local" ;; esac
command -v curl >/dev/null || die "curl not found"
command -v zstd >/dev/null || die "zstd not found (it is in environment.yml)"

sha() { if command -v shasum >/dev/null; then shasum -a 256 "$@"; else sha256sum "$@"; fi; }

mkdir -p "${CACHE:?}"

cat >&2 <<'NOTICE'
------------------------------------------------------------
  These panels contain individual-level genotypes from HGDP
  and the 1000 Genomes Project, released by gnomAD under CC0.

  By downloading them you agree not to attempt to reidentify
  participants. Please cite gnomAD and the original studies;
  the README lists them.
------------------------------------------------------------
NOTICE

# ---- manifest first: it tells us what to expect and what to verify against
log "fetching the manifest"
curl -fsSL "$BASE_URL/MANIFEST.sha256" -o "$CACHE/MANIFEST.sha256" \
  || die "no MANIFEST.sha256 at $BASE_URL -- check the URL"

# Which archives does this run want?
wanted() {
  case "$WHAT" in
    global) [[ $1 == hgdp1kgp_prepared.tar.zst ]] ;;
    local)  [[ $1 == local_ancestry_* ]] ;;
    all)    return 0 ;;
  esac
}

ARCHIVES=()
while read -r _ name; do
  name=${name#./}
  [[ -n $name ]] || continue
  wanted "$name" && ARCHIVES+=("$name")
done < "$CACHE/MANIFEST.sha256"
[[ ${#ARCHIVES[@]} -gt 0 ]] || die "the manifest lists nothing matching -w $WHAT"

log "${#ARCHIVES[@]} archives to fetch"

verify() {  # verify <file-in-cache>
  local f=$1 want got
  want=$(awk -v n1="./$f" -v n2="$f" '$2 == n1 || $2 == n2 {print $1}' \
           "$CACHE/MANIFEST.sha256" | head -1)
  [[ -n $want ]] || return 1
  got=$(sha "$CACHE/$f" | awk '{print $1}')
  [[ $want == "$got" ]]
}

FAILED=()
for a in "${ARCHIVES[@]}"; do
  if [[ -s "$CACHE/$a" ]] && verify "$a"; then
    log "$a: already downloaded and verified"
  else
    log "fetching $a"
    curl -fL --retry 3 --retry-delay 2 -C - "$BASE_URL/$a" -o "$CACHE/$a" \
      || { log "$a: download failed"; FAILED+=("$a"); continue; }
    if ! verify "$a"; then
      log "$a: CHECKSUM MISMATCH -- not unpacking it"
      FAILED+=("$a"); continue
    fi
  fi

  case "$a" in
    hgdp1kgp_prepared.tar.zst) dest="reference/hgdp1kgp/prepared" ;;
    local_ancestry_*)          dest="reference/local_ancestry" ;;
    *) log "$a: unknown archive, skipped"; continue ;;
  esac
  mkdir -p "$dest"
  zstd -dc "$CACHE/$a" | tar -xf - -C "$dest"
  [[ $KEEP -eq 1 ]] || rm -f "$CACHE/$a"
done

echo >&2
if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "  these did not install: ${FAILED[*]}" >&2
  echo "  run this again -- downloads resume and verified files are skipped." >&2
  exit 1
fi

echo "  Installed. You can now skip:" >&2
case "$WHAT" in
  global) echo "    step 2" >&2 ;;
  local)  echo "    step 10" >&2 ;;
  all)    echo "    steps 2 and 10" >&2 ;;
esac
echo >&2
echo "  run_all.sh detects them and will not rebuild:" >&2
echo "    bash scripts/run_all.sh -i YOUR.vcf.gz -o \"Your Name\"" >&2
