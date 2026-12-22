#!/usr/bin/env bash
#
# Step 6: one page combining the global, regional and deep ancestry results.
#
# Reads the output folders of steps 3, 4 and 5 (whichever exist) and writes a
# single self-contained HTML file with percentage breakdowns, a map of the
# reference populations and the PCA figures from each step.
#
# Usage:
#   bash scripts/06_report.sh -n NAME
#   bash scripts/06_report.sh -g results/NAME/03_ancestry -r results/NAME/04_regional \
#                             -d results/NAME/05_deep_ancestry -o report.html

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") [-n NAME] [options]

  -n NAME   Look for results under results/NAME/ and write the page there
  -g DIR    Global ancestry results    (default: results/NAME/03_ancestry)
  -r DIR    Regional ancestry results  (default: results/NAME/04_regional)
  -d DIR    Deep ancestry results      (default: results/NAME/05_deep_ancestry)
  -p DIR    Panel folder with selection.tsv, for the map's coordinates.
            Repeat for several. Default: every reference/aadr_*/prepared found.
  -s ID     Sample name to show on the page
  -o FILE   Output file (default: results/NAME/ancestry_report.html)
  -h        Show this help

Any missing folder is simply left out of the page.
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

NAME=""; GLOBAL=""; REGIONAL=""; DEEP=""; OUT=""; SAMPLE=""; PANELS=()
while getopts ":n:g:r:d:p:s:o:h" opt; do
  case $opt in
    n) NAME=$OPTARG ;;
    g) GLOBAL=$OPTARG ;;
    r) REGIONAL=$OPTARG ;;
    d) DEEP=$OPTARG ;;
    p) PANELS+=("$OPTARG") ;;
    s) SAMPLE=$OPTARG ;;
    o) OUT=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done

"$PYTHON" -c "import pandas" 2>/dev/null \
  || die "$PYTHON needs pandas. Run: conda activate genome-pipeline"

if [[ -n $NAME ]]; then
  [[ -n $GLOBAL   ]] || GLOBAL="$REPO_DIR/results/$NAME/03_ancestry"
  [[ -n $REGIONAL ]] || REGIONAL="$REPO_DIR/results/$NAME/04_regional"
  [[ -n $DEEP     ]] || DEEP="$REPO_DIR/results/$NAME/05_deep_ancestry"
  [[ -n $OUT      ]] || OUT="$REPO_DIR/results/$NAME/ancestry_report.html"
fi
[[ -n $OUT ]] || die "give -n NAME, or -o FILE for the output path"

ARGS=()
for pair in "global:$GLOBAL" "regional:$REGIONAL" "deep:$DEEP"; do
  kind=${pair%%:*}; dir=${pair#*:}
  if [[ -n $dir && -d $dir ]]; then
    ARGS+=("--${kind}-dir" "$dir")
    log "including $kind results from $dir"
  elif [[ -n $dir ]]; then
    log "skipping $kind: $dir not found"
  fi
done
[[ ${#ARGS[@]} -gt 0 ]] || die "none of the result folders exist yet. Run steps 3-5 first."

if [[ ${#PANELS[@]} -eq 0 ]]; then
  for cand in "$REPO_DIR"/reference/aadr_*/prepared; do
    [[ -s $cand/selection.tsv ]] && PANELS+=("$cand")
  done
fi
for p in "${PANELS[@]:-}"; do
  [[ -n $p ]] && ARGS+=(--panel "$p")
done

if [[ -z $SAMPLE && -n $NAME ]]; then SAMPLE=$NAME; fi

"$PYTHON" -I "$SCRIPT_DIR/lib/combined_report.py" "${ARGS[@]}" \
  --world "$REPO_DIR/resources/world_land.json" \
  ${SAMPLE:+--sample "$SAMPLE"} --out "$OUT"

log "Report: $OUT"
echo "$OUT"
