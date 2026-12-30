#!/usr/bin/env bash
#
# Step 12: your ancestry on maps.
#
# Reads what steps 3, 8 and 11 already wrote and draws each layer on the
# globe. It recomputes nothing. Three separate maps, because the three layers
# answer different questions:
#
#   ancient (step 8, qpAdm)  real population movements      -> arrows
#   global  (step 3, PCA)    who you resemble today         -> no arrows
#   local   (step 11, RFMix) what your chromosomes got      -> no arrows
#
# Only the ancient layer is a migration. Drawing the other two with arrows
# would claim journeys that neither method measured.
#
# Nothing here touches your genome: every input is a results file from an
# earlier step.
#
# Usage:
#   bash scripts/12_maps.sh -n NAME
#   bash scripts/12_maps.sh -n NAME -H "53.3,-6.3,Dublin"

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -n NAME [options]

  -n NAME   Results live under results/NAME/
  -r DIR    Results folder (default: results/NAME)
  -H SPEC   Where you are from, as "lat,lon,Name", e.g. "53.3,-6.3,Dublin".
            This is the point the ancient arrows converge on. Without it the
            page falls back to your nearest reference population, which is a
            statement about genetics, not about where anyone lived.
  -p FILE   Coordinates table (default: resources/places.tsv)
  -w FILE   Coastlines      (default: resources/world_land.json)
  -s ID     Sample name to show on the page
  -o FILE   Output file (default: results/NAME/12_maps/maps.html)
  -x DIRS   Result folders to leave out, e.g. "08_qpadm"
  -h        Show this help

Needs step 3 for the global map, step 8 for the ancient one and step 11 for
the local one. Any layer whose step has not been run is left out.
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

NAME=""
RESULTS=""
HOME_SPEC=""
PLACES=""
WORLD=""
SAMPLE=""
OUT=""
SKIP=""
while getopts ":n:r:H:p:w:s:o:x:h" opt; do
  case $opt in
    n) NAME=$OPTARG ;;
    r) RESULTS=$OPTARG ;;
    H) HOME_SPEC=$OPTARG ;;
    p) PLACES=$OPTARG ;;
    w) WORLD=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    o) OUT=$OPTARG ;;
    x) SKIP=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done

[[ -n $NAME || -n $RESULTS ]] || { usage >&2; exit 1; }
RESULTS=${RESULTS:-$REPO_DIR/results/$NAME}
[[ -d $RESULTS ]] || die "no results folder at $RESULTS"
PLACES=${PLACES:-$REPO_DIR/resources/places.tsv}
WORLD=${WORLD:-$REPO_DIR/resources/world_land.json}
[[ -f $PLACES ]] || die "no coordinates table at $PLACES"
[[ -f $WORLD ]] || die "no coastline file at $WORLD"
OUT=${OUT:-$RESULTS/12_maps/maps.html}
mkdir -p "$(dirname "$OUT")"

for s in 03_ancestry 08_qpadm 11_local_ancestry; do
  [[ " $SKIP " == *" $s "* ]] && { log "note: leaving out $s, whose results do not belong to this run"; continue; }
  [[ -d $RESULTS/$s ]] || log "note: $s has not been run; that layer will be left out"
done

log "drawing maps from $RESULTS"
"$PYTHON" "$SCRIPT_DIR/lib/migration_map.py" \
  --results "$RESULTS" \
  --places "$PLACES" \
  --world "$WORLD" \
  ${HOME_SPEC:+--home "$HOME_SPEC"} \
  ${SAMPLE:+--sample "$SAMPLE"} \
  ${SKIP:+--skip "$SKIP"} \
  --out "$OUT" \
  || die "could not draw the maps"

log "Done. Open $OUT"
