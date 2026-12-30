#!/usr/bin/env bash
#
# Step 3: ancestry (genetic similarity) analysis of one genome.
#
# Needs the prepared reference from step 2. Produces a global PCA, group
# probabilities, nearest reference populations, a zoomed PCA, ancestry
# proportions with 95% intervals, figures and an HTML report.
#
# Usage:
#   bash scripts/03_ancestry.sh -i /path/to/genome.vcf.gz [-n NAME] [-s SAMPLE] [-r REFDIR] [-o OUTDIR]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]

  -i FILE   Your VCF on GRCh38 (required). Quote paths with spaces.
  -n NAME   Name for the output folder (default: file name without .vcf.gz)
  -s ID     Sample to analyse if the VCF has several (default: the first)
  -r DIR    Prepared reference folder from step 2
            (default: reference/hgdp1kgp/prepared, else reference/1kgp/prepared)
  -o DIR    Output folder (default: results/NAME/03_ancestry)
  -b N      Bootstrap replicates for the proportion intervals (default: 100)
  -x POPS   Comma-separated populations to leave out of the proportion
            source groups (default: recently admixed ones; see README)
  -h        Show this help
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

INPUT=""; NAME=""; SAMPLE=""; REF=""; OUTDIR=""; BOOT=100; EXCLUDE=""
while getopts ":i:n:s:r:o:b:x:h" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    n) NAME=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    r) REF=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    b) BOOT=$OPTARG ;;
    x) EXCLUDE=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done
[[ -n $INPUT ]] || { usage >&2; exit 1; }
[[ -f $INPUT ]] || die "file not found: $INPUT"
command -v bcftools >/dev/null || die "bcftools not found (conda env create -f environment.yml)"
"$PYTHON" -c "import numpy, pandas, sklearn" 2>/dev/null \
  || die "$PYTHON needs numpy, pandas and scikit-learn. Activate the environment: conda activate genome-pipeline"

if [[ -z $REF ]]; then
  for cand in "$REPO_DIR/reference/hgdp1kgp/prepared" "$REPO_DIR/reference/1kgp/prepared"; do
    if [[ -f "$cand/ref.bed" ]]; then REF=$cand; break; fi
  done
  [[ -n $REF ]] || die "no prepared reference found. Run step 2 first: bash scripts/02_prepare_reference.sh"
fi
for f in ref.bed ref.bim ref.fam labels.tsv; do
  [[ -f "$REF/$f" ]] || die "missing $REF/$f (run step 2)"
done

if [[ -z $NAME ]]; then
  NAME=$(basename "$INPUT" | sed -E 's/\.(g\.)?(vcf(\.b?gz)?|bcf)$//')
fi
OUTDIR=${OUTDIR:-"$REPO_DIR/results/$NAME/03_ancestry"}
mkdir -p "$OUTDIR"
log "Input:     $INPUT"
log "Reference: $REF"
log "Output:    $OUTDIR"

# ---------------------------------------------------------------- checks on the VCF
HEADER=$(bcftools view -h "$INPUT")
CHR1_LEN=$(grep -m1 -E '^##contig=<ID=(chr)?1[,>]' <<<"$HEADER" | sed -nE 's/.*length=([0-9]+).*/\1/p' || true)
case $CHR1_LEN in
  248956422) ;;
  249250621) die "this VCF is on GRCh37 (hg19). The reference is GRCh38: lift the VCF over to GRCh38 first." ;;
  "") log "WARNING: no contig lengths in the header, so the build cannot be checked. Continuing as GRCh38." ;;
  *) log "WARNING: unrecognised chr1 length ($CHR1_LEN); the reference is GRCh38." ;;
esac
FIRST_CHROM=$(grep -m1 '^##contig=' <<<"$HEADER" | sed -E 's/^##contig=<ID=([^,>]+).*/\1/' || true)
[[ -n $FIRST_CHROM ]] || FIRST_CHROM=$(bcftools view -H "$INPUT" 2>/dev/null | head -1 | cut -f1 || true)
if [[ $FIRST_CHROM == chr* ]]; then PREFIX="chr"; else PREFIX=""; fi

if [[ -z $SAMPLE ]]; then
  SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
fi
[[ -n $SAMPLE ]] || die "the VCF has no samples"
bcftools query -l "$INPUT" | awk -v s="$SAMPLE" '$0 == s {f = 1} END {exit !f}' \
  || die "sample '$SAMPLE' is not in the VCF"
if grep -qE '^##GVCFBlock|^##ALT=<ID=NON_REF' <<<"$HEADER"; then
  log "NOTE: this looks like a gVCF. Reference blocks are not used; sites without a"
  log "      record starting at the reference position are taken as homozygous reference."
fi

# ---------------------------------------------------------------- 1. genotypes at reference sites
WORK="$OUTDIR/work"
mkdir -p "$WORK"
awk -v p="$PREFIX" 'BEGIN { OFS = "\t" } { c = $1; sub(/^chr/, "", c); print p c, $4 }' \
  "$REF/ref.bim" > "$WORK/sites.tsv"
log "Reading your genotypes at $(wc -l < "$WORK/sites.tsv" | tr -d ' ') reference sites (about a minute)..."
source "$SCRIPT_DIR/lib/files.sh"
read_calls "$INPUT" "$SAMPLE" "$WORK/sites.tsv" "$WORK/calls_at_reference_sites.tsv" \
  || die "could not read your genotypes from $INPUT"

# ---------------------------------------------------------------- 2. analysis
ARGS=(--ref "$REF/ref" --labels "$REF/labels.tsv" --calls "$WORK/calls_at_reference_sites.tsv"
      --out "$OUTDIR" --name "$NAME" --bootstrap "$BOOT")
[[ -f "$REF/panel_info.tsv" ]] && ARGS+=(--panel-info "$REF/panel_info.tsv")
[[ -n $EXCLUDE ]] && ARGS+=(--exclude-pops "$EXCLUDE")
"$PYTHON" "$SCRIPT_DIR/lib/ancestry.py" "${ARGS[@]}"

# ---------------------------------------------------------------- 3. figures and HTML report
if "$PYTHON" -c "import matplotlib" 2>/dev/null; then
  log "Drawing figures and the HTML report..."
  "$PYTHON" "$SCRIPT_DIR/lib/ancestry_report.py" --dir "$OUTDIR"
  log "Report: $OUTDIR/report.html"
else
  log "matplotlib not installed: skipped figures and the HTML report (conda activate genome-pipeline)."
fi
log "Done."
