#!/usr/bin/env bash
#
# Step 5: deep (ancient) ancestry.
#
# Builds a panel of ancient source populations from the AADR, then models your
# genome as a mixture of them: Zagros and Anatolian Neolithic farmers, Bronze
# Age steppe herders, and so on. Needs step 4's present-day panel, whose
# variants it reuses so the two panels can be compared directly.
#
# Usage:
#   bash scripts/05_deep_ancestry.sh -i /path/to/genome.vcf.gz [-r REFDIR] [-S SOURCES]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

DV="https://dataverse.harvard.edu/api/access/datafile"
GENO_ID=13994808
ANNO_NAME="v66.p1_HO.aadr.PUB.anno"
IND_NAME="v66.p1_HO.aadr.patch.PUB.ind"
SNP_NAME="v66.p1_HO.aadr.patch.PUB.snp"

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]

  -i FILE    Your VCF on GRCh38 (required). Quote paths with spaces.
  -n NAME    Name for the output folder (default: file name without .vcf.gz)
  -s ID      Sample to analyse if the VCF has several (default: the first)
  -r DIR     Present-day panel from step 4 (default: reference/aadr_iran_focus/prepared)
  -S FILE    Source definition: a name in resources/sources (without .tsv) or a
             path to your own file (default: west_eurasia_full)
  -d DIR     Where to build the ancient panel (default: reference/aadr_sources_NAME)
  -G FILE    Use an AADR .geno file you already downloaded
  -o DIR     Output folder (default: results/NAME/05_deep_ancestry)
  -b N       Bootstrap replicates (default: 100)
  -A N       Minimum observed alleles per source per site (default: 6)
  -F         Rebuild the ancient panel even if one is already there
  -t N       Threads for plink2 (default: 4)
  -m MB      Memory for plink2 in MB (default: 8000)
  -h         Show this help
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

INPUT=""; NAME=""; SAMPLE=""; REF=""; SOURCES="west_eurasia_full"; PANELDIR=""
LOCAL_GENO=""; OUTDIR=""; BOOT=100; MINALLELES=6; FORCE=0; THREADS=4; MEMORY=8000
while getopts ":i:n:s:r:S:d:G:o:b:A:Ft:m:h" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    n) NAME=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    r) REF=$OPTARG ;;
    S) SOURCES=$OPTARG ;;
    d) PANELDIR=$OPTARG ;;
    G) LOCAL_GENO=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    b) BOOT=$OPTARG ;;
    A) MINALLELES=$OPTARG ;;
    F) FORCE=1 ;;
    t) THREADS=$OPTARG ;;
    m) MEMORY=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done
[[ -n $INPUT ]] || { usage >&2; exit 1; }
[[ -f $INPUT ]] || die "file not found: $INPUT"
command -v bcftools >/dev/null || die "bcftools not found (conda activate genome-pipeline)"
command -v plink2 >/dev/null || die "plink2 not found (conda activate genome-pipeline)"
"$PYTHON" -c "import numpy, pandas" 2>/dev/null \
  || die "$PYTHON needs numpy and pandas. Run: conda activate genome-pipeline"

[[ -n $NAME ]] || { NAME=$(basename "$INPUT"); NAME=${NAME%.gz}; NAME=${NAME%.vcf}; NAME=${NAME%.bcf}; }

if [[ -z $REF ]]; then
  for cand in "$REPO_DIR"/reference/aadr_*/prepared; do
    [[ -s $cand/ref.bed ]] && { REF=$cand; break; }
  done
fi
[[ -n $REF && -s $REF/ref.bed ]] \
  || die "no present-day panel found. Run step 4 first, or give one with -r"
[[ -s $REF/labels.tsv ]] || die "$REF has no labels.tsv"
log "Present-day panel: $REF"

if [[ -f $SOURCES ]]; then
  SRC_FILE=$SOURCES
else
  SRC_FILE="$REPO_DIR/resources/sources/${SOURCES%.tsv}.tsv"
  [[ -f $SRC_FILE ]] || die "no source file '$SOURCES'. Available: $(ls "$REPO_DIR/resources/sources" 2>/dev/null | tr '\n' ' ')"
fi
SRC_NAME=$(basename "$SRC_FILE" .tsv)
[[ -n $PANELDIR ]] || PANELDIR="$REPO_DIR/reference/aadr_sources_${SRC_NAME}"
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/$NAME/05_deep_ancestry"
mkdir -p "$PANELDIR/work" "$OUTDIR"

# The AADR metadata comes from the shared cache, fetched once and reused by
# every AADR step. See scripts/lib/aadr_common.sh.
source "$SCRIPT_DIR/lib/aadr_common.sh"
META=$(aadr_meta_dir) || die "could not obtain the AADR metadata"
CHAIN="$META/hg19ToHg38.over.chain.gz"
log "AADR metadata: $META"

# ---------------------------------------------------------- build the panel
if [[ -s $PANELDIR/raw/ref.bed && $FORCE -eq 0 ]]; then
  log "Reusing the ancient panel in $PANELDIR/raw (-F rebuilds it)"
else
  GENO_ARG=$(aadr_geno_source "$META") || die "the local AADR genotype file is not usable"
  if [[ -n $LOCAL_GENO ]]; then
    [[ -f $LOCAL_GENO ]] || die "file not found: $LOCAL_GENO"
    GENO_ARG=$LOCAL_GENO
  fi
  log "Selecting ancient source individuals and reading their genotypes"
  "$PYTHON" -I "$SCRIPT_DIR/lib/aadr_build.py" \
    --anno "$META/$ANNO_NAME" --ind "$META/$IND_NAME" --snp "$META/$SNP_NAME" \
    --geno "$GENO_ARG" --region-file "$SRC_FILE" --chain "$CHAIN" \
    --max-date-bp inf --min-per-population 2 --max-per-population 0 \
    --out "$PANELDIR/raw"
fi
[[ -s $PANELDIR/raw/ref.bed ]] || die "the ancient panel build produced no ref.bed"

# Keep exactly the variants of the present-day panel, with loose QC: ancient
# data is sparse, so missingness filters would throw most of it away.
log "Restricting the ancient panel to the present-day panel's variants"
awk '{print $2}' "$REF/ref.bim" > "$PANELDIR/work/shared_ids.txt"
plink2 --bfile "$PANELDIR/raw/ref" --extract "$PANELDIR/work/shared_ids.txt" \
  --make-bed --threads "$THREADS" --memory "$MEMORY" \
  --out "$PANELDIR/prepared_tmp" >/dev/null 2>&1 \
  || die "plink2 could not restrict the ancient panel; see $PANELDIR/prepared_tmp.log"
mkdir -p "$PANELDIR/prepared"
for e in bed bim fam; do mv "$PANELDIR/prepared_tmp.$e" "$PANELDIR/prepared/ref.$e"; done
rm -f "$PANELDIR/prepared_tmp.log"
awk 'NR==FNR {keep[$2]=1; next} FNR==1 || ($1 in keep)' \
  "$PANELDIR/prepared/ref.fam" "$PANELDIR/raw/labels.tsv" > "$PANELDIR/prepared/labels.tsv"
cp "$PANELDIR/raw/selection.tsv" "$PANELDIR/prepared/selection.tsv" 2>/dev/null || true
log "Ancient panel: $(wc -l < "$PANELDIR/prepared/ref.fam" | tr -d ' ') individuals, \
$(wc -l < "$PANELDIR/prepared/ref.bim" | tr -d ' ') variants"

# ------------------------------------------------------ read your genotypes
if [[ -z $SAMPLE ]]; then
  # awk reads the whole list: `head -1` would exit early, bcftools would get
  # SIGPIPE, and `set -o pipefail` would kill this script without a message.
  SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
  [[ -n $SAMPLE ]] || die "no samples in $INPUT"
fi
# Reads the whole header rather than exiting at the first contig. A real
# genome's header is far bigger than the pipe buffer, so exiting early sends
# bcftools SIGPIPE and, under `set -o pipefail`, aborts the run silently.
CHR_STYLE=$(bcftools view -h "$INPUT" \
  | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
PREFIX=""
[[ $CHR_STYLE == chr* ]] && PREFIX="chr"

mkdir -p "$OUTDIR/work"
log "Reading your genotypes at the shared sites (sample: $SAMPLE)"
awk -v p="$PREFIX" 'BEGIN {OFS="\t"} {print p$1, $4}' "$REF/ref.bim" \
  | sort -k1,1 -k2,2n > "$OUTDIR/work/sites.tsv"
source "$SCRIPT_DIR/lib/files.sh"
read_calls "$INPUT" "$SAMPLE" "$OUTDIR/work/sites.tsv" "$OUTDIR/work/calls.tsv" \
  || die "could not read your genotypes from $INPUT"
log "  $(wc -l < "$OUTDIR/work/calls.tsv" | tr -d ' ') records read"

# The report has to describe the same sources, and run_all.sh redoes this step
# when the profile asks for another list.
printf '%s\n' "$SRC_NAME" > "$OUTDIR/source_list.txt"

log "Estimating deep ancestry"
"$PYTHON" -I "$SCRIPT_DIR/lib/deep_ancestry.py" \
  --ref "$REF" --sources "$PANELDIR/prepared" --calls "$OUTDIR/work/calls.tsv" \
  --sample "$SAMPLE" --bootstrap "$BOOT" --min-alleles "$MINALLELES" --out "$OUTDIR"

if "$PYTHON" -c "import matplotlib" 2>/dev/null; then
  log "Drawing figures"
  "$PYTHON" -I "$SCRIPT_DIR/lib/deep_report.py" --dir "$OUTDIR" || \
    log "WARNING: figures failed; the tables and summary.txt are still there"
else
  log "matplotlib not installed: skipping figures"
fi

echo >&2
sed -n '1,40p' "$OUTDIR/summary.txt" >&2
echo >&2
log "Done. Results: $OUTDIR"
