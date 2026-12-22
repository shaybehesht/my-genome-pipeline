#!/usr/bin/env bash
#
# Step 8: qpAdm -- testing whether an ancient model actually fits.
#
# Steps 5 and 7 answer "what mixture of these sources best matches this
# genome?". They always answer, because percentages that sum to 100 exist for
# any set of sources, including a wrong one. qpAdm answers a different and
# harder question: "could these sources have produced this genome at all?" It
# compares f4 statistics relating the target to a set of outgroups, and returns
# a p-value. A model with p < 0.05 is rejected outright.
#
# That makes it the right tool when step 5's own diagnostic looks marginal --
# when the outgroups are soaking up several percent, which is step 5's way of
# saying the sources on offer do not quite work.
#
# This runs ADMIXTOOLS2 (an R package), so the first run needs -I to install
# it. Nothing is installed system-wide: the packages go in .rlib/ in the repo.
#
# Usage:
#   bash scripts/08_qpadm.sh -I                        # one-time install
#   bash scripts/08_qpadm.sh -i /path/to/genome.vcf.gz

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}
RLIB="$REPO_DIR/.rlib"

DV="https://dataverse.harvard.edu/api/access/datafile"
GENO_ID=13994808
ANNO_ID=13994528
IND_ID=13994526
SNP_ID=13994527
ANNO_NAME="v66.p1_HO.aadr.PUB.anno"
IND_NAME="v66.p1_HO.aadr.patch.PUB.ind"
SNP_NAME="v66.p1_HO.aadr.patch.PUB.snp"
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
UA="my-genome-pipeline/0.1 (reference panel builder)"

INPUT=""; NAME=""; MODEL=""; OUTDIR=""; PANELDIR=""; SAMPLE=""
MAXPOP=40; MAXMISS=0; BLGSIZE=0.05; INSTALL=0; FORCE=0

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]
       bash scripts/$(basename "$0") -I

  -I         Install ADMIXTOOLS2 into .rlib/ and exit. Run this once.
  -i FILE    Your VCF on GRCh38. Quote paths with spaces.
  -n NAME    Name for the output folder (default: file name without .vcf.gz)
  -m FILE    qpAdm setup file (default: resources/qpadm/west_asia.tsv)
  -r DIR     Panel directory to reuse or build
             (default: reference/aadr_qpadm_<setup name>)
  -o DIR     Output directory (default: results/<name>/08_qpadm)
  -s NAME    Sample name in the VCF (default: the first one)
  -M N       Cap individuals per source population (default: $MAXPOP)
  -x F       maxmiss for f2 blocks: the most missingness tolerated per
             population, 0 to 1 (default: $MAXMISS, the strict setting)
  -b F       Jackknife block size in Morgans (default: $BLGSIZE)
  -F         Rebuild the panel even if one is already there
  -h         This message

The target's genotypes are read from your VCF once, at the panel's sites. The
panel itself is fetched from the AADR a few hundred individuals at a time, so
it does not download the whole 4 GB genotype file.
EOF
}

while getopts ":i:n:m:r:o:s:M:x:b:IFh" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    n) NAME=$OPTARG ;;
    m) MODEL=$OPTARG ;;
    r) PANELDIR=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    M) MAXPOP=$OPTARG ;;
    x) MAXMISS=$OPTARG ;;
    b) BLGSIZE=$OPTARG ;;
    I) INSTALL=1 ;;
    F) FORCE=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; usage >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

# --------------------------------------------------------------- install
if [[ $INSTALL -eq 1 ]]; then
  command -v Rscript >/dev/null 2>&1 || die "R is not installed. Install R first: https://cloud.r-project.org"
  mkdir -p "$RLIB"
  MK="$(mktemp -t qpadm_makevars.XXXXXX)"
  trap 'rm -f "$MK"' EXIT

  # Two things commonly break a source install of ADMIXTOOLS2 on macOS, and
  # neither is the package's fault. Both are worked around here for the
  # duration of this build only -- no system files are touched.
  #
  #  1. Command Line Tools whose own libc++ headers are missing. clang looks
  #     in CommandLineTools/usr/include/c++/v1; when that directory is absent
  #     but the SDK has the headers, every compile fails on <cmath>.
  #  2. No gfortran. R's default link flags point at /opt/gfortran, which is a
  #     separate download. ADMIXTOOLS2 has no Fortran sources and gets its
  #     LAPACK and BLAS from R itself, so those flags can simply go.
  if [[ "$(uname -s)" == "Darwin" ]]; then
    SDK="$(xcrun --show-sdk-path 2>/dev/null || true)"
    if [[ -n $SDK && -d "$SDK/usr/include/c++/v1" && ! -d "$(xcode-select -p)/usr/include/c++/v1" ]]; then
      log "working around missing libc++ headers (using the SDK's copy)"
      for v in "" 11 14 17 20; do
        printf 'CXX%sFLAGS += -I%s/usr/include/c++/v1\n' "$v" "$SDK" >> "$MK"
      done
    fi
    if [[ ! -d /opt/gfortran/lib ]] && ! command -v gfortran >/dev/null 2>&1; then
      log "no gfortran found; dropping Fortran link flags (not needed here)"
      printf 'FLIBS =\n' >> "$MK"
    fi
  fi

  log "installing ADMIXTOOLS2 into $RLIB (this takes a few minutes)"
  R_LIBS_USER="$RLIB" R_MAKEVARS_USER="$MK" Rscript -e '
    .libPaths(Sys.getenv("R_LIBS_USER"))
    options(repos = c(CRAN = "https://cloud.r-project.org"))
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
    remotes::install_github("uqrmaie1/admixtools", upgrade = "never", dependencies = TRUE)
    if (!requireNamespace("admixtools", quietly = TRUE)) quit(status = 1)
    cat("admixtools", as.character(packageVersion("admixtools")), "installed\n")
  ' || die "the install failed; the log above says why"
  log "done. Now run: bash scripts/$(basename "$0") -i YOUR.vcf.gz"
  exit 0
fi

[[ -n $INPUT ]] || { usage >&2; die "-i is required (or -I to install)"; }
[[ -f $INPUT ]] || die "no such file: $INPUT"
command -v bcftools >/dev/null 2>&1 || die "bcftools not found"
command -v Rscript >/dev/null 2>&1 || die "R is not installed"

[[ -n $MODEL ]] || MODEL="$REPO_DIR/resources/qpadm/west_asia.tsv"
[[ -f $MODEL ]] || die "no such setup file: $MODEL"
MODEL_NAME="$(basename "$MODEL" .tsv)"
[[ -n $NAME ]] || NAME="$(basename "$INPUT" | sed -e 's/\.vcf\.gz$//' -e 's/\.vcf$//' -e 's/\.bcf$//')"
[[ -n $PANELDIR ]] || PANELDIR="$REPO_DIR/reference/aadr_qpadm_${MODEL_NAME}"
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/$NAME/08_qpadm"

if ! R_LIBS_USER="$RLIB" Rscript -e '
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
  quit(status = if (requireNamespace("admixtools", quietly = TRUE)) 0 else 1)' 2>/dev/null; then
  die "ADMIXTOOLS2 is not installed. Run: bash scripts/$(basename "$0") -I"
fi

mkdir -p "$OUTDIR/work" "$PANELDIR"

# ------------------------------------------------------------ build panel
if [[ $FORCE -eq 1 || ! -s "$PANELDIR/raw/ref.bed" ]]; then
  dl() {
    local url=$1 dest=$2
    [[ -s $dest ]] && return 0
    log "  downloading $(basename "$dest")"
    curl -fsSL -A "$UA" -o "$dest.part" "$url" && mv "$dest.part" "$dest"
  }
  # The metadata files are small and shared with the other AADR steps, so
  # reuse a copy from any panel that already has them.
  for f in "$ANNO_NAME:$ANNO_ID" "$IND_NAME:$IND_ID" "$SNP_NAME:$SNP_ID"; do
    fname=${f%:*}; fid=${f#*:}
    if [[ ! -s "$PANELDIR/$fname" ]]; then
      found=$(find "$REPO_DIR/reference" -maxdepth 2 -name "$fname" -size +1k 2>/dev/null | head -1 || true)
      if [[ -n $found ]]; then
        log "  reusing $fname from $(dirname "$found" | xargs basename)"
        cp "$found" "$PANELDIR/$fname"
      else
        dl "$DV/$fid" "$PANELDIR/$fname"
      fi
    fi
  done
  CHAIN="$PANELDIR/hg19ToHg38.over.chain.gz"
  if [[ ! -s $CHAIN ]]; then
    found=$(find "$REPO_DIR/reference" -maxdepth 2 -name "hg19ToHg38.over.chain.gz" -size +1k 2>/dev/null | head -1 || true)
    if [[ -n $found ]]; then cp "$found" "$CHAIN"; else dl "$CHAIN_URL" "$CHAIN"; fi
  fi

  # --max-date-bp inf is not optional here: the builder defaults to 0, which
  # keeps present-day samples only, and every ancient source would vanish
  # without a word.
  #
  # The builder selects individuals from a region file. Generate one from the
  # setup file so the two can never drift apart: every population named as a
  # source or an outgroup becomes its own label.
  REGION="$PANELDIR/work_regions.tsv"
  mkdir -p "$PANELDIR"
  awk -F'\t' 'BEGIN {OFS="\t"}
    /^#/ || NF < 3 {next}
    $1 == "right" || $1 == "left" {
      n = split($3, g, ";")
      for (i = 1; i <= n; i++) if (g[i] != "") print "group", g[i], $1, $2, "-"
    }' "$MODEL" | sort -u > "$REGION"
  [[ -s $REGION ]] || die "no populations found in $MODEL"
  log "Building the qpAdm panel: $(wc -l < "$REGION" | tr -d ' ') AADR groups"

  "$PYTHON" -I "$SCRIPT_DIR/lib/aadr_build.py" \
    --anno "$PANELDIR/$ANNO_NAME" --ind "$PANELDIR/$IND_NAME" \
    --snp "$PANELDIR/$SNP_NAME" --geno "$DV/$GENO_ID" \
    --region-file "$REGION" --chain "$CHAIN" \
    --max-date-bp inf --max-per-population "$MAXPOP" --min-per-population 1 \
    --out "$PANELDIR/raw"
else
  log "Reusing the panel in $PANELDIR (-F rebuilds it)"
fi
[[ -s "$PANELDIR/raw/ref.bed" ]] || die "panel build produced no ref.bed"
log "Panel: $(wc -l < "$PANELDIR/raw/ref.fam" | tr -d ' ') individuals, \
$(wc -l < "$PANELDIR/raw/ref.bim" | tr -d ' ') variants (unpruned, as qpAdm needs)"

# -------------------------------------------------------- read your genome
if [[ -z $SAMPLE ]]; then
  # awk reads the whole list: `head -1` would exit early, bcftools would get
  # SIGPIPE, and `set -o pipefail` would kill this script without a message.
  SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
  [[ -n $SAMPLE ]] || die "no samples in $INPUT"
fi
bcftools query -l "$INPUT" | awk -v s="$SAMPLE" '$0 == s {f = 1} END {exit !f}' \
  || die "sample '$SAMPLE' is not in $INPUT"

# Reads the whole header rather than exiting at the first contig, for the same
# SIGPIPE reason as above.
CHR_STYLE=$(bcftools view -h "$INPUT" \
  | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
PREFIX=""
[[ $CHR_STYLE == chr* ]] && PREFIX="chr"

CALLS="$OUTDIR/work/calls.tsv"
if [[ ! -s $CALLS ]]; then
  log "Reading your genotypes at the panel's sites (sample: $SAMPLE)"
  awk -v p="$PREFIX" 'BEGIN {OFS="\t"} {print p$1, $4}' "$PANELDIR/raw/ref.bim" \
    | sort -k1,1 -k2,2n > "$OUTDIR/work/sites.tsv"
  bcftools query -s "$SAMPLE" -T "$OUTDIR/work/sites.tsv" \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\n' "$INPUT" > "$CALLS"
  log "  $(wc -l < "$CALLS" | tr -d ' ') records read"
else
  log "Reusing $(wc -l < "$CALLS" | tr -d ' ') cached records"
fi

# ------------------------------------------------------- assemble and run
log "Assembling the combined dataset"
"$PYTHON" -I "$SCRIPT_DIR/lib/qpadm_prep.py" \
  --panel "$PANELDIR/raw" --model "$MODEL" --calls "$CALLS" \
  --out "$OUTDIR/work/qpadm" --target-name "$SAMPLE"

log "Running qpAdm"
R_LIBS_USER="$RLIB" Rscript "$SCRIPT_DIR/lib/qpadm_run.R" \
  "$OUTDIR/work/qpadm" "$OUTDIR/work/qpadm.models.tsv" "$OUTDIR" \
  "$MAXMISS" "$BLGSIZE"

if [[ -s "$OUTDIR/models.tsv" ]]; then
  "$PYTHON" -I "$SCRIPT_DIR/lib/qpadm_report.py" \
    --indir "$OUTDIR" --sample "$SAMPLE" --setup "$MODEL" || log "note: the HTML report failed to build"
fi

echo
log "Done. Results in $OUTDIR"
if [[ -s "$OUTDIR/models.tsv" ]]; then
  echo
  awk -F'\t' 'NR==1 {printf "%-22s %10s  %s\n", "MODEL", "P-VALUE", "VERDICT"; next}
    {printf "%-22s %10s  %s\n", $1, ($4=="" ? "-" : sprintf("%.3g", $4+0)), $6}' "$OUTDIR/models.tsv"
  echo
  echo "p < 0.05 means the model is rejected: those sources cannot produce this"
  echo "genome. p > 0.05 means it survives the test, not that it is correct."
fi
