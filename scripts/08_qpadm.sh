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
ADMIXTOOLS_COMMIT="8f8459011dbbb088b4c8f466319826f407256845"   # 2.0.10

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

source "$SCRIPT_DIR/lib/files.sh"
RLIB=""
if command -v Rscript >/dev/null 2>&1; then
  RLIB=$(r_library "$REPO_DIR") || die "R does not run; try: Rscript --version"
fi

# --------------------------------------------------------------- install
if [[ $INSTALL -eq 1 ]]; then
  command -v Rscript >/dev/null 2>&1 || die "R is not installed. Install R first: https://cloud.r-project.org"
  mkdir -p "$RLIB"
  MK="$(mktemp -t qpadm_makevars.XXXXXX)"
  trap 'rm -f "$MK" "$MK.adm"' EXIT

  # Three things commonly break a source install of ADMIXTOOLS2 on macOS, and
  # none is the package's fault. All are worked around here for the
  # duration of this build only -- no system files are touched.
  #
  #  1. Command Line Tools whose own libc++ headers are missing. clang looks
  #     in CommandLineTools/usr/include/c++/v1; when that directory is absent
  #     but the SDK has the headers, every compile fails on <cmath>.
  #  2. No gfortran. R's default link flags point at /opt/gfortran, which is a
  #     separate download. ADMIXTOOLS2 has no Fortran sources and gets its
  #     LAPACK and BLAS from R itself, so those flags can simply go.
  #  3. conda's R for Apple Silicon names the folder of the gfortran it was
  #     built with, which is not the version conda installs beside it, so the
  #     link stops at "library not found for -lheapt_w" with gfortran right
  #     there. Hence no Fortran flags for ADMIXTOOLS2 on any Mac. Its
  #     dependencies keep theirs: some of them do contain Fortran.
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

  cp "$MK" "$MK.adm"
  if [[ "$(uname -s)" == "Darwin" || -n ${PIPELINE_NO_FLIBS:-} ]]; then printf 'FLIBS =\n' >> "$MK.adm"; fi

  # The version is pinned, so the same results come back next year. Its
  # dependencies are in environment.yml; any that are missing are fetched
  # from CRAN.
  log "installing ADMIXTOOLS2 ${ADMIXTOOLS_COMMIT:0:10} into $RLIB (this takes a few minutes)"
  TARBALL="$(mktemp -d)/admixtools.tar.gz"
  trap 'rm -f "$MK" "$MK.adm"; rm -rf "$(dirname "$TARBALL")"' EXIT
  curl -fL --retry 3 -o "$TARBALL" "https://codeload.github.com/uqrmaie1/admixtools/tar.gz/$ADMIXTOOLS_COMMIT" \
    || die "could not download ADMIXTOOLS2 from GitHub"
  R_LIBS_USER="$RLIB" R_MAKEVARS_USER="$MK" Rscript -e '
    lib <- Sys.getenv("R_LIBS_USER"); .libPaths(c(lib, .libPaths()))
    options(repos = c(CRAN = "https://cloud.r-project.org"))
    need <- c("Rcpp", "RcppArmadillo", "abind", "cli", "crayon", "cubelyr", "data.tree", "digest",
              "doParallel", "dplyr", "foreach", "furrr", "future", "ggplot2", "igraph", "jsonlite",
              "lobstr", "magrittr", "parallelly", "pgenlibr", "quadprog", "purrr", "readr", "rlang",
              "stringi", "stringr", "tibble", "tidyr")
    gone <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
    if (length(gone)) install.packages(gone, lib = lib)
    Sys.setenv(R_MAKEVARS_USER = paste0(Sys.getenv("R_MAKEVARS_USER"), ".adm"))
    install.packages(commandArgs(TRUE)[1], lib = lib, repos = NULL, type = "source",
                     INSTALL_opts = "--no-docs")
    if (!requireNamespace("admixtools", quietly = TRUE)) quit(status = 1)
    cat("admixtools", as.character(packageVersion("admixtools")), "installed\n")
  ' "$TARBALL" || die "the install failed; the log above says why"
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
# An earlier run's answers must not outlive a run that stops half way.
rm -f "$OUTDIR/models.tsv" "$OUTDIR/weights.tsv" "$OUTDIR/about.txt" "$OUTDIR/report.html"

# ------------------------------------------------------------ build panel
# The builder selects individuals from a region file. Generate one from the
# setup file so the two can never drift apart: every population named as a
# source or an outgroup becomes its own label.
REGION="$OUTDIR/work/regions.tsv"
awk -F'\t' 'BEGIN {OFS="\t"}
  /^#/ || NF < 3 {next}
  $1 == "right" || $1 == "left" {
    n = split($3, g, ";")
    for (i = 1; i <= n; i++) if (g[i] != "") print "group", g[i], $1, $2, "-"
  }' "$MODEL" | LC_ALL=C sort -u > "$REGION"
[[ -s $REGION ]] || die "no populations found in $MODEL"

# A panel built before a population was added to the setup file does not hold
# it, and every model naming it would be skipped. So compare, and rebuild.
source "$SCRIPT_DIR/lib/files.sh"
REBUILD=$FORCE
if [[ -s "$PANELDIR/work_regions.tsv" ]] && ! same_lines "$REGION" "$PANELDIR/work_regions.tsv"; then
  log "The setup file names different populations from this panel, so it needs rebuilding"
  REBUILD=1
fi

if [[ $REBUILD -eq 1 || ! -s "$PANELDIR/raw/ref.bed" ]]; then
  # The AADR metadata is shared with every other AADR step, so it comes from
  # one cache rather than a copy per panel. See scripts/lib/aadr_common.sh.
  source "$SCRIPT_DIR/lib/aadr_common.sh"
  META=$(aadr_meta_dir) || die "could not obtain the AADR metadata"
  GENO=$(aadr_geno_source "$META") || die "the local AADR genotype file is not usable"
  CHAIN="$META/hg19ToHg38.over.chain.gz"

  # --max-date-bp inf is not optional here: the builder defaults to 0, which
  # keeps present-day samples only, and every ancient source would vanish
  # without a word.
  log "Building the qpAdm panel: $(wc -l < "$REGION" | tr -d ' ') AADR groups"

  "$PYTHON" -I "$SCRIPT_DIR/lib/aadr_build.py" \
    --anno "$META/$ANNO_NAME" --ind "$META/$IND_NAME" \
    --snp "$META/$SNP_NAME" --geno "$GENO" \
    --region-file "$REGION" --chain "$CHAIN" \
    --max-date-bp inf --max-per-population "$MAXPOP" --min-per-population 1 \
    --out "$PANELDIR/raw.new"
  # Swapped in only once it is complete, so a failed download leaves the old
  # panel as it was instead of half of each.
  [[ -s "$PANELDIR/raw.new/ref.bed" ]] || die "panel build produced no ref.bed"
  rm -rf "$PANELDIR/raw"
  mv "$PANELDIR/raw.new" "$PANELDIR/raw"
  cp "$REGION" "$PANELDIR/work_regions.tsv"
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
awk -v p="$PREFIX" 'BEGIN {OFS="\t"} {print p$1, $4}' "$PANELDIR/raw/ref.bim" \
  | sort -k1,1 -k2,2n > "$OUTDIR/work/sites.tsv"
KEY=$(genome_key "$INPUT" "$SAMPLE") || die "could not identify the sample in $INPUT"
if FOUND=$(find_calls "$REPO_DIR/results/$NAME" "$OUTDIR/work/sites.tsv" "$KEY"); then
  CALLS=$FOUND
  log "Reusing $(wc -l < "$CALLS" | tr -d ' ') records read from this genome at the same sites"
else
  log "Reading your genotypes at the panel's sites (sample: $SAMPLE)"
  read_calls "$INPUT" "$SAMPLE" "$OUTDIR/work/sites.tsv" "$CALLS" || die "could not read your genotypes from $INPUT"
  log "  $(wc -l < "$CALLS" | tr -d ' ') records read"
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
