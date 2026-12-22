#!/usr/bin/env bash
#
# Step 9: Neanderthal ancestry.
#
# Estimated as a ratio of two f4 statistics, which is the method the published
# figures come from:
#
#   alpha = f4(Altai, Chimp; you, Mbuti) / f4(Altai, Chimp; Vindija, Mbuti)
#
# The numerator is how much more allele sharing a Neanderthal has with you than
# with an African who has essentially none. The denominator is that same
# quantity for a genome that is Neanderthal. The ratio is your fraction.
#
# Your number is computed alongside French, Han, Yoruba and a dozen others,
# from the same statistic and the same SNPs. That is the point: the Human
# Origins array was designed from present-day human variation, so it
# under-samples the sites where archaic ancestry shows, and absolute
# percentages off it are biased. Published anchors sitting where they should
# is the only practical check, and your value is only meaningful beside them.
#
# Needs ADMIXTOOLS2. Install it once with: bash scripts/08_qpadm.sh -I
#
# Usage:
#   bash scripts/09_archaic.sh -i /path/to/genome.vcf.gz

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

INPUT=""; NAME=""; SETUP=""; OUTDIR=""; PANELDIR=""; SAMPLE=""
MAXPOP=40; MAXMISS=0; BLGSIZE=0.05; FORCE=0

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]

  -i FILE    Your VCF on GRCh38 (required). Quote paths with spaces.
  -n NAME    Name for the output folder (default: file name without .vcf.gz)
  -m FILE    Setup file (default: resources/archaic/neanderthal.tsv)
  -r DIR     Panel directory to reuse or build
             (default: reference/aadr_archaic_<setup name>)
  -o DIR     Output directory (default: results/<name>/09_archaic)
  -s NAME    Sample name in the VCF (default: the first one)
  -M N       Cap individuals per population (default: $MAXPOP)
  -x F       maxmiss for f2 blocks, 0 to 1 (default: $MAXMISS)
  -b F       Jackknife block size in Morgans (default: $BLGSIZE)
  -F         Rebuild the panel even if one is already there
  -h         This message
EOF
}

while getopts ":i:n:m:r:o:s:M:x:b:Fh" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    n) NAME=$OPTARG ;;
    m) SETUP=$OPTARG ;;
    r) PANELDIR=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    M) MAXPOP=$OPTARG ;;
    x) MAXMISS=$OPTARG ;;
    b) BLGSIZE=$OPTARG ;;
    F) FORCE=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; usage >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

# -i is not needed when the genotypes are already cached. Steps 8 and 9 read
# the genome at the same sites -- both panels come from the same AADR variant
# set -- so a run of either leaves a calls file the other can use. Re-reading a
# whole-genome VCF to arrive at a file that already exists is several minutes
# for nothing.
if [[ -n $INPUT ]]; then
  [[ -f $INPUT ]] || die "no such file: $INPUT"
  command -v bcftools >/dev/null 2>&1 || die "bcftools not found"
elif [[ -z $NAME ]]; then
  usage >&2
  die "give -i YOUR.vcf.gz, or -n NAME to reuse genotypes already read for that name"
fi
command -v Rscript >/dev/null 2>&1 || die "R is not installed"

[[ -n $SETUP ]] || SETUP="$REPO_DIR/resources/archaic/neanderthal.tsv"
[[ -f $SETUP ]] || die "no such setup file: $SETUP"
SETUP_NAME="$(basename "$SETUP" .tsv)"
[[ -n $NAME ]] || NAME="$(basename "$INPUT" | sed -e 's/\.vcf\.gz$//' -e 's/\.vcf$//' -e 's/\.bcf$//')"
[[ -n $PANELDIR ]] || PANELDIR="$REPO_DIR/reference/aadr_archaic_${SETUP_NAME}"
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/$NAME/09_archaic"

if ! R_LIBS_USER="$RLIB" Rscript -e '
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
  quit(status = if (requireNamespace("admixtools", quietly = TRUE)) 0 else 1)' 2>/dev/null; then
  die "ADMIXTOOLS2 is not installed. Run: bash scripts/08_qpadm.sh -I"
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
  for f in "$ANNO_NAME:$ANNO_ID" "$IND_NAME:$IND_ID" "$SNP_NAME:$SNP_ID"; do
    fname=${f%:*}; fid=${f#*:}
    if [[ ! -s "$PANELDIR/$fname" ]]; then
      found=$(find "$REPO_DIR/reference" -maxdepth 2 -name "$fname" -size +1k 2>/dev/null | head -1 || true)
      if [[ -n $found ]]; then
        log "  reusing $fname"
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

  # Both "pop" and "test" rows name populations the dataset needs.
  REGION="$PANELDIR/work_regions.tsv"
  awk -F'\t' 'BEGIN {OFS="\t"}
    /^#/ || NF < 3 {next}
    $1 == "pop" || $1 == "test" {
      n = split($3, g, ";")
      for (i = 1; i <= n; i++) if (g[i] != "") print "group", g[i], $1, $2, "-"
    }' "$SETUP" | sort -u > "$REGION"
  [[ -s $REGION ]] || die "no populations found in $SETUP"
  log "Building the archaic panel: $(wc -l < "$REGION" | tr -d ' ') AADR groups"

  # --max-date-bp inf is essential here, far more than elsewhere: the builder
  # keeps present-day samples only by default, and the Altai Neanderthal is
  # dated to about 122,000 BP. Without it every archaic genome is dropped and
  # the step has nothing to measure against.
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

# The whole step rests on having two separate Neanderthal genomes, so check
# rather than discover it in a meaningless ratio later.
for need in Altai Vindija Chimp Mbuti; do
  n=$(awk -F'\t' -v p="$need" 'NR > 1 && $3 == p {c++} END {print c + 0}' \
        "$PANELDIR/raw/labels.tsv")
  [[ $n -gt 0 ]] || die "the panel has no '$need'; the f4 ratio cannot be formed"
  log "  $need: $n individual(s)"
done
log "Panel: $(wc -l < "$PANELDIR/raw/ref.fam" | tr -d ' ') individuals, \
$(wc -l < "$PANELDIR/raw/ref.bim" | tr -d ' ') variants (unpruned)"

# -------------------------------------------------------- read your genome
CALLS="$OUTDIR/work/calls.tsv"
# Look for genotypes another step already read -- but only at THESE sites.
# Steps 3, 4 and 5 cache calls at their own panels' variants (99,071 and
# 69,584), and a file from one of those would line up with nothing here while
# looking perfectly valid. The sibling sites.tsv records which positions were
# asked for, so match its length against this panel's before trusting it.
if [[ ! -s $CALLS ]]; then
  want=$(wc -l < "$PANELDIR/raw/ref.bim" | tr -d ' ')
  for other in "$REPO_DIR/results/$NAME"/*/work/calls.tsv; do
    [[ -s $other ]] || continue
    [[ $other -ef $CALLS ]] && continue
    sites="$(dirname "$other")/sites.tsv"
    [[ -s $sites ]] || continue
    have=$(wc -l < "$sites" | tr -d ' ')
    [[ $have -eq $want ]] || continue
    step=$(basename "$(dirname "$(dirname "$other")")")
    log "Reusing genotypes at the same $want sites, read earlier by $step"
    cp "$other" "$CALLS"
    break
  done
fi
if [[ ! -s $CALLS && -z $INPUT ]]; then
  die "no cached genotypes for '$NAME'; give -i YOUR.vcf.gz"
fi

if [[ -z $SAMPLE && -n $INPUT ]]; then
  # awk reads the whole list: `head -1` would exit early, bcftools would get
  # SIGPIPE, and `set -o pipefail` would kill this script without a message.
  SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
  [[ -n $SAMPLE ]] || die "no samples in $INPUT"
fi
if [[ -n $INPUT ]]; then
  bcftools query -l "$INPUT" | awk -v s="$SAMPLE" '$0 == s {f = 1} END {exit !f}' \
    || die "sample '$SAMPLE' is not in $INPUT"
fi
[[ -n $SAMPLE ]] || SAMPLE="$NAME"

if [[ ! -s $CALLS ]]; then
  CHR_STYLE=$(bcftools view -h "$INPUT" \
    | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
  PREFIX=""
  [[ $CHR_STYLE == chr* ]] && PREFIX="chr"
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
  --panel "$PANELDIR/raw" --model "$SETUP" --calls "$CALLS" \
  --out "$OUTDIR/work/archaic" --target-name "$SAMPLE"

log "Computing f4 ratios"
R_LIBS_USER="$RLIB" Rscript "$SCRIPT_DIR/lib/archaic_run.R" \
  "$OUTDIR/work/archaic" "$SETUP" "$OUTDIR" "$MAXMISS" "$BLGSIZE"

log "Done. Results in $OUTDIR"
