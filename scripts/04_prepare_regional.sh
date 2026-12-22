#!/usr/bin/env bash
#
# Step 4: build a fine-scale regional reference panel from the AADR.
#
# Downloads the Allen Ancient DNA Resource Human Origins metadata, selects the
# present-day individuals named by a region file, lifts their SNP coordinates
# from hg19 to GRCh38, and runs the same quality control as step 2. The result
# is a folder step 3 can be pointed at with -r.
#
# Only the selected individuals' genotypes are read, so a regional panel costs
# a few hundred MB rather than the 4 GB of the full release.
#
# Usage:
#   bash scripts/04_prepare_regional.sh [-r REGION] [-d DIR] [-G LOCAL.geno]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

# AADR v66.p1 on Harvard Dataverse, doi:10.7910/DVN/FFIDCW (CC0).
AADR_VERSION="v66.p1"
DV="https://dataverse.harvard.edu/api/access/datafile"
ANNO_ID=13994528
IND_ID=13994526
SNP_ID=13994527
GENO_ID=13994808
MD5_ID=13995422
ANNO_NAME="v66.p1_HO.aadr.PUB.anno"
IND_NAME="v66.p1_HO.aadr.patch.PUB.ind"
SNP_NAME="v66.p1_HO.aadr.patch.PUB.snp"
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
UA="my-genome-pipeline/0.1 (reference panel builder)"

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") [options]

  -r REGION  Region definition: a name in resources/regions (without .tsv) or a
             path to your own file (default: iran_focus)
  -d DIR     Output folder (default: reference/aadr_REGION)
  -G FILE    Use a local AADR .geno file instead of fetching over HTTP
  -f MAF     Minor allele frequency filter (default: 0.01)
  -p R2      LD pruning r^2 threshold (default: 0.1)
  -N N       Drop populations with fewer than N individuals (default: 4)
  -M N       Keep at most N individuals per population (default: 40, 0 = all)
  -k         Keep related individuals (skip the KING relatedness filter)
  -F         Rebuild the raw panel even if one is already there
  -t N       Threads for plink2 (default: 4)
  -m MB      Memory for plink2 in MB (default: 8000)
  -h         Show this help

Afterwards, run step 3 against the panel:
  bash scripts/03_ancestry.sh -i YOUR.vcf.gz -r DIR/prepared -o results/NAME/04_regional
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

REGION="iran_focus"; OUTDIR=""; LOCAL_GENO=""; MAF=0.01; R2=0.1
MINPOP=4; MAXPOP=40; THREADS=4; MEMORY=8000; KEEP_RELATED=0; FORCE=0
while getopts ":r:d:G:f:p:N:M:kFt:m:h" opt; do
  case $opt in
    r) REGION=$OPTARG ;;
    d) OUTDIR=$OPTARG ;;
    G) LOCAL_GENO=$OPTARG ;;
    f) MAF=$OPTARG ;;
    p) R2=$OPTARG ;;
    N) MINPOP=$OPTARG ;;
    M) MAXPOP=$OPTARG ;;
    k) KEEP_RELATED=1 ;;
    F) FORCE=1 ;;
    t) THREADS=$OPTARG ;;
    m) MEMORY=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done

command -v plink2 >/dev/null || die "plink2 not found (conda env create -f environment.yml)"
command -v curl >/dev/null || die "curl not found"
"$PYTHON" -c "import numpy" 2>/dev/null \
  || die "$PYTHON needs numpy. Activate the environment: conda activate genome-pipeline"

# Region file: a bare name means resources/regions/NAME.tsv
if [[ -f $REGION ]]; then
  REGION_FILE=$REGION
  REGION_NAME=$(basename "$REGION" .tsv)
else
  REGION_FILE="$REPO_DIR/resources/regions/${REGION%.tsv}.tsv"
  REGION_NAME=${REGION%.tsv}
  [[ -f $REGION_FILE ]] || die "no region file '$REGION'. Available: $(ls "$REPO_DIR/resources/regions" 2>/dev/null | tr '\n' ' ')"
fi
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/reference/aadr_${REGION_NAME}"
mkdir -p "$OUTDIR/work"

HIGH_LD="$REPO_DIR/resources/high-LD-regions-hg38-GRCh38.txt"
[[ -f $HIGH_LD ]] || die "missing $HIGH_LD"

fetch() { # id name
  local id=$1 name=$2
  if [[ -s $OUTDIR/$name ]]; then
    log "have $name"
    return
  fi
  log "downloading $name"
  curl -L --fail --retry 5 -C - -A "$UA" -o "$OUTDIR/$name.part" "$DV/$id"
  mv "$OUTDIR/$name.part" "$OUTDIR/$name"
}

log "AADR $AADR_VERSION Human Origins -> $OUTDIR"
fetch "$ANNO_ID" "$ANNO_NAME"
fetch "$IND_ID" "$IND_NAME"
fetch "$SNP_ID" "$SNP_NAME"
fetch "$MD5_ID" "${AADR_VERSION}__files.md5sum"

# Verify what we downloaded against the release's own checksum list.
if command -v md5sum >/dev/null; then MD5CMD="md5sum"; else MD5CMD="md5 -r"; fi
for name in "$ANNO_NAME" "$IND_NAME" "$SNP_NAME"; do
  want=$(awk -v f="$name" '$NF == f || $NF == "./"f || $NF == "aadr_"f {print $(NF-1); exit}' \
         "$OUTDIR/${AADR_VERSION}__files.md5sum" || true)
  [[ -n $want ]] || { log "WARNING: no checksum listed for $name"; continue; }
  got=$($MD5CMD "$OUTDIR/$name" | awk '{print $1}')
  [[ $want == "$got" ]] || die "checksum mismatch for $name (delete it and rerun)"
done
log "checksums verified"

CHAIN="$OUTDIR/hg19ToHg38.over.chain.gz"
if [[ ! -s $CHAIN ]]; then
  log "downloading liftover chain"
  curl -L --fail --retry 5 -A "$UA" -o "$CHAIN.part" "$CHAIN_URL"
  mv "$CHAIN.part" "$CHAIN"
fi

GENO_ARG="$DV/$GENO_ID"
if [[ -n $LOCAL_GENO ]]; then
  [[ -f $LOCAL_GENO ]] || die "file not found: $LOCAL_GENO"
  GENO_ARG=$LOCAL_GENO
fi

if [[ -s $OUTDIR/raw/ref.bed && -s $OUTDIR/raw/labels.tsv && $FORCE -eq 0 ]]; then
  log "reusing the panel already in $OUTDIR/raw (-F rebuilds it)"
else
log "selecting individuals and building a PLINK panel"
"$PYTHON" -I "$SCRIPT_DIR/lib/aadr_build.py" \
  --anno "$OUTDIR/$ANNO_NAME" \
  --ind "$OUTDIR/$IND_NAME" \
  --snp "$OUTDIR/$SNP_NAME" \
  --geno "$GENO_ARG" \
  --region-file "$REGION_FILE" \
  --chain "$CHAIN" \
  --min-per-population "$MINPOP" \
  --max-per-population "$MAXPOP" \
  --out "$OUTDIR/raw"
fi

[[ -s $OUTDIR/raw/ref.bed ]] || die "panel build produced no ref.bed"

# Liftover can leave a few variants out of position order, and plink2's range
# filters need sorted input. Sorting is only supported into .pgen.
log "sorting variants by position"
plink2 --bfile "$OUTDIR/raw/ref" --make-pgen --sort-vars \
  --threads "$THREADS" --memory "$MEMORY" --out "$OUTDIR/work/sorted" >/dev/null
IN=(--pfile "$OUTDIR/work/sorted")

FILTERS=(--snps-only just-acgt --max-alleles 2 --rm-dup exclude-all
         --exclude range "$HIGH_LD" --maf "$MAF" --geno 0.1 --mind 0.1
         --threads "$THREADS" --memory "$MEMORY")
if (( KEEP_RELATED == 0 )); then
  FILTERS+=(--king-cutoff 0.0884)   # removes one of each pair closer than 3rd degree
fi

log "quality control and LD pruning (plink2)"
plink2 "${IN[@]}" "${FILTERS[@]}" \
  --indep-pairwise 1000 50 "$R2" --out "$OUTDIR/work/prune" >/dev/null

[[ -s $OUTDIR/work/prune.prune.in ]] || die "LD pruning kept no variants; try -p 0.2 or -f 0.005"

KEEPARGS=()
if [[ -s $OUTDIR/work/prune.king.cutoff.out.id ]]; then
  KEEPARGS=(--remove "$OUTDIR/work/prune.king.cutoff.out.id")
  log "removing $(( $(wc -l < "$OUTDIR/work/prune.king.cutoff.out.id") - 1 )) related individuals"
fi

mkdir -p "$OUTDIR/prepared"
plink2 "${IN[@]}" "${FILTERS[@]/--king-cutoff/--king-cutoff-ignore}" \
  "${KEEPARGS[@]}" --extract "$OUTDIR/work/prune.prune.in" \
  --make-bed --out "$OUTDIR/prepared/ref" >/dev/null 2>&1 \
  || plink2 "${IN[@]}" --snps-only just-acgt --max-alleles 2 \
       --rm-dup exclude-all --exclude range "$HIGH_LD" --maf "$MAF" --geno 0.1 \
       --mind 0.1 --threads "$THREADS" --memory "$MEMORY" "${KEEPARGS[@]}" \
       --extract "$OUTDIR/work/prune.prune.in" --make-bed --out "$OUTDIR/prepared/ref" >/dev/null

# Keep only the labels of samples that survived QC.
awk 'NR==FNR {keep[$2]=1; next} FNR==1 || ($1 in keep)' \
  "$OUTDIR/prepared/ref.fam" "$OUTDIR/raw/labels.tsv" > "$OUTDIR/prepared/labels.tsv"
cp "$OUTDIR/raw/selection.tsv" "$OUTDIR/prepared/selection.tsv"

N_IND=$(wc -l < "$OUTDIR/prepared/ref.fam" | tr -d ' ')
N_SNP=$(wc -l < "$OUTDIR/prepared/ref.bim" | tr -d ' ')
N_POP=$(awk -F'\t' 'NR>1 {print $3}' "$OUTDIR/prepared/labels.tsv" | sort -u | wc -l | tr -d ' ')
N_REG=$(awk -F'\t' 'NR>1 {print $2}' "$OUTDIR/prepared/labels.tsv" | sort -u | wc -l | tr -d ' ')

{
  echo -e "key\tvalue"
  echo -e "source\tAADR $AADR_VERSION Human Origins, present-day individuals"
  echo -e "doi\t10.7910/DVN/FFIDCW"
  echo -e "region_file\t$(basename "$REGION_FILE")"
  echo -e "build\tGRCh38 (lifted from hg19 with UCSC chains)"
  echo -e "individuals\t$N_IND"
  echo -e "populations\t$N_POP"
  echo -e "regions\t$N_REG"
  echo -e "variants\t$N_SNP"
  echo -e "maf\t$MAF"
  echo -e "ld_r2\t$R2"
  echo -e "max_per_population\t$MAXPOP"
  echo -e "related_removed\t$(( KEEP_RELATED == 0 ? 1 : 0 ))"
} > "$OUTDIR/prepared/panel_info.tsv"

cat >&2 <<EOF

Regional panel ready: $OUTDIR/prepared
  $N_IND individuals, $N_POP populations, $N_REG regions, $N_SNP variants

Populations per region:
$(awk -F'\t' 'NR>1 {n[$2]++; p[$2"\t"$3]=1} END {for (k in p) {split(k,a,"\t"); c[a[1]]++} for (r in n) printf "  %-18s %5d individuals  %3d populations\n", r, n[r], c[r]}' "$OUTDIR/prepared/labels.tsv" | sort)

Next, run the ancestry analysis against it:
  bash scripts/03_ancestry.sh -i YOUR.vcf.gz -r $OUTDIR/prepared -o results/NAME/04_regional

The raw panel in $OUTDIR/raw and the AADR metadata can be deleted afterwards;
only $OUTDIR/prepared is needed.
EOF
