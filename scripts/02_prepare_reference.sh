#!/usr/bin/env bash
#
# Step 2 (run once): download and prepare the ancestry reference panel.
#
# Default panel: the harmonized HGDP + 1000 Genomes panel (about 4,100
# genomes from about 80 populations, GRCh38), packaged by the PGS Catalog
# Calculator from the gnomAD v3.1 release (Koenig et al. 2024, Genome Research).
# Smaller alternative: 1000 Genomes only (-p 1kgp).
#
# What it does:
#   1. Downloads the panel archive (resumable) and checks its MD5.
#   2. Extracts the GRCh38 files.
#   3. Keeps unrelated samples and autosomal biallelic SNVs with MAF >= 5% and
#      < 10% missing calls, removes long-range LD regions, and LD-prunes
#      (r2 < 0.1 by default).
#
#      pgsc_calc, whose archive this is, prunes at r2 < 0.05. That is tuned for
#      polygenic scoring; for ancestry PCA it is harsher than it needs to be. On
#      the HGDP+1kGP panel it leaves ~45,000 SNPs, against ~150,000 at 0.1, and
#      more independent markers means a better-resolved PCA. Pass -r 0.05 to
#      reproduce the pgsc_calc behaviour.
#   4. Writes reference/PANEL/prepared/: ref.bed/.bim/.fam, labels.tsv,
#      panel_info.tsv. Step 3 reads these.
#
# Usage:
#   bash scripts/02_prepare_reference.sh [-p hgdp1kgp|1kgp] [-d DIR] [-a ARCHIVE] [-t THREADS] [-m MEMORY_MB] [-r R2]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
HIGH_LD="$REPO_DIR/resources/high-LD-regions-hg38-GRCh38.txt"

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") [options]

  -p PANEL   hgdp1kgp (default; 15 GB download) or 1kgp (6.9 GB download)
  -d DIR     Where to keep the reference (default: reference/ in the repo)
  -a FILE    Use an archive you already downloaded instead of downloading
  -t N       Threads for plink2 (default: 4)
  -m MB      Memory limit for plink2 in MB (default: plink2 decides)
  -f MAF     Minimum minor-allele frequency (default: 0.05)
  -r R2      LD-pruning r2 threshold (default: 0.1; pgsc_calc uses 0.05, which
             keeps about a third as many SNPs)
  -g COLUMN  Column in the panel's .psam holding the broad group
             (default: detected, e.g. SuperPop)
  -c COLUMN  Column holding the population (default: detected, e.g. Population)
  -h         Show this help

Disk space: about 2.5x the download size while preparing. Afterwards only
reference/PANEL/prepared/ (a few hundred MB) is needed.
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
md5_of() { if command -v md5sum >/dev/null; then md5sum "$1" | awk '{print $1}'; else md5 -q "$1"; fi; }

PANEL="hgdp1kgp"; REF_ROOT="$REPO_DIR/reference"; ARCHIVE=""; THREADS=4; MEMORY=""; MAF="0.05"; R2="0.1"
GROUP_COL=""; POP_COL=""
while getopts ":p:d:a:t:m:f:g:c:r:h" opt; do
  case $opt in
    p) PANEL=$OPTARG ;;
    d) REF_ROOT=$OPTARG ;;
    a) ARCHIVE=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    m) MEMORY=$OPTARG ;;
    f) MAF=$OPTARG ;;
    r) R2=$OPTARG ;;
    g) GROUP_COL=$OPTARG ;;
    c) POP_COL=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done

case $PANEL in
  hgdp1kgp)
    URL="https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/pgsc_HGDP+1kGP_v1.tar.zst"
    MD5="2bd3586e9a09700f9bcbe62ba4dcee49"; SIZE_GB=15 ;;
  1kgp)
    URL="https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/pgsc_1000G_v1.tar.zst"
    MD5="ce0727ec7e975bc5e4107f0e916b46c6"; SIZE_GB=7 ;;
  *) die "unknown panel '$PANEL' (use hgdp1kgp or 1kgp)" ;;
esac

for tool in plink2 zstd tar curl python3; do
  command -v "$tool" >/dev/null || die "$tool not found. Create the conda environment: conda env create -f environment.yml"
done
python3 -c "import numpy, pandas" 2>/dev/null || die "python3 needs numpy and pandas (conda env create -f environment.yml)"
[[ -f $HIGH_LD ]] || die "missing $HIGH_LD (run from a full copy of the repo)"

PANEL_DIR="$REF_ROOT/$PANEL"
EXTRACT="$PANEL_DIR/extracted"
OUT="$PANEL_DIR/prepared"
WORK="$OUT/work"
mkdir -p "$PANEL_DIR" "$EXTRACT" "$WORK"
log "plink2: $(plink2 --version | head -1)"
log "Panel: $PANEL -> $PANEL_DIR"

# ---------------------------------------------------------------- 1. Download
if [[ -n $ARCHIVE ]]; then
  [[ -f $ARCHIVE ]] || die "archive not found: $ARCHIVE"
  log "Using existing archive $ARCHIVE (MD5 not checked)"
else
  ARCHIVE="$PANEL_DIR/$(basename "$URL")"
  if [[ -f "$ARCHIVE.verified" ]]; then
    log "Archive already downloaded and verified."
  else
    free_gb=$(df -Pk "$PANEL_DIR" | awk 'NR == 2 { printf "%d", $4 / 1024 / 1024 }')
    need_gb=$(( SIZE_GB * 5 / 2 ))
    if (( free_gb < need_gb )); then
      die "only ${free_gb} GB free in $PANEL_DIR; about ${need_gb} GB is needed. Use -d to pick another disk."
    fi
    log "Downloading about ${SIZE_GB} GB from $URL"
    log "If it stops, run the same command again: the download resumes."
    if ! curl -L --fail --retry 5 --retry-delay 15 -C - -o "$ARCHIVE" "$URL"; then
      log "curl reported an error; checking whether the file is complete anyway."
    fi
    log "Checking MD5 (a minute or two)..."
    got=$(md5_of "$ARCHIVE")
    [[ $got == "$MD5" ]] || die "MD5 mismatch: got $got, expected $MD5. Run the script again to resume; if it keeps failing, delete $ARCHIVE and rerun."
    touch "$ARCHIVE.verified"
  fi
fi

# ---------------------------------------------------------------- 2. Extract GRCh38 files
if ! ls "$EXTRACT"/GRCh38_*.psam >/dev/null 2>&1; then
  log "Extracting the GRCh38 files (several minutes)..."
  if tar --version 2>/dev/null | grep -q 'GNU tar'; then
    zstd -dc "$ARCHIVE" | tar -xf - -C "$EXTRACT" --wildcards 'GRCh38*' \
      || die "extraction failed. List the archive with: zstd -dc '$ARCHIVE' | tar -tf - | head"
  else
    zstd -dc "$ARCHIVE" | tar -xf - -C "$EXTRACT" 'GRCh38*' \
      || die "extraction failed. List the archive with: zstd -dc '$ARCHIVE' | tar -tf - | head"
  fi
fi

PSAM=$(ls "$EXTRACT"/GRCh38_*_ALL.psam 2>/dev/null | head -1 || true)
[[ -n $PSAM ]] || PSAM=$(ls "$EXTRACT"/GRCh38_*.psam 2>/dev/null | head -1 || true)
[[ -n $PSAM ]] || die "no GRCh38 .psam found in $EXTRACT. Files there: $(ls "$EXTRACT" | tr '\n' ' ')"
PREFIX="${PSAM%.psam}"

if [[ ! -f "$PREFIX.pgen" ]]; then
  [[ -f "$PREFIX.pgen.zst" ]] || die "no $PREFIX.pgen or .pgen.zst found"
  log "Decompressing $(basename "$PREFIX").pgen.zst..."
  plink2 --zst-decompress "$PREFIX.pgen.zst" "$PREFIX.pgen"
fi
PFILE=(--pfile "$PREFIX")
if [[ -f "$PREFIX.pvar.zst" ]]; then PFILE+=(vzs)
elif [[ ! -f "$PREFIX.pvar" ]]; then die "no $PREFIX.pvar or .pvar.zst found"; fi

KING=$(ls "$EXTRACT"/GRCh38_*king.cutoff.out.id 2>/dev/null | head -1 || true)
if [[ -z $KING ]]; then
  log "WARNING: no KING relatedness file found; related samples will be kept."
fi

# ---------------------------------------------------------------- 3. QC and LD pruning
FILTERS=(
  --chr 1-22
  --snps-only just-acgt
  --max-alleles 2
  --set-all-var-ids '@:#:$r:$a'
  --rm-dup exclude-all
  --exclude range "$HIGH_LD"
  --maf "$MAF"
  --geno 0.1
  --mind 0.1
  --threads "$THREADS"
)
[[ -n $KING ]] && FILTERS+=(--remove "$KING")
[[ -n $MEMORY ]] && FILTERS+=(--memory "$MEMORY")

log "QC and LD pruning (10-30 minutes)..."
plink2 "${PFILE[@]}" "${FILTERS[@]}" --indep-pairwise 1000 50 "$R2" --out "$WORK/prune"

log "Writing the pruned reference..."
plink2 "${PFILE[@]}" "${FILTERS[@]}" --extract "$WORK/prune.prune.in" --make-bed --out "$OUT/ref"

# ---------------------------------------------------------------- 4. Labels and panel info
LABEL_ARGS=(--psam "$PSAM" --fam "$OUT/ref.fam" --out "$OUT/labels.tsv")
[[ -n $GROUP_COL ]] && LABEL_ARGS+=(--group-col "$GROUP_COL")
[[ -n $POP_COL ]] && LABEL_ARGS+=(--pop-col "$POP_COL")
python3 "$SCRIPT_DIR/lib/make_labels.py" "${LABEL_ARGS[@]}"

N_SAMPLES=$(wc -l < "$OUT/ref.fam" | tr -d ' ')
N_SNPS=$(wc -l < "$OUT/ref.bim" | tr -d ' ')
{
  printf "panel\t%s\n" "$PANEL"
  printf "source\t%s\n" "$URL"
  printf "build\tGRCh38\n"
  printf "prepared\t%s\n" "$(date +%Y-%m-%d)"
  printf "plink2\t%s\n" "$(plink2 --version | head -1)"
  printf "samples\t%s\n" "$N_SAMPLES"
  printf "snps\t%s\n" "$N_SNPS"
  printf "filters\tautosomal biallelic SNVs; MAF >= %s; missingness < 0.1; unrelated; long-range LD regions removed; --indep-pairwise 1000 50 %s\n" "$MAF" "$R2"
} > "$OUT/panel_info.tsv"

log "Done: $N_SAMPLES reference samples, $N_SNPS SNPs in $OUT"
log "To free space you can now delete $EXTRACT and $ARCHIVE (step 3 only needs $OUT)."
