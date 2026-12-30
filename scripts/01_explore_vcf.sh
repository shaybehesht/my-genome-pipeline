#!/usr/bin/env bash
#
# Step 1: explore a personal-genome VCF before any analysis.
#
# Reports the file format and index, genome build, chromosome naming, samples,
# variant caller, whether the file is a gVCF, variant counts by type and
# chromosome, FILTER values, genotype classes, Ts/Tv, het/hom-alt ratio,
# depth and genotype-quality distributions, allele balance at heterozygous
# sites, and a chromosomal sex check.
#
# The VCF is only read. One exception: if it has no index, an index
# (<file>.tbi or <file>.csi) is written next to it, because later steps need it.
#
# Usage:
#   bash scripts/01_explore_vcf.sh -i /path/to/genome.vcf.gz [-n NAME] [-s SAMPLE] [-o OUTDIR] [-t THREADS]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
AWK_LIB="$SCRIPT_DIR/lib/explore_vcf.awk"

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]

  -i FILE   VCF, VCF.gz or BCF to explore (required). Quote paths with spaces.
  -n NAME   Name for this genome, used for the output folder
            (default: the file name without .vcf.gz)
  -s ID     Sample to analyse if the file has several (default: the first)
  -o DIR    Output folder (default: results/NAME/01_explore inside the repo)
  -t N      Threads for bcftools (default: 4)
  -h        Show this help
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
fmt() { echo "$1" | sed -E -e ':a' -e 's/^([0-9]+)([0-9]{3})/\1,\2/' -e 'ta'; }
pct() { awk -v a="$1" -v b="$2" 'BEGIN { if (b > 0) printf "%.1f%%", 100 * a / b; else printf "NA" }'; }
pct_frac() { awk -v f="$1" 'BEGIN { if (f == "NA") printf "NA"; else printf "%.1f%%", 100 * f }'; }

INPUT=""; NAME=""; SAMPLE=""; OUTDIR=""; THREADS=4
while getopts ":i:n:s:o:t:h" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    n) NAME=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    o) OUTDIR=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    h) usage; exit 0 ;;
    :) die "-$OPTARG needs a value" ;;
    \?) usage >&2; exit 1 ;;
  esac
done
[[ -n $INPUT ]] || { usage >&2; exit 1; }
[[ -f $INPUT ]] || die "file not found: $INPUT"
[[ -f $AWK_LIB ]] || die "missing $AWK_LIB (run the script from a full copy of the repo)"
command -v bcftools >/dev/null || die "bcftools not found. Install it with 'brew install bcftools' or 'conda env create -f environment.yml'."

if [[ -z $NAME ]]; then
  NAME=$(basename "$INPUT" | sed -E 's/\.(g\.)?(vcf(\.b?gz)?|bcf)$//')
fi
OUTDIR=${OUTDIR:-"$REPO_DIR/results/$NAME/01_explore"}
mkdir -p "$OUTDIR"

log "bcftools $(bcftools --version | head -1 | awk '{print $2}')"
log "Input:  $INPUT"
log "Output: $OUTDIR"

# ---------------------------------------------------------------- 1. File format
FILE_FORMAT="unknown"
if command -v htsfile >/dev/null; then
  FILE_FORMAT=$(htsfile "$INPUT" | awk -F'\t' '{print $2}')
fi
VCF="$INPUT"
if [[ $FILE_FORMAT == *gzip-compressed* && $FILE_FORMAT != *BGZF* ]]; then
  log "File is plain gzip, not bgzip, so it cannot be indexed. Writing a bgzipped copy to the output folder."
  VCF="$OUTDIR/$NAME.bgzf.vcf.gz"
  source "$SCRIPT_DIR/lib/files.sh"
  rm -f "$VCF" "$VCF.from" "$VCF.tbi" "$VCF.csi"
  bcftools view --threads "$THREADS" -Oz -o "$VCF" "$INPUT"
  genome_key "$INPUT" "" > "$VCF.from"      # step 11 reuses this copy only for this file
fi

# ---------------------------------------------------------------- 2. Index
INDEX_STATUS="present"
if [[ ! -f "$VCF.tbi" && ! -f "$VCF.csi" ]]; then
  log "No index found. Indexing (about a minute for a 30x genome)..."
  if [[ $VCF == *.bcf ]]; then idx_opt=-c; else idx_opt=-t; fi
  if bcftools index --threads "$THREADS" $idx_opt "$VCF" 2>"$OUTDIR/index.log"; then
    INDEX_STATUS="created"
  else
    INDEX_STATUS="could not be created (see index.log)"
    log "WARNING: indexing failed; continuing without an index."
  fi
fi

# ---------------------------------------------------------------- 3. Header
log "Reading header..."
HEADER="$OUTDIR/header.txt"
bcftools view -h "$VCF" > "$HEADER"

VCF_VERSION=$(grep -m1 '^##fileformat=' "$HEADER" | cut -d= -f2 || true)
VCF_VERSION=${VCF_VERSION:-unknown}

CHR1_LEN=$(grep -m1 -E '^##contig=<ID=(chr)?1[,>]' "$HEADER" | sed -nE 's/.*length=([0-9]+).*/\1/p' || true)
case $CHR1_LEN in
  248956422) BUILD="GRCh38" ;;
  249250621) BUILD="GRCh37" ;;
  248387328) BUILD="T2T-CHM13" ;;
  "")        BUILD="unknown" ;;
  *)         BUILD="unknown" ;;
esac
BUILD_EVIDENCE=${CHR1_LEN:+"chr1 length $CHR1_LEN in ##contig header"}
BUILD_EVIDENCE=${BUILD_EVIDENCE:-"no chr1 length in header"}
REFERENCE_LINE=$(grep -m1 '^##reference=' "$HEADER" | cut -c13-160 || true)

N_CONTIGS=$(grep -c '^##contig=' "$HEADER" || true)
N_EXTRA_CONTIGS=$(grep '^##contig=' "$HEADER" \
  | sed -E 's/^##contig=<ID=([^,>]+).*/\1/' \
  | grep -cvE '^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$' || true)

FIRST_CHROM=$(grep -m1 '^##contig=' "$HEADER" | sed -E 's/^##contig=<ID=([^,>]+).*/\1/' || true)
if [[ -z $FIRST_CHROM ]]; then
  FIRST_CHROM=$(bcftools view -H "$VCF" 2>/dev/null | head -1 | cut -f1 || true)
fi
if [[ $FIRST_CHROM == chr* ]]; then CHROM_STYLE="chr-prefixed (chr1, chr2, ...)"; else CHROM_STYLE="no prefix (1, 2, ...)"; fi

CALLER="unknown"
if   grep -qi 'deepvariant' "$HEADER"; then CALLER="DeepVariant"
elif grep -qi 'dragen' "$HEADER"; then CALLER="DRAGEN"
elif grep -qi 'sentieon' "$HEADER"; then CALLER="Sentieon"
elif grep -qi 'HaplotypeCaller' "$HEADER"; then CALLER="GATK HaplotypeCaller"
elif grep -qi 'strelka' "$HEADER"; then CALLER="Strelka2"
elif grep -qi 'freebayes' "$HEADER"; then CALLER="FreeBayes"
elif grep -q '^##bcftools_call' "$HEADER"; then CALLER="bcftools call"
fi
grep -iE '^##(source=|reference=|[A-Za-z_]*commandline|deepvariant|dragen|sentieon)' "$HEADER" \
  | cut -c1-300 > "$OUTDIR/caller_lines.txt" || true

bcftools query -l "$VCF" > "$OUTDIR/samples.txt"
N_SAMPLES=$(grep -c . "$OUTDIR/samples.txt" || true)
[[ $N_SAMPLES -gt 0 ]] || die "the VCF has no samples (sites-only), so there are no genotypes to analyse."
if [[ -n $SAMPLE ]]; then
  grep -qxF "$SAMPLE" "$OUTDIR/samples.txt" || die "sample '$SAMPLE' is not in the VCF. Samples: $(paste -sd, "$OUTDIR/samples.txt")"
else
  SAMPLE=$(head -1 "$OUTDIR/samples.txt")
fi

FORMAT_TAGS=$(grep '^##FORMAT=<ID=' "$HEADER" | sed -E 's/^##FORMAT=<ID=([^,>]+).*/\1/' | paste -sd, - || true)
has_format() { grep -q "^##FORMAT=<ID=$1," "$HEADER"; }
has_info()   { grep -q "^##INFO=<ID=$1," "$HEADER"; }
has_format GT || die "the VCF has no GT (genotype) field."

GVCF_HEADER="no"
if grep -qE '^##GVCFBlock|^##ALT=<ID=NON_REF|^##ALT=<ID=\*' "$HEADER"; then GVCF_HEADER="yes"; fi

# ---------------------------------------------------------------- 4. One pass over all records
QFMT='%CHROM\t%POS\t%ID\t%REF\t%ALT\t%FILTER\t%QUAL\t[%GT]'
if has_format DP; then QFMT+='\t[%DP]'; DP_SOURCE="FORMAT/DP"
elif has_info DP; then QFMT+='\t%INFO/DP'; DP_SOURCE="INFO/DP"
else QFMT+='\t.'; DP_SOURCE="none"; fi
if has_format GQ; then QFMT+='\t[%GQ]'; else QFMT+='\t.'; fi
if has_format AD; then QFMT+='\t[%AD]'; else QFMT+='\t.'; fi
QFMT+='\n'

log "Scanning all records for sample '$SAMPLE' (a few minutes for a 30x genome)..."
bcftools query -s "$SAMPLE" -f "$QFMT" "$VCF" \
  | awk -v build="$BUILD" -v outdir="$OUTDIR" -f "$AWK_LIB"

sort -t $'\t' -k2,2nr -o "$OUTDIR/filters.tsv" "$OUTDIR/filters.tsv"
sort -t $'\t' -k2,2nr -o "$OUTDIR/genotypes_raw.tsv" "$OUTDIR/genotypes_raw.tsv"

# ---------------------------------------------------------------- 5. bcftools stats (full reference report)
log "Running bcftools stats..."
STATS_STATUS="bcftools_stats.txt"
if ! bcftools stats --threads "$THREADS" -s "$SAMPLE" "$VCF" > "$OUTDIR/bcftools_stats.txt" 2>"$OUTDIR/bcftools_stats.log"; then
  STATS_STATUS="bcftools stats failed (see bcftools_stats.log); the rest of this report is unaffected"
  log "WARNING: $STATS_STATUS"
fi

# ---------------------------------------------------------------- 6. Summary files
M="$OUTDIR/data_metrics.tsv"
m() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$M"; }

GVCF="$GVCF_HEADER"
if [[ $(m gvcf_placeholder_records) -gt 0 ]]; then GVCF="yes"; fi

{
  printf "name\t%s\n" "$NAME"
  printf "input\t%s\n" "$INPUT"
  printf "vcf_used\t%s\n" "$VCF"
  printf "file_format\t%s\n" "$FILE_FORMAT"
  printf "index\t%s\n" "$INDEX_STATUS"
  printf "vcf_version\t%s\n" "$VCF_VERSION"
  printf "build\t%s\n" "$BUILD"
  printf "build_evidence\t%s\n" "$BUILD_EVIDENCE"
  printf "chrom_style\t%s\n" "$( [[ $FIRST_CHROM == chr* ]] && echo chr || echo nochr )"
  printf "n_contigs_header\t%s\n" "$N_CONTIGS"
  printf "caller\t%s\n" "$CALLER"
  printf "n_samples\t%s\n" "$N_SAMPLES"
  printf "sample\t%s\n" "$SAMPLE"
  printf "format_tags\t%s\n" "$FORMAT_TAGS"
  printf "depth_source\t%s\n" "$DP_SOURCE"
  printf "is_gvcf\t%s\n" "$GVCF"
  cat "$M"
} > "$OUTDIR/summary.tsv"

REC=$(m records)
SUMMARY="$OUTDIR/summary.txt"
{
  echo "=================================================================="
  echo " VCF exploration: $NAME"
  echo "=================================================================="
  echo "File:               $INPUT"
  echo "Format:             $FILE_FORMAT"
  echo "Index:              $INDEX_STATUS"
  echo "VCF version:        $VCF_VERSION"
  echo "Genome build:       $BUILD ($BUILD_EVIDENCE)"
  [[ -n $REFERENCE_LINE ]] && echo "##reference:        $REFERENCE_LINE"
  echo "Chromosome names:   $CHROM_STYLE"
  echo "Contigs in header:  $N_CONTIGS ($N_EXTRA_CONTIGS beyond 1-22, X, Y, M)"
  echo "Variant caller:     $CALLER (header lines in caller_lines.txt)"
  echo "Samples in file:    $N_SAMPLES (analysed: $SAMPLE)"
  echo "FORMAT fields:      $FORMAT_TAGS"
  echo "gVCF:               $GVCF"
  echo
  echo "--- Records -------------------------------------------------------"
  echo "Total records:              $(fmt "$REC")"
  echo "PASS (or unfiltered):       $(fmt "$(m pass_records)") ($(pct "$(m pass_records)" "$REC"))"
  echo "SNVs:                       $(fmt "$(m type_SNV)")"
  echo "Indels:                     $(fmt "$(m type_indel)")"
  echo "MNVs:                       $(fmt "$(m type_MNV)")"
  echo "Mixed SNV/indel:            $(fmt "$(m type_mixed)")"
  echo "Symbolic / SV:              $(fmt "$(m type_symbolic_SV)")"
  echo "Reference-only calls:       $(fmt "$(m type_reference_call)")"
  echo "Multiallelic records:       $(fmt "$(m multiallelic_records)") ($(pct "$(m multiallelic_records)" "$REC"))"
  echo "With an rsID:               $(fmt "$(m rsid_records)") ($(pct "$(m rsid_records)" "$REC"))"
  echo "Phased genotypes:           $(fmt "$(m phased_genotypes)")"
  echo "Autosomes / X / Y / MT:     $(fmt "$(m records_autosomes)") / $(fmt "$(m records_X)") / $(fmt "$(m records_Y)") / $(fmt "$(m records_MT)")"
  echo "Other contigs (alt, decoy, HLA, unplaced): $(fmt "$(m records_other_contigs)")"
  echo "  Rough guide for 30x short-read WGS: 3.5-5.5 million SNVs and"
  echo "  0.5-1.1 million indels; more SNVs with African ancestry."
  echo
  echo "--- Genotypes ($SAMPLE) ------------------------------------------"
  echo "Heterozygous (0/1):         $(fmt "$(m gt_het)")"
  echo "Homozygous alt (1/1):       $(fmt "$(m gt_hom_alt)")"
  echo "Het, two alt alleles (1/2): $(fmt "$(m gt_het_alt)")"
  echo "Homozygous ref (0/0):       $(fmt "$(m gt_hom_ref)")"
  echo "Haploid alt / ref:          $(fmt "$(m gt_hap_alt)") / $(fmt "$(m gt_hap_ref)")"
  echo "Missing (./.):              $(fmt "$(m gt_missing)")"
  echo
  echo "--- Quality: PASS biallelic autosomal SNVs ------------------------"
  echo "SNVs used:                  $(fmt "$(( $(m core_auto_snv_het) + $(m core_auto_snv_hom_alt) ))")"
  echo "Ts/Tv:                      $(m ts_tv)   (expect about 1.9-2.1 genome-wide)"
  echo "Het/hom-alt ratio:          $(m het_hom_alt_ratio)   (about 1.4-2.1; higher with African"
  echo "                                       ancestry, lower with parental relatedness)"
  echo "Median depth:               $(m dp_median)   (close to the sequencing depth, e.g. ~30 for 30x; from $DP_SOURCE)"
  echo "Sites with depth < 10:      $(pct_frac "$(m dp_frac_lt10)")"
  echo "Median GQ:                  $(m gq_median)"
  echo "Sites with GQ < 20:         $(pct_frac "$(m gq_frac_lt20)")"
  echo
  echo "--- Allele balance at heterozygous SNVs ----------------------------"
  if [[ $(m het_ab_n) -gt 0 ]]; then
    echo "Median alt-read fraction:   $(m het_ab_median)   (expect close to 0.50)"
    echo "Hets with fraction < 0.25:  $(pct_frac "$(m het_ab_frac_lt025)")   (a large excess can mean contamination"
    echo "Hets with fraction > 0.75:  $(pct_frac "$(m het_ab_frac_gt075)")    or mosaicism; a few % is normal)"
  else
    echo "Not available (no FORMAT/AD field)."
  fi
  echo
  echo "--- Chromosomal sex check (QC only) --------------------------------"
  echo "chrX non-PAR het fraction:  $(m x_nonpar_het_fraction)  (het $(fmt "$(m x_nonpar_het)"), hom-alt $(fmt "$(m x_nonpar_hom_alt)"), haploid $(fmt "$(m x_nonpar_haploid_alt)"))"
  echo "chrY non-PAR variant calls: $(fmt "$(m y_nonpar_nonref)")  (het $(fmt "$(m y_nonpar_het)"), hom-alt $(fmt "$(m y_nonpar_hom_alt)"), haploid $(fmt "$(m y_nonpar_haploid_alt)"); median alt-read fraction $(m y_nonpar_alt_fraction_median))"
  echo "Result:                     $(m sex_check)"
  echo "  (XY-like: chrX het fraction near 0, below 0.2. XX-like: well above 0.4.)"
  Y_N=$(m y_nonpar_nonref); Y_HET=$(m y_nonpar_het)
  if [[ $(m sex_check) == XX-like* && $Y_N -gt 0 ]]; then
    if (( Y_HET * 2 > Y_N )); then
      echo "  Most chrY calls are heterozygous, which a single Y chromosome cannot"
      echo "  produce. This usually means reads from chrX mapped to near-identical"
      echo "  chrY sequence (for example the X-transposed region), a common artefact."
    else
      echo "  Most chrY calls are homozygous. If no Y chromosome is expected, chrY read"
      echo "  coverage in the alignment file (BAM/CRAM) is the next thing to check."
    fi
  fi
  echo
  echo "--- FILTER values (top 10) -----------------------------------------"
  head -10 "$OUTDIR/filters.tsv" | awk -F'\t' '{ printf "  %-30s %s\n", $1, $2 }'
  echo
  echo "--- Notes for the ancestry step ------------------------------------"
  case $BUILD in
    GRCh38) echo "* Build is GRCh38, matching the GRCh38 reference panels (1000 Genomes 30x, HGDP)." ;;
    GRCh37) echo "* Build is GRCh37: the ancestry step will need the GRCh37 1000 Genomes panel or a liftover." ;;
    *)      echo "* Build not determined from the header: check header.txt (##reference, ##contig lines)." ;;
  esac
  if [[ $GVCF == yes ]]; then
    echo "* gVCF: reference calls are explicit and will be used directly."
  else
    echo "* Not a gVCF: reference-panel sites absent from this file will be treated as"
    echo "  homozygous reference, the usual assumption for a single-sample WGS VCF."
  fi
  if [[ $N_SAMPLES -gt 1 ]]; then
    echo "* The file has $N_SAMPLES samples; later steps will analyse '$SAMPLE' (change with -s)."
  fi
  if [[ $(m multiallelic_records) -gt 0 ]]; then
    echo "* Multiallelic records will be split (bcftools norm -m-) before matching to the panel."
  fi
  echo
  echo "Outputs in: $OUTDIR"
  echo "  summary.txt, summary.tsv, per_chromosome.tsv, filters.tsv, genotypes_raw.tsv,"
  echo "  depth_hist.tsv, gq_hist.tsv, allele_balance_hist.tsv, header.txt, caller_lines.txt"
  echo "  Full bcftools report: $STATS_STATUS"
} > "$SUMMARY"

cat "$SUMMARY"
log "Done."
