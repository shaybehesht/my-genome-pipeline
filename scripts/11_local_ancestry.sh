#!/usr/bin/env bash
#
# Step 11: local ancestry with RFMix.
#
# Every earlier step answers "how much": 33% this, 12% that, averaged over the
# whole genome. This one answers "where". It walks each chromosome and labels
# every stretch with the ancestry it came from.
#
# The reason that is worth the trouble is segment length. Ancestry from a
# recent ancestor arrives in a few long blocks, because few generations of
# recombination have had the chance to cut them up. Ancient admixture arrives
# as many short fragments. The genome-wide percentage is identical in both
# cases; only the segments can tell them apart. So this is the step that can
# distinguish a great-grandparent from a migration a hundred generations back.
#
# Needs step 10's phased reference, which is slow but only has to be built
# once. This step reads your genome exactly once, at the reference's sites.
#
# Usage:
#   bash scripts/11_local_ancestry.sh -i /path/to/genome.vcf.gz
#   bash scripts/11_local_ancestry.sh -i /path/to/genome.vcf.gz -c 22

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

INPUT=""; NAME=""; REFDIR=""; OUTDIR=""; SAMPLE=""; CHROMS=""
THREADS=4; GENS=8; NODE_SIZE=5; WINDOW=0.2; FORCE=0; BALANCE=1

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") -i INPUT.vcf.gz [options]

  -i FILE    Your VCF on GRCh38 (required). Quote paths with spaces.
  -n NAME    Output folder name (default: file name without .vcf.gz)
  -r DIR     Phased reference from step 10
             (default: reference/local_ancestry)
  -o DIR     Output directory (default: results/<name>/11_local_ancestry)
  -s NAME    Sample name in the VCF (default: the first one)
  -c LIST    Chromosomes, e.g. "22" or "1 2 3" (default: all 22, and it stops
             if step 10 has not finished every one of them)
  -G N       Generations since admixture, RFMix's -G (default: $GENS)
  -w F       CRF window size in cM, RFMix's -c (default: $WINDOW)
  -N N       Random forest terminal node size (default: $NODE_SIZE)
  -t N       Threads (default: $THREADS)
  -B         Do NOT balance the reference groups (not recommended; see below)
  -F         Redo chromosomes already done
  -h         This message

By default every reference group is cut to the size of the smallest, because
RFMix classifies with a random forest and a forest trained on lopsided classes
wins by guessing the big one. Measured on simulated genomes with known answers,
balancing moved overall accuracy from 68% to 80%, and Middle Eastern segments
from 52% (useless) to 84% (usable). -B turns that off, which is almost always
the wrong choice.

-G is the one knob worth thinking about. It tells RFMix roughly how long ago
the mixing happened, which sets how short a segment it will believe in. Too
high and it chops your chromosomes into noise; too low and it misses real
recent ancestry. The default of 8 suits ancestry that is old but not ancient.
EOF
}

while getopts ":i:n:r:o:s:c:G:w:N:t:BFh" opt; do
  case $opt in
    i) INPUT=$OPTARG ;; n) NAME=$OPTARG ;; r) REFDIR=$OPTARG ;;
    o) OUTDIR=$OPTARG ;; s) SAMPLE=$OPTARG ;; c) CHROMS=$OPTARG ;;
    G) GENS=$OPTARG ;; w) WINDOW=$OPTARG ;; N) NODE_SIZE=$OPTARG ;;
    t) THREADS=$OPTARG ;; B) BALANCE=0 ;; F) FORCE=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; usage >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

[[ -n $INPUT ]] || { usage >&2; die "-i is required"; }
[[ -f $INPUT ]] || die "no such file: $INPUT"
for t in bcftools rfmix SHAPEIT5_phase_common; do
  command -v $t >/dev/null 2>&1 || die "$t not found. Run:
  conda env update -n genome-pipeline -f environment.yml
  conda activate genome-pipeline"
done

[[ -n $REFDIR ]] || REFDIR="$REPO_DIR/reference/local_ancestry"
[[ -s "$REFDIR/sample_map.tsv" ]] || die "no phased reference in $REFDIR; run step 10 first"
[[ -n $NAME ]] || NAME="$(basename "$INPUT" | sed -e 's/\.vcf\.gz$//' -e 's/\.vcf$//' -e 's/\.bcf$//')"
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/results/$NAME/11_local_ancestry"

if [[ -z $CHROMS ]]; then
  # Percentages from part of a genome look exactly like percentages from all
  # of it, so a partial reference has to be asked for by name.
  CHROMS=$(seq 1 22 | tr '\n' ' ')
  GONE=$("$PYTHON" -I "$SCRIPT_DIR/lib/provenance.py" missing-chroms "$REFDIR")
  [[ -z $GONE ]] || die "the phased reference in $REFDIR is incomplete. Missing or unfinished: chromosome $GONE.
Run step 10 or scripts/fetch_prebuilt.sh again to finish it, or name the
chromosomes you want with -c."
fi
log "chromosomes: $CHROMS"

mkdir -p "$OUTDIR/work"

# This is the one step that jumps from chromosome to chromosome instead of
# reading straight through, so it is the one step that needs an index.
source "$SCRIPT_DIR/lib/files.sh"
ORIGINAL=$INPUT
INPUT=$(indexed_vcf "$INPUT" "$REPO_DIR/results/$NAME/01_explore/$NAME.bgzf.vcf.gz" \
  "$OUTDIR/work/input.bgzf.vcf.gz" "$THREADS") \
  || die "could not make an indexed copy of $INPUT; is the file complete?"

if [[ -z $SAMPLE ]]; then
  # awk reads the whole list: `head -1` would exit early, bcftools would get
  # SIGPIPE, and `set -o pipefail` would kill this script without a message.
  SAMPLE=$(bcftools query -l "$INPUT" | awk 'NR == 1 {print}')
  [[ -n $SAMPLE ]] || die "no samples in $INPUT"
fi
bcftools query -l "$INPUT" | awk -v s="$SAMPLE" '$0 == s {f = 1} END {exit !f}' \
  || die "sample '$SAMPLE' is not in $INPUT"
log "sample: $SAMPLE"

# Your VCF names chromosomes one way and the panel may name them another.
# Reads the whole header rather than exiting at the first contig, for the
# SIGPIPE reason above.
CHR_STYLE=$(bcftools view -h "$INPUT" \
  | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
PREFIX=""
[[ $CHR_STYLE == chr* ]] && PREFIX="chr"

# ------------------------------------------------- whose files are in here?
# Every chromosome's files carry a note of the genome, sample, reference and
# settings they came from. Anything without a matching note is deleted before
# work starts: it may be another person's, and a half-replaced folder would be
# summarised as if it were one genome.
KEY=$(genome_key "$ORIGINAL" "$SAMPLE") || die "could not identify the sample in $ORIGINAL"
MAP_ID=$(sites_key "$REFDIR/sample_map.tsv")
SETTINGS="v2 G$GENS c$WINDOW n$NODE_SIZE balance$BALANCE"
chrom_note() {
  [[ -s "$REFDIR/chr$1.phased.bcf" ]] || { echo "no reference"; return 0; }
  printf '%s\t%s\t%s\t%s\n' "$KEY" "$MAP_ID" "$SETTINGS" \
    "$(bcftools index -n "$REFDIR/chr$1.phased.bcf" 2>/dev/null) variants, $(wc -c < "$REFDIR/chr$1.phased.bcf" | tr -d ' ') bytes, map $(cksum < "$REFDIR/chr$1.gmap" | tr ' ' '-')"
}
# A finished chromosome also records its sample and the SHA-256 of its result
# files, written last. Results that were swapped, edited or cut short since
# then do not match, and that chromosome is done again from the start.
finished() {   # finished CHROM -- are its results the ones this step wrote?
  local w="$OUTDIR/work/chr$1"
  [[ -s "$w.from" && -s "$w.done" && "$(cat "$w.from")" == "$(chrom_note "$1")" ]] \
    && [[ "$(result_sums "$1")" == "$(cat "$w.done")" ]] && right_sample "$1"
}
result_sums() { "$PYTHON" -I "$SCRIPT_DIR/lib/provenance.py" sums "$OUTDIR/chr$1".{msp.tsv,fb.tsv,rfmix.Q}; }
right_sample() {   # the .msp file must hold this sample and nobody else
  awk -F'\t' -v s="$SAMPLE" 'NR == 2 {ok = (NF == 8 && $7 == s ".0" && $8 == s ".1")} END {exit !ok}' \
    "$OUTDIR/chr$1.msp.tsv"
}
rm -f "$OUTDIR/segments.tsv" "$OUTDIR/report.html" "$OUTDIR/summary.txt" "$OUTDIR/work/balanced.tsv" "$OUTDIR/work/balanced.txt"
for c in $(seq 1 22); do
  if [[ $FORCE -eq 1 ]] || ! finished "$c"; then
    rm -f "$OUTDIR/chr$c".* "$OUTDIR/work/chr$c".*
  fi
done

for c in $CHROMS; do
  REF="$REFDIR/chr${c}.phased.bcf"
  [[ -s $REF && -s $REF.csi ]] || die "chr$c: no finished phased reference in $REFDIR; run step 10"
  OUT="$OUTDIR/work/chr${c}"
  if [[ -s "$OUT.done" ]]; then
    log "chr$c already done and verified, skipping (-F redoes it)"
    continue
  fi
  chrom_note "$c" > "$OUT.from"

  # ---------------------------------------------------- your genotypes
  log "chr$c: reading your genotypes at the reference's sites"
  # The reference may call this chromosome "22" while your VCF calls it
  # "chr22", so each file is addressed in its own spelling. What comes out is
  # written with the reference's name, position by position, and so always
  # lines up with it.
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$REF" 2>/dev/null > "$OUT.ref_alleles"
  cut -f1,2 "$OUT.ref_alleles" > "$OUT.sites.ref"
  awk -v p="$PREFIX" 'BEGIN {OFS="\t"} {c = $1; sub(/^chr/, "", c); print p c, $2}' "$OUT.sites.ref" \
    > "$OUT.sites.qry"
  bcftools query -s "$SAMPLE" -R "$OUT.sites.qry" \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\n' "$INPUT" > "$OUT.calls.tsv" 2>"$OUT.read.log" \
    || die "could not read $INPUT at chr$c: $(tail -1 "$OUT.read.log")"

  # What is plausible comes from the reference people on this chromosome.
  read -r LOW HIGH < <(bcftools stats -s - "$REF" 2>/dev/null | awk '
    /^PSC/ && $4 + $5 + $6 > 0 {x = ($5 + $6) / ($4 + $5 + $6); if (!n++ || x < a) a = x; if (x > b) b = x}
    END {printf "%.4f %.4f\n", a * 0.5, (b * 1.5 < 1 ? b * 1.5 : 1)}')
  CONTIG=$(bcftools view -h "$REF" 2>/dev/null \
    | awk -v c="$(awk 'NR == 1 {print $1}' "$OUT.sites.ref")" 'index($0, "##contig=<ID=" c ",") == 1 || $0 == "##contig=<ID=" c ">"')
  if ! "$PYTHON" -I "$SCRIPT_DIR/lib/local_query.py" --sites "$OUT.ref_alleles" --calls "$OUT.calls.tsv" \
       --sample "$SAMPLE" --contig "$CONTIG" --low "$LOW" --high "$HIGH" --out "$OUT.query.vcf" 2>"$OUT.match.log"; then
    WHY=$(tail -1 "$OUT.match.log")
    rm -f "$OUT".*
    die "chr$c: $WHY.
Nothing was painted. Check that the VCF is a whole genome on GRCh38, that most
of its calls pass their filters, and that -s names the right sample."
  fi
  log "chr$c:$(cat "$OUT.match.log" | tail -1 | cut -c2-)"
  bcftools view -Oz -o "$OUT.query.vcf.gz" "$OUT.query.vcf" && rm -f "$OUT.query.vcf"
  bcftools index -f -t "$OUT.query.vcf.gz"

  # ---------------------------------------------------- phase you
  log "chr$c: phasing you against the reference"
  SHAPEIT5_phase_common --input "$OUT.query.vcf.gz" --reference "$REF" \
    --map "$REFDIR/chr${c}.gmap" --region "$c" \
    --output "$OUT.phased.bcf" --thread "$THREADS" \
    >"$OUT.phase.log" 2>&1 || die "phasing failed for chr$c; see $OUT.phase.log"
  bcftools index -f "$OUT.phased.bcf"

  # ---------------------------------------------------- balance the groups
  # Phasing in step 10 used every available individual, which is right -- more
  # haplotypes phase better. Classification is the opposite: equal classes.
  USE_REF="$REF"
  USE_MAP="$REFDIR/sample_map.tsv"
  if [[ $BALANCE -eq 1 ]]; then
    if [[ ! -s "$OUTDIR/work/balanced.tsv" ]]; then
      "$PYTHON" -I - "$REFDIR/sample_map.tsv" "$OUTDIR/work" <<'PYEOF'
import sys, random, collections
src, out = sys.argv[1], sys.argv[2]
groups = collections.defaultdict(list)
for line in open(src, encoding="utf-8"):
    f = line.split()
    if len(f) >= 2:
        groups[f[1]].append(f[0])
if not groups:
    sys.exit("empty sample map")
cap = min(len(v) for v in groups.values())
rng = random.Random(7)          # fixed, so a re-run gives the same reference
keep = []
for g in sorted(groups):
    keep += [(s, g) for s in rng.sample(groups[g], cap)]
with open(out + "/balanced.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(s for s, _ in keep) + "\n")
with open(out + "/balanced.tsv", "w", encoding="utf-8") as fh:
    for s, g in keep:
        fh.write(f"{s}\t{g}\n")
print(f"  balanced to {cap} individuals per group, {len(keep)} in total")
PYEOF
    fi
    if [[ ! -s "$OUT.ref.bcf.csi" ]]; then
      bcftools view -S "$OUTDIR/work/balanced.txt" -Ob -o "$OUT.ref.bcf" "$REF" 2>/dev/null \
        || die "could not subset the reference for chr$c"
      bcftools index -f "$OUT.ref.bcf"
    fi
    USE_REF="$OUT.ref.bcf"
    USE_MAP="$OUTDIR/work/balanced.tsv"
  fi

  # ---------------------------------------------------- RFMix
  log "chr$c: running RFMix"
  awk 'BEGIN {OFS="\t"} NR > 1 {print $2, $1, $3}' "$REFDIR/chr${c}.gmap" \
    > "$OUT.rfmix.map"
  rfmix -f "$OUT.phased.bcf" -r "$USE_REF" -m "$USE_MAP" \
    -g "$OUT.rfmix.map" -o "$OUT" --chromosome="$c" \
    -G "$GENS" -c "$WINDOW" -n "$NODE_SIZE" --n-threads="$THREADS" \
    >"$OUT.rfmix.log" 2>&1 || die "RFMix failed for chr$c; see $OUT.rfmix.log"
  for ext in fb.tsv rfmix.Q msp.tsv; do
    [[ -s "$OUT.$ext" ]] && cp "$OUT.$ext" "$OUTDIR/chr${c}.$ext.part" \
      && mv "$OUTDIR/chr${c}.$ext.part" "$OUTDIR/chr${c}.$ext"
  done
  [[ -s "$OUTDIR/chr${c}.msp.tsv" ]] || die "RFMix wrote no segments for chr$c; see $OUT.rfmix.log"
  right_sample "$c" || die "chr$c: RFMix's result does not name sample $SAMPLE"
  result_sums "$c" > "$OUT.done"
  log "chr$c: done"
done

# ------------------------------------------------------------ summarise
if ls "$OUTDIR"/chr*.msp.tsv >/dev/null 2>&1; then
  log "Summarising"
  "$PYTHON" -I "$SCRIPT_DIR/lib/local_ancestry_report.py" \
    --indir "$OUTDIR" --sample "$SAMPLE" --out "$OUTDIR" \
    || die "the summary could not be built"
fi

echo
log "Done. Results in $OUTDIR"
