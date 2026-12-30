#!/usr/bin/env bash
#
# Step 10: build and phase the reference panel that local ancestry needs.
#
# This touches none of your data. It takes the HGDP+1kGP panel from step 2,
# keeps the populations named in the group file, and phases them -- that is,
# works out which alleles sit together on the same inherited chromosome. RFMix
# needs phased reference haplotypes, and the public release is unphased.
#
# It is slow: hours for the full autosome set, and the phasing step is the bulk
# of it. Run it once and keep the output. Nothing here depends on your genome,
# so it can run while you do something else, and the result is reusable by
# anyone running the same panel.
#
# Usage:
#   bash scripts/10_prepare_local_ref.sh              # all autosomes
#   bash scripts/10_prepare_local_ref.sh -c 22        # one chromosome first

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON=${PYTHON:-python3}

MAP_URL="https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip"
UA="my-genome-pipeline/0.1 (reference panel builder)"

PANEL="$REPO_DIR/reference/hgdp1kgp/extracted/GRCh38_HGDP+1kGP_ALL"
# Not GROUPS: that is a bash built-in array of the caller's group ids, and
# assigning to it fails silently, taking the rest of its line with it.
GROUPFILE=""
OUTDIR=""
CHROMS=""
MAF="0.05"
GENO="0.05"
THREADS=4
MEM=8000
FORCE=0
SPACE=1000
# Optional second panel, merged in to add groups HGDP+1kGP does not have.
AUGFILE=""
AUGPANEL="$REPO_DIR/reference/aadr_iran/raw/ref"

usage() {
  cat <<EOF
Usage: bash scripts/$(basename "$0") [options]

  -A FILE    Second group file, for a second panel merged in alongside the
             first. Use it to add groups HGDP+1kGP does not contain, such as
             Iranian, Caucasus and Central Asian. Pair it with -g
             resources/rfmix/regional_plus.tsv. When this is given the site
             list becomes the intersection of the two panels, so the marker
             count drops to whatever the smaller panel carries.
  -P PREFIX  plink1 prefix of that second panel
             (default: reference/aadr_iran/raw/ref)
  -p PREFIX  HGDP+1kGP plink2 prefix
             (default: reference/hgdp1kgp/extracted/GRCh38_HGDP+1kGP_ALL)
  -g FILE    Group definition (default: resources/rfmix/regional.tsv)
  -o DIR     Output (default: reference/local_ancestry)
  -c LIST    Chromosomes, e.g. "22" or "1 2 3" (default: 1..22)
  -f F       Minor allele frequency floor (default: $MAF)
  -m F       Maximum missingness per variant (default: $GENO)
  -s N       Minimum spacing between variants in bases (default: $SPACE;
             0 keeps every common variant)
  -t N       Threads (default: $THREADS)
  -M N       Memory in MB for plink2 (default: $MEM)
  -F         Redo chromosomes that are already done
  -h         This message

Start with -c 22. It is the smallest autosome and will tell you whether the
whole chain works before you commit a night to the rest.
EOF
}

while getopts ":p:g:o:c:f:m:s:t:M:A:P:Fh" opt; do
  case $opt in
    p) PANEL=$OPTARG ;; g) GROUPFILE=$OPTARG ;; o) OUTDIR=$OPTARG ;;
    c) CHROMS=$OPTARG ;; f) MAF=$OPTARG ;; m) GENO=$OPTARG ;;
    s) SPACE=$OPTARG ;;
    A) AUGFILE=$OPTARG ;; P) AUGPANEL=$OPTARG ;;
    t) THREADS=$OPTARG ;; M) MEM=$OPTARG ;; F) FORCE=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; usage >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

[[ -n $GROUPFILE ]] || GROUPFILE="$REPO_DIR/resources/rfmix/regional.tsv"
[[ -n $OUTDIR ]] || OUTDIR="$REPO_DIR/reference/local_ancestry"
[[ -f $GROUPFILE ]] || die "no such group file: $GROUPFILE"
[[ -s "$PANEL.pgen" ]] || die "no panel at $PANEL.pgen; run step 2 first"
[[ -n $CHROMS ]] || CHROMS=$(seq 1 22)

for t in plink2 bcftools SHAPEIT5_phase_common; do
  command -v $t >/dev/null 2>&1 || die "$t not found. Run:
  conda env update -n genome-pipeline -f environment.yml
  conda activate genome-pipeline"
done

mkdir -p "$OUTDIR" "$REPO_DIR/reference/genetic_map"

# ------------------------------------------------------------ sample lists
LABELS="$REPO_DIR/reference/hgdp1kgp/prepared/labels.tsv"
[[ -s $LABELS ]] || die "no labels.tsv in reference/hgdp1kgp/prepared; run step 2"

AUGLABELS=""
if [[ -n $AUGFILE ]]; then
  [[ -s $AUGFILE ]] || die "no group file at $AUGFILE"
  AUGLABELS="$(dirname "$AUGPANEL")/labels.tsv"
  [[ -s $AUGLABELS ]] || die "no labels.tsv beside $AUGPANEL"
  for e in bed bim fam; do
    [[ -s "$AUGPANEL.$e" ]] || die "no $AUGPANEL.$e"
  done
  log "augmenting with $(basename "$AUGFILE") from $(basename "$AUGPANEL")"
fi

"$PYTHON" -I - "$LABELS" "$GROUPFILE" "$OUTDIR" "$AUGFILE" "$AUGLABELS" \
          "${AUGFILE:+$AUGPANEL.fam}" <<'EOF'
import sys, collections
labels, groups, out = sys.argv[1], sys.argv[2], sys.argv[3]
aug_groups = sys.argv[4] if len(sys.argv) > 4 else ""
aug_labels = sys.argv[5] if len(sys.argv) > 5 else ""
aug_fam = sys.argv[6] if len(sys.argv) > 6 else ""

def read_groups(path):
    m = {}
    if not path:
        return m
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = line.split("\t") if "\t" in line else line.split()
        if len(f) >= 2:
            m[f[1].strip()] = f[0].strip()
    return m


def pick(labels_path, pop2grp):
    out_rows = []
    with open(labels_path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        try:
            i_iid, i_pop = head.index("IID"), head.index("population")
        except ValueError:
            sys.exit(f"{labels_path} needs IID and population columns")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(i_iid, i_pop):
                continue
            g = pop2grp.get(f[i_pop])
            if g:
                out_rows.append((f[i_iid], g))
    return out_rows


rows = pick(labels, read_groups(groups))
if not rows:
    sys.exit("no panel sample matched any population in the group file")

aug_rows = pick(aug_labels, read_groups(aug_groups)) if aug_groups else []
# The AADR Human Origins release also contains the HGDP and 1000 Genomes
# samples. Taking a population from both panels would put the same person in
# the reference twice, which quietly inflates that group.
if aug_rows:
    first = {iid for iid, _ in rows}
    bare = {iid.split(".")[0] for iid in first}
    dupes = [iid for iid, _ in aug_rows if iid in first or iid.split(".")[0] in bare]
    if dupes:
        sys.exit(f"{len(dupes)} individual(s) appear in both panels, "
                 f"e.g. {', '.join(sorted(dupes)[:5])}; drop their population "
                 f"from the augmenting group file")

counts = collections.Counter(g for _, g in rows + aug_rows)

with open(out + "/keep.txt", "w", encoding="utf-8") as fh:
    fh.write("#IID\n")
    for iid, _ in rows:
        fh.write(iid + "\n")
with open(out + "/keep_aug.txt", "w", encoding="utf-8") as fh:
    # A plink1 fileset is keyed on FID and IID together, and the AADR .fam
    # puts the population in FID, so an IID-only list matches nothing. Read
    # the pairs straight out of the .fam rather than assuming what FID holds.
    fid = {}
    if aug_fam:
        for line in open(aug_fam, encoding="utf-8"):
            f = line.split()
            if len(f) >= 2:
                fid[f[1]] = f[0]
    missing = [iid for iid, _ in aug_rows if iid not in fid]
    if aug_rows and missing:
        sys.exit(f"{len(missing)} selected individual(s) are not in {aug_fam}, "
                 f"e.g. {', '.join(missing[:5])}")
    for iid, _ in aug_rows:
        fh.write(f"{fid[iid]}\t{iid}\n")
rows = rows + aug_rows
with open(out + "/sample_map.tsv", "w", encoding="utf-8") as fh:
    for iid, g in rows:
        fh.write(f"{iid}\t{g}\n")

# A group with too few haplotypes cannot be learned from, and RFMix will not
# say so -- it will just assign those segments elsewhere.
for g, n in sorted(counts.items(), key=lambda x: -x[1]):
    flag = "   <-- thin, calls for this group will be unreliable" if n < 30 else ""
    print(f"  {g:12s} {n:4d} individuals{flag}")
print(f"  {'total':12s} {len(rows):4d}")
EOF

N_REF=$(( $(wc -l < "$OUTDIR/keep.txt") - 1 ))
N_AUG=0
[[ -s $OUTDIR/keep_aug.txt ]] && N_AUG=$(wc -l < "$OUTDIR/keep_aug.txt")
N_REF=$(( N_REF + N_AUG ))
log "reference: $N_REF individuals$([[ $N_AUG -gt 0 ]] && echo " ($N_AUG from the second panel)")"

# ------------------------------------------------------------ genetic maps
MAPDIR="$REPO_DIR/reference/genetic_map"
if [[ ! -d "$MAPDIR/no_chr_in_chrom_field" && ! -d "$MAPDIR/chr_in_chrom_field" ]]; then
  log "downloading GRCh38 genetic maps"
  curl -fsSL -A "$UA" -o "$MAPDIR/maps.zip" "$MAP_URL" \
    || die "could not download the genetic maps from $MAP_URL"
  ( cd "$MAPDIR" && unzip -o -q maps.zip && rm -f maps.zip )
fi

# The panel names chromosomes without a "chr" prefix, so pick the matching set.
CHROM_STYLE=$(plink2 --pfile "$PANEL" vzs --chr 22 --write-snplist \
  --out "$OUTDIR/.probe" --threads 1 --memory 2000 >/dev/null 2>&1 \
  && head -1 "$OUTDIR/.probe.snplist" | cut -d: -f1 || echo "22")
rm -f "$OUTDIR/.probe."*
if [[ $CHROM_STYLE == chr* ]]; then
  MAPSRC="$MAPDIR/chr_in_chrom_field"; MAPPAT="plink.chrchr%s.GRCh38.map"
else
  MAPSRC="$MAPDIR/no_chr_in_chrom_field"; MAPPAT="plink.chr%s.GRCh38.map"
fi
log "panel names chromosomes as '$CHROM_STYLE'; using $(basename "$MAPSRC")"

# ------------------------------------------------------------ per chromosome
# A chromosome is finished when its index is there, because that is written
# last, and when it holds exactly the people in sample_map.tsv. The file alone
# proves neither: stopping the phasing leaves a cut-off one behind.
source "$SCRIPT_DIR/lib/files.sh"
phased_ready() {
  [[ -s "$1.phased.bcf" && -s "$1.phased.bcf.csi" && -s "$1.gmap" ]] \
    && same_lines <(bcftools query -l "$1.phased.bcf" 2>/dev/null) <(cut -f1 "$OUTDIR/sample_map.tsv")
}
for c in $CHROMS; do
  OUT="$OUTDIR/chr${c}"
  if [[ $FORCE -eq 0 ]] && phased_ready "$OUT"; then
    log "chr$c already phased, skipping (-F redoes it)"
    continue
  fi
  log "chr$c: selecting common variants"
  # Thinning is what makes this finish. Phasing cost grows with variant count,
  # and the full common-variant set is far denser than local ancestry can use:
  # RFMix reasons over windows of a fraction of a centimorgan, and a few dozen
  # markers per window is plenty. On chr22 the unthinned set is ~95,000
  # variants and phases in over an hour; at 5 kb spacing it is ~10,000 and
  # phases in minutes, with nothing lost that RFMix was going to read.
  THIN=()
  [[ ${SPACE:-0} -gt 0 ]] && THIN=(--bp-space "$SPACE")

  if [[ -n $AUGFILE ]]; then
    # Two panels. The site list can only be what both carry, and the second
    # panel is a genotyping array, so it sets the ceiling -- no extra thinning
    # on top of that, or there is nothing left for RFMix to read.
    plink2 --bfile "$AUGPANEL" --keep "$OUTDIR/keep_aug.txt" --chr "$c" \
      --snps-only just-acgt --max-alleles 2 \
      --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 23 missing \
      --make-pgen --out "$OUT.aug" --threads "$THREADS" --memory "$MEM" \
      >"$OUT.aug.log" 2>&1 || die "plink2 failed on the second panel for chr$c; see $OUT.aug.log"
    plink2 --pfile "$PANEL" vzs --keep "$OUTDIR/keep.txt" --chr "$c" \
      --snps-only just-acgt --max-alleles 2 --maf "$MAF" --geno "$GENO" \
      --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 23 missing \
      --extract "$OUT.aug.pvar" \
      --make-pgen --out "$OUT.main" --threads "$THREADS" --memory "$MEM" \
      >"$OUT.plink.log" 2>&1 || die "plink2 failed for chr$c; see $OUT.plink.log"
    # pmerge matches on the ids set above, so a site kept by one panel and not
    # the other, or carrying different alleles, simply does not survive.
    # No --merge-max-allele-ct here: plink2 still refuses it on a
    # non-concatenating merge, and both inputs are already biallelic SNPs.
    plink2 --pfile "$OUT.main" --pmerge "$OUT.aug" \
      --make-pgen --out "$OUT.both" --threads "$THREADS" --memory "$MEM" \
      >"$OUT.merge.log" 2>&1 || die "merging the two panels failed for chr$c; see $OUT.merge.log"
    # id-paste=iid matters here. The HGDP+1kGP pfile has FID "0" throughout, so
    # plink2 normally drops it and writes bare IIDs; once the AADR fileset is
    # merged in the FIDs differ, and plink2 starts writing FID_IID, which no
    # longer matches sample_map.tsv and leaves RFMix with an empty reference.
    plink2 --pfile "$OUT.both" --geno "$GENO" --maf "$MAF" \
      --export vcf bgz id-paste=iid \
      --out "$OUT.sites" --threads "$THREADS" --memory "$MEM" \
      >>"$OUT.merge.log" 2>&1 || die "exporting the merged panel failed for chr$c"
    rm -f "$OUT.main."* "$OUT.aug."* "$OUT.both."*
  else
    plink2 --pfile "$PANEL" vzs --keep "$OUTDIR/keep.txt" --chr "$c" \
      --snps-only just-acgt --max-alleles 2 --maf "$MAF" --geno "$GENO" \
      "${THIN[@]}" \
      --export vcf bgz --out "$OUT.sites" --threads "$THREADS" --memory "$MEM" \
      >"$OUT.plink.log" 2>&1 || die "plink2 failed for chr$c; see $OUT.plink.log"
  fi
  bcftools index -f -t "$OUT.sites.vcf.gz"
  N_VAR=$(bcftools index -n "$OUT.sites.vcf.gz")
  log "chr$c: $N_VAR variants"

  MAPFILE="$MAPSRC/$(printf "$MAPPAT" "$c")"
  [[ -s $MAPFILE ]] || die "no genetic map at $MAPFILE"
  awk 'BEGIN {OFS="\t"; print "pos","chr","cM"}
       {c = $1; sub(/^chr/, "", c); print $4, c, $3}' "$MAPFILE" > "$OUT.gmap"

  log "chr$c: phasing $N_REF individuals (the slow part)"
  SHAPEIT5_phase_common --input "$OUT.sites.vcf.gz" --map "$OUT.gmap" \
    --region "$c" --output "$OUTDIR/.unfinished.chr${c}.bcf" --thread "$THREADS" \
    >"$OUT.phase.log" 2>&1 || die "phasing failed for chr$c; see $OUT.phase.log"
  rm -f "$OUT.phased.bcf.csi"
  mv "$OUTDIR/.unfinished.chr${c}.bcf" "$OUT.phased.bcf"
  rm -f "$OUTDIR/.unfinished.chr${c}.bcf"*
  bcftools index -f "$OUT.phased.bcf"
  rm -f "$OUT.sites.vcf.gz" "$OUT.sites.vcf.gz.tbi"
  log "chr$c: done -> $OUT.phased.bcf"
done

echo
log "Reference ready in $OUTDIR"
log "Next: bash scripts/11_local_ancestry.sh -i YOUR.vcf.gz"
