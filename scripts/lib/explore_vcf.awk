# explore_vcf.awk: summarise one sample's records from `bcftools query`.
#
# Input (tab-separated, one line per record):
#   CHROM  POS  ID  REF  ALT  FILTER  QUAL  GT  DP  GQ  AD
# Variables (-v): build (GRCh38 | GRCh37 | other), outdir
#
# Writes to outdir: data_metrics.tsv, per_chromosome.tsv, filters.tsv,
# genotypes_raw.tsv, depth_hist.tsv, gq_hist.tsv, allele_balance_hist.tsv
#
# Written for POSIX awk (works with macOS awk, gawk and mawk).

function gt_class(g,    a, k) {
  if (g == "" || g ~ /\./) return "missing"
  k = split(g, a, "[/|]")
  if (k == 1) return (a[1] == "0") ? "hap_ref" : "hap_alt"
  if (a[1] == "0" && a[2] == "0") return "hom_ref"
  if (a[1] == a[2]) return "hom_alt"
  if (a[1] == "0" || a[2] == "0") return "het"
  return "het_alt"
}

function median_from_hist(h, maxbin, total,    cum, i) {
  if (total == 0) return "NA"
  cum = 0
  for (i = 0; i <= maxbin; i++) { cum += h[i]; if (cum * 2 >= total) return i }
  return maxbin
}

function frac_below(h, cut, total,    s, i) {
  if (total == 0) return "NA"
  s = 0
  for (i = 0; i < cut; i++) s += h[i]
  return sprintf("%.4f", s / total)
}

function ratio(a, b) { return (b > 0) ? sprintf("%.3f", a / b) : "NA" }

# Alt-allele fraction from an AD string like "15,16"; -1 if not usable
function alt_fraction(ad,    x) {
  if (split(ad, x, ",") < 2) return -1
  if (x[1] !~ /^[0-9]+$/ || x[2] !~ /^[0-9]+$/ || x[1] + x[2] == 0) return -1
  return x[2] / (x[1] + x[2])
}

BEGIN {
  FS = "\t"
  # Pseudoautosomal regions (PAR1 end, PAR2 start)
  if (build == "GRCh37") {
    xpar1_end = 2699520; xpar2_start = 154931044
    ypar1_end = 2649520; ypar2_start = 59034050
  } else {
    xpar1_end = 2781479; xpar2_start = 155701383
    ypar1_end = 2781479; ypar2_start = 56887903
  }
  DPMAX = 200; GQMAX = 100
}

{
  n_records++
  chrom = $1; pos = $2 + 0; id = $3; ref = toupper($4); alt = toupper($5)
  filt = $6; gt = $8; dp = $9; gq = $10; ad = $11

  if (!(chrom in chrom_records)) {
    chrom_order[++n_chrom] = chrom
    chrom_records[chrom] = 0; chrom_nonref[chrom] = 0
  }
  chrom_records[chrom]++

  c = chrom; sub(/^(chr|CHR|Chr)/, "", c)
  if (c ~ /^[0-9]+$/ && c + 0 >= 1 && c + 0 <= 22) where = "auto"
  else if (c == "X") where = (pos > xpar1_end && pos < xpar2_start) ? "X_nonPAR" : "X_PAR"
  else if (c == "Y") where = (pos > ypar1_end && pos < ypar2_start) ? "Y_nonPAR" : "Y_PAR"
  else if (c == "M" || c == "MT") where = "MT"
  else where = "other"
  where_records[where]++

  filter_count[filt]++
  pass = (filt == "PASS" || filt == ".")
  if (pass) n_pass++
  if (id ~ /^rs[0-9]/) n_rsid++

  # ALT alleles, ignoring gVCF placeholders and the spanning-deletion allele (*)
  nalt = split(alt, alts, ",")
  nreal = 0; placeholder = 0; symbolic = 0; snv = 0; mnv = 0; indel = 0
  for (i = 1; i <= nalt; i++) {
    a = alts[i]
    if (a == "<NON_REF>" || a == "<*>") { placeholder = 1; continue }
    if (a == "." || a == "*") continue
    nreal++
    if (substr(a, 1, 1) == "<" || index(a, "[") || index(a, "]")) symbolic = 1
    else if (length(a) == 1 && length(ref) == 1) snv = 1
    else if (length(a) == length(ref)) mnv = 1
    else indel = 1
  }
  if (placeholder) n_placeholder++
  if (nreal >= 2) n_multi++

  if (nreal == 0) vtype = "reference_call"
  else if (symbolic) vtype = "symbolic_SV"
  else if (snv + mnv + indel > 1) vtype = "mixed"
  else if (snv) vtype = "SNV"
  else if (mnv) vtype = "MNV"
  else vtype = "indel"
  type_records[vtype]++
  if (pass) type_pass[vtype]++

  g = gt_class(gt)
  gt_raw[gt]++
  gt_cls[g]++
  if (index(gt, "|")) n_phased++
  nonref = (g == "het" || g == "hom_alt" || g == "het_alt" || g == "hap_alt")
  if (nonref) chrom_nonref[chrom]++

  # Core metrics use PASS biallelic SNVs with a non-reference genotype
  if (!(pass && nonref && vtype == "SNV" && nreal == 1)) next

  if (where == "auto") {
    if (g == "het") auto_het++
    else if (g == "hom_alt") auto_hom++
    pair = ref alt
    if (pair == "AG" || pair == "GA" || pair == "CT" || pair == "TC") ts++
    else tv++
    if (dp ~ /^[0-9]+$/) { b = dp + 0; if (b > DPMAX) b = DPMAX; dp_hist[b]++; n_dp++ }
    if (gq ~ /^[0-9]+$/) { b = gq + 0; if (b > GQMAX) b = GQMAX; gq_hist[b]++; n_gq++ }
    if (g == "het") {
      f = alt_fraction(ad)
      if (f >= 0) { b = int(f * 100 + 0.5); ab_hist[b]++; n_ab++ }
    }
  } else if (where == "X_nonPAR") {
    if (g == "het") x_het++
    else if (g == "hom_alt") x_hom++
    else if (g == "hap_alt") x_hap++
  } else if (where == "Y_nonPAR") {
    y_nonref++
    if (g == "het") y_het++
    else if (g == "hom_alt") y_hom++
    else if (g == "hap_alt") y_hap++
    f = alt_fraction(ad)
    if (f >= 0) { b = int(f * 100 + 0.5); yab_hist[b]++; n_yab++ }
  }
}

END {
  # Chromosomal sex check from chrX heterozygosity (QC only)
  x_dip = x_het + x_hom
  if (x_dip + x_hap < 100) sex = "not determined (too few chrX calls)"
  else if (x_hap > x_dip) sex = "XY-like (chrX called as haploid)"
  else {
    xf = x_het / x_dip
    if (xf < 0.2) sex = "XY-like"
    else if (xf > 0.4) sex = "XX-like"
    else sex = "unclear"
  }

  out = outdir "/data_metrics.tsv"
  printf "records\t%d\n", n_records > out
  printf "pass_records\t%d\n", n_pass > out
  printf "rsid_records\t%d\n", n_rsid > out
  printf "multiallelic_records\t%d\n", n_multi > out
  printf "gvcf_placeholder_records\t%d\n", n_placeholder > out
  printf "phased_genotypes\t%d\n", n_phased > out
  printf "type_SNV\t%d\n", type_records["SNV"] > out
  printf "type_indel\t%d\n", type_records["indel"] > out
  printf "type_MNV\t%d\n", type_records["MNV"] > out
  printf "type_mixed\t%d\n", type_records["mixed"] > out
  printf "type_symbolic_SV\t%d\n", type_records["symbolic_SV"] > out
  printf "type_reference_call\t%d\n", type_records["reference_call"] > out
  printf "pass_SNV\t%d\n", type_pass["SNV"] > out
  printf "pass_indel\t%d\n", type_pass["indel"] > out
  printf "gt_het\t%d\n", gt_cls["het"] > out
  printf "gt_hom_alt\t%d\n", gt_cls["hom_alt"] > out
  printf "gt_het_alt\t%d\n", gt_cls["het_alt"] > out
  printf "gt_hom_ref\t%d\n", gt_cls["hom_ref"] > out
  printf "gt_hap_alt\t%d\n", gt_cls["hap_alt"] > out
  printf "gt_hap_ref\t%d\n", gt_cls["hap_ref"] > out
  printf "gt_missing\t%d\n", gt_cls["missing"] > out
  printf "records_autosomes\t%d\n", where_records["auto"] > out
  printf "records_X\t%d\n", where_records["X_PAR"] + where_records["X_nonPAR"] > out
  printf "records_Y\t%d\n", where_records["Y_PAR"] + where_records["Y_nonPAR"] > out
  printf "records_MT\t%d\n", where_records["MT"] > out
  printf "records_other_contigs\t%d\n", where_records["other"] > out
  printf "core_auto_snv_het\t%d\n", auto_het > out
  printf "core_auto_snv_hom_alt\t%d\n", auto_hom > out
  printf "het_hom_alt_ratio\t%s\n", ratio(auto_het, auto_hom) > out
  printf "ts\t%d\n", ts > out
  printf "tv\t%d\n", tv > out
  printf "ts_tv\t%s\n", ratio(ts, tv) > out
  printf "dp_n\t%d\n", n_dp > out
  printf "dp_median\t%s\n", median_from_hist(dp_hist, DPMAX, n_dp) > out
  printf "dp_frac_lt10\t%s\n", frac_below(dp_hist, 10, n_dp) > out
  printf "gq_n\t%d\n", n_gq > out
  printf "gq_median\t%s\n", median_from_hist(gq_hist, GQMAX, n_gq) > out
  printf "gq_frac_lt20\t%s\n", frac_below(gq_hist, 20, n_gq) > out
  printf "x_nonpar_het\t%d\n", x_het > out
  printf "x_nonpar_hom_alt\t%d\n", x_hom > out
  printf "x_nonpar_haploid_alt\t%d\n", x_hap > out
  printf "x_nonpar_het_fraction\t%s\n", ratio(x_het, x_dip) > out
  printf "y_nonpar_nonref\t%d\n", y_nonref > out
  printf "y_nonpar_het\t%d\n", y_het > out
  printf "y_nonpar_hom_alt\t%d\n", y_hom > out
  printf "y_nonpar_haploid_alt\t%d\n", y_hap > out
  printf "y_nonpar_alt_fraction_median\t%s\n", (n_yab > 0 ? sprintf("%.2f", median_from_hist(yab_hist, 100, n_yab) / 100) : "NA") > out
  printf "het_ab_n\t%d\n", n_ab > out
  printf "het_ab_median\t%s\n", (n_ab > 0 ? sprintf("%.2f", median_from_hist(ab_hist, 100, n_ab) / 100) : "NA") > out
  printf "het_ab_frac_lt025\t%s\n", frac_below(ab_hist, 25, n_ab) > out
  printf "het_ab_frac_gt075\t%s\n", (n_ab > 0 ? sprintf("%.4f", 1 - frac_below(ab_hist, 76, n_ab)) : "NA") > out
  printf "sex_check\t%s\n", sex > out

  out = outdir "/per_chromosome.tsv"
  printf "chrom\trecords\tnon_ref_genotypes\n" > out
  for (i = 1; i <= n_chrom; i++) {
    k = chrom_order[i]
    printf "%s\t%d\t%d\n", k, chrom_records[k], chrom_nonref[k] > out
  }

  out = outdir "/filters.tsv"
  for (k in filter_count) printf "%s\t%d\n", k, filter_count[k] > out

  out = outdir "/genotypes_raw.tsv"
  for (k in gt_raw) printf "%s\t%d\n", k, gt_raw[k] > out

  out = outdir "/depth_hist.tsv"
  printf "depth\tn_sites\n" > out
  for (i = 0; i <= DPMAX; i++) printf "%s\t%d\n", (i == DPMAX ? DPMAX "+" : i), dp_hist[i] > out

  out = outdir "/allele_balance_hist.tsv"
  printf "alt_fraction\tn_het_sites\n" > out
  for (i = 0; i <= 100; i++) printf "%.2f\t%d\n", i / 100, ab_hist[i] > out

  out = outdir "/gq_hist.tsv"
  printf "gq\tn_sites\n" > out
  for (i = 0; i <= GQMAX; i++) printf "%s\t%d\n", (i == GQMAX ? GQMAX "+" : i), gq_hist[i] > out
}
