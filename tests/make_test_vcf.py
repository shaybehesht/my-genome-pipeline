#!/usr/bin/env python3
"""Write a small, entirely made-up single-sample VCF for testing the pipeline.

Nothing in it comes from a real person: positions, alleles and genotypes are
random. It mimics the shape of a short-read WGS VCF on GRCh38 (chr-prefixed
contigs, GT:AD:DP:GQ, a few filtered records, indels, a multiallelic site,
chrX/chrY/chrM records and an unplaced contig).

Usage:
  python3 tests/make_test_vcf.py OUT.vcf [--mode wgs|gvcf|minimal|multi] [--xx] [--seed N]

Compress with `bgzip OUT.vcf` afterwards (or plain `gzip` to test that path).
"""
import argparse
import random

CONTIGS = [("chr1", 248956422), ("chr2", 242193529), ("chrX", 156040895),
           ("chrY", 57227415), ("chrM", 16569), ("chr1_KI270706v1_random", 175055)]
BASES = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--mode", choices=["wgs", "gvcf", "minimal", "multi"], default="wgs")
    ap.add_argument("--xx", action="store_true",
                    help="chrX mostly heterozygous and chrY calls heterozygous (mis-mapping pattern)")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    mode = a.mode

    def snv_alt(ref):
        if rng.random() < 0.67:
            return TRANSITION[ref]
        return rng.choice([b for b in BASES if b not in (ref, TRANSITION[ref])])

    lines = ["##fileformat=VCFv4.2"]
    if mode != "minimal":
        lines += [f"##contig=<ID={c},length={n}>" for c, n in CONTIGS]
        lines += [
            '##FILTER=<ID=LowQual,Description="Low quality">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
            "##source=SyntheticTestData",
            "##reference=GRCh38_test_reference.fa",
        ]
    else:
        lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if mode == "gvcf":
        lines += ['##ALT=<ID=NON_REF,Description="Any other allele">',
                  '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">']
    samples = ["TEST_SAMPLE"] if mode != "multi" else ["TEST_SAMPLE", "TEST_SAMPLE_2"]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))

    def fmt_values(gt, n_alt):
        dp = rng.randint(15, 45)
        alleles = gt.replace("|", "/").split("/")
        if "." in alleles:
            ad = ",".join(["0"] * (n_alt + 1))
        elif alleles[0] != alleles[1]:
            alt_reads = max(1, round(dp * rng.uniform(0.35, 0.65)))
            counts = [0] * (n_alt + 1)
            counts[int(alleles[0])] += dp - alt_reads
            counts[int(alleles[1])] += alt_reads
            ad = ",".join(map(str, counts))
        else:
            counts = [0] * (n_alt + 1)
            counts[int(alleles[0])] = dp
            ad = ",".join(map(str, counts))
        return f"{gt}:{ad}:{dp}:{rng.randint(10, 99)}"

    def rec(chrom, pos, gt, ref=None, alt=None, filt="PASS", rid="."):
        ref = ref or rng.choice(BASES)
        alt = alt or snv_alt(ref)
        n_alt = len(alt.split(","))
        if mode == "gvcf":
            alt += ",<NON_REF>"
            n_alt += 1
        if mode == "minimal":
            fmt, vals = "GT", [gt] * len(samples)
        else:
            fmt, vals = "GT:AD:DP:GQ", [fmt_values(gt, n_alt) for _ in samples]
        lines.append(f"{chrom}\t{pos}\t{rid}\t{ref}\t{alt}\t50\t{filt}\t.\t{fmt}\t" + "\t".join(vals))

    # chr1: 2000 SNVs (60% het), 5% LowQual, 90% with rsIDs
    for p in sorted(rng.sample(range(1_000_000, 200_000_000), 2000)):
        rid = f"rs{rng.randint(1, 10**8)}" if rng.random() < 0.9 else "."
        rec("chr1", p, "0/1" if rng.random() < 0.6 else "1/1",
            filt="LowQual" if rng.random() < 0.05 else "PASS", rid=rid)
    for p in range(200_100_000, 200_100_000 + 300 * 100, 100):      # 300 deletions
        rec("chr1", p, "0/1", ref="AT", alt="A")
    rec("chr1", 200_200_000, "1/2", ref="A", alt="C,T")             # multiallelic
    rec("chr1", 200_200_100, "./.")                                 # missing genotype
    rec("chr1", 200_200_200, "0|1")                                 # phased
    for p in sorted(rng.sample(range(1_000_000, 200_000_000), 500)):
        rec("chr2", p, "0/1" if rng.random() < 0.6 else "1/1")
    for p in range(100_000, 120_000, 1000):                         # chrX PAR1
        rec("chrX", p, "0/1")
    x_het = 0.65 if a.xx else 0.05
    for p in sorted(rng.sample(range(3_000_000, 150_000_000), 300)):  # chrX non-PAR
        rec("chrX", p, "0/1" if rng.random() < x_het else "1/1")
    rec("chrX", 155_800_000, "0/1")                                 # chrX PAR2
    for p in sorted(rng.sample(range(3_000_000, 50_000_000), 50)):  # chrY non-PAR
        rec("chrY", p, "0/1" if a.xx else "1/1")
    for p in (150, 263, 750, 1438, 2706):
        rec("chrM", p, "1/1")
    for p in (1000, 2000, 3000):
        rec("chr1_KI270706v1_random", p, "0/1")

    with open(a.out, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
