#!/usr/bin/env python3
"""Simulate a small prepared reference panel plus a test genome with known ancestry.

Everything is synthetic: five groups (GroupA-GroupE) of three populations each
(A1..E3), drawn under a Balding-Nichols model, plus one recently admixed
population (ADMX, half A1 / half B1, labelled GroupB). The test genome is a
mixture of named populations with the proportions given in --mix, written as a
single-sample GRCh38-style VCF that lists only non-reference sites, like a real
WGS VCF.

Writes to OUT:
  ref.bed/.bim/.fam, labels.tsv, panel_info.tsv   (same layout as step 2's output)
  test_genome.vcf                                 (compress with bgzip)
  truth.tsv                                       (the mixture used)

Usage:
  python3 tests/simulate_reference.py OUT [--mix A1:0.7,B2:0.3] [--snps 20000] [--seed 7]
"""
import argparse
from pathlib import Path

import numpy as np

GRCH38_LENGTHS = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
                  159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
                  114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
                  58617616, 64444167, 46709983, 50818468]


def beta_drift(p, F, rng):
    a = p * (1 - F) / F
    b = (1 - p) * (1 - F) / F
    return np.clip(rng.beta(a, b), 0.001, 0.999)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--mix", default="A1:0.7,B2:0.3")
    ap.add_argument("--snps", type=int, default=20000)
    ap.add_argument("--per-pop", type=int, default=40)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    M = a.snps

    # Allele frequencies: ancestral -> group (Fst 0.08) -> population (Fst 0.01)
    p0 = rng.uniform(0.05, 0.95, M)
    freqs, pop_group = {}, {}
    for g in "ABCDE":
        pg = beta_drift(p0, 0.08, rng)
        for i in (1, 2, 3):
            freqs[f"{g}{i}"] = beta_drift(pg, 0.01, rng)
            pop_group[f"{g}{i}"] = f"Group{g}"
    freqs["ADMX"] = None
    pop_group["ADMX"] = "GroupB"

    # Reference genotypes (ALT allele counts), samples x SNPs
    samples, geno = [], []
    for pop in freqs:
        for i in range(a.per_pop):
            if pop == "ADMX":
                anc = rng.random((2, M)) < 0.5
                p = np.where(anc, freqs["A1"], freqs["B1"])
                g = (rng.random((2, M)) < p).sum(axis=0)
            else:
                g = rng.binomial(2, freqs[pop])
            samples.append((f"{pop}_{i + 1}", pop))
            geno.append(g)
    G = np.array(geno, dtype=np.int8)
    G[rng.random(G.shape) < 0.005] = -1                      # 0.5% missing

    # SNP positions and alleles
    per_chr = int(np.ceil(M / 22))
    chrom = np.repeat(np.arange(1, 23), per_chr)[:M]
    pos = np.zeros(M, dtype=np.int64)
    for c in range(1, 23):
        idx = np.flatnonzero(chrom == c)
        pos[idx] = 1_000_000 + np.arange(len(idx)) * 45_000 + rng.integers(0, 40_000, len(idx))
    bases = np.array(list("ACGT"))
    ref = bases[rng.integers(0, 4, M)]
    alt = np.array([rng.choice([b for b in "ACGT" if b != r]) for r in ref])
    ids = [f"{c}:{p}:{r}:{x}" for c, p, r, x in zip(chrom, pos, ref, alt)]

    # PLINK 1 files, plink2 convention: A1 = ALT (bim col 5), A2 = REF
    with open(out / "ref.bim", "w") as fh:
        for c, i, p, r, x in zip(chrom, ids, pos, ref, alt):
            fh.write(f"{c}\t{i}\t0\t{p}\t{x}\t{r}\n")
    with open(out / "ref.fam", "w") as fh:
        for iid, _ in samples:
            fh.write(f"{iid}\t{iid}\t0\t0\t0\t-9\n")
    code = {2: 0b00, -1: 0b01, 1: 0b10, 0: 0b11}
    n = len(samples)
    nbytes = (n + 3) // 4
    with open(out / "ref.bed", "wb") as fh:
        fh.write(bytes([0x6C, 0x1B, 0x01]))
        for j in range(M):
            buf = bytearray(nbytes)
            for s in range(n):
                buf[s // 4] |= code[int(G[s, j])] << (2 * (s % 4))
            fh.write(buf)
    with open(out / "labels.tsv", "w") as fh:
        fh.write("IID\tgroup\tpopulation\n")
        for iid, pop in samples:
            fh.write(f"{iid}\t{pop_group[pop]}\t{pop}\n")
    with open(out / "panel_info.tsv", "w") as fh:
        fh.write(f"panel\tsimulated test panel\nprepared\tsimulated\nsamples\t{n}\nsnps\t{M}\n")

    # Test genome: each allele drawn from a population chosen by the mixture
    mix = [(k, float(v)) for k, v in (x.split(":") for x in a.mix.split(","))]
    pops, w = zip(*mix)
    w = np.array(w) / sum(w)
    choice = rng.choice(len(pops), size=(2, M), p=w)
    pmat = np.array([freqs[p] for p in pops])
    user = (rng.random((2, M)) < pmat[choice, np.arange(M)]).sum(axis=0)
    with open(out / "truth.tsv", "w") as fh:
        fh.write("population\tgroup\tproportion\n")
        for p, x in zip(pops, w):
            fh.write(f"{p}\t{pop_group[p]}\t{x}\n")

    records = []
    for j in range(M):
        c, p = f"chr{chrom[j]}", pos[j]
        u = user[j]
        roll = rng.random()
        if roll < 0.005:
            records.append((chrom[j], p, f"{c}\t{p}\t.\t{ref[j]}\t{alt[j]}\t20\tPASS\t.\tGT\t./."))
        elif u > 0:
            gt = "0/1" if u == 1 else "1/1"
            filt = "LowQual" if roll > 0.98 else "PASS"
            records.append((chrom[j], p, f"{c}\t{p}\t.\t{ref[j]}\t{alt[j]}\t50\t{filt}\t.\tGT\t{gt}"))
    # Records that are not at reference sites (must be ignored)
    for _ in range(300):
        cc = int(rng.integers(1, 23))
        pp = int(rng.integers(50_000_000, 60_000_000))
        rr, aa = "A", "G"
        records.append((cc, pp, f"chr{cc}\t{pp}\t.\t{rr}\t{aa}\t50\tPASS\t.\tGT\t0/1"))
    records.sort(key=lambda r: (r[0], r[1]))

    with open(out / "test_genome.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for i, L in enumerate(GRCH38_LENGTHS, 1):
            fh.write(f"##contig=<ID=chr{i},length={L}>\n")
        fh.write('##FILTER=<ID=LowQual,Description="Low quality">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSIMULATED\n")
        for r in records:
            fh.write(r[2] + "\n")
    print(f"Wrote {n} reference samples x {M} SNPs and a test genome ({a.mix}) to {out}")


if __name__ == "__main__":
    main()
