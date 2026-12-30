#!/usr/bin/env python3
"""A tiny phased chr22 reference, and one made-up person, for testing step 11.

Three groups of 30 with drifted allele frequencies. The person is GroupX on
the first half of the chromosome and GroupY on the second. Synthetic only.

  python3 tests/simulate_local_reference.py OUT

Writes OUT/ref/{chr22.vcf,chr22.gmap,sample_map.tsv} and OUT/me.vcf. Compress
and index the first two of those with bcftools.
"""
import os
import sys

import numpy as np

out = sys.argv[1]
os.makedirs(os.path.join(out, "ref"), exist_ok=True)
rng = np.random.default_rng(5)
M, N = 1500, 30
pos = np.sort(rng.choice(np.arange(17_000_000, 50_000_000), M, replace=False))
base = rng.uniform(0.1, 0.9, M)
freq = {g: np.clip(rng.beta(base * 4, (1 - base) * 4), 0.02, 0.98) for g in ("GroupX", "GroupY", "GroupZ")}
alleles = [rng.choice(list("ACGT"), 2, replace=False) for _ in range(M)]
head = ('##fileformat=VCFv4.2\n##contig=<ID={c},length=50818468>\n##FILTER=<ID=LowQual,Description="x">\n'
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="x">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="x">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t')

people = [(f"{g}{i}", g) for g in freq for i in range(N)]
H = np.concatenate([rng.random((M, 2 * N)) < freq[g][:, None] for g in freq], axis=1).astype(int)
with open(os.path.join(out, "ref", "chr22.vcf"), "w") as fh:
    fh.write(head.format(c="22") + "\t".join(p for p, _ in people) + "\n")
    for j in range(M):
        gts = "\t".join(f"{H[j, 2 * i]}|{H[j, 2 * i + 1]}" for i in range(len(people)))
        fh.write(f"22\t{pos[j]}\t.\t{alleles[j][0]}\t{alleles[j][1]}\t.\t.\tAC={H[j].sum()};AN={H.shape[1]}\tGT\t{gts}\n")
with open(os.path.join(out, "ref", "sample_map.tsv"), "w") as fh:
    fh.writelines(f"{p}\t{g}\n" for p, g in people)
with open(os.path.join(out, "ref", "chr22.gmap"), "w") as fh:
    fh.write("pos\tchr\tcM\n")
    fh.writelines(f"{p}\t22\t{(p - 17_000_000) / 1e6 * 2:.4f}\n" for p in range(17_000_000, 50_000_001, 500_000))
with open(os.path.join(out, "me.vcf"), "w") as fh:
    fh.write(head.format(c="chr22") + "ME\n")
    for j in range(M):
        g = (rng.random(2) < freq["GroupX" if j < M // 2 else "GroupY"][j]).sum()
        if g:
            fh.write(f"chr22\t{pos[j]}\t.\t{alleles[j][0]}\t{alleles[j][1]}\t50\tPASS\t.\tGT\t{'1/1' if g == 2 else '0/1'}\n")
