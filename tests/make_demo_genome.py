#!/usr/bin/env python3
"""Make a whole-genome VCF for somebody who does not exist.

Used for the demonstration report in the README and to run the whole pipeline
without anybody's private data. Each chromosome copy is walked along the
genetic map and, between crossovers, copied from a randomly chosen person in
the public, CC0 reference panels. The result is a mosaic of dozens of people
with ancestry in the proportions asked for.

This is for demonstration only. The people copied from are still in the
reference panel, so the result says nothing about accuracy; see
docs/VALIDATION.md for how that is measured.

Needs the panels from scripts/fetch_prebuilt.sh.

  python3 tests/make_demo_genome.py --out demo.vcf.gz \\
      --mix MiddleEast:0.5,Europe:0.3,SouthAsia:0.2
"""
import argparse
import os
import subprocess
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts", "lib"))
from ancestry import Bed, reference_bases  # noqa: E402

LENGTHS = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
           138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
           83257441, 80373285, 58617616, 64444167, 46709983, 50818468]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mix", default="MiddleEast:0.5,Europe:0.3,SouthAsia:0.2")
    ap.add_argument("--sample", default="DEMO")
    ap.add_argument("--generations", type=float, default=6)
    ap.add_argument("--donors", type=int, default=12, help="people copied from, per ancestry")
    ap.add_argument("--chroms", default=" ".join(map(str, range(1, 23))))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    local = os.path.join(REPO, "reference/local_ancestry")
    bed = Bed(os.path.join(REPO, "reference/hgdp1kgp/prepared/ref"))
    row = {iid: i for i, iid in enumerate(bed.fam["iid"])}
    ref_base = reference_bases(bed.bim)

    mix = {k: float(v) for k, v in (x.split(":") for x in a.mix.split(","))}
    people = {}
    for line in open(os.path.join(local, "sample_map.tsv"), encoding="utf-8"):
        iid, group = line.split()
        if iid in row:
            people.setdefault(group, []).append(iid)
    donors = [(g, d) for g in mix for d in rng.choice(sorted(people[g]), a.donors, replace=False)]
    weight = np.array([mix[g] / a.donors for g, _ in donors])
    weight /= weight.sum()

    out = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=open(a.out, "wb"), text=True)
    w = out.stdin.write
    w("##fileformat=VCFv4.2\n##source=make_demo_genome.py (synthetic, not a real person)\n")
    w('##FILTER=<ID=PASS,Description="All filters passed">\n')
    for c, n in enumerate(LENGTHS, 1):
        w(f"##contig=<ID=chr{c},length={n}>\n")
    for i, n, t, d in (("GT", "1", "String", "Genotype"), ("AD", "R", "Integer", "Allele depths"),
                       ("DP", "1", "Integer", "Depth"), ("GQ", "1", "Integer", "Genotype quality")):
        w(f'##FORMAT=<ID={i},Number={n},Type={t},Description="{d}">\n')
    w(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{a.sample}\n")

    for c in a.chroms.split():
        gmap = np.loadtxt(os.path.join(local, f"chr{c}.gmap"), skiprows=1, usecols=(0, 2))
        text = subprocess.run(["bcftools", "query", "-s", ",".join(d for _, d in donors),
                               "-f", "%POS\t%REF\t%ALT[\t%GT]\n", os.path.join(local, f"chr{c}.phased.bcf")],
                              capture_output=True, text=True, check=True).stdout
        sites = {}
        for line in text.splitlines():
            f = line.split("\t")
            sites[int(f[0])] = (f[1], f[2], [(int(g[0]), int(g[2])) for g in f[3:]])
        idx = np.flatnonzero(bed.bim["chrom"].to_numpy() == c)
        G = bed.genotypes(idx)[:, [row[d] for _, d in donors]]
        for j, i in enumerate(idx):
            pos = int(bed.bim["pos"].iat[i])
            if pos in sites:
                continue
            a1, a2 = bed.bim["a1"].iat[i], bed.bim["a2"].iat[i]
            alt = a2 if a1 == ref_base[i] else a1
            n_alt = np.where(G[j] < 0, 0, 2 - G[j] if a1 == ref_base[i] else G[j])
            flip = rng.integers(0, 2, len(donors))
            sites[pos] = (ref_base[i], alt, [(int(n == 2 or (n == 1 and f)), int(n == 2 or (n == 1 and not f)))
                                             for n, f in zip(n_alt, flip)])
        order = np.array(sorted(sites))
        cm = np.interp(order, gmap[:, 0], gmap[:, 1])
        source = []
        for _ in range(2):
            cuts = np.sort(rng.uniform(cm[0], cm[-1], rng.poisson((cm[-1] - cm[0]) / 100 * a.generations)))
            who = rng.choice(len(donors), len(cuts) + 1, p=weight)
            side = rng.integers(0, 2, len(cuts) + 1)
            k = np.searchsorted(cuts, cm)
            source.append((who[k], side[k]))
        for n, pos in enumerate(order):
            ref, alt, hap = sites[int(pos)]
            g = [hap[source[h][0][n]][source[h][1][n]] for h in (0, 1)]
            if sum(g) == 0:
                continue
            dp = max(int(rng.poisson(31)), 6)
            ad = dp if sum(g) == 2 else int(rng.binomial(dp, 0.5))
            w(f"chr{c}\t{pos}\t.\t{ref}\t{alt}\t60\tPASS\t.\tGT:AD:DP:GQ\t"
              f"{'1/1' if sum(g) == 2 else '0/1'}:{dp - ad},{ad}:{dp}:{min(99, 3 * dp)}\n")
        print(f"chr{c}: {len(order):,} sites", file=sys.stderr)
    out.stdin.close()
    if out.wait():
        sys.exit("bgzip failed")


if __name__ == "__main__":
    main()
