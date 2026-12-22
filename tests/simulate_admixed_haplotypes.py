#!/usr/bin/env python3
"""Build a synthetic admixed genome whose true local ancestry is known.

There is no way to check a local-ancestry call against a real genome: nobody
knows which ancestry each stretch of a real chromosome came from, which is the
whole reason for running RFMix. So accuracy has to be measured on a genome
built to order, where the answer was written down first.

The construction follows the standard model. Each of the two haplotypes is
walked along the genetic map; crossovers fall as a Poisson process at a rate of
one per Morgan per generation, so `--generations` sets how chopped-up the
result is. Between crossovers the haplotype is copied from one randomly chosen
reference haplotype of one ancestry, drawn according to the requested mixture.

The donors are *held out*: individuals used here are written to an exclusion
list so they can be dropped from the reference RFMix is given. Leaving them in
would let RFMix match a segment to the very haplotype it was copied from, and
the accuracy would come out near-perfect and mean nothing.

Run with -I so a file sitting next to the data cannot shadow an import.
"""

from __future__ import annotations

import argparse
import gzip
import os
import random
import subprocess
import sys


def log(msg):
    print(f"[sim] {msg}", flush=True)


def read_map(path):
    """(positions, cM) from a SHAPEIT-style map: pos, chr, cM with a header."""
    pos, cm = [], []
    with open(path, encoding="utf-8") as fh:
        head = fh.readline()
        if head and head.split()[0].lower() not in ("pos", "position"):
            fh.seek(0)
        for line in fh:
            f = line.split()
            if len(f) >= 3:
                pos.append(int(f[0]))
                cm.append(float(f[2]))
    return pos, cm


def cm_at(pos, mpos, mcm):
    """Linear interpolation into the genetic map, flat outside its range."""
    import bisect
    i = bisect.bisect_left(mpos, pos)
    if i <= 0:
        return mcm[0]
    if i >= len(mpos):
        return mcm[-1]
    x0, x1 = mpos[i - 1], mpos[i]
    y0, y1 = mcm[i - 1], mcm[i]
    if x1 == x0:
        return y0
    return y0 + (y1 - y0) * (pos - x0) / (x1 - x0)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phased", required=True, help="phased reference VCF/BCF")
    ap.add_argument("--sample-map", required=True, help="sample<TAB>group, no header")
    ap.add_argument("--map", required=True, help="genetic map: pos chr cM")
    ap.add_argument("--mix", required=True,
                    help="e.g. MiddleEast:0.5,Europe:0.3,EastAsia:0.2")
    ap.add_argument("--generations", type=float, default=10.0,
                    help="generations since admixture; higher means shorter segments")
    ap.add_argument("--donors-per-group", type=int, default=6,
                    help="individuals held out per ancestry")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--sample", default="SIM_ADMIXED")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--bcftools", default="bcftools")
    a = ap.parse_args()

    rng = random.Random(a.seed)

    mix = {}
    for part in a.mix.split(","):
        k, v = part.split(":")
        mix[k.strip()] = float(v)
    total = sum(mix.values())
    if abs(total - 1.0) > 1e-6:
        log(f"mixture sums to {total:.4f}; rescaling to 1")
        mix = {k: v / total for k, v in mix.items()}

    groups = {}
    for line in open(a.sample_map, encoding="utf-8"):
        f = line.split()
        if len(f) >= 2:
            groups.setdefault(f[1], []).append(f[0])

    missing = [g for g in mix if g not in groups]
    if missing:
        sys.exit(f"no reference samples for: {', '.join(missing)}")

    present = subprocess.run([a.bcftools, "query", "-l", a.phased],
                             capture_output=True, text=True, check=True
                             ).stdout.split()
    present_set = set(present)

    donors, held = {}, []
    for g in mix:
        pool = [s for s in groups[g] if s in present_set]
        if len(pool) < a.donors_per_group + 1:
            sys.exit(f"group {g} has only {len(pool)} samples in the phased file")
        picked = rng.sample(pool, a.donors_per_group)
        donors[g] = picked
        held += picked
        log(f"{g}: {len(pool)} available, {len(picked)} held out as donors")

    with open(a.out + ".holdout.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(held) + "\n")

    # Column index of each donor in the VCF, so the genotype field can be read
    # straight out of the text stream without loading the whole matrix.
    col = {s: 9 + present.index(s) for s in held}

    mpos, mcm = read_map(a.map)
    labels = sorted(mix)
    weights = [mix[g] for g in labels]

    # One crossover per Morgan per generation; two independent haplotypes.
    def draw_segments(span_cm):
        segs, at = [], 0.0
        cur = rng.choices(labels, weights)[0]
        while at < span_cm:
            step = rng.expovariate(a.generations / 100.0) if a.generations > 0 else 1e9
            nxt = min(at + step, span_cm)
            segs.append((at, nxt, cur, rng.choice(donors[cur]), rng.randint(0, 1)))
            at = nxt
            nxt_lab = rng.choices(labels, weights)[0]
            cur = nxt_lab
        return segs

    span = mcm[-1] - mcm[0]
    hap_segs = [draw_segments(span), draw_segments(span)]
    log(f"chromosome spans {span:.1f} cM; "
        f"{len(hap_segs[0])} and {len(hap_segs[1])} segments drawn")

    def seg_for(hap, c):
        for lo, hi, lab, donor, which in hap:
            if lo <= c < hi:
                return lab, donor, which
        lo, hi, lab, donor, which = hap[-1]
        return lab, donor, which

    opener = gzip.open if a.phased.endswith((".gz", ".bgz")) else open
    if a.phased.endswith(".bcf"):
        src = subprocess.Popen([a.bcftools, "view", a.phased],
                               stdout=subprocess.PIPE, text=True).stdout
    else:
        src = opener(a.phased, "rt")

    truth_rows, n_var = [], 0
    out_vcf = a.out + ".vcf"
    with open(out_vcf, "w", encoding="utf-8") as out:
        for line in src:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                          + a.sample + "\n")
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos = f[0], int(f[1])
            c = cm_at(pos, mpos, mcm) - mcm[0]
            alleles, labs = [], []
            for h in (0, 1):
                lab, donor, which = seg_for(hap_segs[h], c)
                gt = f[col[donor]].split(":")[0].replace("|", "/").split("/")
                alleles.append(gt[which] if len(gt) > which else gt[0])
                labs.append(lab)
            out.write("\t".join(f[:8] + ["GT", f"{alleles[0]}|{alleles[1]}"]) + "\n")
            truth_rows.append((chrom, pos, labs[0], labs[1]))
            n_var += 1

    with open(a.out + ".truth.tsv", "w", encoding="utf-8") as fh:
        fh.write(f"# sample: {a.sample}\n")
        fh.write("chrom\tpos\thap1\thap2\n")
        for r in truth_rows:
            fh.write("\t".join(map(str, r)) + "\n")

    counts = {}
    for _, _, h1, h2 in truth_rows:
        counts[h1] = counts.get(h1, 0) + 1
        counts[h2] = counts.get(h2, 0) + 1
    log(f"wrote {n_var} variants to {out_vcf}")
    log("true ancestry by site: " + ", ".join(
        f"{k} {100.0 * v / (2 * n_var):.1f}%" for k, v in sorted(counts.items())))
    log(f"donors held out: {a.out}.holdout.txt")


if __name__ == "__main__":
    main()
