#!/usr/bin/env python3
"""Simulate a genome from a prepared panel's own allele frequencies.

Use it to check a panel end to end: build a genome that is, say, 70% one
reference population and 30% another, run step 3 against the panel, and see
whether the estimate comes back near the mix you asked for. No real person's
genome is involved.

    python3 tests/simulate_genome_from_panel.py \\
      --panel reference/aadr_iran_focus/prepared \\
      --mix Iranian_Fars:0.7,Georgian:0.3 --out /tmp/sim.vcf.gz

Needs plink2 and bgzip on the PATH; it uses plink2 only to read allele
frequencies, so it does not depend on the pipeline's own panel reader.
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

# GRCh38 primary assembly lengths, for the VCF header.
CONTIG_LENGTHS = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468,
}


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_labels(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def population_frequencies(panel, population, labels, fid_of, work, threads):
    ids = [r["IID"] for r in labels if r["population"] == population]
    if not ids:
        pops = sorted({r["population"] for r in labels})
        die(f"population '{population}' not in the panel. Available: {', '.join(pops)}")
    keep = os.path.join(work, f"keep_{population}.txt")
    # plink2 matches on FID and IID, so both columns are needed.
    with open(keep, "w", encoding="utf-8") as fh:
        for i in ids:
            fh.write(f"{fid_of.get(i, '0')}\t{i}\n")
    out = os.path.join(work, f"freq_{population}")
    subprocess.run(
        ["plink2", "--bfile", os.path.join(panel, "ref"), "--keep", keep,
         "--freq", "--threads", str(threads), "--out", out],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    ids_, freqs = [], []
    with open(out + ".afreq", encoding="utf-8") as fh:
        header = fh.readline().lstrip("#").split()
        col_id = header.index("ID")
        col_f = header.index("ALT_FREQS")
        for line in fh:
            f = line.split()
            ids_.append(f[col_id])
            freqs.append(float(f[col_f]) if f[col_f] not in ("NA", "nan") else np.nan)
    return ids_, np.asarray(freqs), len(ids)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="prepared panel folder")
    ap.add_argument("--mix", required=True,
                    help="POP:FRACTION pairs, comma separated, fractions summing to 1")
    ap.add_argument("--out", required=True, help="output .vcf.gz")
    ap.add_argument("--sample", default="SIM_GENOME")
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--missing", type=float, default=0.01,
                    help="fraction of sites left uncalled (default 0.01)")
    ap.add_argument("--chr-prefix", action="store_true", default=True,
                    help="write chromosomes as chr1 (default)")
    ap.add_argument("--no-chr-prefix", dest="chr_prefix", action="store_false")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    for tool in ("plink2", "bgzip"):
        if shutil.which(tool) is None:
            die(f"{tool} not found (conda activate genome-pipeline)")

    mix = {}
    for part in a.mix.split(","):
        if ":" not in part:
            die(f"bad --mix entry '{part}', expected POP:FRACTION")
        pop, frac = part.rsplit(":", 1)
        mix[pop.strip()] = float(frac)
    total = sum(mix.values())
    if abs(total - 1.0) > 1e-6:
        die(f"--mix fractions sum to {total}, not 1")

    labels = read_labels(os.path.join(a.panel, "labels.tsv"))
    bim = [l.split() for l in open(os.path.join(a.panel, "ref.bim"), encoding="utf-8")]
    fid_of = {}
    with open(os.path.join(a.panel, "ref.fam"), encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                fid_of[f[1]] = f[0]
    by_id = {row[1]: row for row in bim}

    work = tempfile.mkdtemp(prefix="simgenome_")
    try:
        combined = None
        order = None
        for pop, weight in mix.items():
            ids_, freqs, n = population_frequencies(a.panel, pop, labels, fid_of, work, a.threads)
            print(f"{pop}: {n} reference individuals, {len(ids_)} variants", file=sys.stderr)
            if order is None:
                order = ids_
                combined = np.zeros(len(ids_))
            elif ids_ != order:
                die("variant order differs between frequency files")
            combined += weight * np.nan_to_num(freqs)

        rng = np.random.default_rng(a.seed)
        dosage = rng.binomial(2, np.clip(combined, 0.0, 1.0))
        uncalled = rng.random(len(dosage)) < a.missing

        prefix = "chr" if a.chr_prefix else ""
        raw = os.path.join(work, "sim.vcf")
        written = 0
        with open(raw, "w", encoding="utf-8") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write("##source=simulate_genome_from_panel.py (synthetic)\n")
            fh.write("##reference=GRCh38\n")
            for name, length in CONTIG_LENGTHS.items():
                fh.write(f"##contig=<ID={prefix}{name},length={length}>\n")
            fh.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
            fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            fh.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                     f"{a.sample}\n")
            for vid, d, miss in zip(order, dosage, uncalled):
                row = by_id.get(vid)
                if row is None:
                    continue
                chrom, _vid, _cm, pos, a1, a2 = row[:6]
                if chrom not in CONTIG_LENGTHS:
                    continue
                gt = "./." if miss else {0: "0/0", 1: "0/1", 2: "1/1"}[int(d)]
                if gt == "0/0":
                    continue  # a real WGS VCF lists non-reference sites
                fh.write(
                    f"{prefix}{chrom}\t{pos}\t.\t{a2}\t{a1}\t100\tPASS\t.\tGT:DP\t"
                    f"{gt}:40\n"
                )
                written += 1

        subprocess.run(["bgzip", "-c", raw], check=True,
                       stdout=open(a.out, "wb"))
        subprocess.run(["bcftools", "index", "-t", a.out], check=False,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        print(f"Wrote {a.out}: {written} non-reference records, sample {a.sample}",
              file=sys.stderr)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
