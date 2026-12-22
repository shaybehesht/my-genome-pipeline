#!/usr/bin/env python3
"""Write a miniature, made-up AADR release for testing step 4.

Produces .anno, .ind, .snp and an individual-major (TGENO) .geno file, plus a
liftover chain with a known offset, a region file, and the truth tables the
checker compares against. No real genotypes are involved.

The fake release deliberately contains the awkward cases the builder must
handle: curator-flagged groups, a person present twice on two platforms, a
reference-genome row, an ancient individual, a population below the size
floor, one above the cap, and a chromosome whose chain is on the minus strand.
"""

from __future__ import annotations

import argparse
import os
import random
import zlib

import numpy as np

# hg19 chromosome sizes, needed in the chain header.
T_SIZE = {"1": 249250621, "2": 243199373}
Q_SIZE = {"1": 248956422, "2": 242193529}
OFFSET = 1000          # every lifted position shifts by this much
CHAIN_SPAN = 20_000_000  # how much of each chromosome the chain covers

# population -> (region, n individuals, country, locality)
POPULATIONS = {
    "Alphan":        ("Northland", 12, "Alphania", "Alpha City"),
    "Alphan_Coast":  ("Northland", 10, "Alphania", "Coast Province"),
    "Betan":         ("Southland", 11, "Betania", "Beta Town"),
    "Betan_Hills":   ("Southland",  9, "Betania", "Hill Province"),
    "Gamman":        ("Eastland",  45, "Gammania", "Gamma City"),   # above the cap
    "Deltan":        ("Westland",   3, "Deltania", "Delta Town"),   # below the floor
}
# Ancient populations: pseudo-haploid (0 or 2, never heterozygous) and mostly
# missing, as real ancient DNA is.
ANCIENT = {
    "Oldland_N":     ("Ancient_farmer", 14, "Oldlandia", "Old Tell", 9000),
    "Steppeland_BA": ("Ancient_steppe", 12, "Steppelandia", "Kurgan 4", 5000),
    "Coldland_HG":   ("Ancient_HG",      6, "Coldlandia", "Cave 2", 8000),
}
FLAGGED = {
    "Alphan-o":          ("Northland", 4, "Alphania", "Alpha City"),
    "Betan-QCremove":    ("Southland", 4, "Betania", "Beta Town"),
    "Ignore_Gamman_bad": ("Eastland",  4, "Gammania", "Gamma City"),
    "Gamman_1-1":        ("Eastland",  4, "Gammania", "Gamma City"),
}
ANNO_COLUMNS = 49


def write_snp(path, n_snps, rng):
    """SNPs on chr1 (plus strand chain) and chr2 (minus strand chain)."""
    rows = []
    bases = "ACGT"
    per_chrom = n_snps // 2
    for chrom in ("1", "2"):
        pos = 10_000
        for _ in range(per_chrom):
            pos += rng.randrange(100, 2_000)
            ref, alt = rng.sample(bases, 2)
            rows.append((f"rs{chrom}_{pos}", chrom, pos / 1e8, pos, ref, alt))
    with open(path, "w", encoding="utf-8") as fh:
        for name, chrom, cm, pos, ref, alt in rows:
            fh.write(f"{name:>20s} {chrom:>5s} {cm:21.9f} {pos:>15d} {ref} {alt}\n")
    return rows


def build_individuals(rng):
    people = []

    def add(pop, meta, idx, data_type="HumanOrigins", date="0",
            assessment="Pass", individual_id=None, suffix="HO"):
        region, _n, country, locality = meta
        gid = f"{pop}_{idx}.{suffix}"
        lat, lon = place_for(pop)
        people.append({
            "genetic_id": gid,
            "individual_id": individual_id or f"{pop}_{idx}",
            "group": pop,
            "region": region,
            "country": country,
            "locality": locality,
            "data_type": data_type,
            "date": date,
            "assessment": assessment,
            "sex": rng.choice("MF"),
            "coverage": rng.randrange(400_000, 600_000),
            "lat": lat,
            "lon": lon,
        })

    for pop, meta in POPULATIONS.items():
        for i in range(meta[1]):
            add(pop, meta, i)
    for pop, meta in FLAGGED.items():
        for i in range(meta[1]):
            add(pop, meta, i)
    for pop, meta in ANCIENT.items():
        for i in range(meta[1]):
            add(pop, (meta[0], meta[1], meta[2], meta[3]), i,
                data_type="1240k", date=str(meta[4]), suffix="AA")

    # The same person, sequenced as well as genotyped: must collapse to one,
    # keeping the HumanOrigins record.
    add("Alphan", POPULATIONS["Alphan"], 0, data_type="Shotgun.diploid",
        individual_id="Alphan_0", suffix="DG")
    # An ancient individual, and a reference-genome row: both must go.
    add("Alphan", POPULATIONS["Alphan"], 900, date="4200")
    add("Alphan", POPULATIONS["Alphan"], 901, assessment="Questionable")
    people.append({
        "genetic_id": "Href.REF", "individual_id": "hg19ref", "group": "hg19ref",
        "region": "-", "country": "Alphania", "locality": "-",
        "data_type": "Reference Genome", "date": "0", "assessment": "Pass",
        "sex": "U", "coverage": 0, "lat": 0.0, "lon": 0.0,
    })
    rng.shuffle(people)
    return people


PLACES = {}


def place_for(group):
    """A stable made-up latitude/longitude per population.

    zlib.crc32, not hash(): Python salts string hashing per process, and the
    fake release has to come out the same every run.
    """
    if group not in PLACES:
        h = zlib.crc32(group.encode()) % 100000
        PLACES[group] = (25.0 + (h % 300) / 10.0, 30.0 + (h // 300 % 400) / 10.0)
    return PLACES[group]


def write_ind(path, people):
    with open(path, "w", encoding="utf-8") as fh:
        for p in people:
            fh.write(f"{p['genetic_id']:>25s} {p['sex']} {p['group']:>24s}\n")


def write_anno(path, people):
    header = [f"col{i}" for i in range(ANNO_COLUMNS)]
    header[0] = "Genetic ID"
    header[2] = "Individual ID"
    header[10] = "Date mean in BP"
    header[14] = "Group ID"
    header[15] = "Locality"
    header[16] = "Political Entity"
    header[21] = "Data type"
    header[27] = "SNPs hit on autosomal targets (HO snpset)"
    header[30] = "Molecular Sex"
    header[47] = "ASSESSMENT"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for p in people:
            row = [".."] * ANNO_COLUMNS
            row[0] = p["genetic_id"]
            row[1] = p["genetic_id"]
            row[2] = p["individual_id"]
            row[10] = p["date"]
            row[14] = p["group"]
            row[15] = p["locality"]
            row[16] = p["country"]
            row[17] = f"{p['lat']:.4f}"
            row[18] = f"{p['lon']:.4f}"
            row[21] = p["data_type"]
            row[27] = str(p["coverage"])
            row[30] = p["sex"]
            row[47] = p["assessment"]
            fh.write("\t".join(row) + "\n")


def write_geno(path, matrix):
    """Individual-major packed genotypes, two bits per SNP, high bits first."""
    n_ind, n_snp = matrix.shape
    record_len = max(48, (n_snp + 3) // 4)
    header = f"TGENO{n_ind:8d}{n_snp:8d} {'0' * 8} {'0' * 8}".encode()
    header = header[:48].ljust(48, b" ")
    pad = (-n_snp) % 4
    with open(path, "wb") as fh:
        fh.write(header)
        for row in matrix:
            vals = np.concatenate([row, np.full(pad, 3, dtype=np.uint8)]) if pad else row
            g = vals.reshape(-1, 4).astype(np.uint8)
            packed = (g[:, 0] << 6) | (g[:, 1] << 4) | (g[:, 2] << 2) | g[:, 3]
            fh.write(packed.tobytes().ljust(record_len, b"\x00"))


def write_chain(path):
    """chr1 on the plus strand, chr2 on the minus strand."""
    lines = []
    lines.append(
        f"chain 1000000 chr1 {T_SIZE['1']} + 0 {CHAIN_SPAN} "
        f"chr1 {Q_SIZE['1']} + {OFFSET} {CHAIN_SPAN + OFFSET} 1"
    )
    lines.append(f"{CHAIN_SPAN}\n")
    lines.append(
        f"chain 900000 chr2 {T_SIZE['2']} + 0 {CHAIN_SPAN} "
        f"chr2 {Q_SIZE['2']} - {OFFSET} {CHAIN_SPAN + OFFSET} 2"
    )
    lines.append(f"{CHAIN_SPAN}\n")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))


def write_sources_file(path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# made-up ancient sources for the self-test\n")
        for pop, meta in ANCIENT.items():
            fh.write(f"group\t{pop}\t{meta[0]}\t-\t-\n")
        fh.write("group\tGamman\tOutgroup\t-\t-\n")


def write_calls(path, snps, alt_freqs, rng, prefix="chr", missing=0.01):
    """A genome drawn from given ALT allele frequencies, as bcftools prints it.

    Only non-reference sites are listed, the way a whole-genome VCF does; the
    rest are filled in as homozygous reference by the matcher.
    """
    written = 0
    with open(path, "w", encoding="utf-8") as fh:
        for (name, chrom, _cm, pos, ref, alt), f in zip(snps, alt_freqs):
            if chrom != "1":          # chr2 is on the minus-strand chain
                continue
            d = int(rng.binomial(2, min(max(f, 0.0), 1.0)))
            gt = "./." if rng.random() < missing else {0: "0/0", 1: "0/1", 2: "1/1"}[d]
            if gt == "0/0":
                continue
            fh.write(f"{prefix}{chrom}\t{pos + OFFSET}\t{ref}\t{alt}\tPASS\t{gt}\n")
            written += 1
    return written


def write_region_file(path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# made-up regions for the self-test\n")
        fh.write("locality\tAlphan\tNorthland\tAlphan_City\tAlpha City\n")
        fh.write("group\tAlphan_Coast\tNorthland\t-\t-\n")
        fh.write("country\tBetania\tSouthland\t-\t-\n")
        fh.write("group\tGamman\tEastland\t-\t-\n")
        fh.write("group\tDeltan\tWestland\t-\t-\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("--snps", type=int, default=600)
    ap.add_argument("--seed", type=int, default=20261220)
    a = ap.parse_args()

    rng = random.Random(a.seed)
    nprng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)

    snps = write_snp(os.path.join(a.out, "test.snp"), a.snps, rng)
    people = build_individuals(rng)

    # Genotypes with real population structure, or the mixture tests would be
    # measuring noise: ancestral frequencies, then per-population frequencies
    # drawn with the Balding-Nichols model, then genotypes from those.
    n_snp = len(snps)
    ancestral = nprng.uniform(0.08, 0.92, n_snp)
    pops = sorted({p["group"] for p in people})
    fst = {pop: float(nprng.uniform(0.04, 0.12)) for pop in pops}
    pop_freq = {}
    for pop in pops:
        f = fst[pop]
        alpha = ancestral * (1 - f) / f
        beta = (1 - ancestral) * (1 - f) / f
        pop_freq[pop] = np.clip(nprng.beta(alpha, beta), 0.001, 0.999)
    matrix = np.zeros((len(people), n_snp), dtype=np.uint8)
    for i, person in enumerate(people):
        matrix[i] = nprng.binomial(2, pop_freq[person["group"]]).astype(np.uint8)
    # A little missingness, and a fully-typed reference row.
    missing = nprng.random(matrix.shape) < 0.01
    matrix[missing] = 3
    for i, p in enumerate(people):
        if p["data_type"] == "Reference Genome":
            matrix[i] = 2
        elif p["group"] in ANCIENT:
            row = matrix[i]
            # One sampled allele per site: homozygous calls only.
            row[:] = np.where(nprng.random(len(row)) < (row / 2.0), 2, 0)
            row[nprng.random(len(row)) < 0.55] = 3      # most sites uncalled

    write_ind(os.path.join(a.out, "test.ind"), people)
    write_anno(os.path.join(a.out, "test.anno"), people)
    write_geno(os.path.join(a.out, "test.geno"), matrix)
    write_chain(os.path.join(a.out, "test.chain"))
    write_region_file(os.path.join(a.out, "test_regions.tsv"))
    write_sources_file(os.path.join(a.out, "test_sources.tsv"))

    # A target genome that is 70% Oldland_N and 30% Steppeland_BA, drawn from
    # those populations' own allele frequencies in this fake release.
    mix = {"Oldland_N": 0.7, "Steppeland_BA": 0.3}
    ref_freq = np.zeros(len(snps))
    for pop, weight in mix.items():
        rows = [i for i, p in enumerate(people) if p["group"] == pop]
        sub = matrix[rows]
        seen = sub != 3
        n = np.maximum(seen.sum(axis=0), 1)
        ref_freq += weight * (np.where(seen, sub, 0).sum(axis=0) / (2 * n))
    # A packed value counts copies of the .snp column-5 allele, which is the
    # reference base; a VCF genotype counts copies of ALT. Invert before
    # drawing, or the target genome ends up anti-correlated with its sources.
    n_calls = write_calls(os.path.join(a.out, "target_calls.tsv"), snps,
                          1.0 - ref_freq, nprng)
    with open(os.path.join(a.out, "target_truth.tsv"), "w", encoding="utf-8") as fh:
        fh.write("source\tproportion\n")
        for pop, weight in mix.items():
            fh.write(f"{pop}\t{weight}\n")

    np.save(os.path.join(a.out, "truth_geno.npy"), matrix)
    with open(os.path.join(a.out, "truth_people.tsv"), "w", encoding="utf-8") as fh:
        fh.write("row\tgenetic_id\tindividual_id\tgroup\tdata_type\tdate\tassessment\n")
        for i, p in enumerate(people):
            fh.write(f"{i}\t{p['genetic_id']}\t{p['individual_id']}\t{p['group']}\t"
                     f"{p['data_type']}\t{p['date']}\t{p['assessment']}\n")
    with open(os.path.join(a.out, "truth_snps.tsv"), "w", encoding="utf-8") as fh:
        fh.write("row\tname\tchrom\tpos_hg19\tref\talt\n")
        for i, (name, chrom, _cm, pos, ref, alt) in enumerate(snps):
            fh.write(f"{i}\t{name}\t{chrom}\t{pos}\t{ref}\t{alt}\n")

    print(f"Wrote a fake AADR release to {a.out}: "
          f"{len(people)} individuals, {len(snps)} SNPs, "
          f"{len(ANCIENT)} ancient populations, {n_calls} target calls")


if __name__ == "__main__":
    main()
