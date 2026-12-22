#!/usr/bin/env python3
"""Check a panel built by aadr_build.py against the fake release's truth files.

Verifies the selection rules, the lifted coordinates (recomputing the chain
arithmetic independently of liftover.py), the allele columns and every
genotype in ref.bed.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np

Q_SIZE = {"1": 248956422, "2": 242193529}
OFFSET = 1000
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

failures = []


def check(ok, msg):
    print(("  PASS  " if ok else "  FAIL  ") + msg)
    if not ok:
        failures.append(msg)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_bed(path, n_ind, n_var):
    raw = np.fromfile(path, dtype=np.uint8)
    if len(raw) < 3 or raw[0] != 0x6C or raw[1] != 0x1B:
        sys.exit("ref.bed does not start with the PLINK magic bytes")
    if raw[2] != 1:
        sys.exit("ref.bed is not variant-major")
    per_var = (n_ind + 3) // 4
    body = raw[3:]
    if len(body) != per_var * n_var:
        sys.exit(f"ref.bed has {len(body)} data bytes, expected {per_var * n_var}")
    b = body.reshape(n_var, per_var)
    # PLINK packs four samples per byte, least significant pair first.
    codes = np.stack([b & 3, (b >> 2) & 3, (b >> 4) & 3, (b >> 6) & 3], axis=2)
    return codes.reshape(n_var, -1)[:, :n_ind]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fake", required=True, help="folder from simulate_aadr.py")
    ap.add_argument("--panel", required=True, help="folder written by aadr_build.py")
    ap.add_argument("--max-per-population", type=int, default=40)
    a = ap.parse_args()

    people = read_tsv(os.path.join(a.fake, "truth_people.tsv"))
    snps = read_tsv(os.path.join(a.fake, "truth_snps.tsv"))
    truth = np.load(os.path.join(a.fake, "truth_geno.npy"))

    fam = [l.split() for l in open(os.path.join(a.panel, "ref.fam"), encoding="utf-8")]
    bim = [l.split() for l in open(os.path.join(a.panel, "ref.bim"), encoding="utf-8")]
    labels = read_tsv(os.path.join(a.panel, "labels.tsv"))

    print("Selection")
    kept_ids = [f[1] for f in fam]
    kept_set = set(kept_ids)
    check(len(kept_ids) == len(kept_set), "no duplicated individuals in ref.fam")

    by_gid = {p["genetic_id"]: p for p in people}
    bad_group = [i for i in kept_ids
                 if by_gid[i]["group"].endswith(("-o", "-QCremove"))
                 or by_gid[i]["group"].startswith("Ignore_")
                 or by_gid[i]["group"].endswith("_1-1")]
    check(not bad_group, f"curator-flagged groups excluded ({len(bad_group)} found)")
    check("Href.REF" not in kept_set, "reference-genome row excluded")
    ancient = [i for i in kept_ids if by_gid[i]["date"] not in ("0", "0.0")]
    check(not ancient, f"ancient individuals excluded ({len(ancient)} found)")
    questionable = [i for i in kept_ids
                    if by_gid[i]["assessment"].lower() not in
                    ("pass", "provisional_pass", "merge_pass")]
    check(not questionable, f"failed-assessment individuals excluded ({len(questionable)} found)")

    # The person genotyped and sequenced must appear once, as the array record.
    dup_ids = [i for i in kept_ids if by_gid[i]["individual_id"] == "Alphan_0"]
    check(len(dup_ids) == 1, f"the duplicated person appears once (got {len(dup_ids)})")
    if dup_ids:
        check(dup_ids[0].endswith(".HO"),
              f"the array record won the duplicate ({dup_ids[0]})")

    pops = {}
    for row in labels:
        pops.setdefault(row["population"], []).append(row["IID"])
    check("Deltan" not in pops, "population below the size floor dropped")
    check(pops.get("Gamman") and len(pops["Gamman"]) == a.max_per_population,
          f"population above the cap trimmed to {a.max_per_population} "
          f"(got {len(pops.get('Gamman', []))})")
    check("Alphan_City" in pops and "Alphan" not in pops,
          "locality rule renamed the split population")
    regions = {row["group"] for row in labels}
    check(regions == {"Northland", "Southland", "Eastland"},
          f"regions are the three expected ones (got {sorted(regions)})")
    check({row["IID"] for row in labels} == kept_set,
          "labels.tsv lists exactly the individuals in ref.fam")

    print("Coordinates and alleles")
    by_name = {s["name"]: s for s in snps}
    pos_ok = allele_ok = chrom_ok = 0
    for chrom, vid, _cm, pos, a1, a2 in bim:
        src_chrom, src_pos, ref, alt = _lookup(vid, by_name, snps)
        if src_chrom == "1":
            want = int(src_pos) + OFFSET
            want_a2, want_a1 = ref, alt
        else:
            q0 = OFFSET + (int(src_pos) - 1)
            want = (Q_SIZE["2"] - 1 - q0) + 1
            want_a2, want_a1 = COMPLEMENT[ref], COMPLEMENT[alt]
        chrom_ok += chrom == src_chrom
        pos_ok += int(pos) == want
        allele_ok += (a1 == want_a1 and a2 == want_a2)
    check(chrom_ok == len(bim), f"every variant kept its chromosome ({chrom_ok}/{len(bim)})")
    check(pos_ok == len(bim), f"every position lifted correctly ({pos_ok}/{len(bim)})")
    check(allele_ok == len(bim),
          f"alleles correct, complemented on the minus-strand chain ({allele_ok}/{len(bim)})")
    ids_ok = sum(1 for chrom, vid, _c, pos, a1, a2 in bim
                 if vid == f"{chrom}:{pos}:{a2}:{a1}")
    check(ids_ok == len(bim), f"variant IDs are chrom:pos:REF:ALT ({ids_ok}/{len(bim)})")

    print("Genotypes")
    codes = read_bed(os.path.join(a.panel, "ref.bed"), len(fam), len(bim))
    row_of = {p["genetic_id"]: int(p["row"]) for p in people}
    snp_row = {s["name"]: int(s["row"]) for s in snps}
    want_rows = [row_of[i] for i in kept_ids]
    want_cols = [snp_row[_name_of(vid, by_name, snps)] for _c, vid, *_r in bim]
    sub = truth[np.ix_(want_rows, want_cols)].T       # (variants, individuals)
    eig_to_plink = np.array([0b00, 0b10, 0b11, 0b01], dtype=np.uint8)
    expected = eig_to_plink[sub]
    same = int((expected == codes).sum())
    total = expected.size
    check(same == total, f"all {total} genotypes match the source ({same} correct)")

    print()
    if failures:
        print(f"{len(failures)} check(s) failed")
        return 1
    print("All AADR panel checks passed")
    return 0


def _lookup(vid, by_name, snps):
    s = by_name[_name_of(vid, by_name, snps)]
    return s["chrom"], s["pos_hg19"], s["ref"], s["alt"]


_name_cache: dict[str, str] = {}


def _name_of(vid, by_name, snps):
    """Map a chrom:pos:REF:ALT id back to the fake release's SNP name."""
    if not _name_cache:
        for s in snps:
            if s["chrom"] == "1":
                pos = int(s["pos_hg19"]) + OFFSET
                ref, alt = s["ref"], s["alt"]
            else:
                q0 = OFFSET + (int(s["pos_hg19"]) - 1)
                pos = (Q_SIZE["2"] - 1 - q0) + 1
                ref, alt = COMPLEMENT[s["ref"]], COMPLEMENT[s["alt"]]
            _name_cache[f"{s['chrom']}:{pos}:{ref}:{alt}"] = s["name"]
    return _name_cache[vid]


if __name__ == "__main__":
    sys.exit(main())
