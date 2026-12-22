#!/usr/bin/env python3
"""Write labels.tsv (IID, group, population) for the samples kept in the
pruned reference, taking the labels from the panel's .psam file.

The group and population columns are detected from common names
(SuperPop / Population and similar) unless given with --group-col / --pop-col.
"""
import argparse
import sys

import pandas as pd

GROUP_CANDIDATES = ["superpop", "super_pop", "superpopulation", "super_population",
                    "genetic_region", "region", "continental_group", "group"]
POP_CANDIDATES = ["population", "pop", "population_code", "pop_code"]


def find_col(columns, wanted, candidates, kind):
    if wanted:
        if wanted not in columns:
            sys.exit(f"ERROR: column '{wanted}' not in the .psam. Columns: {', '.join(columns)}")
        return wanted
    lower = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand in lower:
            return lower[cand]
    sys.exit(f"ERROR: could not find a {kind} column in the .psam. Columns: {', '.join(columns)}\n"
             f"Name it with --{'group' if kind == 'group' else 'pop'}-col (step 2 options -g / -c).")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--psam", required=True)
    ap.add_argument("--fam", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--group-col")
    ap.add_argument("--pop-col")
    a = ap.parse_args()

    psam = pd.read_csv(a.psam, sep=r"\s+", dtype=str)
    psam.columns = [c.lstrip("#") for c in psam.columns]
    if "IID" not in psam.columns:
        sys.exit(f"ERROR: no IID column in {a.psam}. Columns: {', '.join(psam.columns)}")
    gcol = find_col(list(psam.columns), a.group_col, GROUP_CANDIDATES, "group")
    pcol = find_col(list(psam.columns), a.pop_col, POP_CANDIDATES, "population")

    fam = pd.read_csv(a.fam, sep=r"\s+", header=None, dtype=str)
    kept = set(fam[1])
    lab = psam.loc[psam["IID"].isin(kept), ["IID", gcol, pcol]]
    lab.columns = ["IID", "group", "population"]
    missing = len(kept) - len(lab)
    if missing:
        print(f"WARNING: {missing} reference samples have no label and will be ignored.", file=sys.stderr)
    lab.to_csv(a.out, sep="\t", index=False)

    print(f"Labels from columns '{gcol}' (group) and '{pcol}' (population):", file=sys.stderr)
    counts = lab.groupby("group").agg(samples=("IID", "size"), populations=("population", "nunique"))
    print(counts.to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
