#!/usr/bin/env python3
"""Build the combined PLINK dataset that qpAdm needs.

qpAdm wants one dataset holding the target, every source ("left") population
and every outgroup ("right") population, with a population label per
individual. ADMIXTOOLS2 reads PLINK and takes the population from the .fam
file's first column, so that is what this writes.

Two things differ from the panels the earlier steps use:

  * No LD pruning. f-statistics are averages over sites and gain nothing from
    thinning; pruning only throws away the data the block jackknife needs for
    its standard errors. So this reads the unpruned raw/ panel, not prepared/.

  * The target is appended as one extra sample. Its genotypes come from the
    same calls file the other steps use, so nothing re-reads the genome.

Run with -I so a file sitting next to the data cannot shadow an import.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ancestry import Bed, log, match_genotypes, reference_bases, require_overlap, require_plausible  # noqa: E402

# PLINK1 .bed packs four samples per byte, least significant pair first, and
# counts copies of A1. Our panels write A1 = ALT, so an ALT dosage of 2 is the
# "two copies of A1" code. 0b01 is PLINK's missing code.
BITS = {2: 0b00, 1: 0b10, 0: 0b11, -1: 0b01}
BED_MAGIC = bytes([0x6C, 0x1B, 0x01])


def read_model(path):
    """Parse a qpAdm setup file into (rights, lefts, models)."""
    rights, lefts, models = {}, {}, []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            kind, name, value = parts[0].strip(), parts[1].strip(), parts[2].strip()
            opts = parts[3].strip() if len(parts) > 3 else "-"
            note = parts[4].strip() if len(parts) > 4 else ""
            # "pop" and "test" are how the archaic setup names a population
            # it simply needs in the dataset. They carry no left/right meaning,
            # but assembling the dataset is the same job, so one path serves
            # both steps rather than two that can drift apart.
            if kind in ("right", "pop", "test"):
                rights[name] = [g for g in value.split(";") if g]
            elif kind == "left":
                lefts[name] = [g for g in value.split(";") if g]
            elif kind == "model":
                named = [x.strip() for x in opts.partition(":")[2].split(",") if x.strip()]
                drop = named if opts.startswith("drop_right:") else []
                add = named if opts.startswith("add_right:") else []
                models.append({
                    "name": name,
                    "left": [x for x in value.split(";") if x],
                    "drop_right": drop,
                    "add_right": add,
                    "note": note,
                })
    return rights, lefts, models


def resolve_members(panel_dir, rights, lefts):
    """Map each panel individual to the model population it belongs to.

    An AADR group may appear under more than one model name -- Han is both a
    right population and the East_Asian source. That is legitimate, but the two
    uses are mutually exclusive within one model, so both labels cannot live on
    one row. The right-population label wins here and the model that needs Han
    as a source drops it from the right set instead.
    """
    sel_path = os.path.join(panel_dir, "selection.tsv")
    if not os.path.exists(sel_path):
        sys.exit(f"no selection.tsv in {panel_dir}; rebuild the panel")
    sel = pd.read_csv(sel_path, sep="\t", dtype=str)
    if "aadr_group" not in sel.columns:
        sys.exit("selection.tsv has no aadr_group column; rebuild the panel")

    want = {}
    for name, groups in rights.items():
        for g in groups:
            want.setdefault(g, ("right", name))
    for name, groups in lefts.items():
        for g in groups:
            want.setdefault(g, ("left", name))

    pops, kinds = [], []
    for g in sel["aadr_group"].fillna(""):
        if g in want:
            kinds.append(want[g][0])
            pops.append(want[g][1])
        else:
            kinds.append("")
            pops.append("")
    sel = sel.assign(_pop=pops, _kind=kinds)
    return sel[sel["_pop"] != ""].reset_index(drop=True), sel


def pack_variant(counts):
    """Pack one variant's A1 counts into PLINK1 bytes.

    Anything that is not a clean 0, 1 or 2 becomes PLINK's missing code. The
    two sources of genotypes here mark missing differently -- the panel reader
    uses -1, the calls matcher uses NaN for a site whose alleles do not line up
    with the panel's -- so both are funnelled through one rule rather than
    trusted to agree.
    """
    codes = np.fromiter((BITS.get(int(c) if c in (0, 1, 2) else -1, BITS[-1])
                         for c in counts), dtype=np.uint8, count=len(counts))
    pad = (-len(codes)) % 4
    if pad:
        codes = np.concatenate([codes, np.full(pad, BITS[-1], dtype=np.uint8)])
    g = codes.reshape(-1, 4)
    return (g[:, 0] | (g[:, 1] << 2) | (g[:, 2] << 4) | (g[:, 3] << 6)).tobytes()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="unpruned panel dir (raw/)")
    ap.add_argument("--model", required=True, help="qpAdm setup TSV")
    ap.add_argument("--calls", required=True, help="target calls at panel sites")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--target-name", default="Target")
    ap.add_argument("--chunk", type=int, default=20000)
    a = ap.parse_args()

    rights, lefts, models = read_model(a.model)
    log(f"setup: {len(rights)} right, {len(lefts)} left, {len(models)} model(s)")

    bed = Bed(os.path.join(a.panel, "ref"))
    log(f"panel: {bed.n} individuals, {bed.m} variants")

    keep, _ = resolve_members(a.panel, rights, lefts)
    if keep.empty:
        sys.exit("no panel individual matched any population in the setup file")

    fam_iid = bed.fam["iid"].tolist()
    pos = {iid: i for i, iid in enumerate(fam_iid)}
    idx, pops, iids = [], [], []
    for _, row in keep.iterrows():
        gid = row.get("genetic_id") or row.get("individual_id")
        if gid in pos:
            idx.append(pos[gid])
            pops.append(row["_pop"])
            iids.append(gid)
    if not idx:
        sys.exit("selection.tsv and ref.fam do not share any identifier")
    idx = np.asarray(idx, dtype=int)

    counts = pd.Series(pops).value_counts()
    missing = [p for p in list(rights) + list(lefts) if p not in counts.index]
    for p, n in counts.sort_index().items():
        kind = "right" if p in rights else "left"
        flag = "  <-- thin" if n < 3 else ""
        log(f"  {kind:5s} {p:14s} {n:4d} individual(s){flag}")
    if missing:
        log(f"WARNING: no individuals for: {', '.join(missing)}")

    # The target's genotypes, from the cached calls -- the genome is not reread.
    ref_base = reference_bases(bed.bim)
    tgt, status, n_records = match_genotypes(bed.bim, ref_base, a.calls)
    require_overlap(bed.bim["chrom"], status)
    require_plausible(bed, ref_base, tgt)
    # NaN means the site's alleles did not line up with the panel's; make it
    # explicit missing now so the packer never sees a float it cannot place.
    tgt = np.where(np.isfinite(tgt), tgt, -1.0)
    tgt = np.where(np.isin(tgt, (0.0, 1.0, 2.0)), tgt, -1.0).astype(np.int16)
    called = int((tgt >= 0).sum())
    log(f"target: {called} of {bed.m} sites called ({n_records} records read)")
    if called < 20000:
        log("WARNING: fewer than 20,000 sites called; standard errors will be wide")

    n_out = len(idx) + 1
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)

    with open(a.out + ".bed", "wb") as out:
        out.write(BED_MAGIC)
        for start in range(0, bed.m, a.chunk):
            stop = min(start + a.chunk, bed.m)
            block = bed.genotypes(np.arange(start, stop))
            for j in range(stop - start):
                row = np.empty(n_out, dtype=np.int16)
                row[:-1] = block[j][idx]
                row[-1] = tgt[start + j]
                out.write(pack_variant(row))
            log(f"  packed {stop}/{bed.m} variants")

    bed.bim.to_csv(a.out + ".bim", sep="\t", header=False, index=False)
    fam = pd.DataFrame({
        "fid": pops + [a.target_name],
        "iid": iids + [a.target_name],
        "pat": 0, "mat": 0, "sex": 0, "phe": -9,
    })
    fam.to_csv(a.out + ".fam", sep=" ", header=False, index=False)

    pd.DataFrame([{
        "model": m["name"],
        "left": ";".join(m["left"]),
        "right": ";".join([r for r in rights if r not in m["drop_right"]] + m["add_right"]),
        "dropped_right": ";".join(m["drop_right"]),
        "note": m["note"],
    } for m in models]).to_csv(a.out + ".models.tsv", sep="\t", index=False)

    log(f"wrote {a.out}.bed/.bim/.fam with {n_out} individuals, {bed.m} variants")


if __name__ == "__main__":
    main()
