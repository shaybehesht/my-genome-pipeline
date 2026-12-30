#!/usr/bin/env python3
"""Turn RFMix v2 output into a compact, validated JSON file.

Reads chr*.msp.tsv (the segment calls) and chr*.fb.tsv (the posterior
probabilities, when present) from one folder. Everything about the layout comes
from the files' own header lines: the ancestry codes, the haplotype columns and
the sample. Input files are only read, never changed.

What it keeps
  segments   runs of one ancestry on one haplotype, merged where RFMix splits a
             run only because the *other* haplotype changed
  windows    for every RFMix window, the posterior of the label that was
             assigned, and the label with the highest posterior
  gaps       stretches of 1 Mb or more with no marker (mostly centromeres).
             RFMix carries a label across them, but nothing was observed there

Haplotypes are called A and B. They are RFMix's .0 and .1 columns; nothing in
the files says which parent either one came from.

Usage: python3 scripts/parse_rfmix.py results/NAME/11_local_ancestry -o local.json
"""
import argparse
import glob
import json
import os
import re
import sys

GRCH38 = dict(zip((str(i) for i in range(1, 23)), (
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
    145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
    101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468)))
MIN_GAP = 1_000_000


class FormatError(ValueError):
    pass


def norm_chrom(c):
    return re.sub(r"^chr", "", c)


def read_msp(path, sample=None):
    """Return (codes {int: name}, [(chrom, start, end, cm0, cm1, n, a, b)])."""
    with open(path) as fh:
        first, header = fh.readline().rstrip("\n"), fh.readline().rstrip("\n").split("\t")
        if not first.startswith("#Subpopulation order/codes:"):
            raise FormatError(f"{os.path.basename(path)}: no ancestry codes on line 1")
        codes = {int(v): k for k, v in
                 (kv.split("=") for kv in first.split(":", 1)[1].split())}
        need = ["#chm", "spos", "epos", "sgpos", "egpos", "n snps"]
        if header[:6] != need:
            raise FormatError(f"{os.path.basename(path)}: expected columns {need}, found {header[:6]}")
        haps = header[6:]
        if len(haps) != 2 or not (haps[0].endswith(".0") and haps[1].endswith(".1")):
            raise FormatError(f"{os.path.basename(path)}: expected one sample with .0 and .1 haplotypes, found {len(haps)} columns")
        if sample is not None and haps != [f"{sample}.0", f"{sample}.1"]:
            raise FormatError(f"{os.path.basename(path)}: holds another sample's results; not used")
        rows = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 8:
                rows.append((norm_chrom(f[0]), int(f[1]), int(f[2]), float(f[3]),
                             float(f[4]), int(f[5]), int(f[6]), int(f[7])))
    return codes, rows


def read_fb(path, sample=None):
    """Return (names, [(pos, [post hap1], [post hap2])])."""
    with open(path) as fh:
        first, header = fh.readline().rstrip("\n"), fh.readline().rstrip("\n").split("\t")
        names = first.split(":", 1)[1].split()
        k = len(names)
        want = [f"hap{h}:::{n}" for h in (1, 2) for n in names]
        got = [c.split(":::", 1)[1] if ":::" in c else c for c in header[4:]]
        if header[1] != "physical_position" or got != want:
            raise FormatError(f"{os.path.basename(path)}: posterior columns are not hap1/hap2 x {names}")
        if sample is not None and any(c.split(":::", 1)[0] != sample for c in header[4:]):
            raise FormatError(f"{os.path.basename(path)}: holds another sample's results; not used")
        out = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 4 + 2 * k:
                v = [float(x) for x in f[4:]]
                out.append((int(f[1]), v[:k], v[k:]))
    return names, out


def marker_gaps(path, lo, hi):
    """Stretches >= MIN_GAP between consecutive reference marker positions."""
    if not path or not os.path.exists(path):
        return None
    prev, gaps = None, []
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            pos = int(f[1])
            if prev is not None and pos - prev >= MIN_GAP and prev >= lo and pos <= hi:
                gaps.append([prev, pos])
            prev = pos
    return gaps


def merged_runs(rows, hap):
    runs = []
    for r in rows:
        lab = r[6 + hap]
        if runs and runs[-1]["a"] == lab and runs[-1]["e"] == r[1]:
            runs[-1]["e"], runs[-1]["cm"][1] = r[2], r[4]
        else:
            runs.append({"h": "AB"[hap], "a": lab, "s": r[1], "e": r[2], "cm": [r[3], r[4]]})
    return runs


def overlap(s, e, gaps):
    return sum(max(0, min(e, g[1]) - max(s, g[0])) for g in gaps or [])


def parse_folder(folder, sample=None):
    """sample: whose results these must be. Without it nobody is checked."""
    issues, chroms, codes0 = [], [], None
    def note(level, check, msg):
        issues.append({"level": level, "check": check, "message": msg})

    for c in map(str, range(1, 23)):
        msp = os.path.join(folder, f"chr{c}.msp.tsv")
        if not os.path.exists(msp):
            continue
        try:
            codes, rows = read_msp(msp, sample)
            if not rows or any(r[0] != c for r in rows):
                raise FormatError(f"{os.path.basename(msp)}: empty, or rows for another chromosome")
            if codes0 is None:
                codes0 = codes
            elif codes != codes0:
                raise FormatError(f"{os.path.basename(msp)}: ancestry codes differ from the other chromosomes")
            if any(r[6] not in codes or r[7] not in codes for r in rows):
                raise FormatError(f"{os.path.basename(msp)}: a segment uses an undeclared ancestry code")
        except (FormatError, ValueError) as err:
            note("error", "rfmix-format", str(err))
            continue
        if rows[-1][2] > GRCH38[c]:
            note("error", "assembly", f"chr{c} ends at {rows[-1][2]:,}, past the end of GRCh38; not used")
            continue
        for x, y in zip(rows, rows[1:]):
            if x[2] != y[1]:
                note("warning", "rfmix-contiguity", f"chr{c}: gap or overlap between {x[2]:,} and {y[1]:,}")

        lo, hi = rows[0][1], rows[-1][2]
        gaps = marker_gaps(os.path.join(folder, "work", f"chr{c}.sites.ref"), lo, hi)
        entry = {"chrom": c, "length": GRCH38[c], "covered": [lo, hi], "gaps": gaps,
                 "segments": [], "windows": None, "source": [os.path.basename(msp)]}

        fb = os.path.join(folder, f"chr{c}.fb.tsv")
        if os.path.exists(fb):
            try:
                names, pts = read_fb(fb, sample)
                if names != [codes[i] for i in sorted(codes)]:
                    raise FormatError(f"{os.path.basename(fb)}: ancestry order differs from the msp file")
                w = {"pos": [p[0] for p in pts], "postA": [], "postB": [], "topA": "", "topB": ""}
                j, bad = 0, 0
                for pos, a, b in pts:
                    while j < len(rows) - 1 and pos >= rows[j][2]:
                        j += 1
                    for h, v in ((0, a), (1, b)):
                        bad += abs(sum(v) - 1) > 0.01
                        w["post" + "AB"[h]].append(round(v[rows[j][6 + h]], 3))
                        w["top" + "AB"[h]] += str(max(range(len(v)), key=v.__getitem__))
                if bad:
                    note("warning", "posterior-sum", f"chr{c}: {bad} windows where posteriors do not sum to 1")
                entry["windows"] = w
                entry["source"].append(os.path.basename(fb))
            except (FormatError, ValueError, IndexError) as err:
                note("error", "rfmix-format", str(err))

        for h in (0, 1):
            for run in merged_runs(rows, h):
                seen = run["e"] - run["s"] - overlap(run["s"], run["e"], gaps)
                run["observed"] = seen
                if entry["windows"]:
                    w = entry["windows"]
                    ends = w["pos"][1:] + [hi]
                    num = den = 0
                    for p0, p1, q in zip(w["pos"], ends, w["post" + run["h"]]):
                        s, e = max(p0, run["s"]), min(p1, run["e"])
                        if e > s:
                            bp = e - s - overlap(s, e, gaps)
                            num, den = num + q * bp, den + bp
                    run["post"] = round(num / den, 3) if den else None
                else:
                    run["post"] = None
                entry["segments"].append(run)
        chroms.append(entry)

    if not chroms:
        return None, issues
    have = {c["chrom"] for c in chroms}
    missing = [str(i) for i in range(1, 23) if str(i) not in have]
    if missing:
        note("warning", "chromosome-coverage", "Local ancestry is incomplete; missing chromosomes " + ", ".join(missing))
    if any(c["gaps"] is None for c in chroms):
        note("warning", "marker-gaps", "Marker positions not found for some chromosomes, so marker-free stretches cannot be shown there")
    return {"kind": "rfmix-local-ancestry", "schema_version": 1, "assembly": "GRCh38",
            "codes": [codes0[i] for i in sorted(codes0)], "chromosomes": chroms,
            "missing_chromosomes": missing, "min_gap": MIN_GAP,
            "posteriors": all(c["windows"] for c in chroms), "parental_phase": False}, issues


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--sample", help="refuse files that hold anybody else's results")
    a = ap.parse_args()
    data, issues = parse_folder(a.folder, a.sample)
    for i in issues:
        print(f"{i['level'].upper():8}{i['check']}: {i['message']}", file=sys.stderr)
    if data is None:
        sys.exit(f"ERROR: no usable chr*.msp.tsv in {a.folder}")
    data["validation"] = issues
    with open(a.out, "w") as fh:
        json.dump(data, fh, separators=(",", ":"))
    print(f"{len(data['chromosomes'])} chromosomes, "
          f"{sum(len(c['segments']) for c in data['chromosomes'])} segments -> {a.out}")


if __name__ == "__main__":
    main()
