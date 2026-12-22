#!/usr/bin/env python3
"""Score an RFMix call set against the truth from simulate_admixed_haplotypes.py.

Reports, per ancestry, how often RFMix got it right and -- more usefully --
which ancestry it mistook it for. A single overall accuracy number hides the
thing you need to know, which is that some groups in a regional panel are
reliable and others are not.

Which haplotype RFMix calls "0" is arbitrary, so per-haplotype accuracy is
scored under both pairings and the better one is reported. Diploid accuracy
compares the unordered pair and sidesteps the question.

Run with -I so a file beside the data cannot shadow an import.
"""

from __future__ import annotations

import argparse
import collections
import sys


def load_calls(path):
    """(code -> name, {sample: [(start, end, hap0_code, hap1_code), ...]})"""
    codes = {}
    with open(path, encoding="utf-8") as fh:
        for tok in fh.readline().replace("#", "").split():
            if "=" in tok:
                name, val = tok.split("=")
                codes[int(val)] = name
        # Split the header on tabs, not whitespace: the sixth field is spelled
        # "n snps", with a space in it, so a whitespace split shifts every
        # sample column one place past where it sits in the data rows.
        cols = [c.strip() for c in fh.readline().lstrip("#").rstrip("\n").split("\t")]
        # Columns after the six fixed ones come in pairs: SAMPLE.0, SAMPLE.1
        pairs = {}
        for i, name in enumerate(cols):
            if i >= 6 and "." in name:
                base, hap = name.rsplit(".", 1)
                pairs.setdefault(base, {})[hap] = i
        segs = {s: [] for s in pairs}
        for line in fh:
            f = line.split()
            if len(f) < 8:
                continue
            start, end = int(f[1]), int(f[2])
            for s, idx in pairs.items():
                a_i, b_i = idx.get("0"), idx.get("1")
                if a_i is None or b_i is None or b_i >= len(f):
                    continue
                segs[s].append((start, end, int(f[a_i]), int(f[b_i])))
    return codes, segs


def load_truth(path):
    """(sample_name_or_None, [(pos, hap1, hap2), ...])"""
    rows, sample = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                if "sample:" in line:
                    sample = line.split("sample:", 1)[1].strip()
                continue
            f = line.split()
            if len(f) >= 4 and f[0] != "chrom":
                rows.append((int(f[1]), f[2], f[3]))
    return sample, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--msp", required=True, help="RFMix .msp.tsv")
    ap.add_argument("--truth", required=True, nargs="+",
                    help="one or more .truth.tsv files from the simulator")
    ap.add_argument("--min-recall", type=float, default=0.0,
                    help="exit non-zero if any ancestry falls below this (0-1)")
    ap.add_argument("--label", default="")
    a = ap.parse_args()

    codes, all_segs = load_calls(a.msp)
    if not all_segs:
        sys.exit("no samples found in the msp file")

    idx_total = n = 0
    dip_ok = hap_a = hap_b = 0
    conf = collections.Counter()
    per_true = collections.Counter()
    n_samples = 0

    for tpath in a.truth:
        sample, truth = load_truth(tpath)
        if sample is None:
            if len(all_segs) == 1:
                sample = next(iter(all_segs))
            else:
                sys.exit(f"{tpath} does not name its sample and the msp holds "
                         f"{len(all_segs)}; regenerate it with the current simulator")
        if sample not in all_segs:
            sys.exit(f"sample {sample} from {tpath} is not in {a.msp}")
        segs = sorted(all_segs[sample])
        if not segs or not truth:
            continue
        n_samples += 1
        idx_total += len(segs)

        # Walk segments with a cursor rather than scanning per site.
        idx = 0
        for pos, t1, t2 in truth:
            while idx < len(segs) and segs[idx][1] < pos:
                idx += 1
            if idx >= len(segs) or segs[idx][0] > pos:
                continue
            c1 = codes.get(segs[idx][2])
            c2 = codes.get(segs[idx][3])
            n += 1
            if sorted((c1, c2)) == sorted((t1, t2)):
                dip_ok += 1
            hap_a += (c1 == t1) + (c2 == t2)
            hap_b += (c1 == t2) + (c2 == t1)
            for tr, cl in ((t1, c1), (t2, c2)):
                per_true[tr] += 1
                conf[(tr, cl)] += 1

    if n == 0:
        sys.exit("no truth site fell inside a called segment")

    head = f" [{a.label}]" if a.label else ""
    print(f"Local ancestry accuracy{head}")
    print(f"  individuals         {n_samples}")
    print(f"  sites scored        {n}")
    print(f"  segments called     {idx_total}")
    print(f"  diploid exact match {100.0 * dip_ok / n:5.1f}%")
    print(f"  per-haplotype       {100.0 * max(hap_a, hap_b) / (2 * n):5.1f}%")

    print("\n  recall by true ancestry")
    worst, worst_name = 1.0, ""
    for t, tot in per_true.most_common():
        r = conf[(t, t)] / tot
        mark = ""
        if r < 0.5:
            mark = "   <-- unreliable, do not report these calls"
        elif r < 0.7:
            mark = "   <-- weak"
        print(f"    {t:11s} {100.0 * r:5.1f}%  ({tot} haplotype-sites){mark}")
        if r < worst:
            worst, worst_name = r, t

    print("\n  commonest confusions")
    shown = 0
    for (t, c), k in conf.most_common():
        if t != c and shown < 8:
            print(f"    {t:11s} -> {str(c):11s} {100.0 * k / per_true[t]:5.1f}%")
            shown += 1

    if a.min_recall > 0 and worst < a.min_recall:
        print(f"\nFAIL: {worst_name} recall {100.0 * worst:.1f}% is below the "
              f"{100.0 * a.min_recall:.0f}% floor")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
