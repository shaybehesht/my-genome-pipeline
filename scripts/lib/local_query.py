#!/usr/bin/env python3
"""One person's genotypes at a phased reference's sites, as a VCF to phase.

Step 11 reads genotypes by the same rules as every other step, from the same
code (ancestry.match_genotypes):

  no record at the site          homozygous reference, as a whole-genome VCF means it
  record fails FILTER or FT      missing. Not the call, and not reference either
  no call, wrong REF, an allele
  the reference lacks, records
  that disagree                  missing

SHAPEIT5 fills missing genotypes in from the reference while phasing. That is
sound for some sites and invention for most of them, so a chromosome without
enough usable genotypes, or with an implausible number of variants, is an
error and nothing is written.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ancestry import match_genotypes, overlap_problem  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True, help="CHROM POS REF ALT of the reference, no header")
    ap.add_argument("--calls", required=True, help="CHROM POS REF ALT FILTER GT of the person")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--contig", required=True, help="the reference's ##contig line for this chromosome")
    ap.add_argument("--low", type=float, required=True, help="lowest plausible non-reference share")
    ap.add_argument("--high", type=float, required=True, help="highest plausible non-reference share")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    ref = pd.read_csv(a.sites, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"],
                      dtype={"chrom": str, "ref": str, "alt": str}, keep_default_na=False)
    bim = pd.DataFrame({"chrom": ref["chrom"], "pos": ref["pos"], "a1": ref["alt"], "a2": ref["ref"]})
    copies, status, _ = match_genotypes(bim, ref["ref"].str.upper().to_numpy(), a.calls)
    print("  " + ", ".join(f"{n:,} {s}" for s, n in pd.Series(status).value_counts().items()), file=sys.stderr)

    why = overlap_problem(ref["chrom"], status)
    if why:
        sys.exit(f"{why}. Calls that fail their FILTER do not count")
    share = float((copies[~np.isnan(copies)] > 0).mean())
    if not a.low <= share <= a.high:
        sys.exit(f"you carry a variant at {100 * share:.1f}% of the usable sites, and a person would at "
                 f"{100 * a.low:.0f}% to {100 * a.high:.0f}%")

    gt = {0.0: ("0/0", 0, 2), 1.0: ("0/1", 1, 2), 2.0: ("1/1", 2, 2)}
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(f"##fileformat=VCFv4.2\n{a.contig}\n"
                 '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
                 '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{a.sample}\n")
        for c, p, r, alt, n in zip(ref["chrom"], ref["pos"], ref["ref"], ref["alt"], copies):
            call, ac, an = gt.get(n, ("./.", 0, 0))
            fh.write(f"{c}\t{p}\t{c}:{p}:{r}:{alt}\t{r}\t{alt}\t.\t.\tAC={ac};AN={an}\tGT\t{call}\n")


if __name__ == "__main__":
    main()
