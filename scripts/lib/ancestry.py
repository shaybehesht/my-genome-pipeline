#!/usr/bin/env python3
"""Genetic-similarity (ancestry) analysis of one genome against a reference panel.

Inputs
  --ref PREFIX   pruned reference from step 2 (PREFIX.bed/.bim/.fam)
  --labels FILE  labels.tsv from step 2 (IID, group, population)
  --calls FILE   the genome's calls at the reference sites, tab-separated
                 CHROM POS REF ALT FILTER GT (from bcftools query in step 3)
  --out DIR      output folder

Methods
  1. Genotype matching. For each reference SNP, count the genome's copies of
     the reference file's A1 allele. A site absent from the VCF is taken as
     homozygous reference, because a single-sample WGS VCF lists only
     non-reference sites. A site that is present but not PASS, not called,
     or whose REF base differs is treated as missing. Every record at a site
     is read together, so a multiallelic site split over several lines gives
     the same answer in any order. Too little overlap is an error.
  2. PCA. Genotypes are standardised with reference allele frequencies, and a
     relationship matrix is built over the reference samples plus the
     genome. Its top eigenvectors are the PCs. Because the genome is part of
     the decomposition (augmentation) instead of being projected afterwards,
     its coordinates do not shrink towards the origin, the bias that affects
     simple projection (Zhang, Dey & Lee 2020; Prive et al. 2020).
  3. Group assignment. A random forest trained on the reference PCs gives the
     probability that the genome sits with each reference group (the approach
     used by gnomAD and the PGS Catalog Calculator).
  4. Nearest reference populations and individuals in PC space.
  5. A zoomed PCA using only the most similar group(s).
  6. Ancestry proportions: maximum likelihood with fixed reference-group allele
     frequencies (the ADMIXTURE model with known frequencies, as in ADMIXTURE
     projection and fastNGSadmix), solved by accelerated EM, with 95%
     intervals from a block bootstrap over 5 Mb windows.

Results describe genetic similarity to reference groups, not identity.
"""
import argparse
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

# Recently admixed reference populations: kept for PCA and group assignment,
# left out of the source groups used for ancestry proportions. Matched
# case-insensitively against the population label.
DEFAULT_ADMIXED = ["ASW", "ACB", "MXL", "PUR", "CLM", "PEL", "Hazara", "Uygur", "Uyghur"]

GT_SPLIT = re.compile(r"[/|]")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def norm_chrom(c):
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


# ------------------------------------------------------------------ PLINK .bed reader
class Bed:
    """Memory-resident PLINK 1 .bed (SNP-major). genotypes() returns A1 counts, -1 = missing."""

    def __init__(self, prefix):
        self.bim = pd.read_csv(prefix + ".bim", sep=r"\s+", header=None,
                               names=["chrom", "id", "cm", "pos", "a1", "a2"],
                               dtype={"chrom": str, "id": str, "a1": str, "a2": str})
        self.fam = pd.read_csv(prefix + ".fam", sep=r"\s+", header=None,
                               names=["fid", "iid", "pat", "mat", "sex", "pheno"], dtype=str)
        self.n, self.m = len(self.fam), len(self.bim)
        self.bytes_per_snp = (self.n + 3) // 4
        raw = np.fromfile(prefix + ".bed", dtype=np.uint8)
        if raw[:3].tolist() != [0x6C, 0x1B, 0x01]:
            sys.exit("ERROR: ref.bed is not a SNP-major PLINK 1 .bed file")
        if raw.size - 3 != self.m * self.bytes_per_snp:
            sys.exit("ERROR: ref.bed size does not match ref.bim / ref.fam")
        self.data = raw[3:].reshape(self.m, self.bytes_per_snp)
        code_to_count = np.array([2, -1, 1, 0], dtype=np.int8)  # 00 hom A1, 01 missing, 10 het, 11 hom A2
        self.lut = np.array([[code_to_count[(b >> (2 * k)) & 3] for k in range(4)] for b in range(256)],
                            dtype=np.int8)

    def genotypes(self, snp_idx):
        g = self.lut[self.data[snp_idx]]
        return g.reshape(len(snp_idx), self.bytes_per_snp * 4)[:, :self.n]


def reference_bases(bim):
    """REF base per SNP, from IDs written as chrom:pos:REF:ALT in step 2 (fallback: A2)."""
    parts = bim["id"].str.split(":")
    ok = parts.str.len() >= 4
    ref = np.where(ok, parts.str[-2], bim["a2"])
    return pd.Series(ref, index=bim.index).str.upper().to_numpy()


# ------------------------------------------------------------------ genotype matching
ABSENT = "absent: filled as hom-ref"

# An absent site is read as homozygous reference, so a VCF that has nothing to
# do with the panel does not look empty: it looks like a complete genome with
# no variants, and every estimator downstream will happily return percentages
# for it. These are the lines below which the answer is refused instead.
#
# Every one of the 3,330 people in the HGDP + 1000 Genomes panel is
# non-reference at 45-51% of its sites (docs/VALIDATION.md). A GRCh37 file read as GRCh38, an exome, a
# single chromosome or an empty file all land in the low single digits.
MIN_CALLED_FRACTION = 0.10
MAX_REF_MISMATCH = 0.10      # of the sites where a record was found
MIN_CHROM_SITES = 100        # panel sites a chromosome needs before it is judged
MIN_CHROM_CALLED = 0.02
AUTOSOMES = {str(c) for c in range(1, 23)}


def match_genotypes(bim, ref_base, calls_path):
    """A1 counts at every panel SNP, their status, and the records matched.

    All records at a position are collected before any is interpreted, so the
    result cannot depend on the order they appear in the file.
    """
    a1 = bim["a1"].str.upper().to_numpy()
    a2 = bim["a2"].str.upper().to_numpy()
    usable = (a1 == ref_base) | (a2 == ref_base)
    counts = np.where(a1 == ref_base, 2.0, 0.0)          # homozygous reference
    status = np.array([ABSENT] * len(bim), dtype=object)

    keys = {}
    for i, (c, p) in enumerate(zip(bim["chrom"].map(norm_chrom), bim["pos"].astype(str))):
        keys.setdefault(f"{c}:{p}", []).append(i)

    calls = pd.read_csv(calls_path, sep="\t", header=None, dtype=str, keep_default_na=False,
                        names=["chrom", "pos", "ref", "alt", "filter", "gt"])
    at_site = {}
    n_records = 0
    for c, p, r, alt, filt, gt in calls.itertuples(index=False):
        key = f"{norm_chrom(c)}:{p}"
        if key in keys:
            n_records += 1
            at_site.setdefault(key, []).append((r.upper(), alt.upper(), filt, gt))
    for key, records in at_site.items():
        for i in keys[key]:
            counts[i], status[i] = genotype_from_records(records, a1[i], a2[i], ref_base[i])
    counts[~usable] = np.nan
    status[~usable] = "unusable reference alleles"
    return counts, status, n_records


def genotype_from_records(records, a1, a2, ref_base):
    """Copies of a1 at one site, from every VCF record that starts there.

    One site can be spread over several records. A caller, or
    `bcftools norm -m -`, may write a person who is G/T at an A site as two
    lines, A>G 0/1 and A>T 0/1. Neither line alone is the genotype. So count
    how many of the two chromosomes carry each non-reference base across all
    the lines; whatever is left over carries the reference base.

    Anything that does not add up to one diploid genotype made of the panel's
    two alleles is missing. It is never guessed.
    """
    # A deletion or insertion anchored here leaves this base alone, so SNV
    # records decide when there are any.
    simple = [r for r in records if len(r[0]) == 1]
    deciding = simple or records
    if any(filt not in ("PASS", ".") for _, _, filt, _ in deciding):
        return np.nan, "missing: not PASS"
    if any(ref[0] != ref_base for ref, _, _, _ in deciding):
        return np.nan, "missing: REF does not match reference"

    copies = {}                      # (REF, ALT) -> chromosomes carrying it
    claims = []                      # what each record says about the others
    for ref, alt, _, gt in deciding:
        idx = GT_SPLIT.split(gt)
        dots = idx.count(".")
        if len(idx) != 2 or "" in idx or (dots and len(deciding) == 1):
            return np.nan, "missing: no call or not diploid"
        alleles = [ref] + alt.split(",")
        here = {}
        for k in idx:
            if k == ".":
                continue
            k = int(k)
            if k >= len(alleles) or alleles[k] in ("*", ".") or alleles[k].startswith("<"):
                return np.nan, "missing: symbolic allele"
            if k:
                here[(ref, alleles[k])] = here.get((ref, alleles[k]), 0) + 1
        if dots:                     # "." says: another record has this allele
            claims.append(dots + sum(here.values()))
        for allele, n in here.items():
            if copies.setdefault(allele, n) != n:
                return np.nan, "missing: records disagree"

    carried = sum(copies.values())
    if carried > 2 or any(c != carried for c in claims):
        return np.nan, "missing: records disagree"
    bases = [ref_base] * (2 - carried)
    for (_, alt), n in copies.items():
        bases += [alt[0]] * n
    if any(b not in (a1, a2) for b in bases):
        return np.nan, "missing: allele not in the panel"
    return float(sum(b == a1 for b in bases)), "called"


def overlap_problem(chroms, status, min_called=MIN_CALLED_FRACTION):
    """Why these genotypes cannot support an estimate, or None if they can."""
    status = np.asarray(status, dtype=object)
    n = len(status)
    called = status == "called"
    share = called.sum() / max(n, 1)
    if share < min_called:
        return (f"only {called.sum():,} of {n:,} reference sites ({100 * share:.1f}%) have a usable "
                f"genotype in your VCF; at least {100 * min_called:.0f}% are needed")
    wrong = int((status == "missing: REF does not match reference").sum())
    found = int((status != ABSENT).sum())
    if wrong > MAX_REF_MISMATCH * found:
        return (f"the REF base disagrees with the reference panel at {wrong:,} of {found:,} sites, "
                "which means a different genome build")
    chroms = np.asarray([norm_chrom(c) for c in chroms], dtype=object)
    # Autosomes only: X and Y depend on the person, and are often named apart.
    empty = [c for c in dict.fromkeys(chroms)
             if c in AUTOSOMES and (chroms == c).sum() >= MIN_CHROM_SITES
             and called[chroms == c].mean() < min(MIN_CHROM_CALLED, min_called)]
    if empty:
        return ("your VCF has almost no calls on chromosome " + ", ".join(empty) +
                ", which would be read as homozygous reference from end to end")
    return None


def require_overlap(chroms, status, min_called=MIN_CALLED_FRACTION):
    """Stop, before anything is estimated, when the overlap is insufficient."""
    why = overlap_problem(chroms, status, min_called)
    if why:
        sys.exit(f"ERROR: not enough of your genome matches the reference panel: {why}.\n"
                 "No ancestry was estimated. Check that the VCF is a whole genome (not an exome, an "
                 "array or a single chromosome), that it is on GRCh38, and that -s names the right sample.")


# A usable genotype is not evidence by itself: a file of nothing but 0/0 calls
# has a genotype everywhere and describes nobody. So the share of sites where
# you carry a non-reference allele also has to look like a person. What that
# means depends on the panel's variants, so it is read off the panel's own
# people, with a quarter to spare on each side for populations it lacks.
VARIANT_SLACK = 0.25
CHROM_SLACK = 0.50           # one chromosome varies more than a whole genome
MIN_PANEL_CALL_RATE = 0.90   # leaves out ancient genomes, which are half missing


def panel_variant_shares(bed, ref_base, snp_idx, groups, chunk=8000):
    """Each panel person's share of non-reference sites: overall, and one row
    per group in `groups` (a chromosome code per SNP in snp_idx)."""
    k = int(groups.max()) + 1
    carried, seen = np.zeros((k, bed.n)), np.zeros((k, bed.n))
    a1_ref = bed.bim["a1"].str.upper().to_numpy()[snp_idx] == ref_base
    for start in range(0, len(snp_idx), chunk):
        part = slice(start, start + chunk)
        g = bed.genotypes(snp_idx[part])
        has = np.where(a1_ref[part][:, None], g < 2, g > 0) & (g >= 0)
        for c in np.unique(groups[part]):
            rows = groups[part] == c
            carried[c] += has[rows].sum(axis=0)
            seen[c] += (g[rows] >= 0).sum(axis=0)
    rate = seen.sum(axis=0) / max(len(snp_idx), 1)
    people = rate >= MIN_PANEL_CALL_RATE if (rate >= MIN_PANEL_CALL_RATE).sum() >= 10 else rate > 0
    total = carried.sum(axis=0)[people] / seen.sum(axis=0)[people]
    return total, (carried / np.maximum(seen, 1))[:, people]


def variant_problem(chroms, carries, panel_total, panel_by_chrom):
    """Why the amount of variation cannot be a person's, or None if it can.

    carries: 1 where you have a non-reference allele, 0 where you do not, NaN
    where missing. panel_by_chrom: rows in the order chromosomes first appear.
    """
    share = float(np.nanmean(carries)) if np.isfinite(carries).any() else 0.0
    low, high = float(panel_total.min()), float(panel_total.max())
    said = (f"you carry a non-reference allele at {100 * share:.1f}% of the sites, and the people in this "
            f"panel at {100 * low:.0f}% to {100 * high:.0f}%")
    if share < low * (1 - VARIANT_SLACK):
        return said + ". Far too few: the file may list only reference calls, or only part of the genome"
    if share > high * (1 + VARIANT_SLACK):
        return said + ". Far too many: the sample may be contaminated, or several people merged into one"
    flat = []
    for row, c in enumerate(dict.fromkeys(chroms)):
        here = carries[chroms == c]
        here = here[np.isfinite(here)]
        if c in AUTOSOMES and len(here) >= MIN_CHROM_SITES \
                and here.mean() < panel_by_chrom[row].min() * (1 - CHROM_SLACK):
            flat.append(c)
    if flat:
        return "chromosome " + ", ".join(flat) + " has almost no variants, which no person in this panel shows"
    return None


def require_plausible(bed, ref_base, user, snp_idx=None):
    """Stop unless the genotypes vary the way a real person's do."""
    snp_idx = np.arange(bed.m) if snp_idx is None else np.asarray(snp_idx)
    chroms = np.array([norm_chrom(c) for c in bed.bim["chrom"].to_numpy()[snp_idx]], dtype=object)
    a1_ref = bed.bim["a1"].str.upper().to_numpy()[snp_idx] == ref_base
    user = np.asarray(user, dtype=float)
    carries = np.where(np.isfinite(user) & (user >= 0), np.where(a1_ref, user < 2, user > 0), np.nan)
    codes = pd.factorize(pd.Series(chroms))[0]
    why = variant_problem(chroms, carries, *panel_variant_shares(bed, ref_base, snp_idx, codes))
    if why:
        sys.exit(f"ERROR: these genotypes do not look like a person's: {why}.\n"
                 "No ancestry was estimated. Check the VCF and the sample named with -s.")


def discard(folder, *names):
    """Remove an earlier run's answers, so a run that stops cannot leave them."""
    for name in names:
        Path(folder, name).unlink(missing_ok=True)


# ------------------------------------------------------------------ PCA
def pca_with_genome(bed, sample_idx, user, snp_idx, n_pcs, maf_min, chunk=4000):
    """Top PCs of reference samples (sample_idx) plus the genome (last row)."""
    ns = len(sample_idx)
    G = np.zeros((ns + 1, ns + 1))
    used = 0
    for start in range(0, len(snp_idx), chunk):
        sidx = snp_idx[start:start + chunk]
        g = bed.genotypes(sidx)[:, sample_idx]
        miss = g < 0
        gf = g.astype(np.float32)
        gf[miss] = 0
        nobs = (~miss).sum(axis=1)
        p = gf.sum(axis=1) / np.maximum(2 * nobs, 1)
        keep = (nobs > 0) & (p >= maf_min) & (p <= 1 - maf_min)
        if not keep.any():
            continue
        gf, miss, p, u = gf[keep], miss[keep], p[keep], user[sidx][keep]
        sd = np.sqrt(2 * p * (1 - p))
        Z = (gf - 2 * p[:, None]) / sd[:, None]
        Z[miss] = 0
        zu = (u - 2 * p) / sd
        zu[np.isnan(zu)] = 0
        M = np.vstack([Z.T, zu[None, :]]).astype(np.float32)
        G += (M @ M.T).astype(np.float64)
        used += int(keep.sum())
    if used == 0:
        sys.exit("ERROR: no SNPs passed the frequency filter for PCA")
    G /= used
    vals, vecs = np.linalg.eigh(G)
    order = np.argsort(vals)[::-1][:n_pcs]
    vals, vecs = vals[order], vecs[:, order]
    scores = vecs * np.sqrt(np.clip(vals, 0, None))
    # Deterministic signs: each PC's long tail (skew) points in the positive direction
    for k in range(scores.shape[1]):
        if np.sum(scores[:-1, k] ** 3) < 0:
            scores[:, k] *= -1
    return scores, vals / np.trace(G), used


# ------------------------------------------------------------------ ancestry proportions
def group_frequencies(bed, groups_idx, snp_idx, chunk=8000):
    F = np.zeros((len(groups_idx), len(snp_idx)))
    for start in range(0, len(snp_idx), chunk):
        sidx = snp_idx[start:start + chunk]
        g = bed.genotypes(sidx)
        for k, idx in enumerate(groups_idx):
            sub = g[:, idx]
            obs = sub >= 0
            cnt = np.where(obs, sub, 0).sum(axis=1)
            F[k, start:start + len(sidx)] = (cnt + 0.5) / (2 * obs.sum(axis=1) + 1)
    return F


def _em_step(q, g, F, w, W):
    a = np.clip(q @ F, 1e-9, 1 - 1e-9)
    return q * (F @ (w * g / a) + (1 - F) @ (w * (2 - g) / (1 - a))) / (2 * W)


def _loglik(q, g, F, w):
    a = np.clip(q @ F, 1e-9, 1 - 1e-9)
    return float(np.sum(w * (g * np.log(a) + (2 - g) * np.log(1 - a))))


def _to_simplex(q):
    q = np.clip(q, 1e-10, None)
    return q / q.sum()


def admixture_em(g, F, w=None, q0=None, tol=1e-7, max_iter=2000):
    """Single-genome ADMIXTURE with fixed allele frequencies F (K x J).

    EM accelerated with SQUAREM (Varadhan & Roland 2008). The extrapolation
    step is shortened until it stays inside the simplex (alpha -> -1 gives the
    plain two-step EM point), and is rejected if it lowers the likelihood.
    """
    K = F.shape[0]
    w = np.ones(F.shape[1]) if w is None else w
    W = w.sum()
    q = np.full(K, 1.0 / K) if q0 is None else _to_simplex(q0)
    for it in range(max_iter):
        q1 = _em_step(q, g, F, w, W)
        q2 = _em_step(q1, g, F, w, W)
        r, v = q1 - q, q2 - 2 * q1 + q
        nv = np.linalg.norm(v)
        q_new = q2
        if nv > 0:
            alpha = min(-np.linalg.norm(r) / nv, -1.0)
            while alpha < -1.0 + 1e-6:
                q_ext = q - 2 * alpha * r + alpha ** 2 * v
                if np.all(q_ext > 0):
                    cand = _em_step(q_ext / q_ext.sum(), g, F, w, W)
                    if _loglik(cand, g, F, w) >= _loglik(q2, g, F, w):
                        q_new = cand
                    break
                alpha = (alpha - 1.0) / 2.0
        if np.max(np.abs(q_new - q)) < tol:
            q = q_new
            break
        q = q_new
    return q, it + 1, _loglik(q, g, F, w)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", default="genome")
    ap.add_argument("--panel-info")
    ap.add_argument("--n-pcs", type=int, default=20, help="PCs to compute (default 20)")
    ap.add_argument("--n-assign", type=int, default=10, help="PCs used for assignment and distances (default 10)")
    ap.add_argument("--assign-threshold", type=float, default=0.75)
    ap.add_argument("--n-neighbours", type=int, default=25)
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--block-mb", type=float, default=5.0)
    ap.add_argument("--exclude-pops", default=",".join(DEFAULT_ADMIXED),
                    help="comma-separated populations left out of proportion source groups")
    ap.add_argument("--min-group-size", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    discard(out, "ancestry_proportions.tsv", "results.json", "summary.txt", "report.html",
            "nearest_populations.tsv", "group_probabilities.tsv", "pca_global.tsv")
    rng = np.random.default_rng(a.seed)

    log("Loading the reference panel...")
    bed = Bed(a.ref)
    labels = pd.read_csv(a.labels, sep="\t", dtype=str)
    fam = bed.fam[["iid"]].merge(labels, left_on="iid", right_on="IID", how="left")
    have_label = fam["group"].notna().to_numpy()
    ref_idx = np.flatnonzero(have_label)
    ref = fam.loc[have_label, ["iid", "group", "population"]].reset_index(drop=True)
    log(f"  {len(ref_idx)} labelled reference samples, {bed.m} SNPs")

    # 1. genotype matching ------------------------------------------------------
    log("Matching your genotypes to the reference SNPs...")
    ref_base = reference_bases(bed.bim)
    user, status, n_records = match_genotypes(bed.bim, ref_base, a.calls)
    match = pd.Series(status).value_counts().rename_axis("status").reset_index(name="sites")
    match.to_csv(out / "site_matching.tsv", sep="\t", index=False)
    n_called = int((status == "called").sum())
    n_filled = int((status == ABSENT).sum())
    n_missing = int(np.isnan(user).sum())
    a1_is_ref = bed.bim["a1"].str.upper().to_numpy() == ref_base
    nonref = np.where(a1_is_ref, 2 - user, user)
    nonref_frac = float(np.mean(nonref[~np.isnan(nonref)] > 0))
    log(f"  {n_called} sites called, {n_filled} filled as hom-ref, {n_missing} missing")
    require_overlap(bed.bim["chrom"], status)
    require_plausible(bed, ref_base, user)
    snp_all = np.arange(bed.m)

    # 2. global PCA ---------------------------------------------------------------
    log("Global PCA (reference + your genome)...")
    scores, varexp, n_pca_snps = pca_with_genome(bed, ref_idx, user, snp_all, a.n_pcs, maf_min=0.01)
    pc_cols = [f"PC{i + 1}" for i in range(scores.shape[1])]
    pca = pd.DataFrame(scores, columns=pc_cols)
    pca.insert(0, "IID", list(ref["iid"]) + [a.name])
    pca.insert(1, "group", list(ref["group"]) + ["YOU"])
    pca.insert(2, "population", list(ref["population"]) + ["YOU"])
    pca.to_csv(out / "pca_global.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame({"PC": pc_cols, "variance_explained": varexp}).to_csv(
        out / "pca_global_variance.tsv", sep="\t", index=False, float_format="%.6g")

    k = min(a.n_assign, scores.shape[1])
    Xref, xu = scores[:-1, :k], scores[-1, :k]

    # 3. random-forest group probabilities ----------------------------------------
    log("Group assignment (random forest on PCs)...")
    from sklearn.ensemble import RandomForestClassifier
    rf = RandomForestClassifier(n_estimators=500, oob_score=True, random_state=a.seed, n_jobs=-1)
    rf.fit(Xref, ref["group"])
    proba = rf.predict_proba(xu.reshape(1, -1))[0]
    probs = pd.DataFrame({"group": rf.classes_, "probability": proba}).sort_values(
        "probability", ascending=False).reset_index(drop=True)
    probs.to_csv(out / "group_probabilities.tsv", sep="\t", index=False, float_format="%.4f")
    top_group, top_p = probs.loc[0, "group"], float(probs.loc[0, "probability"])
    assigned = top_group if top_p >= a.assign_threshold else None

    # 4. nearest populations and individuals --------------------------------------
    d_ind = np.sqrt(((Xref - xu) ** 2).sum(axis=1))
    nn = np.argsort(d_ind)[:a.n_neighbours]
    nearest_ind = ref.iloc[nn].assign(distance=d_ind[nn]).rename(columns={"iid": "IID"})
    nearest_ind.to_csv(out / "nearest_individuals.tsv", sep="\t", index=False, float_format="%.5g")
    cent = pd.DataFrame(Xref).groupby([ref["group"], ref["population"]]).mean()
    d_pop = np.sqrt(((cent.to_numpy() - xu) ** 2).sum(axis=1))
    nearest_pop = cent.index.to_frame(index=False).assign(distance=d_pop).sort_values("distance")
    nearest_pop.to_csv(out / "nearest_populations.tsv", sep="\t", index=False, float_format="%.5g")

    # 5. ancestry proportions ------------------------------------------------------
    log("Ancestry proportions...")
    excluded = {p.strip().lower() for p in a.exclude_pops.split(",") if p.strip()}
    is_source = ~ref["population"].str.lower().isin(excluded)
    sources, src_idx, src_info = [], [], []
    for grp in sorted(ref["group"].unique()):
        sel = is_source & (ref["group"] == grp)
        n_src = int(sel.sum())
        dropped = sorted(set(ref.loc[(ref["group"] == grp) & ~is_source, "population"]))
        if n_src >= a.min_group_size:
            sources.append(grp)
            src_idx.append(ref_idx[sel.to_numpy()])
        src_info.append({"group": grp, "source_samples": n_src, "left_out_admixed": ";".join(dropped),
                         "used": n_src >= a.min_group_size})
    pd.DataFrame(src_info).to_csv(out / "proportion_sources.tsv", sep="\t", index=False)
    obs = ~np.isnan(user)
    F = group_frequencies(bed, src_idx, np.flatnonzero(obs))
    gu = user[obs]
    q, iters, ll = admixture_em(gu, F)
    chrom = bed.bim["chrom"].map(norm_chrom).to_numpy()[obs]
    pos = bed.bim["pos"].to_numpy()[obs]
    block = pd.factorize(pd.Series(chrom) + ":" + pd.Series(pos // int(a.block_mb * 1e6)).astype(str))[0]
    n_blocks = block.max() + 1
    boot = np.zeros((a.bootstrap, len(sources)))
    q_start = 0.9 * q + 0.1 / len(q)          # warm start that can still leave zero
    for b in range(a.bootstrap):
        wblock = np.bincount(rng.integers(0, n_blocks, n_blocks), minlength=n_blocks)
        boot[b], _, _ = admixture_em(gu, F, w=wblock[block].astype(float), q0=q_start)
    props = pd.DataFrame({
        "group": sources, "proportion": q,
        "ci_low": np.percentile(boot, 2.5, axis=0) if a.bootstrap else np.nan,
        "ci_high": np.percentile(boot, 97.5, axis=0) if a.bootstrap else np.nan,
        "se": boot.std(axis=0, ddof=1) if a.bootstrap > 1 else np.nan,
    }).sort_values("proportion", ascending=False)
    props.to_csv(out / "ancestry_proportions.tsv", sep="\t", index=False, float_format="%.4f")

    # 6. zoomed PCA -----------------------------------------------------------------
    # Groups contributing >= 15% ancestry (at most 3). The proportions are used
    # rather than the random forest, which is less reliable for mixed ancestry.
    zoom_groups = [g for g, v in zip(props["group"], props["proportion"]) if v >= 0.15][:3] \
        or [props["group"].iloc[0]]
    log(f"Zoomed PCA within: {', '.join(zoom_groups)}...")
    in_zoom = ref["group"].isin(zoom_groups).to_numpy()
    zref = ref[in_zoom].reset_index(drop=True)
    zscores, zvar, n_zoom_snps = pca_with_genome(bed, ref_idx[in_zoom], user, snp_all,
                                                 min(10, a.n_pcs), maf_min=0.01)
    zcols = [f"PC{i + 1}" for i in range(zscores.shape[1])]
    zpca = pd.DataFrame(zscores, columns=zcols)
    zpca.insert(0, "IID", list(zref["iid"]) + [a.name])
    zpca.insert(1, "group", list(zref["group"]) + ["YOU"])
    zpca.insert(2, "population", list(zref["population"]) + ["YOU"])
    zpca.to_csv(out / "pca_zoom.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame({"PC": zcols, "variance_explained": zvar}).to_csv(
        out / "pca_zoom_variance.tsv", sep="\t", index=False, float_format="%.6g")
    kz = min(a.n_assign, zscores.shape[1])
    zc = pd.DataFrame(zscores[:-1, :kz]).groupby([zref["group"], zref["population"]]).mean()
    zd = np.sqrt(((zc.to_numpy() - zscores[-1, :kz]) ** 2).sum(axis=1))
    zoom_pop = zc.index.to_frame(index=False).assign(distance=zd).sort_values("distance")
    zoom_pop.to_csv(out / "zoom_nearest_populations.tsv", sep="\t", index=False, float_format="%.5g")

    # results.json + summary.txt ---------------------------------------------------
    panel = {}
    if a.panel_info and Path(a.panel_info).exists():
        panel = dict(pd.read_csv(a.panel_info, sep="\t", header=None, dtype=str).values)
    res = {
        "name": a.name, "panel": panel,
        "reference_samples": int(len(ref_idx)), "reference_snps": int(bed.m),
        "records_matched": int(n_records), "sites_called": n_called, "sites_filled_hom_ref": n_filled,
        "sites_missing": n_missing, "nonref_fraction": nonref_frac,
        "pca_snps": n_pca_snps, "zoom_pca_snps": n_zoom_snps, "n_assign_pcs": k,
        "oob_accuracy": float(rf.oob_score_), "assign_threshold": a.assign_threshold,
        "top_group": top_group, "top_probability": top_p, "assigned_group": assigned,
        "zoom_groups": zoom_groups, "proportion_snps": int(obs.sum()), "proportion_blocks": int(n_blocks),
        "em_iterations": int(iters), "loglik": ll, "bootstrap": a.bootstrap,
        "neighbour_populations": Counter(nearest_ind["population"]).most_common(),
    }
    (out / "results.json").write_text(json.dumps(res, indent=2))
    write_summary(out / "summary.txt", res, probs, nearest_pop, zoom_pop, props)
    print((out / "summary.txt").read_text())


def write_summary(path, r, probs, nearest_pop, zoom_pop, props):
    L = []
    w = L.append
    w("=" * 70)
    w(f" Ancestry (genetic similarity): {r['name']}")
    w("=" * 70)
    p = r["panel"]
    if p:
        w(f"Reference panel:  {p.get('panel', '?')}, {r['reference_samples']} samples, "
          f"{r['reference_snps']:,} SNPs (prepared {p.get('prepared', '?')})")
    tot = r["reference_snps"]
    w(f"Your genome at the reference SNPs: {r['sites_called']:,} called "
      f"({100 * r['sites_called'] / tot:.1f}%), {r['sites_filled_hom_ref']:,} absent and taken as "
      f"homozygous reference ({100 * r['sites_filled_hom_ref'] / tot:.1f}%), "
      f"{r['sites_missing']:,} missing ({100 * r['sites_missing'] / tot:.1f}%).")
    w(f"You carry at least one non-reference allele at {100 * r['nonref_fraction']:.1f}% of them.")
    w("")
    w(f"--- Most similar reference group (random forest, PC1-{r['n_assign_pcs']}) ---")
    for g, pr in zip(probs["group"], probs["probability"]):
        if pr >= 0.005:
            w(f"  {g:<12} {pr:6.3f}")
    if r["assigned_group"]:
        w(f"Assignment: {r['assigned_group']} (probability >= {r['assign_threshold']})")
    else:
        w(f"Assignment: none. No group reaches {r['assign_threshold']}; this usually means mixed "
          f"ancestry or a population the panel represents poorly.")
    w(f"(Out-of-bag accuracy of the classifier on the reference: {r['oob_accuracy']:.3f})")
    w("")
    w("--- Nearest reference populations (distance in PC space) ---")
    for i, row in enumerate(nearest_pop.head(10).itertuples(index=False), 1):
        w(f"  {i:2d}. {row.population} ({row.group})  {row.distance:.4f}")
    w("")
    nb = r["neighbour_populations"]
    w(f"--- Your {sum(n for _, n in nb)} nearest reference individuals ---")
    w("  " + ", ".join(f"{pop} {n}" for pop, n in nb))
    w("")
    w(f"--- Zoomed PCA within {', '.join(r['zoom_groups'])}: nearest populations ---")
    for i, row in enumerate(zoom_pop.head(10).itertuples(index=False), 1):
        w(f"  {i:2d}. {row.population} ({row.group})  {row.distance:.4f}")
    w("")
    w("--- Ancestry proportions (fixed reference groups, 95% block-bootstrap interval) ---")
    for row in props.itertuples(index=False):
        ci = f"  ({100 * row.ci_low:.1f}-{100 * row.ci_high:.1f}%)" if not np.isnan(row.ci_low) else ""
        val = f"{100 * row.proportion:5.1f}%" if row.proportion >= 0.001 else "  <0.1%"
        w(f"  {row.group:<12} {val}{ci}")
    w(f"  ({r['proportion_snps']:,} SNPs in {r['proportion_blocks']} blocks; source groups and the "
      f"admixed populations left out are in proportion_sources.tsv)")
    w("")
    w("--- How to read this ---")
    w("* These are measures of genetic similarity to the reference groups, not identity,")
    w("  ethnicity or nationality.")
    w("* Proportions depend on which groups are in the panel. A population missing from")
    w("  the panel shows up as a mix of its nearest groups. Closely related groups (for")
    w("  example Europe, the Middle East and Central/South Asia) share much of their")
    w("  ancestry, so their split is less certain. A component whose 95% interval")
    w("  reaches 0% may be noise.")
    w("* The group probabilities come from a classifier trained on the reference PCs.")
    w("  For mixed ancestry they are less informative than the proportions.")
    w("* The zoomed PCA and nearest populations show finer structure but are limited to")
    w("  the populations sampled in the panel.")
    Path(path).write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
