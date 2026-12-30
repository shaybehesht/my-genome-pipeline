#!/usr/bin/env python3
"""Deep (ancient) ancestry for one genome.

Models the genome as a mixture of ancient reference populations: Zagros and
Anatolian Neolithic farmers, Bronze Age steppe herders and so on. Reports
proportions with bootstrap intervals, and places the genome and the ancient
populations on a PCA built from present-day people.

What this is, and is not
------------------------
This is supervised admixture with fixed source allele frequencies, the same
estimator step 3 uses, with ancient populations as the sources. It is not
qpAdm: there is no formal test of whether the model fits, and no use of
outgroup f4-statistics. The proportions answer "which mixture of these sources
best explains this genome", not "is this the right model". Changing the source
list changes the answer, which is why the source file is yours to edit.

Ancient genotypes are pseudo-haploid (one sampled read per site), so a source
frequency is estimated from one allele per individual, and sites without
enough calls in every source are dropped.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ancestry import (Bed, admixture_em, discard, log, match_genotypes,  # noqa: E402
                      reference_bases, require_overlap, require_plausible)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_labels(path, what):
    if not os.path.exists(path):
        die(f"no labels.tsv in {os.path.dirname(path)} ({what})")
    lab = pd.read_csv(path, sep="\t", dtype=str)
    need = {"IID", "group", "population"}
    if not need <= set(lab.columns):
        die(f"{path} needs columns {sorted(need)}")
    return lab


def source_frequencies(bed, groups_idx, snp_idx, min_alleles, chunk=8000):
    """Allele frequencies per source, plus the number of observed alleles.

    Returns (F, n_obs) with shape (n_sources, n_snps).
    """
    K = len(groups_idx)
    F = np.zeros((K, len(snp_idx)))
    obs = np.zeros((K, len(snp_idx)))
    for start in range(0, len(snp_idx), chunk):
        sidx = snp_idx[start:start + chunk]
        g = bed.genotypes(sidx)
        sl = slice(start, start + len(sidx))
        for k, idx in enumerate(groups_idx):
            sub = g[:, idx]
            seen = sub >= 0
            n_alleles = 2 * seen.sum(axis=1)
            cnt = np.where(seen, sub, 0).sum(axis=1)
            F[k, sl] = (cnt + 0.5) / (n_alleles + 1)
            obs[k, sl] = n_alleles
    keep = (obs >= min_alleles).all(axis=0)
    return F, obs, keep


def pca_backbone(bed, snp_idx, n_pcs, maf_min=0.01, chunk=4000):
    """PCA of the present-day panel, returning scores and SNP loadings.

    Loadings let anything else be projected onto the same axes: an ancient
    population's mean genotype, or one genome.
    """
    n = bed.n
    grm = np.zeros((n, n))
    used = []
    means = {}
    sds = {}
    for start in range(0, len(snp_idx), chunk):
        sidx = snp_idx[start:start + chunk]
        g = bed.genotypes(sidx).astype(np.float64)
        seen = g >= 0
        cnt = np.where(seen, g, 0).sum(axis=1)
        n_obs = seen.sum(axis=1)
        p = np.where(n_obs > 0, cnt / np.maximum(2 * n_obs, 1), 0.0)
        sd = np.sqrt(2 * p * (1 - p))
        ok = (p > maf_min) & (p < 1 - maf_min) & (sd > 0)
        if not ok.any():
            continue
        z = np.where(seen, g - 2 * p[:, None], 0.0) / np.where(sd > 0, sd, 1.0)[:, None]
        z = z[ok]
        grm += z.T @ z
        for j, keep_it in enumerate(ok):
            if keep_it:
                means[start + j] = p[j]
                sds[start + j] = sd[j]
        used.extend([start + j for j, keep_it in enumerate(ok) if keep_it])
    m = len(used)
    if m == 0:
        die("no variants passed the PCA frequency filter")
    grm /= m
    vals, vecs = np.linalg.eigh(grm)
    order = np.argsort(vals)[::-1][:n_pcs]
    vals, vecs = vals[order], vecs[:, order]

    # Loadings V = Z^T U, accumulated in the same chunks.
    V = np.zeros((len(snp_idx), len(order)))
    for start in range(0, len(snp_idx), chunk):
        sidx = snp_idx[start:start + chunk]
        g = bed.genotypes(sidx).astype(np.float64)
        rows = [j for j in range(len(sidx)) if (start + j) in means]
        if not rows:
            continue
        p = np.array([means[start + j] for j in rows])
        sd = np.array([sds[start + j] for j in rows])
        sub = g[rows]
        seen = sub >= 0
        z = np.where(seen, sub - 2 * p[:, None], 0.0) / sd[:, None]
        V[[start + j for j in rows]] = z @ vecs
    scores = vecs * (m * vals)
    # Put the axes in readable units: one unit = one standard deviation across
    # the present-day reference samples. Loadings are scaled to match, so
    # anything projected later lands on the same scale.
    sd = scores.std(axis=0)
    sd[sd == 0] = 1.0
    scores = scores / sd
    V = V / sd
    # Fix the sign so the axes are reproducible run to run.
    for j in range(scores.shape[1]):
        if np.sum(scores[:, j] ** 3) < 0:
            scores[:, j] *= -1
            V[:, j] *= -1
    return scores, V, vals / vals.sum() if vals.sum() else vals, means, sds, np.array(used)


def project(vector_counts, means, sds, V, n_snps):
    """Project A1 counts (-1 = missing) onto the PCA axes."""
    z = np.zeros(n_snps)
    for j, p in means.items():
        g = vector_counts[j]
        if g >= 0:
            z[j] = (g - 2 * p) / sds[j]
    return z @ V


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="present-day panel (step 4 output)")
    ap.add_argument("--sources", required=True, help="ancient source panel")
    ap.add_argument("--calls", required=True, help="genotype calls at panel sites")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", default="")
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--block-mb", type=float, default=5.0)
    ap.add_argument("--use-sources", default="",
                    help="comma-separated subset of the panel's sources, to try "
                         "a different model without rebuilding the panel")
    ap.add_argument("--min-alleles", type=int, default=6,
                    help="minimum observed alleles per source per site (default 6)")
    ap.add_argument("--pcs", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261220)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    discard(a.out, "deep_proportions.tsv", "results.json", "summary.txt", "pca_deep.tsv", "nearest_sources.tsv")

    log("Loading the ancient source panel...")
    src = Bed(os.path.join(a.sources, "ref"))
    src_lab = read_labels(os.path.join(a.sources, "labels.tsv"), "sources")
    log(f"  {src.n} individuals, {src.m} variants")

    log("Loading the present-day panel...")
    ref = Bed(os.path.join(a.ref, "ref"))
    ref_lab = read_labels(os.path.join(a.ref, "labels.tsv"), "reference")
    log(f"  {ref.n} individuals, {ref.m} variants")

    # Variants shared by both panels, in the present-day panel's order.
    shared = pd.Index(ref.bim["id"]).intersection(pd.Index(src.bim["id"]))
    if len(shared) < 200:
        die(f"only {len(shared)} variants are shared by the two panels; "
            "were they built from the same AADR release?")
    if len(shared) < 5000:
        log(f"WARNING: only {len(shared)} variants are shared by the two panels. "
            "That is enough to run, but the proportions will be noisy.")
    ref_pos = pd.Series(np.arange(ref.m), index=ref.bim["id"])
    src_pos = pd.Series(np.arange(src.m), index=src.bim["id"])
    ref_idx = ref_pos[shared].to_numpy()
    src_idx = src_pos[shared].to_numpy()
    order = np.argsort(ref_idx)
    ref_idx, src_idx = ref_idx[order], src_idx[order]
    shared = shared[order]
    log(f"Variants shared by both panels: {len(shared)}")

    # Alleles must agree, or a genotype means the opposite thing in each panel.
    mismatch = (ref.bim["a1"].to_numpy()[ref_idx] != src.bim["a1"].to_numpy()[src_idx]) | \
               (ref.bim["a2"].to_numpy()[ref_idx] != src.bim["a2"].to_numpy()[src_idx])
    if mismatch.any():
        keep = ~mismatch
        log(f"  dropping {int(mismatch.sum())} variants whose alleles differ between panels")
        ref_idx, src_idx, shared = ref_idx[keep], src_idx[keep], shared[keep]

    # Sources, in the order the source file lists them.
    src_fam_pos = pd.Series(np.arange(src.n), index=src.fam["iid"])
    src_lab = src_lab[src_lab["IID"].isin(src.fam["iid"])]
    sources = list(dict.fromkeys(src_lab["population"]))
    if a.use_sources:
        wanted = [x.strip() for x in a.use_sources.split(",") if x.strip()]
        unknown = [x for x in wanted if x not in sources]
        if unknown:
            die(f"--use-sources names populations the panel does not hold: "
                f"{', '.join(unknown)}.\nIt holds: {', '.join(sources)}")
        if len(wanted) < 2:
            die("--use-sources needs at least two sources")
        sources = wanted
        src_lab = src_lab[src_lab["population"].isin(sources)]
        log(f"Using {len(sources)} of the panel's sources, as asked")
    categories = {r["population"]: r["group"] for _, r in src_lab.iterrows()}
    groups_idx = [src_fam_pos[src_lab.loc[src_lab["population"] == s, "IID"]].to_numpy()
                  for s in sources]
    log(f"Sources ({len(sources)}): " +
        ", ".join(f"{s} n={len(i)}" for s, i in zip(sources, groups_idx)))

    log("Computing source allele frequencies...")
    F_all, obs, enough = source_frequencies(src, groups_idx, src_idx, a.min_alleles)
    log(f"  {int(enough.sum())} of {len(shared)} sites have at least "
        f"{a.min_alleles} observed alleles in every source")
    if enough.sum() < min(200, len(shared) // 4):
        die("too few sites are called in every source. Drop the sparsest source "
            "from the source file, or lower --min-alleles.")
    if enough.sum() < 2000:
        log("WARNING: fewer than 2000 usable sites; treat the proportions as "
            "indicative only.")

    # The user's genotypes, matched on the present-day panel's variants.
    bim_shared = ref.bim.iloc[ref_idx].reset_index(drop=True)
    ref_base = reference_bases(bim_shared)
    gu, status, simple = match_genotypes(bim_shared, ref_base, a.calls)
    counts = pd.Series(status).value_counts()
    pd.DataFrame({"status": counts.index, "sites": counts.to_numpy()}).to_csv(
        os.path.join(a.out, "site_matching.tsv"), sep="\t", index=False)
    require_overlap(bim_shared["chrom"], status)
    require_plausible(ref, ref_base, gu, ref_idx)

    usable = enough & (gu >= 0)
    log(f"Sites used for the proportions: {int(usable.sum())}")
    F = F_all[:, usable]
    g_user = gu[usable].astype(float)

    chrom = bim_shared["chrom"].to_numpy()[usable]
    pos = bim_shared["pos"].to_numpy()[usable].astype(np.int64)
    block = pd.factorize(pd.Series(chrom) + ":" +
                         pd.Series(pos // int(a.block_mb * 1e6)).astype(str))[0]
    n_blocks = block.max() + 1

    log("Estimating ancestry proportions...")
    q, iters, ll = admixture_em(g_user, F)
    rng = np.random.default_rng(a.seed)
    boot = np.zeros((a.bootstrap, len(sources)))
    q_start = 0.9 * q + 0.1 / len(sources)
    for b in range(a.bootstrap):
        w = np.bincount(rng.integers(0, n_blocks, n_blocks), minlength=n_blocks)
        boot[b], _, _ = admixture_em(g_user, F, w=w[block].astype(float), q0=q_start)
    props = pd.DataFrame({
        "source": sources,
        "category": [categories[s] for s in sources],
        "proportion": q,
        "ci_low": np.percentile(boot, 2.5, axis=0) if a.bootstrap else np.nan,
        "ci_high": np.percentile(boot, 97.5, axis=0) if a.bootstrap else np.nan,
        "se": boot.std(axis=0, ddof=1) if a.bootstrap > 1 else np.nan,
        "sites": int(usable.sum()),
    }).sort_values("proportion", ascending=False)
    props.to_csv(os.path.join(a.out, "deep_proportions.tsv"), sep="\t", index=False,
                 float_format="%.4f")

    log("Building the PCA backbone from present-day individuals...")
    scores, V, varexp, means, sds, used = pca_backbone(ref, ref_idx, a.pcs)
    n_shared = len(ref_idx)
    pc_cols = [f"PC{i+1}" for i in range(scores.shape[1])]

    rows = []
    lab_by_iid = ref_lab.set_index("IID")
    for i, iid in enumerate(ref.fam["iid"]):
        if iid in lab_by_iid.index:
            r = lab_by_iid.loc[iid]
            rows.append(dict(kind="present-day", iid=iid, group=r["group"],
                             population=r["population"],
                             **{c: scores[i, j] for j, c in enumerate(pc_cols)}))
    # Ancient populations: project the mean genotype of each.
    for s, idx in zip(sources, groups_idx):
        g = src.genotypes(src_idx)[:, idx]
        seen = g >= 0
        with np.errstate(invalid="ignore"):
            mean = np.where(seen.sum(axis=1) > 0,
                            np.where(seen, g, 0).sum(axis=1) / np.maximum(seen.sum(axis=1), 1),
                            -1.0)
        sc = project(mean, means, sds, V, n_shared)
        rows.append(dict(kind="ancient source", iid=s, group=categories[s], population=s,
                         **{c: sc[j] for j, c in enumerate(pc_cols)}))
    sc_user = project(gu.astype(float), means, sds, V, n_shared)
    rows.append(dict(kind="you", iid=a.sample or "YOU", group="You", population="You",
                     **{c: sc_user[j] for j, c in enumerate(pc_cols)}))
    pca = pd.DataFrame(rows)
    pca.to_csv(os.path.join(a.out, "pca_deep.tsv"), sep="\t", index=False,
               float_format="%.6f")
    pd.DataFrame({"pc": pc_cols, "variance_explained": varexp}).to_csv(
        os.path.join(a.out, "pca_deep_variance.tsv"), sep="\t", index=False,
        float_format="%.6f")

    # How far is each ancient source from the genome, in PC space?
    anc = pca[pca["kind"] == "ancient source"]
    d = np.linalg.norm(anc[pc_cols[:4]].to_numpy() - sc_user[:4], axis=1)
    pd.DataFrame({"source": anc["population"].to_numpy(), "distance": d}).sort_values(
        "distance").to_csv(os.path.join(a.out, "nearest_sources.tsv"), sep="\t",
                           index=False, float_format="%.5f")

    info = {
        "sources": sources,
        "source_sizes": {s: int(len(i)) for s, i in zip(sources, groups_idx)},
        "variants_shared": int(len(shared)),
        "sites_called_in_all_sources": int(enough.sum()),
        "sites_used": int(usable.sum()),
        "iterations": int(iters),
        "loglik": float(ll),
        "bootstrap": a.bootstrap,
        "min_alleles": a.min_alleles,
        "proportions": {r["source"]: float(r["proportion"]) for _, r in props.iterrows()},
    }
    with open(os.path.join(a.out, "results.json"), "w", encoding="utf-8") as fh:
        json.dump(info, fh, indent=2)

    write_summary(os.path.join(a.out, "summary.txt"), props, info, a)
    log(f"Wrote {a.out}")


def write_summary(path, props, info, a):
    with open(path, "w", encoding="utf-8") as fh:
        w = fh.write
        w("Deep (ancient) ancestry\n")
        w("=" * 60 + "\n\n")
        w(f"Sites used: {info['sites_used']} of {info['variants_shared']} shared by both panels\n")
        w(f"Bootstrap replicates: {info['bootstrap']}\n\n")
        w("Estimated proportions\n")
        w("-" * 60 + "\n")
        for _, r in props.iterrows():
            bar = "#" * int(round(r["proportion"] * 40))
            w(f"  {r['source']:24s} {r['proportion']*100:5.1f}%  "
              f"({r['ci_low']*100:4.1f}-{r['ci_high']*100:4.1f}%)  {bar}\n")
        out_share = float(props.loc[props["category"] == "Outgroup",
                                    "proportion"].sum())
        w("\nModel fit\n")
        w("-" * 60 + "\n")
        w(f"  Share taken by the outgroups: {out_share*100:.1f}%\n")
        if out_share > 0.05:
            w("""
  This is high. The outgroups are there to absorb ancestry the listed sources
  cannot explain, so unless you expect East Asian or African ancestry, a share
  this large means the model fits poorly: the real sources of your ancestry are
  missing from the list, and every other percentage here is distorted to
  compensate. Measured example: a genome simulated from present-day northern
  Iranians gives 9.7% East Asian under a distal-only source list, against the
  few percent that published work reports. Adding later Iranian and Central
  Asian sources brought it to 1.8% and changed the other numbers by more than
  20 points. Treat a high outgroup share as a signal to change the source list,
  not as a finding.
""")
        else:
            w("  Low, which is what a usable fit looks like: the listed sources\n"
              "  explain your genotypes without much help from the outgroups.\n")
        w("\nSource populations\n")
        w("-" * 60 + "\n")
        for s, n in info["source_sizes"].items():
            w(f"  {s:24s} {n:4d} individuals\n")
        w("""
How to read this
----------------
* These are proportions of a mixture model, not of your genome's history. They
  say which combination of the listed sources best explains your genotypes.
* The sources are not independent. Bronze Age steppe populations are themselves
  part Caucasus hunter-gatherer and part eastern European hunter-gatherer, and
  the Neolithic farmer groups share ancestry too. Where sources overlap, the
  split between them is weakly determined and the intervals widen.
* The model has no goodness-of-fit test. It will always return proportions,
  including for a source list that makes no historical sense. This is not qpAdm.
  The outgroup share above is the nearest thing to a fit check this gives you.
* The method was tested on simulated data where the mixture model is exactly
  true: it recovered a 70/30 mixture as 72/28, with the two decoy sources at
  zero. On real genomes the model is never exactly true, and the error is much
  larger than those intervals suggest.
* Adding or removing a source changes every other number. If you want a
  different model, edit the source file and run it again.
* Ancient genomes are sequenced from degraded DNA: one allele is sampled per
  site, and most sites are missing. Only sites called in every source are used,
  which is why the site count is far below the panel size.
* On the PCA, ancient populations and your genome are projected onto axes built
  from present-day people. Projected points sit closer to the centre than they
  would if they had helped build the axes; this is expected and does not mean
  they are intermediate.
""")


if __name__ == "__main__":
    main()
