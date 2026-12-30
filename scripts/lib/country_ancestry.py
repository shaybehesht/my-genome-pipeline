#!/usr/bin/env python3
"""Ancestry proportions grouped by country, and by individual population.

Step 3 answers at continental resolution: MID, CSA, EUR. That is a true answer
and a useless one if you already know roughly where you are from. This asks the
same question of the same panel with the reference people grouped two other
ways: by the country they were sampled in, and one population at a time.

It reuses the calls file step 3 already wrote, so it never reads your VCF.

What a percentage here is, and is not
-------------------------------------
It is the share of your genotypes best explained by that group's allele
frequencies. It is NOT a claim that you have an ancestor from that country.
Where your own population is missing from the panel, the model reconstructs you
out of whatever neighbours it has, and those neighbours get the percentages.
Read the country list as "which references resemble me, and how much", and read
the note each report prints about populations too close to tell apart.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ancestry import (Bed, admixture_em, discard, group_frequencies, log,  # noqa: E402
                      match_genotypes, norm_chrom, reference_bases, require_overlap,
                      require_plausible)


def _step_batch(Q, g, F, Fc, W2, Wt):
    """One EM step for every replicate at once. Q is (B, K), Wt is (B, J)."""
    A = np.clip(Q @ F, 1e-9, 1 - 1e-9)
    return Q * ((Wt * g) / A @ F.T + (Wt * (2.0 - g)) / (1.0 - A) @ Fc.T) / W2


def _loglik_batch(Q, g, F, Wt):
    A = np.clip(Q @ F, 1e-9, 1 - 1e-9)
    return np.sum(Wt * (g * np.log(A) + (2.0 - g) * np.log(1.0 - A)), axis=1)


def admixture_em_batch(g, F, Wt, q0, tol=1e-6, max_iter=800):
    """ADMIXTURE for many bootstrap weightings at once.

    Same model and the same SQUAREM acceleration as ancestry.admixture_em, but
    every replicate advances together, so one matrix product serves them all.

    Replicates converge at very different rates: at K=73 some settle in 150
    iterations and others take 800. Running the whole batch until the slowest
    one finishes is slower than doing them one at a time, so finished
    replicates are retired and the working arrays are compacted once enough of
    them have dropped out.

    The one deviation from the scalar version: where the extrapolated point
    leaves the simplex this falls back to the plain two-step EM point instead
    of shortening the step. An extrapolation is still only accepted when it
    raises the likelihood, so the sequence is monotone either way. Agreement
    with the scalar version was checked at 4e-05 per proportion.

    The tolerance is 1e-6, not the 1e-7 the scalar version uses. Where sources
    are near-duplicates the likelihood is almost flat and a replicate can crawl
    past 2000 iterations without reaching 1e-7, which is minutes of work to
    refine a number that is printed to one decimal place of a percent.
    """
    B = Wt.shape[0]
    Fc = 1.0 - F
    out = np.zeros((B, F.shape[0]))
    q_init = np.clip(q0, 1e-10, None)
    q_init = q_init / q_init.sum()

    rows = np.arange(B)                      # which replicate each slot holds
    Q = np.tile(q_init, (B, 1))
    W = Wt
    W2 = (2.0 * W.sum(axis=1))[:, None]

    for _ in range(max_iter):
        Q1 = _step_batch(Q, g, F, Fc, W2, W)
        Q2 = _step_batch(Q1, g, F, Fc, W2, W)
        r, v = Q1 - Q, Q2 - 2 * Q1 + Q
        nv = np.linalg.norm(v, axis=1)
        nr = np.linalg.norm(r, axis=1)
        alpha = np.minimum(-nr / np.where(nv > 0, nv, 1.0), -1.0)[:, None]
        ext = Q - 2 * alpha * r + alpha ** 2 * v
        ok = (nv > 0) & np.all(ext > 0, axis=1)
        Qn = Q2
        if ok.any():
            safe = np.where(ok[:, None], ext, 1.0)
            cand = _step_batch(safe / safe.sum(axis=1, keepdims=True),
                               g, F, Fc, W2, W)
            take = ok & (_loglik_batch(cand, g, F, W)
                         >= _loglik_batch(Q2, g, F, W))
            Qn = np.where(take[:, None], cand, Q2)

        settled = np.max(np.abs(Qn - Q), axis=1) < tol
        Q = Qn
        if settled.any():
            for slot in np.flatnonzero(settled):
                out[rows[slot]] = Q[slot]
            keep = ~settled
            if not keep.any():
                break
            # Compacting copies the weight matrix, so only do it when it pays.
            if keep.sum() <= 0.75 * len(rows):
                rows, Q, W, W2 = rows[keep], Q[keep], W[keep], W2[keep]
            else:
                # Park finished rows on a zero weight: they stop moving.
                for slot in np.flatnonzero(settled):
                    rows[slot] = -1
                live = rows >= 0
                if not live.any():
                    break
                rows, Q, W, W2 = rows[live], Q[live], W[live], W2[live]
    for slot, rep in enumerate(rows):
        if rep >= 0:
            out[rep] = Q[slot]
    return out / out.sum(axis=1, keepdims=True)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_country_map(path):
    """population -> (country, exclude_as_source)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            f = line.split("\t")
            if f[0] == "population":          # header
                continue
            if len(f) < 2:
                die(f"bad line in {path}: {line!r}")
            excl = len(f) > 2 and f[2].strip() == "1"
            out[f[0]] = (f[1].strip(), excl)
    if not out:
        die(f"no population rows in {path}")
    return out


def countries_from_selection(panel_dir):
    """population -> (label, exclude) from an AADR panel's selection.tsv.

    A bare country name is often the wrong unit. In the Iran panel, "Russia"
    covers 40 ethnic Russians and 189 people from the North Caucasus: Adygei,
    Ossetian, Chechen, Lezgin and the rest. One "Russia" percentage would read
    as Slavic ancestry when it is almost entirely Caucasus, which is a very
    different statement about someone from Iran.

    So where a country spans more than one of the panel's own regions, the
    region is kept in the label: "Russia (Caucasus)" and "Russia (Europe)".
    Where a country sits in one region the plain name is used.
    """
    sel = None
    for cand in (os.path.join(panel_dir, "selection.tsv"),
                 os.path.join(panel_dir, "prepared", "selection.tsv")):
        if os.path.exists(cand):
            sel = pd.read_csv(cand, sep="\t", dtype=str)
            break
    if sel is None or not {"label", "country"} <= set(sel.columns):
        return None

    def clean(series):
        vals = [x for x in series.fillna("") if x and x not in ("..", "-")]
        return pd.Series(vals).mode().iloc[0] if vals else ""

    per_pop = {}
    for label, grp in sel.groupby("label"):
        country = clean(grp["country"])
        if not country:
            continue
        region = clean(grp["region"]) if "region" in grp.columns else ""
        per_pop[label] = (country, region)

    regions_of = {}
    for country, region in per_pop.values():
        regions_of.setdefault(country, set()).add(region)

    out = {}
    for pop, (country, region) in per_pop.items():
        split = len(regions_of[country]) > 1 and region
        out[pop] = (f"{country} ({region.replace('_', ' ')})" if split
                    else country, False)
    return out


def fit(bed, ref, ref_idx, user, obs, names, keyed, min_samples, bootstrap,
        block_mb, rng, level, floor=0.005):
    """Supervised admixture over whichever grouping `keyed` describes."""
    sources, src_idx, sizes = [], [], []
    for name in names:
        sel = (keyed == name).to_numpy()
        n = int(sel.sum())
        if n < min_samples:
            continue
        sources.append(name)
        src_idx.append(ref_idx[sel])
        sizes.append(n)
    if len(sources) < 2:
        die(f"only {len(sources)} {level} sources have at least {min_samples} "
            "samples; lower --min-samples")
    log(f"{level}: {len(sources)} sources, "
        f"{sum(sizes)} reference samples, smallest {min(sizes)}")

    snp_idx = np.flatnonzero(obs)
    gu = user[obs]

    # Sources that contribute nothing sit on the boundary of the simplex, and
    # EM crawls there: at 26 country sources the point estimate ran the full
    # 2000 iterations without converging, because most countries are at zero
    # and the likelihood is almost flat between the rest. Dropping the empty
    # ones and refitting makes the problem well posed and fast. Anything
    # dropped was below `floor` of the genome, so this moves no real signal.
    keep = list(range(len(sources)))
    dropped = []
    for _ in range(12):
        F = group_frequencies(bed, [src_idx[i] for i in keep], snp_idx)
        q, iters, _ = admixture_em(gu, F)
        small = [j for j, v in enumerate(q) if v < floor]
        if not small or len(keep) - len(small) < 2:
            break
        dropped += [sources[keep[j]] for j in small]
        keep = [keep[j] for j in range(len(keep)) if j not in set(small)]
        log(f"  dropped {len(small)} source(s) under {floor*100:g}%, "
            f"{len(keep)} left")
    if dropped:
        log(f"  not in the final fit: {', '.join(sorted(dropped))}")
    if iters >= 2000:
        log("  WARNING: the fit did not settle; treat these numbers as rough")
    sources = [sources[i] for i in keep]
    sizes = [sizes[i] for i in keep]
    src_idx = [src_idx[i] for i in keep]

    chrom = bed.bim["chrom"].map(norm_chrom).to_numpy()[obs]
    pos = bed.bim["pos"].to_numpy()[obs]
    block = pd.factorize(pd.Series(chrom) + ":"
                         + pd.Series(pos // int(block_mb * 1e6)).astype(str))[0]
    n_blocks = block.max() + 1
    q_start = 0.9 * q + 0.1 / len(q)
    boot = np.zeros((bootstrap, len(sources)))
    # In chunks, so the (replicates x sites) weight matrix stays a sane size.
    chunk = max(1, min(bootstrap, int(4e8 / max(len(gu), 1))))
    done_n = 0
    while done_n < bootstrap:
        b = min(chunk, bootstrap - done_n)
        counts = np.stack([np.bincount(rng.integers(0, n_blocks, n_blocks),
                                       minlength=n_blocks) for _ in range(b)])
        boot[done_n:done_n + b] = admixture_em_batch(
            gu, F, counts[:, block].astype(float), q_start)
        done_n += b
        log(f"  bootstrap {done_n}/{bootstrap}")
    return pd.DataFrame({
        level: sources,
        "proportion": q,
        "ci_low": np.percentile(boot, 2.5, axis=0) if bootstrap else np.nan,
        "ci_high": np.percentile(boot, 97.5, axis=0) if bootstrap else np.nan,
        "se": boot.std(axis=0, ddof=1) if bootstrap > 1 else np.nan,
        "reference_samples": sizes,
    }).sort_values("proportion", ascending=False).reset_index(drop=True)


def bars(df, key, min_pct=0.1):
    rows = []
    for _, r in df.iterrows():
        pct = r["proportion"] * 100
        if pct < min_pct:
            continue
        lo, hi = r["ci_low"] * 100, r["ci_high"] * 100
        wide = (hi - lo) > max(6.0, pct)
        rows.append(f"""
    <div class="row{' uncertain' if wide else ''}">
      <div class="name">{r[key]}</div>
      <div class="track"><div class="fill" style="width:{min(pct, 100):.2f}%"></div></div>
      <div class="pct">{pct:.1f}%<span class="ci">{lo:.1f}&ndash;{hi:.1f}%</span></div>
    </div>""")
    hidden = int((df["proportion"] * 100 < min_pct).sum())
    tail = (f'<p class="small">{hidden} more below {min_pct}%, not shown.</p>'
            if hidden else "")
    return f'<div class="bars">{"".join(rows)}</div>{tail}'


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="prepared panel folder")
    ap.add_argument("--calls", required=True, help="calls file from step 3 or 4")
    ap.add_argument("--countries", default="", help="population -> country TSV")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", default="")
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--block-mb", type=float, default=5.0)
    ap.add_argument("--min-samples", type=int, default=8)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    discard(a.out, "by_country.tsv", "by_population.tsv", "summary.txt", "report.html")

    prefix = os.path.join(a.ref, "ref")
    if not os.path.exists(prefix + ".bed"):
        die(f"no ref.bed in {a.ref}")
    log(f"Loading the panel in {a.ref}")
    bed = Bed(prefix)
    labels = pd.read_csv(os.path.join(a.ref, "labels.tsv"), sep="\t", dtype=str)
    fam = bed.fam[["iid"]].merge(labels, left_on="iid", right_on="IID", how="left")
    have = fam["group"].notna().to_numpy()
    ref_idx = np.flatnonzero(have)
    ref = fam.loc[have, ["iid", "group", "population"]].reset_index(drop=True)
    log(f"  {len(ref_idx)} labelled samples, {bed.m} SNPs")

    cmap = read_country_map(a.countries) if a.countries else countries_from_selection(a.ref)
    if not cmap:
        die("no country information. Pass --countries with a population->country "
            "file (see resources/countries/), or use a panel whose selection.tsv "
            "has a country column.")
    unmapped = sorted(set(ref["population"]) - set(cmap))
    if unmapped:
        log(f"  WARNING: no country for {len(unmapped)} populations, left out: "
            + ", ".join(unmapped[:8]) + ("..." if len(unmapped) > 8 else ""))
    ref["country"] = ref["population"].map(lambda p: cmap.get(p, ("", True))[0])
    ref["admixed"] = ref["population"].map(lambda p: cmap.get(p, ("", True))[1])

    log("Matching your genotypes to the panel")
    ref_base = reference_bases(bed.bim)
    user, status, n_records = match_genotypes(bed.bim, ref_base, a.calls)
    obs = ~np.isnan(user)
    n_called = int(np.sum(pd.Series(status).str.startswith("called").to_numpy()))
    log(f"  {n_records} records read, {int(obs.sum())} sites usable")
    require_overlap(bed.bim["chrom"], status)
    require_plausible(bed, ref_base, user)

    usable = (~ref["admixed"]) & (ref["country"] != "")
    excluded_pops = sorted(set(ref.loc[ref["admixed"], "population"]))
    if excluded_pops:
        log("  not used as sources (recently admixed): " + ", ".join(excluded_pops))

    by_country = fit(bed, ref, ref_idx, user, obs,
                     sorted(set(ref.loc[usable, "country"])),
                     ref["country"].where(usable, ""), a.min_samples,
                     a.bootstrap, a.block_mb, rng, "country")
    by_pop = fit(bed, ref, ref_idx, user, obs,
                 sorted(set(ref.loc[usable, "population"])),
                 ref["population"].where(usable, ""), a.min_samples,
                 a.bootstrap, a.block_mb, rng, "population")

    by_country.to_csv(os.path.join(a.out, "by_country.tsv"), sep="\t",
                      index=False, float_format="%.4f")
    by_pop.to_csv(os.path.join(a.out, "by_population.tsv"), sep="\t",
                  index=False, float_format="%.4f")

    pop_country = {p: cmap.get(p, ("", True))[0] for p in by_pop["population"]}
    detail = by_pop.assign(country=by_pop["population"].map(pop_country))

    top = by_country.iloc[0]
    close = detail[detail["proportion"] >= 0.02]
    crowded = [c for c, g in close.groupby("country") if len(g) > 1]

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Ancestry by country{(' — ' + a.sample) if a.sample else ''}</title>
<style>
 body {{ font: 16px/1.6 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
        color: #191919; margin: 0 auto; max-width: 940px; padding: 36px 20px 72px; }}
 h1 {{ font-size: 27px; margin: 0 0 6px; }}
 h2 {{ font-size: 20px; margin: 36px 0 4px; }}
 .sub, .lede {{ color: #666; margin: 0 0 20px; }}
 .bars {{ margin: 10px 0 8px; }}
 .row {{ display: grid; grid-template-columns: minmax(130px,230px) 1fr 142px;
         gap: 14px; align-items: center; padding: 5px 0; }}
 .name {{ font-size: 14.5px; }}
 .track {{ background: #f2f2f2; border-radius: 3px; height: 11px; }}
 .fill {{ background: #257de0; height: 11px; border-radius: 3px; }}
 .row.uncertain .fill {{ background: repeating-linear-gradient(135deg,
    #257de0 0 5px, #8fbdf0 5px 10px); }}
 .pct {{ font-variant-numeric: tabular-nums; font-size: 14px; text-align: right; }}
 .ci {{ color: #666; font-size: 12px; display: block; }}
 .small {{ color: #666; font-size: 13px; }}
 .note {{ border-left: 3px solid #f47230; padding: 4px 0 4px 14px; color: #666;
          margin: 20px 0; font-size: 14.5px; }}
 .note strong {{ color: #191919; }}
 @media (max-width: 620px) {{ .row {{ grid-template-columns: 1fr; gap: 2px; }}
   .pct {{ text-align: left; }} .ci {{ display: inline; margin-left: 8px; }} }}
</style></head><body>
<h1>Ancestry by country</h1>
<p class="sub">{a.sample or "one genome"} &middot; {len(by_country)} source countries,
   {len(by_pop)} populations &middot; {int(obs.sum()):,} sites used</p>

<div class="note"><strong>These are not percentages of your ancestors.</strong>
 Each number is the share of your genotypes best explained by people sampled in
 that country. If your own population is not in this panel, the model builds you
 out of whichever references are nearest, and they take the percentages instead.
 A striped bar means the confidence interval is wide relative to the estimate.</div>

<h2>By country</h2>
<p class="lede">Reference people grouped by where they were sampled.</p>
{bars(by_country, "country")}

<h2>By population</h2>
<p class="lede">The same fit, one reference population at a time. This is where
 the detail is, and also where the model is least sure.</p>
{bars(by_pop, "population")}

<div class="note">
 <strong>Why the small percentages wobble.</strong> Neighbouring populations can
 be nearly identical &mdash; Balochi, Brahui and Makrani, or Tuscan and Italian
 &mdash; and the model has little to go on when it divides your ancestry between
 them. Their individual percentages can move a lot between runs while their
 total stays put, which is why the country view above is the steadier of the two.
 {"Here that affects: " + "; ".join(crowded) + "." if crowded else ""}
</div>

<h2>How this was made</h2>
<p class="small">Supervised admixture: each source's allele frequencies are taken
 as known, and your genotypes are fitted as a mixture of them. Intervals are a
 95% block bootstrap over {a.block_mb:g} Mb windows, {a.bootstrap} replicates, which
 accounts for linkage between nearby sites but not for the sources being
 imperfect. Recently admixed reference populations are excluded as sources
 ({", ".join(excluded_pops) if excluded_pops else "none here"}), since they are
 themselves mixtures. Sources with fewer than {a.min_samples} samples are dropped.
 Your closest single country here is <strong>{top['country']}</strong> at
 {top['proportion']*100:.1f}%.</p>
</body></html>
"""
    with open(os.path.join(a.out, "report.html"), "w", encoding="utf-8") as fh:
        fh.write(page)

    with open(os.path.join(a.out, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("Ancestry by country\n" + "=" * 60 + "\n\n")
        fh.write(f"Sites used: {int(obs.sum())} ({n_called} called in your VCF)\n")
        fh.write(f"Sources: {len(by_country)} countries, {len(by_pop)} populations\n\n")
        for title, df, key in (("By country", by_country, "country"),
                               ("By population", by_pop, "population")):
            fh.write(title + "\n" + "-" * 60 + "\n")
            for _, r in df.iterrows():
                if r["proportion"] * 100 < 0.1:
                    continue
                bar = "#" * int(round(r["proportion"] * 40))
                fh.write(f"  {r[key]:24s} {r['proportion']*100:5.1f}%  "
                         f"({r['ci_low']*100:4.1f}-{r['ci_high']*100:4.1f}%)  {bar}\n")
            fh.write("\n")
        fh.write("A percentage is the share of your genotypes best explained by\n"
                 "that group, not a share of your ancestors. Populations that are\n"
                 "nearly identical split your ancestry between them more or less\n"
                 "arbitrarily; trust the country totals over the single names.\n")

    log(f"Wrote {a.out}/report.html")
    print(os.path.join(a.out, "report.html"))


if __name__ == "__main__":
    main()
