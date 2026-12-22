#!/usr/bin/env python3
"""Figures and a self-contained HTML report from the outputs of ancestry.py.

Usage: python3 scripts/lib/ancestry_report.py --dir results/NAME/03_ancestry
Writes fig_pca_global.png, fig_pca_groups.png, fig_pca_zoom.png,
fig_proportions.png and report.html into the same folder.
"""
import argparse
import base64
import html
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import patheffects as pe  # noqa: E402

# Palette: context grey, one highlight (blue) and the genome (orange)
BLUE, ORANGE = "#257de0", "#f47230"
CONTEXT = "#c2c2c2"
INK, INK2 = "#191919", "#666666"
GRID, AXIS, SURFACE = "#e7e7e7", "#c2c2c2", "#ffffff"
HALO = [pe.withStroke(linewidth=3, foreground=SURFACE)]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.dpi": 160,
})


def pc_label(var, pc):
    return f"{pc} ({100 * var.get(pc, float('nan')):.1f}%)"


def draw_genome(ax, x, y):
    ax.scatter([x], [y], s=190, marker="*", color=ORANGE, edgecolor=INK, linewidth=0.8, zorder=6)
    ax.annotate("You", (x, y), xytext=(7, 7), textcoords="offset points", color=INK,
                fontsize=9, fontweight="bold", path_effects=HALO, zorder=7)


def centroid_labels(ax, df, col, xc, yc, fontsize=8, color=INK, min_dist=0.07):
    """Label each category at its median position; labels that would collide are merged."""
    cents = df.groupby(col)[[xc, yc]].median()
    order = df[col].value_counts().index           # largest first
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    placed = []                                     # [fx, fy, x, y, names]
    for name in order:
        x, y = cents.loc[name, xc], cents.loc[name, yc]
        fx, fy = (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)
        for p in placed:
            if np.hypot(fx - p[0], fy - p[1]) < min_dist:
                p[4].append(str(name))
                break
        else:
            placed.append([fx, fy, x, y, [str(name)]])
    for _, _, x, y, names in placed:
        names = sorted(names)
        text = "/".join(names) if len(names) <= 3 else f"{names[0]} +{len(names) - 1}"
        ax.text(x, y, text, fontsize=fontsize, color=color, ha="center", va="center",
                path_effects=HALO, zorder=4)


def fig_global(pca, var, out):
    ref, me = pca[pca["group"] != "YOU"], pca[pca["group"] == "YOU"].iloc[0]
    pairs = [("PC1", "PC2"), ("PC3", "PC4"), ("PC5", "PC6")]
    pairs = [p for p in pairs if p[1] in pca.columns]
    fig, axes = plt.subplots(1, len(pairs), figsize=(4.6 * len(pairs), 4.4))
    axes = np.atleast_1d(axes)
    for ax, (xc, yc) in zip(axes, pairs):
        ax.scatter(ref[xc], ref[yc], s=6, color=CONTEXT, alpha=0.7, linewidths=0, rasterized=True)
        draw_genome(ax, me[xc], me[yc])
        centroid_labels(ax, ref, "group", xc, yc, fontsize=9)
        ax.set_xlabel(pc_label(var, xc))
        ax.set_ylabel(pc_label(var, yc))
    fig.suptitle("Your genome among the reference panel (labels mark each group's centre)",
                 x=0.01, ha="left", color=INK, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_groups(pca, var, out):
    ref, me = pca[pca["group"] != "YOU"], pca[pca["group"] == "YOU"].iloc[0]
    groups = sorted(ref["group"].unique())
    ncol = min(4, len(groups))
    nrow = int(np.ceil(len(groups) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.1 * nrow), sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()
    for ax, grp in zip(axes, groups):
        other, this = ref[ref["group"] != grp], ref[ref["group"] == grp]
        ax.scatter(other["PC1"], other["PC2"], s=4, color=CONTEXT, alpha=0.5, linewidths=0, rasterized=True)
        ax.scatter(this["PC1"], this["PC2"], s=7, color=BLUE, alpha=0.85, linewidths=0, rasterized=True)
        ax.scatter([me["PC1"]], [me["PC2"]], s=150, marker="*", color=ORANGE, edgecolor=INK,
                   linewidth=0.8, zorder=6)
        ax.set_title(f"{grp} (n={len(this)})", loc="left")
    for ax in axes[len(groups):]:
        ax.set_visible(False)
    for ax in axes[:len(groups)]:
        ax.tick_params(labelsize=7)
    fig.supxlabel(pc_label(var, "PC1"), color=INK2, fontsize=9)
    fig.supylabel(pc_label(var, "PC2"), color=INK2, fontsize=9)
    fig.suptitle("Each reference group highlighted in blue; your genome is the orange star",
                 x=0.01, ha="left", color=INK, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_zoom(zpca, zvar, nearest, groups, out):
    ref, me = zpca[zpca["group"] != "YOU"], zpca[zpca["group"] == "YOU"].iloc[0]
    near3 = list(nearest["population"].head(3))
    pairs = [("PC1", "PC2"), ("PC3", "PC4")]
    pairs = [p for p in pairs if p[1] in zpca.columns]
    fig, axes = plt.subplots(1, len(pairs), figsize=(5.6 * len(pairs), 5.0))
    axes = np.atleast_1d(axes)
    for ax, (xc, yc) in zip(axes, pairs):
        rest, near = ref[~ref["population"].isin(near3)], ref[ref["population"].isin(near3)]
        ax.scatter(rest[xc], rest[yc], s=8, color=CONTEXT, alpha=0.8, linewidths=0, rasterized=True,
                   label="Other reference individuals")
        ax.scatter(near[xc], near[yc], s=10, color=BLUE, alpha=0.9, linewidths=0, rasterized=True,
                   label="3 nearest populations: " + ", ".join(near3))
        draw_genome(ax, me[xc], me[yc])
        centroid_labels(ax, ref, "population", xc, yc, fontsize=7.5, min_dist=0.05)
        ax.set_xlabel(pc_label(zvar, xc))
        ax.set_ylabel(pc_label(zvar, yc))
    axes[0].legend(loc="upper left", bbox_to_anchor=(0, -0.14), frameon=False, fontsize=8,
                   labelcolor=INK2, ncol=2)
    fig.suptitle(f"Zoomed PCA within {', '.join(groups)} (labels mark each population's centre)",
                 x=0.01, ha="left", color=INK, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_proportions(props, out):
    p = props[props["proportion"] >= 0.001].iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, 0.55 * len(p) + 1.3))
    y = np.arange(len(p))
    ax.barh(y, 100 * p["proportion"], height=0.5, color=BLUE, zorder=2)
    if p["ci_low"].notna().all():
        lo = 100 * (p["proportion"] - p["ci_low"]).clip(lower=0)
        hi = 100 * (p["ci_high"] - p["proportion"]).clip(lower=0)
        ax.errorbar(100 * p["proportion"], y, xerr=[lo, hi], fmt="none", ecolor=INK, elinewidth=1,
                    capsize=3, zorder=3)
    for yi, (v, h) in enumerate(zip(100 * p["proportion"], 100 * p["ci_high"].fillna(p["proportion"]))):
        ax.text(max(v, h) + 1.2, yi, f"{v:.1f}%", va="center", color=INK, fontsize=9)
    ax.set_yticks(y, p["group"])
    ax.set_xlim(0, 105)
    ax.set_xlabel("Estimated proportion (%), with 95% block-bootstrap interval")
    ax.grid(axis="y", visible=False)
    ax.set_title("Ancestry proportions relative to the reference groups", loc="left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def table_html(df, fmt=None):
    fmt = fmt or {}
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in df.columns)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for c in df.columns:
            v = r[c]
            txt = fmt[c](v) if c in fmt and pd.notna(v) else ("" if pd.isna(v) else str(v))
            num = isinstance(v, (int, float, np.number)) and not isinstance(v, bool)
            cells.append(f'<td class="{"num" if num else ""}">{html.escape(txt)}</td>')
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def img(path):
    data = base64.b64encode(Path(path).read_bytes()).decode()
    return f'<img src="data:image/png;base64,{data}" alt="{html.escape(Path(path).stem)}">'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", required=True)
    d = Path(ap.parse_args().dir)
    res = json.loads((d / "results.json").read_text())
    pca = pd.read_csv(d / "pca_global.tsv", sep="\t")
    var = dict(pd.read_csv(d / "pca_global_variance.tsv", sep="\t").values)
    zpca = pd.read_csv(d / "pca_zoom.tsv", sep="\t")
    zvar = dict(pd.read_csv(d / "pca_zoom_variance.tsv", sep="\t").values)
    probs = pd.read_csv(d / "group_probabilities.tsv", sep="\t")
    nearest = pd.read_csv(d / "nearest_populations.tsv", sep="\t")
    znear = pd.read_csv(d / "zoom_nearest_populations.tsv", sep="\t")
    props = pd.read_csv(d / "ancestry_proportions.tsv", sep="\t")
    matching = pd.read_csv(d / "site_matching.tsv", sep="\t")

    fig_global(pca, var, d / "fig_pca_global.png")
    fig_groups(pca, var, d / "fig_pca_groups.png")
    fig_zoom(zpca, zvar, znear, res["zoom_groups"], d / "fig_pca_zoom.png")
    fig_proportions(props, d / "fig_proportions.png")

    pct = lambda v: f"{100 * v:.1f}%"  # noqa: E731
    props_t = props.assign(interval=[f"{100 * a:.1f}-{100 * b:.1f}%" for a, b in zip(props.ci_low, props.ci_high)])
    props_t = props_t[["group", "proportion", "interval"]]
    summary = html.escape((d / "summary.txt").read_text())
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Ancestry report: {html.escape(res['name'])}</title>
<style>
  :root {{ --ink:{INK}; --ink2:{INK2}; --grid:{GRID}; --page:#f9f9f9; --surface:{SURFACE}; }}
  body {{ margin:0; background:var(--page); color:var(--ink);
         font-family: system-ui, -apple-system, "Segoe UI", sans-serif; line-height:1.5; }}
  main {{ max-width: 1100px; margin: 0 auto; padding: 32px 24px 64px; }}
  h1 {{ font-size: 1.6rem; margin: 0 0 4px; }}
  h2 {{ font-size: 1.15rem; margin: 40px 0 8px; }}
  p, li {{ max-width: 75ch; }}
  .sub {{ color: var(--ink2); margin: 0 0 24px; }}
  .card {{ background: var(--surface); border: 1px solid rgba(11,11,11,0.10); border-radius: 8px;
          padding: 16px; margin: 12px 0; overflow-x: auto; }}
  img {{ max-width: 100%; height: auto; display: block; }}
  table {{ border-collapse: collapse; font-size: 0.9rem; }}
  th, td {{ text-align: left; padding: 4px 14px 4px 0; border-bottom: 1px solid var(--grid); }}
  th {{ color: var(--ink2); font-weight: 600; }}
  td.num {{ font-variant-numeric: tabular-nums; }}
  pre {{ font-size: 0.8rem; white-space: pre-wrap; }}
</style></head>
<body><main>
<h1>Ancestry (genetic similarity) report</h1>
<p class="sub">{html.escape(res['name'])} &middot; reference: {html.escape(str(res['panel'].get('panel', '')))},
{res['reference_samples']:,} samples, {res['reference_snps']:,} SNPs</p>

<h2>Ancestry proportions</h2>
<div class="card">{img(d / 'fig_proportions.png')}</div>
<div class="card">{table_html(props_t, {'proportion': pct})}</div>
<p>Estimated with the ADMIXTURE model using fixed allele frequencies of each reference group.
Recently admixed reference populations are left out of the source groups (see proportion_sources.tsv).
A component whose interval reaches 0% may be noise.</p>

<h2>Global PCA</h2>
<div class="card">{img(d / 'fig_pca_global.png')}</div>
<div class="card">{img(d / 'fig_pca_groups.png')}</div>

<h2>Most similar reference group</h2>
<div class="card">{table_html(probs[probs.probability >= 0.005], {'probability': lambda v: f'{v:.3f}'})}</div>
<p>Random-forest probabilities on PC1-{res['n_assign_pcs']}; the genome is assigned to a group only
when its probability reaches {res['assign_threshold']}. Out-of-bag accuracy on the reference:
{res['oob_accuracy']:.3f}. For mixed ancestry, the proportions above are more informative.</p>

<h2>Zoomed PCA within {html.escape(', '.join(res['zoom_groups']))}</h2>
<div class="card">{img(d / 'fig_pca_zoom.png')}</div>
<div class="card">{table_html(znear.head(10), {'distance': lambda v: f'{v:.4f}'})}</div>

<h2>Nearest reference populations (global PCA)</h2>
<div class="card">{table_html(nearest.head(10), {'distance': lambda v: f'{v:.4f}'})}</div>

<h2>Genotype matching</h2>
<div class="card">{table_html(matching)}</div>

<h2>Full text summary</h2>
<div class="card"><pre>{summary}</pre></div>
</main></body></html>
"""
    (d / "report.html").write_text(page)


if __name__ == "__main__":
    main()
