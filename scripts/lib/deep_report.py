#!/usr/bin/env python3
"""Figures and an HTML page for step 5 (deep ancestry)."""

from __future__ import annotations

import argparse
import base64
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ancestry_report import (AXIS, BLUE, CONTEXT, GRID, HALO, INK,  # noqa: E402
                            INK2, ORANGE, centroid_labels, draw_genome,
                            img, pc_label, table_html)


def style(ax):
    ax.set_facecolor("white")
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)


def label_points(ax, pts, xc, yc, max_labels=9, taken=()):
    """Direct labels, skipping any that would land on one already drawn.

    A dozen ancient sources often pile into one corner of the plot; labelling
    every one there makes an unreadable smear. Those that sit furthest from the
    middle are labelled first, since they are the ones the plot is about, and a
    label is dropped when it would collide. The rest are in the proportions
    table, so nothing is lost.
    """
    if not len(pts):
        return
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    spanx, spany = max(x1 - x0, 1e-9), max(y1 - y0, 1e-9)
    cx = float(pts[xc].median())
    cy = float(pts[yc].median())
    order = pts.assign(_d=(((pts[xc] - cx) / spanx) ** 2
                           + ((pts[yc] - cy) / spany) ** 2)) \
               .sort_values("_d", ascending=False)
    # "You" is labelled separately and must not be written over.
    placed = [((float(x) - x0) / spanx, (float(y) - y0) / spany) for x, y in taken]
    for _, r in order.iterrows():
        fx = (float(r[xc]) - x0) / spanx
        fy = (float(r[yc]) - y0) / spany
        if any(abs(fx - px) < 0.17 and abs(fy - py) < 0.045 for px, py in placed):
            continue
        placed.append((fx, fy))
        ax.annotate(r["population"], (r[xc], r[yc]), textcoords="offset points",
                    xytext=(8, 4), fontsize=8, color=INK, path_effects=HALO,
                    zorder=5)
        if len(placed) >= max_labels:
            break


def fig_pca(pca, var, out, pcs=(("PC1", "PC2"), ("PC3", "PC4"))):
    present = pca[pca["kind"] == "present-day"]
    ancient = pca[pca["kind"] == "ancient source"]
    you = pca[pca["kind"] == "you"]
    fig, axes = plt.subplots(1, len(pcs), figsize=(6.2 * len(pcs), 5.6))
    axes = [axes] if len(pcs) == 1 else list(axes)
    for ax, (xc, yc) in zip(axes, pcs):
        style(ax)
        ax.scatter(present[xc], present[yc], s=7, c=CONTEXT, linewidths=0, alpha=0.55,
                   label="present-day reference")
        ax.scatter(ancient[xc], ancient[yc], s=70, c=BLUE, marker="D",
                   edgecolors="white", linewidths=1.2, zorder=4,
                   label="ancient source")
        if len(you):
            draw_genome(ax, float(you[xc].iloc[0]), float(you[yc].iloc[0]))
        ax.autoscale_view()
        taken = ([(float(you[xc].iloc[0]), float(you[yc].iloc[0]))]
                 if len(you) else [])
        label_points(ax, ancient, xc, yc, taken=taken)
        ax.set_xlabel(pc_label(var, xc), fontsize=9, color=INK2)
        ax.set_ylabel(pc_label(var, yc), fontsize=9, color=INK2)
    axes[0].legend(frameon=False, fontsize=8, loc="best", labelcolor=INK2)
    fig.suptitle("Ancient sources and your genome, on present-day axes",
                 fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def fig_proportions(props, out):
    d = props[props["proportion"] > 0.001].iloc[::-1]
    if d.empty:
        d = props.iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.6, 0.52 * len(d) + 1.4))
    style(ax)
    ax.grid(axis="y", visible=False)
    y = range(len(d))
    ax.barh(y, d["proportion"] * 100, color=BLUE, height=0.6)
    ax.errorbar(d["proportion"] * 100, y,
                xerr=[(d["proportion"] - d["ci_low"]) * 100,
                      (d["ci_high"] - d["proportion"]) * 100],
                fmt="none", ecolor=INK2, elinewidth=1.1, capsize=3)
    ax.set_yticks(list(y))
    ax.set_yticklabels(d["source"], fontsize=9, color=INK)
    for yy, v in zip(y, d["proportion"] * 100):
        ax.annotate(f"{v:.1f}%", (v, yy), textcoords="offset points", xytext=(6, 0),
                    va="center", fontsize=8, color=INK2, path_effects=HALO)
    ax.set_xlabel("share of the mixture model (%)", fontsize=9, color=INK2)
    ax.set_xlim(0, max(60, float(d["ci_high"].max() * 100) + 8))
    fig.tight_layout()
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", required=True)
    a = ap.parse_args()
    d = a.dir

    props = pd.read_csv(os.path.join(d, "deep_proportions.tsv"), sep="\t")
    pca = pd.read_csv(os.path.join(d, "pca_deep.tsv"), sep="\t")
    var = pd.read_csv(os.path.join(d, "pca_deep_variance.tsv"),
                      sep="\t").set_index("pc")["variance_explained"]
    nearest = pd.read_csv(os.path.join(d, "nearest_sources.tsv"), sep="\t")

    have_pc34 = {"PC3", "PC4"} <= set(pca.columns)
    pcs = (("PC1", "PC2"), ("PC3", "PC4")) if have_pc34 else (("PC1", "PC2"),)
    fig_pca(pca, var, os.path.join(d, "fig_pca_deep.png"), pcs)
    fig_proportions(props, os.path.join(d, "fig_deep_proportions.png"))

    summary = open(os.path.join(d, "summary.txt"), encoding="utf-8").read()
    show = props.copy()
    for c in ("proportion", "ci_low", "ci_high", "se"):
        show[c] = (show[c] * 100).round(1)
    show = show.rename(columns={"proportion": "percent", "ci_low": "ci_low_%",
                                "ci_high": "ci_high_%", "se": "se_%"})
    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Deep ancestry</title>
<style>
 body {{ font: 15px/1.6 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
        color: {INK}; margin: 0 auto; max-width: 980px; padding: 32px 20px 64px; }}
 h1 {{ font-size: 25px; margin: 0 0 4px; }}
 h2 {{ font-size: 18px; margin: 34px 0 10px; }}
 p.lede {{ color: {INK2}; margin: 0 0 24px; }}
 img {{ max-width: 100%; height: auto; }}
 table {{ border-collapse: collapse; font-size: 13.5px; margin: 10px 0 18px; }}
 th, td {{ text-align: left; padding: 5px 14px 5px 0; border-bottom: 1px solid {GRID}; }}
 th {{ color: {INK2}; font-weight: 600; }}
 pre {{ background: #fafafa; border: 1px solid {GRID}; border-radius: 6px;
        padding: 14px; font-size: 12.5px; overflow-x: auto; color: {INK}; }}
 .note {{ border-left: 3px solid {ORANGE}; padding: 2px 0 2px 14px; color: {INK2};
          margin: 18px 0; }}
</style></head><body>
<h1>Deep ancestry</h1>
<p class="lede">Your genome modelled as a mixture of ancient reference populations.</p>

<div class="note">These are proportions of a mixture model, not a record of your
family history. The sources overlap, the model has no goodness-of-fit test, and
a different source list gives different numbers. Read it alongside the regional
result, not instead of it.</div>

<h2>Proportions</h2>
<img src="fig_deep_proportions.png" alt="ancient ancestry proportions">
{table_html(show)}

<h2>Where the sources sit</h2>
<img src="fig_pca_deep.png" alt="PCA of ancient sources and your genome">

<h2>Closest sources in PC space</h2>
{table_html(nearest.head(10))}

<h2>Summary</h2>
<pre>{summary.replace("&", "&amp;").replace("<", "&lt;")}</pre>
</body></html>
"""
    with open(os.path.join(d, "report.html"), "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"Report: {os.path.join(d, 'report.html')}")


if __name__ == "__main__":
    main()
