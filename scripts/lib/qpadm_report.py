#!/usr/bin/env python3
"""Turn step 8's qpAdm tables into one HTML page.

The page leads with the verdicts rather than the percentages, because that is
what qpAdm adds over the earlier steps. A rejected model still has weights, and
they still sum to 100, and quoting them would be wrong -- so they are shown
struck through and behind a label, not as a tidy bar chart competing for
attention with the models that survived.

Run with -I so a file sitting next to the data cannot shadow an import.
"""

from __future__ import annotations

import argparse
import html
import os
import re
import sys

import numpy as np
import pandas as pd

BLUE = "#257de0"
BLUE_PALE = "#8fbdf0"
ORANGE = "#f47230"
INK = "#191919"
INK2 = "#666666"
CONTEXT = "#c2c2c2"

CSS = """
 body { font: 16px/1.6 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
        color: #191919; margin: 0 auto; max-width: 940px; padding: 36px 20px 72px; }
 h1 { font-size: 27px; margin: 0 0 6px; }
 h2 { font-size: 20px; margin: 36px 0 4px; }
 h3 { font-size: 16px; margin: 24px 0 2px; }
 .sub, .lede { color: #666; margin: 0 0 20px; }
 table { border-collapse: collapse; width: 100%; margin: 12px 0 8px;
         font-size: 14.5px; }
 th { text-align: left; font-weight: 600; font-size: 13px; color: #666;
      border-bottom: 1px solid #e7e7e7; padding: 6px 10px 6px 0; }
 td { padding: 7px 10px 7px 0; border-bottom: 1px solid #f2f2f2;
      vertical-align: top; }
 td.num { font-variant-numeric: tabular-nums; text-align: right;
          white-space: nowrap; }
 tr.rejected td.model, tr.rejected td.num { color: #666; }
 .verdict { font-size: 13.5px; white-space: nowrap; }
 .mark { font-weight: 600; margin-right: 5px; }
 .ok .mark { color: #257de0; }
 .no .mark { color: #666; }
 .warn-mark .mark { color: #f47230; }
 .srcs { color: #666; font-size: 13px; }
 .bars { margin: 10px 0 8px; }
 .row { display: grid; grid-template-columns: minmax(130px,230px) 1fr 142px;
        gap: 14px; align-items: center; padding: 5px 0; }
 .name { font-size: 14.5px; }
 .track { background: #f2f2f2; border-radius: 3px; height: 11px;
          position: relative; }
 .fill { background: #257de0; height: 11px; border-radius: 3px; }
 .row.uncertain .fill { background: repeating-linear-gradient(135deg,
    #257de0 0 5px, #8fbdf0 5px 10px); }
 .row.negative .track { background: repeating-linear-gradient(135deg,
    #f2f2f2 0 5px, #e0e0e0 5px 10px); }
 .row.nonsig .fill { background: #c2c2c2; }
 .row.over .track { background: repeating-linear-gradient(135deg,
    #f2f2f2 0 5px, #e0e0e0 5px 10px); }
 .row.over .fill { background: repeating-linear-gradient(135deg,
    #f47230 0 5px, #f9b183 5px 10px); }
 .pct { font-variant-numeric: tabular-nums; font-size: 14px; text-align: right; }
 .ci { color: #666; font-size: 12px; display: block; }
 .small { color: #666; font-size: 13px; }
 .note { border-left: 3px solid #f47230; padding: 4px 0 4px 14px; color: #666;
         margin: 20px 0; font-size: 14.5px; }
 .note strong { color: #191919; }
 .quiet { border-left: 3px solid #e7e7e7; padding: 4px 0 4px 14px; color: #666;
          margin: 18px 0; font-size: 14px; }
 .modelblock { margin: 0 0 10px; }
 .dead { opacity: 0.55; }
 @media (max-width: 620px) { .row { grid-template-columns: 1fr; gap: 2px; }
   .pct { text-align: left; } .ci { display: inline; margin-left: 8px; } }
"""


def esc(x):
    return html.escape(str(x))


def fmt_p(p):
    """p-values here span 1 to 1e-20, so a fixed number of decimals will not do."""
    if p is None or pd.isna(p):
        return "&ndash;"
    p = float(p)
    if p >= 0.001:
        return f"{p:.3f}"
    mant, exp = f"{p:.1e}".split("e")
    return f"{mant}&times;10<sup>{int(exp)}</sup>"


def read_about(path):
    """Pull the run's settings out of about.txt, if the R step wrote one."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path, encoding="utf-8"):
        m = re.match(r"^([A-Za-z][^:]*):\s*(.+?)\s*$", line)
        if m:
            out[m.group(1).strip().lower()] = m.group(2).strip()
    return out


def source_notes(path):
    """Plain-English description per source, from the setup file's own notes.

    The tables call sources Iran_N and Anatolia_N, which say nothing to anyone
    who has not read the setup file. The file already carries a one-line gloss
    for each, so use it rather than making the reader go and look.
    """
    out = {}
    if not path or not os.path.exists(path):
        return out
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) >= 5 and parts[0].strip() in ("left", "pop", "test"):
            note = parts[4].strip()
            if note and note != "-":
                out[parts[1].strip()] = note.split(";")[0].strip()
    return out


def weight_bars(w, notes=None, dead=False):
    """Bars for one model's source weights, with 95% intervals.

    A weight can come out below zero, which is qpAdm saying the source does not
    belong. A bar cannot be negative, so those rows get a hatched empty track
    and the number says so -- better than clipping it to zero, which would read
    as "contributes nothing" when it actually means "the model is strained".
    """
    rows = []
    for _, r in w.iterrows():
        pct = float(r["weight"]) * 100
        se = float(r["se"]) * 100 if pd.notna(r["se"]) else 0.0
        lo, hi = pct - 1.96 * se, pct + 1.96 * se
        # Three states worth telling apart, in order of how much they matter:
        # a weight below zero (the source does not belong), a weight whose
        # interval still covers zero (it may contribute nothing), and a weight
        # that is merely imprecise. Lumping the middle one in with "wide" would
        # hide the single most useful fact about a source.
        cls, flag = [], ""
        if pct < 0:
            cls.append("negative")
            flag = "below zero"
        elif pct > 100:
            # A bar cannot show 155%, so it clips to full width and then looks
            # like the most confident result on the page -- inside a model that
            # is broken precisely because of this number. Mark it like a
            # negative: the two failures are the same failure.
            cls.append("over")
            flag = "above 100%"
        elif lo <= 0 <= hi:
            cls.append("nonsig")
            flag = "could be zero"
        elif (hi - lo) > max(6.0, abs(pct)):
            cls.append("uncertain")
        shown = max(0.0, min(pct, 100.0))
        tag = f' &middot; {flag}' if flag else ""
        g = (notes or {}).get(r["source"], "")
        gloss = f'<div class="srcs">{esc(g)}</div>' if g else ""
        rows.append(f"""
    <div class="row{(' ' + ' '.join(cls)) if cls else ''}">
      <div class="name">{esc(r['source'])}{gloss}</div>
      <div class="track"><div class="fill" style="width:{shown:.2f}%"></div></div>
      <div class="pct">{pct:.1f}%<span class="ci">{lo:.1f} to {hi:.1f}%{tag}</span></div>
    </div>""")
    return f'<div class="bars{" dead" if dead else ""}">{"".join(rows)}</div>'


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--indir", required=True, help="step 8 output directory")
    ap.add_argument("--out", default="", help="output HTML (default: <indir>/report.html)")
    ap.add_argument("--sample", default="", help="name to show for the genome")
    ap.add_argument("--setup", default="", help="qpAdm setup TSV, for source descriptions")
    a = ap.parse_args()

    mpath = os.path.join(a.indir, "models.tsv")
    if not os.path.exists(mpath):
        sys.exit(f"no models.tsv in {a.indir}; run step 8 first")
    models = pd.read_csv(mpath, sep="\t")
    wpath = os.path.join(a.indir, "weights.tsv")
    weights = pd.read_csv(wpath, sep="\t") if os.path.exists(wpath) else pd.DataFrame()
    about = read_about(os.path.join(a.indir, "about.txt"))
    setup = a.setup or os.path.join(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))),
        "resources", "qpadm", "west_asia.tsv")
    notes = source_notes(setup)
    out_path = a.out or os.path.join(a.indir, "report.html")

    target = a.sample or about.get("target", "one genome")
    nsnp = about.get("snps per pair (mean)", "")
    settings = about.get("maxmiss", "")
    if settings:
        settings = "maxmiss " + " ".join(settings.split())

    # Recomputed here rather than read from the column: an earlier run may have
    # used a looser rule, and re-running step 8 to correct a flag would mean
    # recomputing every f2 block. Same rule as scripts/lib/qpadm_run.R.
    if not weights.empty:
        ok = {}
        for name, w in weights.groupby("model"):
            se = w["se"].fillna(0.0).to_numpy()
            tol = np.minimum(2.0 * se, 0.15)
            v = w["weight"].to_numpy()
            ok[name] = bool(((v >= -tol) & (v <= 1.0 + tol)).all())
        models["weights_in_range"] = models["model"].map(ok).fillna(True)

    models = models.sort_values("p_value", ascending=False, na_position="last")
    inr = models["weights_in_range"].astype(str).str.upper() != "FALSE"
    survived = models[(models["p_value"] >= 0.05) & inr]
    broken = models[(models["p_value"] >= 0.05) & ~inr]
    rejected = models[models["p_value"] < 0.05]

    # ------------------------------------------------------------ the table
    trs = []
    for _, r in models.iterrows():
        p = r["p_value"]
        is_rej = pd.notna(p) and float(p) < 0.05
        inrange = str(r.get("weights_in_range", "")).upper() != "FALSE"
        if is_rej:
            kls, mark, word = "no", "&times;", "rejected"
        elif not inrange:
            kls, mark, word = "warn-mark", "!", "survives, but a weight is out of range"
        else:
            kls, mark, word = "ok", "&check;", "not rejected"
        srcs = str(r.get("left", "")).replace(";", " + ")
        trs.append(f"""
  <tr class="{'rejected' if is_rej else ''}">
    <td class="model"><strong>{esc(r['model'])}</strong>
        <div class="srcs">{esc(srcs)}</div></td>
    <td class="num">{fmt_p(p)}</td>
    <td class="num">{int(r['n_outgroups']) if pd.notna(r.get('n_outgroups')) else '&ndash;'}</td>
    <td class="verdict {kls}"><span class="mark">{mark}</span>{word}</td>
  </tr>""")

    # ----------------------------------------------------------- the weights
    blocks = []
    for _, r in models.iterrows():
        if weights.empty:
            break
        w = weights[weights["model"] == r["model"]]
        if w.empty:
            continue
        p = r["p_value"]
        is_rej = pd.notna(p) and float(p) < 0.05
        inrange = str(r.get("weights_in_range", "")).upper() != "FALSE"
        if is_rej:
            lead = ('<p class="small">This model is rejected, so these numbers '
                    'do not describe anything. They are here only to show what '
                    'a rejected fit looks like.</p>')
        elif not inrange:
            lead = ('<p class="small">A weight falls outside 0&ndash;100% by more '
                    'than two standard errors, which means this model is wrong '
                    'whatever its p-value.</p>')
        else:
            lead = ""
        blocks.append(f"""
<div class="modelblock">
  <h3>{esc(r['model'])} &middot; p = {fmt_p(p)}</h3>
  {lead}
  {weight_bars(w, notes, dead=is_rej)}
</div>""")

    extra = ""
    if len(broken):
        names = ", ".join(esc(x) for x in broken["model"])
        extra = (f" A further {len(broken)} ({names}) clears the p-value but has "
                 "weights far outside 0&ndash;100%, which is a broken fit rather "
                 "than a competing explanation.")
    if len(survived) == 0 and len(broken) == 0:
        headline = ("<strong>Every model was rejected.</strong> None of the "
                    "source sets on offer can produce this genome. That usually "
                    "means a source is missing, or too few SNPs survived the "
                    "missingness filter &mdash; try a looser <code>-x</code>.")
    elif len(survived) == 0:
        headline = ("<strong>No model stands up.</strong> Those not rejected "
                    "outright have weights outside 0&ndash;100%, which fails them "
                    "just as surely." + extra)
    elif len(survived) == 1:
        headline = (f"<strong>One model stands up: "
                    f"{esc(survived.iloc[0]['model'])}</strong> "
                    f"(p = {fmt_p(survived.iloc[0]['p_value'])}). "
                    f"{len(rejected)} of {len(models)} were rejected outright."
                    + extra)
    else:
        headline = (f"<strong>{len(survived)} models stand up.</strong> "
                    f"That is not {len(survived)} answers &mdash; it means the "
                    "data cannot tell them apart. The firm findings are the "
                    f"{len(rejected)} rejections." + extra)

    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>qpAdm model tests</title>
<style>{CSS}</style></head><body>
<h1>qpAdm: which ancient models fit</h1>
<p class="sub">{esc(target)}
  {f"&middot; ~{esc(nsnp)} SNPs per statistic" if nsnp and nsnp != "unknown" else ""}
  {f"&middot; {esc(settings)}" if settings else ""}</p>

<div class="note">{headline}</div>

<p class="lede">Unlike the earlier steps, qpAdm can say no. It compares f4
statistics relating you to a set of outgroups and tests whether <em>any</em>
weighting of the sources reproduces your genome. A model below p = 0.05 is
rejected outright, and its percentages should not be quoted.</p>

<h2>Models tested</h2>
<table>
  <tr><th>Model and sources</th><th style="text-align:right">p-value</th>
      <th style="text-align:right">outgroups</th><th>Verdict</th></tr>
  {''.join(trs)}
</table>

<div class="quiet"><strong>Surviving is not being right.</strong>
p&nbsp;&gt;&nbsp;0.05 means these sources <em>could</em> have produced you, not
that they did. Several incompatible models often survive together. And a weak
outgroup set makes everything look fine &mdash; passing with three outgroups
says far less than passing with eight.</div>

<h2>Source weights</h2>
<p class="small">Bars show each source's share with its 95% interval.
A <strong>grey</strong> bar marked &ldquo;could be zero&rdquo; has an interval
covering zero, so that source may contribute nothing. A <strong>striped</strong>
bar is a positive contribution measured imprecisely. An <strong>orange hatched</strong>
bar is a weight above 100% and a <strong>hatched empty</strong> track is one
below zero &mdash; both mean the model has come apart, not that the source is
strong.</p>
{''.join(blocks) if blocks else '<p class="small">No weights were written.</p>'}

<div class="note"><strong>These are not percentages of your ancestors.</strong>
Each weight is the share of your genome best explained by a population standing
in for a long-vanished group, measured on a few hundred thousand sites. The
sources are themselves mixtures, and ancient DNA is sparse. Treat the ordering
and the rejections as the result; treat the decimals as approximate.</div>

<p class="small">Computed with ADMIXTOOLS2. Setup, including why particular
outgroups are excluded, is in <code>resources/qpadm/</code>.</p>
</body></html>
"""
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(doc)
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
