#!/usr/bin/env python3
"""Turn RFMix segment calls into a readable report.

The point of local ancestry is not the percentages -- earlier steps already
give those, from more markers and with better-behaved statistics. The point is
the segments: how long they are and where they sit.

Segment length dates admixture. An ancestry inherited from one recent ancestor
arrives in a few long blocks, because few meioses have had the chance to cut
them. Ancient gene flow arrives as many short fragments. The genome-wide
percentage is the same either way, so only the lengths can tell a
great-grandparent from a migration a hundred generations back. The report
leads with that, and shows the generations implied by the mean block length.

It also refuses to present every label as equally solid. Measured accuracy per
group is read from resources/rfmix/accuracy.tsv and shown beside each one;
groups that scored badly on simulated genomes are marked, because a confident
colour is otherwise indistinguishable from a reliable one.

Run with -I so a file beside the data cannot shadow an import.
"""

from __future__ import annotations

import argparse
import collections
import html
import os
import sys

# Categorical slots stepped for a dark surface, in a fixed order. Checked with
# the palette validator against this report's card colour (#131b2b): lightness
# band, chroma floor, CVD separation, normal-vision floor and contrast all pass
# on the adjacent pairlist, which is the one the composition bar uses.
SLOTS = ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23",
         "#9887ef", "#eb6263"]
# Fixed per ancestry, so a colour never changes meaning between runs or
# between people.
ORDER = ["EastAsia", "MiddleEast", "Europe", "SouthAsia", "Africa", "Indus"]

# Readable names. The group codes are panel labels, not how anyone speaks.
NICE = {
    "EastAsia": "East Asian",
    "MiddleEast": "Middle Eastern",
    "Europe": "European",
    "SouthAsia": "South Asian",
    "Africa": "African",
    "Indus": "Indus / Baloch",
}

# A label whose measured recall is below this is not reported as fact.
RELIABLE = 0.70


def plural(n, word):
    if n == 1:
        return f"{n} {word}"
    # "ancestry" -> "ancestries", not "ancestrys"
    if word.endswith("y") and word[-2:-1] not in "aeiou":
        return f"{n} {word[:-1]}ies"
    return f"{n} {word}s"


def log(msg):
    print(f"[report] {msg}", flush=True)


def read_accuracy(path):
    acc = {}
    if not path or not os.path.exists(path):
        return acc
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) >= 2:
            try:
                acc[f[0]] = (float(f[1]), f[2] if len(f) > 2 else "-")
            except ValueError:
                pass
    return acc


def read_msp(path):
    """(code -> name, {sample: [(chrom, spos, epos, scm, ecm, a, b)]})"""
    codes = {}
    with open(path, encoding="utf-8") as fh:
        for tok in fh.readline().replace("#", "").split():
            if "=" in tok:
                name, val = tok.split("=")
                codes[int(val)] = name
        # Tabs, not whitespace: the sixth column is spelled "n snps", with a
        # space in it, so a whitespace split shifts every sample column one
        # place past where it sits in the data rows.
        cols = [c.strip() for c in fh.readline().lstrip("#").rstrip("\n").split("\t")]
        order = []
        for i, name in enumerate(cols):
            if i >= 6 and "." in name:
                base, hap = name.rsplit(".", 1)
                if hap == "0":
                    order.append(base)
        out = {s: [] for s in order}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, s, e = f[0], int(f[1]), int(f[2])
            scm, ecm = float(f[3]), float(f[4])
            for j, sample in enumerate(order):
                a, b = 6 + 2 * j, 7 + 2 * j
                if b < len(f):
                    out[sample].append((chrom, s, e, scm, ecm, int(f[a]), int(f[b])))
    return codes, out


def merge_runs(segs, hap):
    """Collapse consecutive windows with the same call into real blocks.

    RFMix emits one row per CRF window, so a single inherited block comes back
    as a run of identical windows. Block length is the whole point here, so the
    runs have to be joined before anything is measured.
    """
    out = []
    for chrom, s, e, scm, ecm, a, b in segs:
        code = a if hap == 0 else b
        if out and out[-1][0] == chrom and out[-1][5] == code:
            prev = out[-1]
            out[-1] = (chrom, prev[1], e, prev[3], ecm, code)
        else:
            out.append((chrom, s, e, scm, ecm, code))
    return out


CSS = """
*{box-sizing:border-box}
body{margin:0;background:radial-gradient(ellipse at 75% 0,#1c1c36,transparent 49%),#0b101d;color:#f6f5fc;font:15px/1.5 system-ui,sans-serif;min-height:100vh;--line:#ffffff1c;--mut:#a6b1c8;--lil:#c5afff}
header,nav,.flex,.row,.brand,.legend{display:flex;align-items:center;gap:12px}
header,main,footer{width:min(92%,1280px);margin:auto}
header{height:80px;border-bottom:1px solid var(--line)}
.brand{font:25px Georgia;letter-spacing:-1px;margin-right:auto}
.brand svg{color:var(--lil);width:37px;height:40px}
svg.icon{width:19px;height:19px;fill:none;stroke:currentColor;stroke-width:1.6;stroke-linecap:round;stroke-linejoin:round;flex:none}
.badge,.eyebrow,.tag{font:11px ui-monospace,monospace;text-transform:uppercase;letter-spacing:1.6px}
.badge{padding:7px 11px;background:#ffca7410;color:#ffd39b;border:1px solid #ffc07438;border-radius:30px;letter-spacing:1px}
.intro{padding:38px 0 21px;justify-content:space-between}
.eyebrow{color:var(--lil)}
h1,h2,h3{font:normal 64px/1.12 Georgia,serif;letter-spacing:-2.5px;margin:9px 0}
i{color:var(--lil)}
h2{font-size:32px;letter-spacing:-1px;margin:0}
h3{font-size:23px;letter-spacing:-.5px;margin:0}
p{margin:6px 0;color:var(--mut)}
nav{border-bottom:1px solid var(--line);gap:32px;margin-bottom:25px}
.card{background:#131b2b;border:1px solid var(--line);border-radius:20px;overflow:hidden;padding:26px;min-width:0;margin-bottom:20px}
.split{justify-content:space-between}
.mut,small,footer{font-size:13px;color:var(--mut)}
.bar,.track{display:flex;gap:3px;height:13px;border-radius:6px;overflow:hidden;margin:22px 0 12px}
.bar div{min-width:2px}
.dot{display:inline-block;width:11px;height:11px;border-radius:50%;background:var(--c);flex:none}
.row{width:100%;padding:15px 0;border-bottom:1px solid var(--line);text-align:left}
.row:last-child{border-bottom:none}
.row b{margin-left:auto;font-weight:550;font-variant-numeric:tabular-nums}
.row .meta{color:var(--mut);font-size:13px;font-variant-numeric:tabular-nums;white-space:nowrap}
.note{font-size:13px;color:var(--mut);margin-top:18px}
.link{font-size:14px;color:var(--lil);padding:6px 0}
.legend{flex-wrap:wrap;gap:10px 22px;margin:18px 0 0}
.lg{display:flex;align-items:center;gap:7px;font-size:13px;color:#bec7db}
.facet{margin:0 0 24px}
.facet:last-child{margin-bottom:0}
.fhead{display:flex;align-items:baseline;gap:10px;margin:0 0 10px;flex-wrap:wrap}
.fmeta{color:var(--mut);font-size:13px;font-variant-numeric:tabular-nums}
.chrow{display:flex;align-items:center;gap:10px;margin:3px 0}
.clab{width:30px;text-align:right;font:11px ui-monospace,monospace;color:var(--mut)}
.cp{flex:1;height:15px;display:block}
table{border-collapse:collapse;width:100%;font-size:14px;margin-top:6px}
th{text-align:left;font:11px ui-monospace,monospace;text-transform:uppercase;letter-spacing:1.6px;color:var(--mut);border-bottom:1px solid var(--line);padding:0 10px 10px;font-weight:400}
td{padding:13px 10px;border-bottom:1px solid var(--line);vertical-align:middle}
tr:last-child td{border-bottom:none}
td.num{text-align:right;font-variant-numeric:tabular-nums}
footer{padding:30px 0 60px}
@media(max-width:700px){h1{font-size:40px;letter-spacing:-1.6px}h2{font-size:25px}.card{padding:18px}}
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--indir", required=True, help="directory of chr*.msp.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", required=True, help="exactly as in the .msp files")
    ap.add_argument("--accuracy", default="")
    ap.add_argument("--title", default="Local ancestry")
    a = ap.parse_args()

    if not a.accuracy:
        here = os.path.dirname(os.path.abspath(__file__))
        a.accuracy = os.path.join(os.path.dirname(os.path.dirname(here)),
                                  "resources", "rfmix", "accuracy.tsv")
    acc = read_accuracy(a.accuracy)

    files = sorted((f for f in os.listdir(a.indir) if f.endswith(".msp.tsv")),
                   key=lambda f: int("".join(ch for ch in f.split(".")[0]
                                             if ch.isdigit()) or 0))
    if not files:
        sys.exit(f"no chr*.msp.tsv in {a.indir}")

    codes = {}
    per_hap = {0: [], 1: []}
    for fn in files:
        c, samples = read_msp(os.path.join(a.indir, fn))
        codes.update(c)
        # Never fall back on whoever is in the file: that would put one
        # person's ancestry under another's name.
        if a.sample not in samples:
            sys.exit(f"ERROR: {fn} does not hold sample {a.sample}. It holds: {', '.join(samples) or 'nobody'}")
        for hap in (0, 1):
            per_hap[hap] += merge_runs(samples[a.sample], hap)
    sample_name = a.sample
    n_blocks = len(per_hap[0]) + len(per_hap[1])
    log(f'{plural(len(files), "chromosome")}, {plural(n_blocks, "merged block")}')

    # Genetic length, not physical: recombination is what cut these blocks, so
    # centimorgans are the honest unit for "how much".
    total_cm = collections.Counter()
    lengths = collections.defaultdict(list)
    for hap in (0, 1):
        for chrom, s, e, scm, ecm, code in per_hap[hap]:
            nm = codes.get(code, str(code))
            span = max(ecm - scm, 0.0)
            total_cm[nm] += span
            if span > 0:
                lengths[nm].append(span)
    grand = sum(total_cm.values())
    if grand <= 0:
        sys.exit("blocks carry no genetic length; is the genetic map right?")

    rows = []
    for nm, cm in total_cm.most_common():
        ls = lengths[nm]
        mean_cm = sum(ls) / len(ls) if ls else 0.0
        # Under the standard model a block of ancestry survives g generations
        # with expected length 100/g cM, so g ~ 100 / mean length.
        gens = 100.0 / mean_cm if mean_cm > 0 else float("nan")
        recall, confused = acc.get(nm, (None, ""))
        rows.append((nm, 100.0 * cm / grand, cm, len(ls), mean_cm,
                     max(ls) if ls else 0.0, gens, recall, confused))

    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "segments.tsv"), "w", encoding="utf-8") as fh:
        fh.write("ancestry\tpercent_cm\ttotal_cM\tn_blocks\tmean_cM\t"
                 "longest_cM\timplied_generations\tmeasured_recall\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]:.2f}\t{r[2]:.1f}\t{r[3]}\t{r[4]:.2f}\t"
                     f"{r[5]:.1f}\t{r[6]:.1f}\t"
                     f"{'' if r[7] is None else f'{r[7]:.3f}'}\n")

    order = [r[0] for r in rows]
    colour = {n: SLOTS[(ORDER.index(n) if n in ORDER else i) % len(SLOTS)]
              for i, n in enumerate(order)}
    nice = {n: NICE.get(n, n) for n in order}

    # ------------------------------------------------------------- bar + rows
    bar = "".join(
        f'<div style="flex:{max(r[1], 0.25):.3f};background:{colour[r[0]]}" '
        f'title="{html.escape(nice[r[0]])} {r[1]:.1f}%"></div>' for r in rows)

    listing = []
    for nm, pct, cm, n, mean_cm, longest, gens, recall, conf in rows:
        weak = recall is not None and recall < RELIABLE
        pill = ('<span class="badge">unreliable</span>' if weak else "")
        listing.append(f"""
        <div class="row" style="--c:{colour[nm]}">
          <span class="dot"></span>
          <span>{html.escape(nice[nm])}</span>
          {pill}
          <span class="meta">{plural(n, "block")}</span>
          <b>{pct:.1f}%</b>
        </div>""")

    # ------------------------------------------------------------- table
    trows = []
    for nm, pct, cm, n, mean_cm, longest, gens, recall, conf in rows:
        weak = recall is not None and recall < RELIABLE
        if recall is None:
            rel = "<span class='mut'>not measured</span>"
        elif weak:
            # The accuracy file stores panel codes; show the readable names.
            pretty = ", ".join(NICE.get(c.strip(), c.strip())
                               for c in conf.split(",") if c.strip() and c.strip() != "-")
            rel = (f"<span style='color:#ffd39b'>{recall * 100:.0f}% &mdash; "
                   f"confused with {html.escape(pretty or 'other groups')}</span>")
        else:
            rel = f"<span class='mut'>{recall * 100:.0f}% accurate</span>"
        trows.append(f"""
        <tr>
          <td><span class="dot" style="--c:{colour[nm]}"></span>
              &nbsp;{html.escape(nice[nm])}</td>
          <td class="num">{n}</td>
          <td class="num">{mean_cm:.1f}</td>
          <td class="num">{longest:.0f}</td>
          <td class="num">{gens:.0f}</td>
          <td>{rel}</td>
        </tr>""")

    # ------------------------------------------------------------- painting
    by_chrom = collections.defaultdict(lambda: {0: [], 1: []})
    for hap in (0, 1):
        for chrom, s_, e_, scm, ecm, code in per_hap[hap]:
            by_chrom[chrom][hap].append((scm, ecm, code))
    chrom_order = sorted(by_chrom,
                         key=lambda c: int("".join(ch for ch in c
                                                   if ch.isdigit()) or 0))
    max_cm = max((max((x[1] for x in v[0] + v[1]), default=0.0)
                  for v in by_chrom.values()), default=1.0) or 1.0

    facets = []
    for nm, pct, cm, n, mean_cm, longest, gens, recall, conf in rows:
        weak = recall is not None and recall < RELIABLE
        tracks = []
        for chrom in chrom_order:
            svg = []
            for hap in (0, 1):
                y = 1 + hap * 7
                svg.append(f'<rect x="0" y="{y}" width="100%" height="5.5" '
                           f'rx="1.5" fill="#ffffff12"/>')
                for scm, ecm, code in sorted(by_chrom[chrom][hap]):
                    if codes.get(code) != nm:
                        continue
                    x = 100.0 * scm / max_cm
                    w = max(100.0 * (ecm - scm) / max_cm, 0.12)
                    svg.append(
                        f'<rect x="{x:.3f}%" y="{y}" width="{w:.3f}%" '
                        f'height="5.5" rx="1.5" fill="{colour[nm]}">'
                        f'<title>chr{html.escape(chrom)} &middot; '
                        f'{html.escape(nice[nm])} &middot; {ecm - scm:.1f} cM'
                        f'</title></rect>')
            tracks.append(
                f'<div class="chrow"><div class="clab">{html.escape(chrom)}</div>'
                f'<svg viewBox="0 0 100 14" preserveAspectRatio="none" class="cp">'
                f'{"".join(svg)}</svg></div>')
        facets.append(f"""
      <div class="facet">
        <div class="fhead">
          <span class="dot" style="--c:{colour[nm]}"></span>
          <h3>{html.escape(nice[nm])}</h3>
          <span class="fmeta">{pct:.1f}% &middot; {plural(n, "block")} &middot;
            longest {longest:.0f} cM</span>
          {'<span class="badge">unreliable</span>' if weak else ''}
        </div>
        {''.join(tracks)}
      </div>""")

    legend = "".join(
        f'<span class="lg"><span class="dot" style="--c:{colour[n]}"></span>'
        f'{html.escape(nice[n])}</span>' for n in order)

    # Mean block length is bounded by the chromosomes present, so with only a
    # few of them the "generations" figure is an artefact of how much genome
    # was looked at rather than of when the mixing happened.
    thin = len(files) < 12 or n_blocks < 40
    thin_note = ""
    if thin:
        thin_note = f"""
  <section class="card" style="border-color:#ffc07438">
    <div class="flex split">
      <h2>Not enough genome yet</h2>
      <span class="badge">partial run</span>
    </div>
    <p>This report covers {plural(len(files), "chromosome")} and
       {plural(n_blocks, "block")}. That is enough to show the pipeline works,
       and not nearly enough to read ancestry proportions or dates from: a
       single long block can move a percentage by tens of points, and mean
       block length is capped by the chromosomes actually present, so the
       generations column below reflects how much genome was looked at rather
       than when any mixing happened. An ancestry missing here may simply sit
       on a chromosome that has not been run.</p>
    <p class="note">Run <code>scripts/10_prepare_local_ref.sh</code> for all
       autosomes, then step 11 again, before taking any number on this page
       seriously.</p>
  </section>"""

    longest_row = max(rows, key=lambda r: r[5]) if rows else None
    lead = ""
    if longest_row and longest_row[5] > 0:
        lead = (f"Your longest unbroken block is <strong>{longest_row[5]:.0f} cM</strong> "
                f"of {html.escape(nice[longest_row[0]])} ancestry.")

    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(a.title)}</title>
<style>{CSS}</style></head><body>
<header>
  <div class="brand">
    <svg viewBox="0 0 40 44" fill="none" stroke="currentColor" stroke-width="2"
         stroke-linecap="round"><path d="M11 3c0 10 18 12 18 22S11 37 11 41"/>
      <path d="M29 3c0 10-18 12-18 22s18 6 18 16"/><path d="M13 11h14M13 33h14"/></svg>
    Genome
  </div>
  <span class="eyebrow">Step 11</span>
</header>
<main>
  <div class="intro">
    <div>
      <div class="eyebrow">Local ancestry</div>
      <h1>Where your ancestry<br>sits on the <i>chromosome</i></h1>
      <p>{html.escape(str(sample_name))} &middot;
         {plural(len(files), "chromosome")} &middot;
         {plural(n_blocks, "ancestry block")}</p>
    </div>
  </div>

  {thin_note}

  <section class="card">
    <div class="flex split">
      <h2>Composition</h2>
      <small>{plural(len(rows), "ancestry")}</small>
    </div>
    <div class="bar">{bar}</div>
    <small>share of total genetic length</small>
    {''.join(listing)}
    <div class="note">Percentages here are shares of genetic length
      (centimorgans), not base pairs &mdash; recombination is what cut these
      blocks, so that is the unit they live in. Earlier steps estimate
      genome-wide proportions more precisely; what this step adds is
      <em>where</em>.</div>
  </section>

  <section class="card">
    <div class="flex split">
      <h2>How old is each ancestry?</h2>
      <span class="badge">block length = time</span>
    </div>
    <p>{lead} A few long blocks mean a recent ancestor, because few generations
       of recombination have had the chance to cut them up. Many short ones mean
       old, gradual mixing. The same percentage can mean either, so the lengths
       carry the history that the percentage cannot.</p>
    <table>
      <tr><th>Ancestry</th><th>Blocks</th><th>Mean cM</th><th>Longest</th>
          <th>Gens</th><th>Reliability</th></tr>
      {''.join(trows)}
    </table>
    <div class="note">"Gens" converts mean block length into roughly how many
      generations ago that ancestry entered the line, assuming it arrived all at
      once. For old or repeated gene flow that is a floor, not a date.
      Reliability is measured, not claimed: each figure comes from calling
      simulated genomes whose true ancestry was known in advance.</div>
  </section>

  <section class="card">
    <div class="flex split">
      <h2>Painted chromosomes</h2>
      <small>two rows per chromosome, one per inherited copy</small>
    </div>
    <p>One track per ancestry, each read against empty grey rather than against
       five other colours &mdash; six ancestries cannot be told apart reliably by
       hue alone. Drawn to genetic scale; hover a block for its length.</p>
    <div style="margin-top:22px">{''.join(facets)}</div>
    <div class="legend">{legend}</div>
  </section>

  <section class="card">
    <h2>What this cannot tell you</h2>
    <p>The reference panel has no Iranian samples at all, and only 15 Adygei, so
       Caucasus and Iranian ancestry cannot be labelled as such. Segments that
       really came from there are forced into whichever group sits nearest,
       usually Middle Eastern or European. Any ancestry marked
       <span class="badge">unreliable</span> should be read as "somewhere in
       this part of the world", not as the name given.</p>
  </section>

</main>
<footer>Generated by step 11 of my-genome-pipeline &middot; RFMix segment calls,
  balanced reference, accuracy measured on simulated genomes.</footer>
</body></html>"""

    out_html = os.path.join(a.out, "report.html")
    with open(out_html, "w", encoding="utf-8") as fh:
        fh.write(doc)
    log(f"wrote {out_html}")

    print()
    print(f"  {'ancestry':16s} {'share':>7s} {'blocks':>7s} {'mean cM':>8s} {'gens':>5s}")
    for nm, pct, cm, n, mean_cm, longest, gens, recall, conf in rows:
        mark = "  (unreliable)" if recall is not None and recall < RELIABLE else ""
        print(f"  {nice[nm]:16s} {pct:6.1f}% {n:7d} {mean_cm:8.1f} {gens:5.0f}{mark}")


if __name__ == "__main__":
    main()
