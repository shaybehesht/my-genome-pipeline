#!/usr/bin/env python3
"""One page combining the global, regional and deep ancestry results.

Reads whichever of the three result folders exist and writes a single
self-contained HTML file: percentage breakdowns, a map of the reference
populations your genome is closest to, and the PCA figures from each step.

Every number comes from the step that produced it; nothing is recomputed here.
"""

from __future__ import annotations

import argparse
import base64
import datetime as dt
import html
import json
import os
import sys
from collections import Counter

import pandas as pd

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2 = "#191919", "#666666"
GRID, CONTEXT = "#e7e7e7", "#c2c2c2"
LAND = "#efefef"
LAND_EDGE = "#dcdcdc"


def log(msg):
    print(f"[report] {msg}", file=sys.stderr, flush=True)


def read_tsv(path):
    return pd.read_csv(path, sep="\t") if os.path.exists(path) else None


def esc(x):
    return html.escape(str(x))


# ----------------------------------------------------------------- layers


def load_layer(d, kind):
    """Collect what a results folder offers. Returns None if there is nothing."""
    if not d or not os.path.isdir(d):
        return None
    if kind == "deep":
        props = read_tsv(os.path.join(d, "deep_proportions.tsv"))
        nearest = read_tsv(os.path.join(d, "nearest_sources.tsv"))
        if props is None:
            return None
        props = props.rename(columns={"source": "name", "category": "parent"})
        nearest = nearest.rename(columns={"source": "population"}) if nearest is not None else None
    else:
        props = read_tsv(os.path.join(d, "ancestry_proportions.tsv"))
        nearest = read_tsv(os.path.join(d, "nearest_populations.tsv"))
        if props is None:
            return None
        props = props.rename(columns={"group": "name"})
        props["parent"] = ""
    info = {}
    j = os.path.join(d, "results.json")
    if os.path.exists(j):
        with open(j, encoding="utf-8") as fh:
            info = json.load(fh)
    figs = [f for f in sorted(os.listdir(d)) if f.startswith("fig_") and f.endswith(".png")]
    return {"dir": d, "kind": kind, "props": props, "nearest": nearest,
            "info": info, "figs": figs,
            "probs": read_tsv(os.path.join(d, "group_probabilities.tsv")),
            "matching": read_tsv(os.path.join(d, "site_matching.tsv"))}


def population_places(panel_dirs):
    """population -> (lat, lon, locality, country, region, n) from selection.tsv."""
    places = {}
    for pdir in panel_dirs:
        if not pdir:
            continue
        sel = None
        for cand in (os.path.join(pdir, "selection.tsv"),
                     os.path.join(pdir, "prepared", "selection.tsv"),
                     os.path.join(os.path.dirname(pdir), "selection.tsv")):
            if os.path.exists(cand):
                sel = pd.read_csv(cand, sep="\t", dtype=str)
                break
        if sel is None or "latitude" not in sel.columns:
            continue
        for label, grp in sel.groupby("label"):
            lat = pd.to_numeric(grp["latitude"], errors="coerce").dropna()
            lon = pd.to_numeric(grp["longitude"], errors="coerce").dropna()
            if lat.empty or lon.empty:
                continue
            locs = [x for x in grp.get("locality", pd.Series(dtype=str)).fillna("")
                    if x and x not in ("..", "-")]
            countries = [x for x in grp.get("country", pd.Series(dtype=str)).fillna("")
                         if x and x not in ("..", "-")]
            dates = pd.to_numeric(grp.get("date_bp", pd.Series(dtype=str)),
                                  errors="coerce").dropna()
            places[label] = {
                "lat": float(lat.median()), "lon": float(lon.median()),
                "locality": Counter(locs).most_common(1)[0][0] if locs else "",
                "country": Counter(countries).most_common(1)[0][0] if countries else "",
                "region": grp["region"].iloc[0] if "region" in grp.columns else "",
                "n": int(len(grp)),
                "date_bp": int(dates.median()) if len(dates) else 0,
            }
    return places


# -------------------------------------------------------------------- map


def svg_map(pins, world_path, width=940, height=470):
    """Equirectangular SVG map cropped to the pins."""
    if not pins:
        return ""
    with open(world_path, encoding="utf-8") as fh:
        rings = json.load(fh)["rings"]

    focus = [p for p in pins if p["weight"] > 0.005 or p.get("top")]
    if len(focus) < 3:
        focus = pins
    lons = [p["lon"] for p in focus]
    lats = [p["lat"] for p in focus]
    pad_x = max(9.0, (max(lons) - min(lons)) * 0.10)
    pad_y = max(7.0, (max(lats) - min(lats)) * 0.14)
    lon0, lon1 = max(-180.0, min(lons) - pad_x), min(180.0, max(lons) + pad_x)
    lat0, lat1 = max(-85.0, min(lats) - pad_y), min(85.0, max(lats) + pad_y)
    # Keep the aspect ratio honest at this latitude.
    span_x, span_y = lon1 - lon0, lat1 - lat0
    want = (width / height) * (span_y / max(span_x, 1e-6))
    if want > 1:
        extra = span_x * (want - 1) / 2
        lon0, lon1 = max(-180.0, lon0 - extra), min(180.0, lon1 + extra)
    else:
        extra = span_y * (1 / max(want, 1e-6) - 1) / 2
        lat0, lat1 = max(-85.0, lat0 - extra), min(85.0, lat1 + extra)
    span_x, span_y = lon1 - lon0, lat1 - lat0

    def X(lon):
        return (lon - lon0) / span_x * width

    def Y(lat):
        return (lat1 - lat) / span_y * height

    parts = [f'<svg viewBox="0 0 {width} {height}" width="100%" '
             f'xmlns="http://www.w3.org/2000/svg" role="img" '
             f'aria-label="Map of the reference populations closest to this genome">',
             f'<rect width="{width}" height="{height}" fill="white"/>']
    for ring in rings:
        xs = [pt[0] for pt in ring]
        if max(xs) < lon0 - 5 or min(xs) > lon1 + 5:
            continue
        ys = [pt[1] for pt in ring]
        if max(ys) < lat0 - 5 or min(ys) > lat1 + 5:
            continue
        pts = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in ring)
        parts.append(f'<polygon points="{pts}" fill="{LAND}" stroke="{LAND_EDGE}" '
                     f'stroke-width="0.8"/>')
    # Graticule every 10 degrees.
    g = 10
    for lon in range(int(lon0 // g * g), int(lon1) + g, g):
        if lon0 <= lon <= lon1:
            parts.append(f'<line x1="{X(lon):.1f}" y1="0" x2="{X(lon):.1f}" '
                         f'y2="{height}" stroke="{GRID}" stroke-width="0.6"/>')
    for lat in range(int(lat0 // g * g), int(lat1) + g, g):
        if lat0 <= lat <= lat1:
            parts.append(f'<line x1="0" y1="{Y(lat):.1f}" x2="{width}" '
                         f'y2="{Y(lat):.1f}" stroke="{GRID}" stroke-width="0.6"/>')

    visible = [p for p in pins if lon0 - 1 <= p["lon"] <= lon1 + 1
               and lat0 - 1 <= p["lat"] <= lat1 + 1]
    ranked = sorted(visible, key=lambda p: (not p.get("top"), -p["weight"]))
    for p in ranked:
        x, y = X(p["lon"]), Y(p["lat"])
        r = 3.2 + 9.5 * (p["weight"] ** 0.75)
        if p.get("top"):
            r = max(r, 7.5)
        colour = ORANGE if p.get("top") else BLUE
        op = 0.85 if p["weight"] > 0 else 0.30
        title = p["label"]
        if p.get("place"):
            title += f" — {p['place']}"
        if p.get("region_share", 0) > 0:
            title += (f" · {p.get('region','its region')} "
                      f"{p['region_share']*100:.1f}% of the mixture")
        if p.get("top"):
            title += " · among your closest matches"
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{colour}" '
            f'fill-opacity="{op}" stroke="white" stroke-width="1.4">'
            f'<title>{esc(title)}</title></circle>')
    # Label only the few that matter, so the map stays readable.
    # Label only the closest matches, and only where a label fits: a crowded
    # region is better read from the hover text than from overlapping names.
    placed = []
    for p in [q for q in ranked if q.get("top")][:6]:
        x, y = X(p["lon"]), Y(p["lat"])
        if any(abs(x - px) < 120 and abs(y - py) < 26 for px, py in placed):
            continue
        placed.append((x, y))
        label = p["label"]
        anchor = "end" if x > width - 150 else "start"
        dx = -11 if anchor == "end" else 11
        parts.append(
            f'<text x="{x + dx:.1f}" y="{y + 4:.1f}" text-anchor="{anchor}" '
            f'font-size="12" fill="{INK}" paint-order="stroke" stroke="white" '
            f'stroke-width="3" stroke-linejoin="round">{esc(label)}</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def build_pins(layer, places, nearest_names):
    """One pin per reference population.

    Size shows the share estimated for that population's whole region, not a
    share invented for the population itself: the model works at region level,
    and splitting a region's percentage between its populations would read as
    a precision the estimate does not have.
    """
    weights = {}
    if layer is not None:
        for _, r in layer["props"].iterrows():
            weights[r["name"]] = float(r["proportion"])
    pins = []
    for label, pl in places.items():
        region = pl.get("region", "")
        share = weights.get(label, weights.get(region, 0.0))
        share = max(0.0, min(1.0, share))
        place = ", ".join(x for x in (pl["locality"], pl["country"]) if x)
        pins.append({"label": label, "lat": pl["lat"], "lon": pl["lon"],
                     "weight": share, "region_share": share, "region": region,
                     "place": place, "top": label in nearest_names})
    return pins


# ------------------------------------------------------------------- html


def bars(df, name_col="name", top_n=None, note=""):
    d = df.sort_values("proportion", ascending=False)
    if top_n:
        d = d.head(top_n)
    rows = []
    for _, r in d.iterrows():
        pct = float(r["proportion"]) * 100
        lo = float(r.get("ci_low", float("nan"))) * 100
        hi = float(r.get("ci_high", float("nan"))) * 100
        if pct < 0.05:
            continue
        ci = "" if pd.isna(lo) else f'<span class="ci">{lo:.1f}–{hi:.1f}%</span>'
        rows.append(f"""
      <div class="row">
        <div class="name">{esc(r[name_col])}</div>
        <div class="track"><div class="fill" style="width:{min(pct,100):.2f}%"></div></div>
        <div class="pct">{pct:.1f}%{ci}</div>
      </div>""")
    if not rows:
        rows.append('<div class="row"><div class="name">nothing above 0.05%</div></div>')
    return f'<div class="bars">{"".join(rows)}</div>' + (
        f'<p class="small">{note}</p>' if note else "")


def nearest_table(df, cols, caption):
    if df is None or df.empty:
        return ""
    d = df.head(10)
    head = "".join(f"<th>{esc(c)}</th>" for c in cols)
    body = "".join(
        "<tr>" + "".join(f"<td>{esc(round(r[c], 4) if isinstance(r[c], float) else r[c])}</td>"
                         for c in cols) + "</tr>"
        for _, r in d.iterrows())
    return f'<p class="small">{caption}</p><table><tr>{head}</tr>{body}</table>'


def embed(path):
    with open(path, "rb") as fh:
        return "data:image/png;base64," + base64.b64encode(fh.read()).decode("ascii")


def figures(layer, titles):
    out = []
    for f in layer["figs"]:
        t = titles.get(f, f.replace("fig_", "").replace(".png", "").replace("_", " "))
        out.append(f'<figure><img src="{embed(os.path.join(layer["dir"], f))}" '
                   f'alt="{esc(t)}"><figcaption>{esc(t)}</figcaption></figure>')
    return "".join(out)


FIG_TITLES = {
    "fig_pca_global.png": "Global PCA: you against every reference population",
    "fig_pca_groups.png": "Global PCA, one panel per reference group",
    "fig_pca_zoom.png": "Zoomed PCA: your closest populations",
    "fig_proportions.png": "Estimated proportions with 95% intervals",
    "fig_pca_deep.png": "Ancient sources and you, on present-day axes",
    "fig_deep_proportions.png": "Ancient source proportions with 95% intervals",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--global-dir", dest="global_dir")
    ap.add_argument("--regional-dir", dest="regional_dir")
    ap.add_argument("--deep-dir", dest="deep_dir")
    ap.add_argument("--panel", action="append", default=[],
                    help="panel folder with selection.tsv, for map coordinates "
                         "(repeatable)")
    ap.add_argument("--world", default=None, help="world_land.json")
    ap.add_argument("--sample", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    world = a.world or os.path.join(os.path.dirname(here), "..", "resources",
                                    "world_land.json")
    world = os.path.normpath(world)

    glob = load_layer(a.global_dir, "global")
    reg = load_layer(a.regional_dir, "regional")
    deep = load_layer(a.deep_dir, "deep")
    if not any((glob, reg, deep)):
        sys.exit("ERROR: none of the result folders given hold ancestry results")
    log("layers: " + ", ".join(k for k, v in
                               (("global", glob), ("regional", reg), ("deep", deep)) if v))

    places = population_places(a.panel)
    log(f"{len(places)} reference populations have coordinates")

    nearest_names = set()
    best = None
    source_layer = reg or glob
    if source_layer and source_layer["nearest"] is not None:
        nn = source_layer["nearest"]
        col = "population" if "population" in nn.columns else nn.columns[1]
        nearest_names = set(nn[col].head(5))
        best = nn.iloc[0]

    pins = build_pins(source_layer, places, nearest_names)
    map_svg = svg_map(pins, world) if (pins and os.path.exists(world)) else ""
    if not map_svg:
        log("no map drawn (no coordinates, or world_land.json missing)")

    # ---- hero
    hero = ""
    if best is not None:
        bl = best[col] if col in best else ""
        pl = places.get(bl, {})
        where = ", ".join(x for x in (pl.get("locality", ""), pl.get("country", "")) if x)
        hero = (f'<p class="hero">Closest reference population: '
                f'<strong>{esc(bl)}</strong>'
                + (f' <span class="where">{esc(where)}</span>' if where else "") + "</p>")

    sections = []
    if glob:
        sections.append(f"""
<section id="global">
  <h2>Global ancestry</h2>
  <p class="lede">Your genome against reference populations worldwide, at
     continental resolution.</p>
  {bars(glob["props"])}
  {nearest_table(glob["nearest"], [c for c in ("group", "population", "distance")
                                   if glob["nearest"] is not None
                                   and c in glob["nearest"].columns],
                 "Closest reference populations, by distance in PC space.")}
  {figures(glob, FIG_TITLES)}
</section>""")
    if reg:
        sections.append(f"""
<section id="regional">
  <h2>Regional ancestry</h2>
  <p class="lede">The same analysis against a panel built for one region, where
     the populations are named at country and province level.</p>
  {bars(reg["props"])}
  {nearest_table(reg["nearest"], [c for c in ("group", "population", "distance")
                                  if reg["nearest"] is not None
                                  and c in reg["nearest"].columns],
                 "Closest reference populations, by distance in PC space.")}
  {figures(reg, FIG_TITLES)}
</section>""")
    if deep:
        out_share = float(deep["props"].loc[
            deep["props"]["parent"] == "Outgroup", "proportion"].sum())
        if out_share > 0.05:
            fit = (f'<p class="warn"><strong>This model fits poorly.</strong> The '
                   f'outgroups took {out_share*100:.1f}% of the mixture. They are '
                   "there to absorb ancestry the listed sources cannot explain, so "
                   "unless you expect East Asian or African ancestry, a share this "
                   "large means the sources that matter for you are missing from "
                   "the list and every percentage below is distorted. Change the "
                   "source list rather than reading these numbers.</p>")
        else:
            fit = (f'<p class="small">Model fit: the outgroups took '
                   f'{out_share*100:.1f}% of the mixture. Low is what a usable fit '
                   "looks like — the listed sources explain the genotypes without "
                   "much help from them.</p>")
        sections.append(f"""
<section id="deep">
  <h2>Deep ancestry</h2>
  <p class="lede">Your genome modelled as a mixture of ancient populations,
     thousands of years old.</p>
  {fit}
  {bars(deep["props"])}
  {nearest_table(deep["nearest"], [c for c in ("population", "distance")
                                   if deep["nearest"] is not None
                                   and c in deep["nearest"].columns],
                 "Ancient sources closest to you in PC space.")}
  {figures(deep, FIG_TITLES)}
</section>""")

    ancient_places = {k: v for k, v in places.items() if v.get("date_bp", 0) > 0}
    map_note = ("Pin size is the share estimated for that population's whole "
                "region, so every population in a region is sized alike; orange "
                "marks your closest individual matches. Pins sit where the "
                "reference people were sampled, which is not where your "
                "ancestors lived.")
    if ancient_places:
        map_note += (f" {len(ancient_places)} of the pins are archaeological sites "
                     "rather than present-day sampling places.")

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Ancestry report{(" — " + esc(a.sample)) if a.sample else ""}</title>
<style>
 :root {{ --blue: {BLUE}; --orange: {ORANGE}; --ink: {INK}; --ink2: {INK2};
          --grid: {GRID}; }}
 * {{ box-sizing: border-box; }}
 body {{ font: 16px/1.65 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto,
         sans-serif; color: var(--ink); margin: 0 auto; max-width: 1000px;
         padding: 40px 22px 80px; background: #fff; }}
 header {{ border-bottom: 1px solid var(--grid); padding-bottom: 22px;
           margin-bottom: 10px; }}
 h1 {{ font-size: 30px; margin: 0 0 6px; letter-spacing: -0.3px; }}
 h2 {{ font-size: 21px; margin: 0 0 6px; letter-spacing: -0.2px; }}
 .sub {{ color: var(--ink2); margin: 0; }}
 .hero {{ font-size: 19px; margin: 16px 0 0; }}
 .hero .where {{ color: var(--ink2); font-size: 15px; }}
 section {{ padding: 30px 0; border-bottom: 1px solid var(--grid); }}
 .lede {{ color: var(--ink2); margin: 0 0 18px; }}
 .bars {{ margin: 6px 0 14px; }}
 .row {{ display: grid; grid-template-columns: minmax(130px, 210px) 1fr 150px;
         gap: 14px; align-items: center; padding: 5px 0; }}
 .name {{ font-size: 14.5px; }}
 .track {{ background: #f2f2f2; border-radius: 3px; height: 11px; }}
 .fill {{ background: var(--blue); height: 11px; border-radius: 3px; }}
 .pct {{ font-variant-numeric: tabular-nums; font-size: 14px; text-align: right; }}
 .ci {{ color: var(--ink2); font-size: 12px; display: block; }}
 table {{ border-collapse: collapse; font-size: 13.5px; margin: 6px 0 20px; }}
 th, td {{ text-align: left; padding: 5px 16px 5px 0;
           border-bottom: 1px solid var(--grid); }}
 th {{ color: var(--ink2); font-weight: 600; }}
 figure {{ margin: 20px 0; }}
 figure img {{ max-width: 100%; height: auto; border: 1px solid var(--grid);
               border-radius: 6px; }}
 figcaption {{ color: var(--ink2); font-size: 13px; margin-top: 6px; }}
 .small {{ color: var(--ink2); font-size: 13px; }}
 .mapwrap {{ border: 1px solid var(--grid); border-radius: 8px; overflow: hidden; }}
 .caveats {{ background: #fafafa; border: 1px solid var(--grid); border-radius: 8px;
             padding: 18px 22px; margin-top: 28px; }}
 .caveats h2 {{ font-size: 17px; }}
 .warn {{ border-left: 3px solid var(--orange); padding: 2px 0 2px 14px;
          margin: 0 0 16px; font-size: 14.5px; color: var(--ink2); }}
 .warn strong {{ color: var(--ink); }}
 .caveats li {{ margin: 7px 0; color: var(--ink2); font-size: 14.5px; }}
 nav a {{ color: var(--blue); text-decoration: none; margin-right: 16px;
          font-size: 14px; }}
 @media (max-width: 620px) {{
   .row {{ grid-template-columns: 1fr; gap: 3px; }}
   .pct {{ text-align: left; }} .ci {{ display: inline; margin-left: 8px; }}
 }}
</style></head><body>
<header>
  <h1>Ancestry report</h1>
  <p class="sub">{esc(a.sample) if a.sample else "one genome"} &middot;
     generated {dt.date.today().isoformat()} &middot; all analysis run locally</p>
  {hero}
  <nav style="margin-top:14px">
    {'<a href="#global">Global</a>' if glob else ''}
    {'<a href="#regional">Regional</a>' if reg else ''}
    {'<a href="#deep">Deep</a>' if deep else ''}
    {'<a href="#map">Map</a>' if map_svg else ''}
    <a href="#caveats">How to read this</a>
  </nav>
</header>

{"".join(sections)}

{f'''<section id="map">
  <h2>Where the reference populations are</h2>
  <p class="lede">Hover a pin for its name, place and share.</p>
  <div class="mapwrap">{map_svg}</div>
  <p class="small">{map_note}</p>
</section>''' if map_svg else ''}

<div class="caveats" id="caveats">
  <h2>How to read this</h2>
  <ul>
    <li><strong>These are measures of genetic similarity, not a family tree.</strong>
        A percentage says how much of your genome is best explained by a
        reference group, not that an ancestor came from there.</li>
    <li><strong>A population missing from a panel shows up as its neighbours.</strong>
        No panel covers every population, and sample sizes are often 10 to 40
        people. Where your own population is absent, the regional answer is
        right and the names are approximate.</li>
    <li><strong>Neighbouring groups overlap.</strong> Within a region, groups are
        often genetically very close, so a split between them is uncertain even
        when the interval looks narrow. Expect a list of close matches rather
        than a single answer.</li>
    <li><strong>The deep-ancestry numbers come from a mixture model with no
        goodness-of-fit test.</strong> They say which combination of the listed
        ancient sources best explains your genotypes. A different source list
        gives different numbers.</li>
    <li><strong>Projected points shrink toward the centre</strong> of a PCA built
        from other samples. On the deep-ancestry plot this affects the ancient
        populations and you, and does not mean you are intermediate.</li>
    <li><strong>Nothing here left your computer.</strong> The reference data was
        downloaded; your genome was not uploaded.</li>
  </ul>
</div>
</body></html>
"""
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(page)
    log(f"wrote {a.out} ({os.path.getsize(a.out)/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
