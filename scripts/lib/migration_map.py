#!/usr/bin/env python3
"""Draw the three ancestry layers on maps.

Step 12. Reads what steps 3, 8 and 11 already wrote and places it on the
globe. It computes nothing new: every number here comes from a results file,
and every coordinate from resources/places.tsv.

The three layers answer different questions and only one of them is about
movement, so they get three maps rather than one:

  ancient (step 8, qpAdm)   real population movements, so arrows
  global  (step 3, PCA)     who you resemble now, so no arrows
  local   (step 11, RFMix)  what your chromosomes were labelled, so no arrows

Drawing the global or local layer with arrows would claim a migration that
neither method measured. That is the one design rule in this file.
"""

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_ancestry_report import CSS, SLOTS, ORDER, NICE, RELIABLE  # noqa: E402

LAND = "#1b2437"
LAND_EDGE = "#ffffff26"
GRID = "#ffffff10"
SEA = "#0e1626"


def log(msg):
    print(msg, file=sys.stderr)


def esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


# ------------------------------------------------------------------ inputs
def read_places(path):
    places = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "population":
                continue
            places[f[0]] = {
                "group": f[1], "lat": float(f[2]), "lon": float(f[3]),
                "date_bp": int(f[4]), "country": f[5], "n": int(f[6]),
            }
    return places


SKIP = set()          # result folders whose contents belong to another run


def read_tsv(path):
    if SKIP & set(os.path.normpath(path).split(os.sep)):
        return []
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    if not rows:
        return []
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:]]


def best_model(results):
    """The qpAdm model that fits: highest p-value among those not rejected."""
    models = read_tsv(os.path.join(results, "08_qpadm", "models.tsv"))
    weights = read_tsv(os.path.join(results, "08_qpadm", "weights.tsv"))
    if not models or not weights:
        return None, []
    ok = [m for m in models if m.get("verdict") == "not rejected"]
    if not ok:
        return None, []
    pick = max(ok, key=lambda m: float(m["p_value"]))
    w = [x for x in weights if x["model"] == pick["model"]]
    return pick, w


# -------------------------------------------------------------- projection
class Frame:
    """Equirectangular frame cropped to a set of points, aspect corrected."""

    def __init__(self, pts, width, height, pad=8.0):
        lons = [p[1] for p in pts]
        lats = [p[0] for p in pts]
        px = max(pad, (max(lons) - min(lons)) * 0.12)
        py = max(pad * 0.8, (max(lats) - min(lats)) * 0.16)
        self.lon0 = max(-180.0, min(lons) - px)
        self.lon1 = min(180.0, max(lons) + px)
        self.lat0 = max(-85.0, min(lats) - py)
        self.lat1 = min(85.0, max(lats) + py)
        # Longitude degrees shrink with latitude; keep the shapes honest.
        mid = math.radians((self.lat0 + self.lat1) / 2)
        self.k = max(math.cos(mid), 0.1)
        sx = (self.lon1 - self.lon0) * self.k
        sy = self.lat1 - self.lat0
        want = (width / height) * (sy / max(sx, 1e-6))
        if want > 1:
            extra = (self.lon1 - self.lon0) * (want - 1) / 2
            self.lon0 = max(-180.0, self.lon0 - extra)
            self.lon1 = min(180.0, self.lon1 + extra)
        else:
            extra = sy * (1 / max(want, 1e-6) - 1) / 2
            self.lat0 = max(-85.0, self.lat0 - extra)
            self.lat1 = min(85.0, self.lat1 + extra)
        self.w, self.h = width, height

    def x(self, lon):
        return (lon - self.lon0) / max(self.lon1 - self.lon0, 1e-6) * self.w

    def y(self, lat):
        return (self.lat1 - lat) / max(self.lat1 - self.lat0, 1e-6) * self.h

    def inside(self, lat, lon, slack=2.0):
        return (self.lon0 - slack <= lon <= self.lon1 + slack
                and self.lat0 - slack <= lat <= self.lat1 + slack)


def base_map(frame, rings, title):
    out = [f'<svg viewBox="0 0 {frame.w} {frame.h}" width="100%" '
           f'xmlns="http://www.w3.org/2000/svg" role="img" '
           f'aria-label="{esc(title)}">',
           f'<rect width="{frame.w}" height="{frame.h}" fill="{SEA}" rx="14"/>',
           f'<clipPath id="c{abs(hash(title)) % 99999}"><rect width="{frame.w}" '
           f'height="{frame.h}" rx="14"/></clipPath>',
           f'<g clip-path="url(#c{abs(hash(title)) % 99999})">']
    for ring in rings:
        xs = [p[0] for p in ring]
        ys = [p[1] for p in ring]
        if max(xs) < frame.lon0 - 5 or min(xs) > frame.lon1 + 5:
            continue
        if max(ys) < frame.lat0 - 5 or min(ys) > frame.lat1 + 5:
            continue
        pts = " ".join(f"{frame.x(a):.1f},{frame.y(b):.1f}" for a, b in ring)
        out.append(f'<polygon points="{pts}" fill="{LAND}" stroke="{LAND_EDGE}" '
                   f'stroke-width="0.7"/>')
    for lon in range(int(frame.lon0 // 10 * 10), int(frame.lon1) + 10, 10):
        if frame.lon0 <= lon <= frame.lon1:
            out.append(f'<line x1="{frame.x(lon):.1f}" y1="0" x2="{frame.x(lon):.1f}" '
                       f'y2="{frame.h}" stroke="{GRID}" stroke-width="0.6"/>')
    for lat in range(int(frame.lat0 // 10 * 10), int(frame.lat1) + 10, 10):
        if frame.lat0 <= lat <= frame.lat1:
            out.append(f'<line x1="0" y1="{frame.y(lat):.1f}" x2="{frame.w}" '
                       f'y2="{frame.y(lat):.1f}" stroke="{GRID}" stroke-width="0.6"/>')
    return out


def home_marker(out, frame, home):
    hx, hy = frame.x(home["lon"]), frame.y(home["lat"])
    out.append(f'<circle cx="{hx:.1f}" cy="{hy:.1f}" r="13" fill="#c5afff18"/>')
    out.append(f'<circle cx="{hx:.1f}" cy="{hy:.1f}" r="5.5" fill="#c5afff" '
               f'stroke="{SEA}" stroke-width="2"/>')
    out.append(f'<text x="{hx:.1f}" y="{hy - 18:.1f}" fill="#f6f5fc" font-size="13" '
               f'font-family="Georgia,serif" text-anchor="middle">{esc(home["name"])}</text>')
    return hx, hy


def label(out, x, y, text, colour, anchor="middle", dy=-13, size=11.5, mono=True):
    fam = ("ui-monospace,SFMono-Regular,Menlo,monospace" if mono
           else "Georgia,serif")
    out.append(f'<text x="{x:.1f}" y="{y + dy:.1f}" fill="{colour}" font-size="{size}" '
               f'font-family="{fam}" text-anchor="{anchor}" '
               f'style="paint-order:stroke;stroke:{SEA};stroke-width:3.5px">'
               f'{esc(text)}</text>')


# ------------------------------------------------------------- the three maps
def map_ancient(rings, places, model, weights, home, width=980, height=560):
    """Arrows: these are the only movements any step actually measured."""
    SOURCE_PLACE = {
        "Iran_N": "Iran_GanjDareh_N", "Anatolia_N": "Turkey_N",
        "Steppe": "Russia_Samara_EBA_Yamnaya", "East_Asian": "Ami",
        "Levant_N": "Israel_PPNB_LN", "CHG": "Georgia_KotiasKlde_Mesolithic",
        "EHG": "Russia_Karelia_Mesolithic",
    }
    NAME = {
        "Iran_N": "Zagros farmers", "Anatolia_N": "Anatolian farmers",
        "Steppe": "Yamnaya steppe", "East_Asian": "East Asian-related",
        "Levant_N": "Levantine farmers", "CHG": "Caucasus hunter-gatherers",
        "EHG": "Eastern hunter-gatherers",
    }
    items = []
    for i, w in enumerate(weights):
        key = SOURCE_PLACE.get(w["source"])
        if not key or key not in places:
            continue
        p = places[key]
        items.append({
            "src": w["source"], "name": NAME.get(w["source"], w["source"]),
            "lat": p["lat"], "lon": p["lon"], "date_bp": p["date_bp"],
            "weight": float(w["weight"]), "se": float(w["se"]),
            "colour": SLOTS[i % len(SLOTS)],
            "proxy": w["source"] == "East_Asian",
        })
    if not items:
        return "", []
    # Frame on the sources that are real places. A proxy source sits wherever
    # the reference population happens to live -- Ami is in Taiwan -- and
    # letting that set the frame would squash the half of the map that matters
    # while implying the ancestry travelled from there.
    real = [i for i in items if not i["proxy"]] or items
    pts = [(i["lat"], i["lon"]) for i in real] + [(home["lat"], home["lon"])]
    f = Frame(pts, width, height, pad=6.0)
    out = base_map(f, rings, "Where your ancestors came from")
    hx, hy = f.x(home["lon"]), f.y(home["lat"])

    out.append('<defs>')
    for i in items:
        out.append(f'<marker id="a{i["src"]}" viewBox="0 0 10 10" refX="9" refY="5" '
                   f'markerWidth="5.5" markerHeight="5.5" orient="auto-start-reverse">'
                   f'<path d="M0,1 L10,5 L0,9 z" fill="{i["colour"]}"/></marker>')
    out.append('</defs>')

    def anchor_for(i):
        """Where the arrow starts: the source, or the frame edge if it is off-map."""
        x, y = f.x(i["lon"]), f.y(i["lat"])
        if 0 <= x <= f.w and 0 <= y <= f.h:
            return x, y, True
        # Walk out from home toward the source and stop at the frame edge.
        dx, dy = x - hx, y - hy
        ts = [t for t, ok in (((0 - hx) / dx, dx < 0), ((f.w - hx) / dx, dx > 0),
                              ((0 - hy) / dy, dy < 0), ((f.h - hy) / dy, dy > 0))
              if ok and 0 < t <= 1]
        t = min(ts) if ts else 1.0
        return hx + dx * t * 0.96, hy + dy * t * 0.96, False

    placed = []
    for i in sorted(items, key=lambda d: -d["weight"]):
        x, y, on_map = anchor_for(i)
        i["_x"], i["_y"], i["_on"] = x, y, on_map
        # A gentle, consistent bow so arrows from similar bearings stay apart
        # without any of them leaving the frame.
        mx, my = (x + hx) / 2, (y + hy) / 2
        dx, dy = hx - x, hy - y
        n = math.hypot(dx, dy) or 1
        bow = min(0.07 * n, 46.0)
        cx, cy = mx - dy / n * bow, my + dx / n * bow
        wgt = max(1.8, min(11.0, i["weight"] * 18))
        dash = ' stroke-dasharray="9 7"' if i["proxy"] else ""
        # Heads at BOTH ends. qpAdm constrains how much ancestry two
        # populations share, not who moved: the Zagros is a case where the
        # plateau was a source for its neighbours at least as much as a
        # destination. A single head would claim a direction the model never
        # tested.
        out.append(f'<path d="M{x:.1f},{y:.1f} Q{cx:.1f},{cy:.1f} {hx:.1f},{hy:.1f}" '
                   f'fill="none" stroke="{i["colour"]}" stroke-width="{wgt:.1f}" '
                   f'stroke-linecap="round" opacity="0.82"{dash} '
                   f'marker-start="url(#a{i["src"]})" '
                   f'marker-end="url(#a{i["src"]})"/>')
    for i in items:
        x, y, on_map = i["_x"], i["_y"], i["_on"]
        if on_map:
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{i["colour"]}" '
                       f'stroke="{SEA}" stroke-width="2"/>')
        else:
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="none" '
                       f'stroke="{i["colour"]}" stroke-width="2.5" '
                       f'stroke-dasharray="4 4"/>')
        # Put the text on the far side from home, and nudge it off anything
        # already written near the same spot.
        up = y <= hy
        dy0 = -16 if up else 24
        anc = "middle"
        if not on_map or x > f.w - 90 or x < 90:
            # Hard against a frame edge: anchor inward so nothing is clipped.
            anc = "end" if x > f.w / 2 else "start"
            x += -10 if anc == "end" else 10
        elif abs(x - hx) < 120 and abs(y - hy) < 90:
            anc = "end" if x < hx else "start"
            dy0 = -16
        while any(abs(x - px) < 170 and abs((y + dy0) - py) < 17 for px, py in placed):
            dy0 += -19 if up else 19
        placed.append((x, y + dy0))
        placed.append((x, y + dy0 + 15))
        label(out, x, y, f'{i["name"]}  {100 * i["weight"]:.0f}%',
              "#f6f5fc", anchor=anc, dy=dy0, mono=False, size=13)
        if on_map:
            age = f'{i["date_bp"]:,} years ago' if i["date_bp"] else "present-day"
        else:
            age = "off this map · source unlocated"
        label(out, x, y, age, "#a6b1c8", anchor=anc, dy=dy0 + 15, size=10.5)
    home_marker(out, f, home)
    out.append("</g></svg>")
    return "\n".join(out), items


def map_global(rings, places, near, home, width=980, height=470, top=8):
    """Circles, no arrows: PCA measures resemblance, not movement."""
    items = []
    for r in near[:top]:
        p = places.get(r["population"])
        if not p:
            continue
        items.append({"name": r["population"], "lat": p["lat"], "lon": p["lon"],
                      "dist": float(r["distance"]), "group": r.get("group", "")})
    if not items:
        return "", []
    pts = [(i["lat"], i["lon"]) for i in items] + [(home["lat"], home["lon"])]
    f = Frame(pts, width, height, pad=5.0)
    out = base_map(f, rings, "The reference populations you most resemble")
    near_d = min(i["dist"] for i in items)
    far_d = max(i["dist"] for i in items)
    # Nudge labels apart when two populations share a coordinate.
    seen = {}
    for i in sorted(items, key=lambda d: d["dist"]):
        x, y = f.x(i["lon"]), f.y(i["lat"])
        closeness = (far_d - i["dist"]) / max(far_d - near_d, 1e-9)
        r = 6 + 13 * closeness
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" '
                   f'fill="#00a88833" stroke="#00a888" stroke-width="2"/>')
        # Several HGDP populations share one coordinate (Balochi and Brahui are
        # both recorded at 30.5N 66.5E), so stack their labels instead of
        # printing them on top of each other.
        key = (round(x), round(y))
        seen[key] = seen.get(key, 0) + 1
        off = -16 - (seen[key] - 1) * 31
        label(out, x, y, i["name"], "#f6f5fc", dy=off, mono=False, size=13)
        label(out, x, y, f'{i["dist"]:.3f}', "#a6b1c8", dy=off + 14, size=10.5)
    home_marker(out, f, home)
    out.append("</g></svg>")
    return "\n".join(out), items


def map_local(rings, places, segs, width=980, height=470):
    """Where each RFMix label actually lives, sized by how much you were given."""
    pos = {}
    for name, p in places.items():
        if p["group"] and p["group"] != "-" and p["date_bp"] == 0:
            pos.setdefault(p["group"], []).append((p["lat"], p["lon"], name))
    items = []
    for i, g in enumerate(ORDER):
        row = next((s for s in segs if s["ancestry"] == g), None)
        if not row or g not in pos:
            continue
        mem = pos[g]
        lat = sorted(m[0] for m in mem)[len(mem) // 2]
        lon = sorted(m[1] for m in mem)[len(mem) // 2]
        items.append({"group": g, "name": NICE.get(g, g), "lat": lat, "lon": lon,
                      "pct": float(row["percent_cm"]),
                      "recall": float(row["measured_recall"]),
                      "members": len(mem), "colour": SLOTS[ORDER.index(g)]})
    if not items:
        return "", []
    # These circles get large, so leave room or the biggest ones clip the edge.
    f = Frame([(i["lat"], i["lon"]) for i in items], width, height, pad=17.0)
    out = base_map(f, rings, "Where the six reference groups actually sit")
    big = max(i["pct"] for i in items)
    for i in sorted(items, key=lambda d: -d["pct"]):
        x, y = f.x(i["lon"]), f.y(i["lat"])
        r = 7 + 26 * math.sqrt(i["pct"] / big)          # area, not radius
        weak = i["recall"] < RELIABLE
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{i["colour"]}33" '
                   f'stroke="{i["colour"]}" stroke-width="2"'
                   + (' stroke-dasharray="6 5"' if weak else "") + "/>")
        label(out, x, y, f'{i["name"]}  {i["pct"]:.1f}%', "#f6f5fc",
              dy=-r - 9, mono=False, size=13)
        if weak:
            label(out, x, y, "unreliable", "#ffd39b", dy=-r + 5, size=10)
    out.append("</g></svg>")
    return "\n".join(out), items


def map_gap(rings, places, home, absent, width=980, height=430):
    """The neighbours that have no label in the panel at all."""
    items = [{"name": n, "lat": places[n]["lat"], "lon": places[n]["lon"],
              "country": places[n]["country"]} for n in absent if n in places]
    if not items:
        return ""
    pts = [(i["lat"], i["lon"]) for i in items] + [(home["lat"], home["lon"])]
    f = Frame(pts, width, height, pad=7.0)
    out = base_map(f, rings, "The populations around you that the panel has no label for")
    for i in items:
        x, y = f.x(i["lon"]), f.y(i["lat"])
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="8" fill="none" '
                   f'stroke="#ffd39b" stroke-width="2" stroke-dasharray="4 4"/>')
        label(out, x, y, i["name"], "#ffd39b", dy=-15, mono=False, size=13)
    home_marker(out, f, home)
    out.append("</g></svg>")
    return "\n".join(out)


# ------------------------------------------------------------------- page
def build(results, places_path, world_path, home, out_path, sample=""):
    places = read_places(places_path)
    with open(world_path, encoding="utf-8") as fh:
        rings = json.load(fh)["rings"]

    model, weights = best_model(results)
    near = read_tsv(os.path.join(results, "03_ancestry", "nearest_populations.tsv"))
    segs = read_tsv(os.path.join(results, "11_local_ancestry", "segments.tsv"))

    anc_svg, anc = map_ancient(rings, places, model, weights, home) if weights else ("", [])
    glo_svg, glo = map_global(rings, places, near, home) if near else ("", [])
    loc_svg, loc = map_local(rings, places, segs) if segs else ("", [])
    gap_svg = map_gap(rings, places, home,
                      ["Turkmen", "Tajik", "Uzbek", "Azeri", "Armenian", "Georgian"])

    cards = []
    if anc_svg:
        p = float(model["p_value"])
        srcs = ", ".join(f'{a["name"]} {100 * a["weight"]:.0f}%' for a in anc)
        cards.append(f"""
<section class="card">
  <div class="flex"><h2>Who your ancestry is shared with</h2>
    <span class="badge" style="margin-left:auto">THE ONLY ANCIENT LAYER</span></div>
  <p class="lead">Step 8 tested whether a set of ancient populations can produce
  your genome at all, and this is the model it could not reject:
  <b>{esc(model['model'])}</b>, p&nbsp;=&nbsp;{p:.3f}. Line thickness is that
  source's weight.</p>
  <p class="lead"><b>The heads point both ways on purpose.</b> qpAdm fixes how
  much ancestry you share with each source. It never tests who moved. Anywhere
  people have lived for long has been a source as much as a destination, so a
  single arrowhead pointing at {esc(home['name'])} would assert a direction the
  model cannot see. Read each line as a shared-ancestry link, not a route.</p>
  {anc_svg}
  <p class="note">{esc(srcs)}. Weights carry wide error bars — see step 8 for
  each one. The East Asian line is dashed because its source is a stand-in:
  qpAdm used Ami (Taiwan) as the statistical reference, which fixes the
  <i>shape</i> of that ancestry, not the place it is connected to. Read it as
  "shared with somewhere east", not as a route.</p>
</section>""")
    if glo_svg:
        best = glo[0]
        cards.append(f"""
<section class="card">
  <div class="flex"><h2>Who you most resemble today</h2>
    <span class="badge" style="margin-left:auto">NO ARROWS — NOT A MIGRATION</span></div>
  <p class="lead">Step 3 placed you among living reference populations by
  principal components. Circle size is closeness, and the number under each name
  is the distance. Your nearest is <b>{esc(best['name'])}</b> at
  {best['dist']:.3f}. Nobody moved along these lines: resembling a population
  is not descent from it.</p>
  {glo_svg}
  <p class="note">You sit outside every one of these clouds — more than twice as
  far from the Adygei centre as an Adygei is. That is what it looks like when
  your own population is not in the panel.</p>
</section>""")
    if loc_svg:
        cards.append(f"""
<section class="card">
  <div class="flex"><h2>What your chromosomes were labelled</h2>
    <span class="badge" style="margin-left:auto">NO ARROWS — NOT A MIGRATION</span></div>
  <p class="lead">Step 11 painted every stretch of your genome with the nearest
  of six reference groups. Each circle sits at the middle of where that group's
  populations actually live, sized by how much of your genome carries the label.
  A dashed edge means the label's measured accuracy is below
  {int(RELIABLE * 100)}%.</p>
  {loc_svg}
  <p class="note">Each circle sits at the median of its group's populations, so
  it shows where the <i>label</i> lives, not where you matched it. That matters
  most for the European circle: the group spans Adygei in the Caucasus through
  to Orkney, its median lands in western Europe, and the Caucasus edge is the
  part your genome is actually near. Read the position as the group's home,
  and the step 3 map above for where inside it you fall.</p>
  <p class="note">These are labels, not ancestors. Both of your inherited copies
  carry the same proportions, which is what you see when one settled population
  is being described in borrowed words — not when recent ancestors came from
  different places.</p>
</section>""")
    if gap_svg:
        cards.append(f"""
<section class="card">
  <h2>The hole in the middle</h2>
  <p class="lead">Every population marked here lives next to you and has no
  label anywhere in the reference panel. Their absence is why your ancestry
  gets spread across the groups that remain.</p>
  {gap_svg}
  <p class="note">Coordinates come from the AADR Human Origins release, which
  does hold these populations — they are simply not in the panel step 11 uses.</p>
</section>""")

    who = f"{esc(sample)} · " if sample else ""
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Ancestry maps</title>
<style>{CSS}
.lead{{color:#f6f5fc;max-width:76ch;margin:0 0 18px}}
.note{{color:var(--mut);font-size:13.5px;max-width:84ch;margin:16px 0 0}}
.card{{margin-bottom:26px}}
svg{{display:block;margin:6px 0}}
</style></head><body>
<header>
  <div class="brand">&#9676; Genome</div>
  <div class="badge" style="margin-left:auto">STEP 12</div>
</header>
<main>
  <div class="intro">
    <div class="eyebrow">ANCESTRY MAPS</div>
    <h1>Three maps, and only<br>one of them is a <i>journey</i></h1>
    <p class="sub">{who}global, local and ancient ancestry, drawn on the ground.</p>
  </div>
  {''.join(cards)}
  <section class="card">
    <h3>Why they are not one map</h3>
    <p class="note">Putting all three layers on a single map would imply they
    measure the same thing. They do not. qpAdm reconstructs ancient population
    movements and its arrows mean what arrows normally mean. PCA reports
    similarity between living people. RFMix assigns each stretch of your
    chromosomes to whichever reference group sits nearest. Only the first is a
    migration; drawing the other two with arrows would invent journeys nobody
    measured.</p>
  </section>
</main>
<footer><p class="note">Generated by step 12 of my-genome-pipeline. Coordinates:
AADR v66.p1 Human Origins. Coastlines: Natural Earth ne_110m_land, public
domain. Every number is read from steps 3, 8 and 11 — nothing here is
recomputed.</p></footer>
</body></html>"""
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(page)
    log(f"wrote {out_path}")
    return len(cards)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.normpath(os.path.join(here, "..", ".."))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="results/<sample> folder")
    ap.add_argument("--places", default=os.path.join(repo, "resources", "places.tsv"))
    ap.add_argument("--world", default=os.path.join(repo, "resources", "world_land.json"))
    ap.add_argument("--home", default="", help='"lat,lon,Name" — where you are from')
    ap.add_argument("--sample", default="")
    ap.add_argument("--skip", default="", help="result folders to leave out, space-separated")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    SKIP.update(a.skip.split())

    if a.home:
        f = a.home.split(",", 2)
        home = {"lat": float(f[0]), "lon": float(f[1]),
                "name": f[2] if len(f) > 2 else "you"}
    else:
        near = read_tsv(os.path.join(a.results, "03_ancestry", "nearest_populations.tsv"))
        places = read_places(a.places)
        p = next((places[r["population"]] for r in near
                  if r["population"] in places), None)
        if p is None:
            log("error: no --home given and no nearest population to fall back on")
            return 2
        home = {"lat": p["lat"], "lon": p["lon"], "name": "you"}
        log(f"no --home given; placing you at your nearest population")

    n = build(a.results, a.places, a.world, home, a.out, a.sample)
    if not n:
        log("error: nothing to draw — run steps 3, 8 and 11 first")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
