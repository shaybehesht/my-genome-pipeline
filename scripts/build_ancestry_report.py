#!/usr/bin/env python3
"""Build the standalone ancestry report from whatever steps 1-11 have written.

  results/NAME/*  ->  results/NAME/ancestry_report.json  ->  reports/*.html

Existing results are only read. An analysis that has not been run is listed as
missing and its section says "Analysis pending"; nothing is filled in. Values
that fail a check are reported, never rescaled or repaired.

Usage: python3 scripts/build_ancestry_report.py --name NAME --owner "First Last"
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))
import parse_rfmix  # noqa: E402
import provenance  # noqa: E402

WORLD_NAMES = {"MID": "Middle East", "CSA": "Central & South Asia", "EUR": "Europe",
               "EAS": "East Asia", "AMR": "Americas", "AFR": "Africa"}
LOCAL_NAMES = {"MiddleEast": "Middle East", "SouthAsia": "South Asia", "EastAsia": "East Asia",
               "Indus": "Indus / Baloch"}
# Archaeological periods, read off the AADR group names listed in the source file.
PERIOD = [("_LateUP", "Upper Palaeolithic"), ("_UP", "Upper Palaeolithic"), ("Natufian", "Epipalaeolithic"),
          ("_Mesolithic", "Mesolithic"), ("_PPN", "Neolithic"), ("_N", "Neolithic"),
          ("_Eneolithic", "Eneolithic"), ("_C", "Chalcolithic"), ("_EBA", "Bronze Age"),
          ("_BA", "Bronze Age"), ("_IA", "Iron Age")]

ISSUES, INVENTORY = [], []


def note(level, check, msg):
    ISSUES.append({"level": level, "check": check, "message": msg})


FOLDER = [None]       # results/NAME, set in main()


def rel(p):
    """A path for the report. The results folder is usually named after the
    VCF, and labs name VCFs after the sample, so its real name stays out."""
    p = os.path.relpath(p, REPO)
    mine = os.path.join("results", FOLDER[0] or "")
    return os.path.join("results", "NAME", p[len(mine) + 1:]) if FOLDER[0] and p.startswith(mine + os.sep) else p


def tsv(path):
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8", errors="replace") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]] if rows else []


def keyval(path):
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return dict(l.rstrip("\n").split("\t", 1) for l in fh if "\t" in l)


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def pretty(s):
    s = re.sub(r"(?<=[a-z])(?=[A-Z])", " ", s.replace("_", " "))
    return re.sub(r"\bHG$", "hunter-gatherers", s)


def inventory(step, name, path, ok, detail=""):
    INVENTORY.append({"step": step, "name": name, "status": "available" if ok else "missing",
                      "source": rel(path), "detail": detail,
                      "modified": dt.datetime.fromtimestamp(os.path.getmtime(path)).strftime("%Y-%m-%d") if ok and os.path.exists(path) else None})


def check_shares(rows, label, tol=0.005):
    """Shares must lie in 0-1, sit inside their interval and sum to 1. Never rescaled."""
    total = sum(r["share"] for r in rows)
    if abs(total - 1) > tol:
        note("error", "proportions", f"{label}: shares sum to {total:.4f}, not 1. Shown as written, not normalized.")
    for r in rows:
        if not 0 <= r["share"] <= 1:
            note("error", "proportions", f"{label}: {r['id']} has share {r['share']}")
        if r["lo"] is not None and not r["lo"] - 1e-3 <= r["share"] <= r["hi"] + 1e-3:
            note("warning", "intervals", f"{label}: {r['id']} lies outside its own 95% interval")
    return round(total, 4)


# ---------------------------------------------------------------- coordinates
def overrides():
    out = {}
    for r in tsv(os.path.join(REPO, "resources/report/coordinates.tsv")) or []:
        out[r["population"]] = (num(r["lat"]), num(r["lon"]), r["note"])
    return out


def anno_path(*panels):
    for p in panels:
        d = os.path.join(REPO, "reference", p)
        if os.path.isdir(d):
            for f in sorted(os.listdir(d)):
                if f.endswith(".anno"):
                    return os.path.join(d, f)
    return None


def read_anno(path):
    """Columns found by their header text; the release has long free-text headers."""
    if not path:
        return {}
    want = {"id": "Genetic ID", "pub": "Publication abbreviation", "doi": "doi for publication",
            "bp": "Date mean in BP", "sd": "Date standard deviation", "group": "Group ID", "place": "Locality",
            "lat": "Latitude", "lon": "Longitude"}
    with open(path, encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = [h.strip('" ') for h in next(rd)]
        idx = {}
        for k, t in want.items():
            hit = [i for i, h in enumerate(head) if h.startswith(t)]
            if not hit:
                note("error", "aadr-anno", f"No '{t}' column in {rel(path)}")
                return {}
            idx[k] = hit[0]
        return {r[idx["id"]]: {k: r[i] for k, i in idx.items()} for r in rd if len(r) > max(idx.values())}


def median_or_none(v):
    v = [x for x in v if x is not None]
    return round(st.median(v), 4) if v else None


# ---------------------------------------------------------------- global
def build_global(folder, key, label, short, panel_dir, countries_dir, names, anno, local_pops, step):
    prop = tsv(os.path.join(folder, "ancestry_proportions.tsv"))
    inventory(step, f"Global ancestry, {label}", os.path.join(folder, "ancestry_proportions.tsv"), bool(prop))
    if not prop:
        return None
    labels = tsv(os.path.join(panel_dir, "prepared/labels.tsv"))
    info = keyval(os.path.join(panel_dir, "prepared/panel_info.tsv"))
    run = json.load(open(os.path.join(folder, "results.json"))) if os.path.exists(os.path.join(folder, "results.json")) else {}
    if labels is None:
        note("error", "panel", f"{label}: no labels.tsv for the reference panel, so labels cannot be verified")
        labels = []
    if not info.get("build", "").startswith("GRCh38"):
        note("warning", "assembly", f"{label}: panel build is '{info.get('build', 'unknown')}'")

    cols = list(labels[0]) if labels else []
    gcol = "group" if "group" in cols else ("region" if "region" in cols else cols[1] if len(cols) > 1 else None)
    pcol = "population" if "population" in cols else (cols[2] if len(cols) > 2 else None)
    members = {}
    for r in labels:
        members.setdefault(r[gcol], {}).setdefault(r[pcol], []).append(r[cols[0]])

    sel = {r["genetic_id"]: r for r in tsv(os.path.join(panel_dir, "prepared/selection.tsv")) or []}
    by_group = {}
    for a in anno.values():
        if a["bp"] == "0":
            by_group.setdefault(a["group"], []).append(a)
    over = overrides()

    def coord(pop, ids):
        if pop in over:
            return over[pop]
        pts = [(num(sel[i]["latitude"]), num(sel[i]["longitude"])) for i in ids if i in sel]
        if not pts:
            pts = [(num(a["lat"]), num(a["lon"])) for a in by_group.get(pop, [])]
        la, lo = median_or_none([p[0] for p in pts]), median_or_none([p[1] for p in pts])
        if la is None or lo is None:
            return None, None, "No coordinate in the AADR annotation"
        return la, lo, "AADR annotation, median over sampled individuals"

    dist = {(r["group"], r["population"]): num(r["distance"]) for r in tsv(os.path.join(folder, "nearest_populations.tsv")) or []}
    rank = {k: i + 1 for i, k in enumerate(sorted(dist, key=dist.get))}
    prob = {r["group"]: num(r["probability"]) for r in tsv(os.path.join(folder, "group_probabilities.tsv")) or []}
    src = {r["group"]: r for r in tsv(os.path.join(folder, "proportion_sources.tsv")) or []}
    fit_rows = tsv(os.path.join(countries_dir, "by_population.tsv"))
    inventory(7, f"Country and population fit, {short}", os.path.join(countries_dir, "by_population.tsv"), bool(fit_rows))
    est = lambda r: {"share": num(r["proportion"]), "lo": num(r["ci_low"]), "hi": num(r["ci_high"]), "se": num(r["se"])}
    fit = {r["population"]: est(r) for r in fit_rows or []}
    country = [{"id": r["country"], **est(r), "n": int(r["reference_samples"])} for r in tsv(os.path.join(countries_dir, "by_country.tsv")) or []]
    if country:
        check_shares(country, f"{short} country fit")
        check_shares([{"id": k, **v} for k, v in fit.items()], f"{short} population fit")

    # Step 7 fits a population once even when the panel lists it in two groups.
    for p, v in fit.items():
        inside = [g for g, m in members.items() if p in m]
        if len(inside) > 1:
            v["pooled"] = [names.get(g, pretty(g)) for g in inside]

    groups, unlabelled = [], []
    for r in prop:
        g = r["group"]
        if g not in members:
            unlabelled.append(g)
        pops = []
        for p, ids in sorted(members.get(g, {}).items()):
            la, lo, why = coord(p, ids)
            pops.append({"id": p, "name": pretty(p), "n": len(ids), "lat": la, "lon": lo, "where": why,
                         "dist": dist.get((g, p)), "rank": rank.get((g, p)), "fit": fit.get(p)})
        pops.sort(key=lambda p: (p["dist"] is None, p["dist"]))
        # A local-ancestry label belongs to this group when most of its reference
        # populations do. Decided from panel membership, not from the names.
        links = []
        for loc, lp in local_pops.items():
            shared = [p for p in lp if any(p in m for m in members.values()) or any(q.startswith(p) for m in members.values() for q in m)]
            mine = [p for p in shared if p in members.get(g, {}) or any(q.startswith(p) for q in members.get(g, {}))]
            if shared and len(mine) * 2 > len(shared):
                links.append(loc)
        s = src.get(g, {})
        groups.append({"id": g, "label": names.get(g, pretty(g)), **est(r), "prob": prob.get(g),
                       "source_n": int(s["source_samples"]) if s.get("source_samples") else None,
                       "left_out": [x for x in s.get("left_out_admixed", "").split(";") if x], "local": links, "pops": pops})
    if unlabelled:
        note("error", "labels", f"{label}: groups not in the reference panel: {', '.join(unlabelled)}")
    elif labels:
        note("pass", "labels", f"{label}: all {len(groups)} group labels match the panel's labels.tsv")
    bad = [p for (g, p) in dist if p not in members.get(g, {})]
    if bad:
        note("error", "labels", f"{label}: populations not in the panel: {', '.join(bad)}")
    total = check_shares(groups, label)

    pca = None
    pts = tsv(os.path.join(folder, "pca_global.tsv"))
    inventory(step, f"PCA, {short}", os.path.join(folder, "pca_global.tsv"), bool(pts))
    if pts:
        var = [num(r["variance_explained"]) for r in tsv(os.path.join(folder, "pca_global_variance.tsv")) or []]
        ids = [g["id"] for g in groups]
        pn = sorted({r["population"] for r in pts if r["group"] in ids})
        xyz = lambda r: [round(num(r[f"PC{i}"]) * 1e4) for i in (1, 2, 3)]
        pca = {"variance": var[:3], "groups": ids, "pops": pn, "scale": 1e4,
               "points": [[ids.index(r["group"]), pn.index(r["population"]), *xyz(r)] for r in pts if r["group"] in ids],
               "you": next((xyz(r) for r in pts if r["group"] == "YOU"), None),
               "source": rel(os.path.join(folder, "pca_global.tsv"))}

    return {"id": key, "label": label, "short": short, "groups": groups, "sum": total, "country": country, "pca": pca,
            "samples": run.get("reference_samples"), "snps": run.get("proportion_snps"), "called": run.get("sites_called"),
            "filled": run.get("sites_filled_hom_ref"), "missing_sites": run.get("sites_missing"),
            "blocks": run.get("proportion_blocks"), "bootstrap": run.get("bootstrap"),
            "assign": {"top": run.get("top_group"), "p": run.get("top_probability"), "threshold": run.get("assign_threshold"),
                       "assigned": run.get("assigned_group"), "oob": run.get("oob_accuracy")},
            "build": info.get("build"), "panel_source": info.get("source"),
            "sources": {"composition": rel(os.path.join(folder, "ancestry_proportions.tsv")),
                        "distance": rel(os.path.join(folder, "nearest_populations.tsv")),
                        "country": rel(os.path.join(countries_dir, "by_country.tsv")),
                        "population_fit": rel(os.path.join(countries_dir, "by_population.tsv")),
                        "labels": rel(os.path.join(panel_dir, "prepared/labels.tsv"))}}


# ---------------------------------------------------------------- local
def local_panel():
    pops = {}
    path = os.path.join(REPO, "resources/rfmix/regional.tsv")
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                g, p = line.split()[:2]
                pops.setdefault(g, []).append(p)
    return pops


def build_local(folder, pops, sample):
    data, issues = parse_rfmix.parse_folder(folder, sample)
    ISSUES.extend(issues)
    inventory(11, "RFMix local ancestry", folder, bool(data),
              f"{len(data['chromosomes'])} of 22 autosomes; posteriors {'present' if data['posteriors'] else 'incomplete'}" if data else "")
    if not data:
        return None
    acc = {}
    ap = os.path.join(REPO, "resources/rfmix/accuracy.tsv")
    if os.path.exists(ap):
        for l in open(ap):
            f = l.rstrip("\n").split("\t")
            if len(f) == 3 and not l.startswith("#"):
                acc[f[0]] = (num(f[1]), "" if f[2] == "-" else f[2])
    unknown = [c for c in data["codes"] if c not in pops]
    if unknown:
        note("error", "labels", f"RFMix labels not in resources/rfmix/regional.tsv: {', '.join(unknown)}")
    else:
        note("pass", "labels", f"RFMix: all {len(data['codes'])} ancestry labels match the reference group table")
    data["ancestries"] = [{"id": c, "label": LOCAL_NAMES.get(c, pretty(c)), "populations": pops.get(c, []),
                           "recall": acc.get(c, (None, ""))[0], "confused_with": acc.get(c, (None, ""))[1]} for c in data["codes"]]
    n_ref = {}
    bal = os.path.join(folder, "work/balanced.tsv")
    if os.path.exists(bal):
        for l in open(bal):
            f = l.split()
            n_ref[f[-1]] = n_ref.get(f[-1], 0) + 1
    data["reference_n"] = n_ref
    data["reference_panel"] = "HGDP + 1000 Genomes, phased, balanced per group"
    data["source"] = rel(folder)

    # Recompute the pipeline's own table from the segments and compare.
    mine = {}
    for ch in data["chromosomes"]:
        for s in ch["segments"]:
            m = mine.setdefault(data["codes"][s["a"]], [0, 0.0])
            m[0] += 1
            m[1] += s["cm"][1] - s["cm"][0]
    rows = tsv(os.path.join(folder, "segments.tsv")) or []
    off = [r["ancestry"] for r in rows if r["ancestry"] not in mine or mine[r["ancestry"]][0] != int(r["n_blocks"])
           or abs(mine[r["ancestry"]][1] - num(r["total_cM"])) > 0.6]
    if rows:
        note("warning" if off else "pass", "local-recount",
             f"Segment counts or lengths differ from segments.tsv for {', '.join(off)}" if off else
             f"{sum(v[0] for v in mine.values())} segments recounted from the .msp files agree with segments.tsv")
    data["percent_cm"] = {r["ancestry"]: num(r["percent_cm"]) for r in rows}
    if data["posteriors"]:
        n = d = 0
        for ch in data["chromosomes"]:
            w = ch["windows"]
            for h in "AB":
                segs = [s for s in ch["segments"] if s["h"] == h]
                j = 0
                for p, t in zip(w["pos"], w["top" + h]):
                    while j < len(segs) - 1 and p >= segs[j]["e"]:
                        j += 1
                    d += 1
                    n += int(t) != segs[j]["a"]
        data["not_top"] = {"windows": d, "count": n}
        note("info", "posterior-vs-call", f"In {n:,} of {d:,} haplotype windows ({100*n/d:.1f}%) the assigned label is not the one with the highest "
             "posterior. RFMix smooths its calls along the chromosome, so this can happen; those windows show the assigned label's own, low, posterior.")
    return data


# ---------------------------------------------------------------- ancient
def period(group):
    for k, v in PERIOD:
        if k in group:
            return v
    return None


def group_block(rows, anno):
    out = []
    for g in dict.fromkeys(r["aadr_group"] for r in rows):
        rs = [r for r in rows if r["aadr_group"] == g]
        ages = [num(r["date_bp"]) for r in rs]
        sites = {}
        for r in rs:
            la, lo = num(r["latitude"]), num(r["longitude"])
            s = sites.setdefault((r["locality"], la, lo), {"place": r["locality"], "lat": la, "lon": lo, "n": 0})
            s["n"] += 1
        pubs = {}
        for r in rs:
            a = anno.get(r["genetic_id"])
            if a:
                pubs[a["pub"]] = a["doi"] if a["doi"].startswith("http") else None
        out.append({"id": g, "name": pretty(g), "n": len(rs), "country": rs[0]["country"], "period": period(g) or ("Present day" if max(ages) == 0 else None),
                    "bp": [min(ages), st.median(ages), max(ages)], "sites": list(sites.values()), "ids": [r["genetic_id"] for r in rs],
                    "pubs": [{"name": k, "doi": v} for k, v in pubs.items()]})
    return out


def build_mixture(folder, panel_dir, anno, version):
    path = os.path.join(folder, "deep_proportions.tsv")
    prop = tsv(path)
    inventory(5, "Ancient mixture model", path, bool(prop))
    if not prop:
        return None
    sel = tsv(os.path.join(panel_dir, "prepared/selection.tsv")) or []
    if not sel:
        note("error", "ancient-metadata", f"No sample table in {rel(panel_dir)}; ages and sites are unavailable")
    src = []
    for r in prop:
        rows = [s for s in sel if s["label"] == r["source"]]
        if sel and not rows:
            note("error", "labels", f"Ancient source {r['source']} is not in the source panel")
        gs = group_block(rows, anno)
        ages = [num(s["date_bp"]) for s in rows]
        src.append({"id": r["source"], "label": pretty(r["source"]), "category": r["category"], "share": num(r["proportion"]),
                    "lo": num(r["ci_low"]), "hi": num(r["ci_high"]), "se": num(r["se"]), "n": len(rows), "groups": gs,
                    "periods": list(dict.fromkeys(g["period"] for g in gs if g["period"])),
                    "bp": [min(ages), st.median(ages), max(ages)] if ages else None})
    total = check_shares(src, "Ancient mixture model")
    if sel:
        note("pass", "labels", f"Ancient mixture model: all {len(src)} sources found in the AADR sample table")
    out = sum(s["share"] for s in src if s["category"] == "Outgroup")
    if out > 0.05:
        note("warning", "ancient-fit", f"The outgroups take {100*out:.1f}% of the ancient mixture model. Step 5 treats more than 5% as a poor fit, "
             "so the other shares are distorted and should be read with caution.")
    run = json.load(open(os.path.join(folder, "results.json"))) if os.path.exists(os.path.join(folder, "results.json")) else {}
    return {"model": "Supervised mixture model (step 5)", "sources": src, "sum": total, "outgroup_share": round(out, 4), "sites": int(num(prop[0]["sites"])),
            "bootstrap": run.get("bootstrap"), "dataset": version, "source": rel(path)}


def read_highlight(cfg, found):
    """Tests that get a section of their own, or None. See resources/report/highlights/."""
    path = os.path.join(REPO, "resources/report/highlights", os.path.basename(cfg))
    if not os.path.exists(path):
        return None
    h = {"tests": []}
    with open(path, encoding="utf-8") as fh:
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if f[0] == "test" and f[1] in found:
                h["tests"].append(dict(zip(("id", "name", "people", "yes", "border", "no"), f[1:])))
            elif len(f) == 2 and not l.startswith("#"):
                h[f[0]] = f[1]
    return h if h["tests"] else None


def build_qpadm(folder, panel_dir, cfg, anno, version):
    models, weights = tsv(os.path.join(folder, "models.tsv")), tsv(os.path.join(folder, "weights.tsv"))
    inventory(8, "qpAdm models", os.path.join(folder, "models.tsv"), bool(models and weights))
    if not (models and weights):
        return None
    sel = tsv(os.path.join(panel_dir, "raw/selection.tsv")) or []
    pops = {}
    for r in sel:
        pops.setdefault((r["region"], r["label"]), []).append(r)
    defs = {}
    with open(cfg, encoding="utf-8") as fh:
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if f[0] in ("right", "left", "model") and len(f) >= 4:
                defs[(f[0], f[1])] = f
    rights = [k[1] for k in defs if k[0] == "right"]
    strangers = [r["model"] for r in models if ("model", r["model"]) not in defs]
    if strangers:
        note("error", "qpadm-setup", f"{rel(cfg)} does not define {', '.join(strangers)}. The results came from a different "
             "setup, so the outgroups and notes shown are wrong; rebuild with the --profile that was used.")
    about = open(os.path.join(folder, "about.txt")).read() if os.path.exists(os.path.join(folder, "about.txt")) else ""
    m = re.search(r"SNPs per pair \(mean\): (.+)", about)
    snps = m.group(1).strip() if m else "unknown"
    soft = re.search(r"\((ADMIXTOOLS2? [^)]+)\)", about)
    if snps == "unknown":
        note("info", "qpadm-snps", "qpAdm did not record how many SNPs it used (about.txt says 'unknown')")

    out, bad = [], []
    for r in models:
        ws = [{"source": w["source"], "weight": num(w["weight"]), "se": num(w["se"])} for w in weights if w["model"] == r["model"]]
        inr = all(w["weight"] is not None and 0 <= w["weight"] <= 1 for w in ws)
        if (r["weights_in_range"].upper() != "FALSE") != inr:
            bad.append(r["model"])
        if abs(sum(w["weight"] for w in ws) - 1) > 0.001:
            note("error", "qpadm-weights", f"{r['model']}: weights do not sum to 1")
        opt = defs.get(("model", r["model"]), [""] * 4)[3]
        named = opt.partition(":")[2].split(",")
        drop = named if opt.startswith("drop_right:") else []
        rs = [x for x in rights if x not in drop] + (named if opt.startswith("add_right:") else [])
        if len(rs) != int(r["n_outgroups"]):
            note("warning", "qpadm-outgroups", f"{r['model']}: {len(rs)} outgroups in the setup file, {r['n_outgroups']} in the results")
        p = num(r["p_value"])
        out.append({"id": r["model"], "p": p, "chisq": num(r["chisq"]), "rejected": p < 0.05, "feasible": inr,
                    "weights": ws, "right": rs, "note": r["note"]})
    if bad:
        note("warning", "qpadm-weights", f"models.tsv marks weights_in_range TRUE for {', '.join(bad)}, but weights.tsv has weights outside 0-1. "
             "The report uses the weights themselves and marks these models infeasible.")
    meta = {}
    for (side, lab), rows in pops.items():
        g = group_block(rows, anno)
        d = defs.get((side, lab))
        meta[lab] = {"n": len(rows), "groups": [{"name": x["name"], "bp": x["bp"][1], "n": x["n"]} for x in g], "note": d[4] if d and len(d) > 4 else ""}
    return {"models": out, "highlight": read_highlight(cfg, {m["id"] for m in out}), "populations": meta, "snps": None if snps == "unknown" else snps, "software": soft.group(1) if soft else None,
            "dataset": version, "source": rel(os.path.join(folder, "models.tsv")), "weights_source": rel(os.path.join(folder, "weights.tsv"))}


def build_archaic(folder):
    path = os.path.join(folder, "neanderthal.tsv")
    rows = tsv(path)
    inventory(9, "Neanderthal f4 ratio", path, bool(rows))
    if not rows:
        return None
    return {"source": rel(path), "statistics": {s: [
        {"pop": None if r["is_target"] == "TRUE" else pretty(r["population"]), "target": r["is_target"] == "TRUE", "pct": num(r["neanderthal_pct"]),
         "lo": num(r["ci_low_pct"]), "hi": num(r["ci_high_pct"]), "se": num(r["se_pct"])} for r in rows if r["statistic"] == s]
        for s in dict.fromkeys(r["statistic"] for r in rows)}}


# ---------------------------------------------------------------- profile
def read_profile(name):
    """What the profile sets, read from the same file run_all.sh sources."""
    path = os.path.join(REPO, "resources/profiles", name + ".conf")
    if not os.path.exists(path):
        sys.exit(f"ERROR: no profile '{name}' in resources/profiles/")
    with open(path, encoding="utf-8") as fh:
        return dict(re.findall(r'^([A-Z_]+)="([^"]*)"', fh.read(), re.M))


def first_existing(*panels):
    """The first of these reference folders that has been built."""
    paths = [os.path.join(REPO, "reference", p) for p in panels]
    return next((p for p in paths if os.path.isdir(p)), paths[0])


# Where a sample ID or a private path could end up: paths and sentences the
# pipeline writes. Names, numbers and population labels are not searched, or a
# sample called "1" or "French" would match half the report.
PATH_FIELDS = {"source", "weights_source"}
PATH_GROUPS = {"composition", "distance", "country", "population_fit", "labels"}
TEXT_FIELDS = {"message", "detail"}


# A path from the root of the disk, but not the slash in "his/her" or a web link.
LOCAL_PATH = re.compile(r"(?<![\w:/.])/(?:[^\s/:;,'\"()<>]+/)+([^\s/:;,'\"()<>]*)")


def no_local_paths(text):
    """Folder names give away a user name, a project or a patient. Files keep
    their own name; where they are on this computer does not leave it."""
    mine = os.path.join("results", FOLDER[0] or "") + os.sep
    text = text.replace(REPO + os.sep, "").replace(mine if FOLDER[0] else "\0", os.path.join("results", "NAME", ""))
    home = os.path.expanduser("~")
    # Folders with spaces in them: cut from the home folder to the file name.
    if home not in ("", "/"):
        text = re.sub(re.escape(home) + r"/(?:[^/:;,'\"\n]+/)*", "", text)
    return LOCAL_PATH.sub(r"\1", text)


def keep_private(report, sample, vcf):
    """Take the sample ID out of sentences, and list the paths that expose it."""
    leaks = []
    word = re.compile(rf"(?<!\w){re.escape(sample)}(?!\w)") if sample and len(sample) >= 4 else None

    def path_leaks(value):
        # Every path in a report is inside the repo, with the results folder's
        # name already masked by rel(). Anything else is somebody's own folder.
        parts = value.split("/")
        inside = parts[0] in ("reference", "resources") or parts[:2] == ["results", "NAME"]
        return not inside or bool(vcf and value == vcf)

    def walk(node, where):
        if isinstance(node, list):
            for n, item in enumerate(node):
                walk(item, f"{where}[{n}]")
            return
        if not isinstance(node, dict):
            return
        for key, value in node.items():
            here = f"{where}.{key}" if where else key
            if not isinstance(value, str):
                walk(value, here)
            elif key in TEXT_FIELDS:
                if vcf:
                    value = value.replace(vcf, "your VCF")
                value = no_local_paths(value)
                node[key] = word.sub("your sample", value) if word else value
            elif (key in PATH_FIELDS and "weight" not in node and "/" in value) \
                    or (key in PATH_GROUPS and where.endswith(".sources")):
                if path_leaks(value):
                    leaks.append(here)
    walk(report, "")
    return leaks


def own_results(R, profile, excluded=()):
    """A function giving a step's folder, or a path that does not exist when
    those results are not proven to belong to this genome and profile."""
    bad = provenance.unverified(R, profile, excluded)
    if provenance.owner_of(R) is None:
        note("warning", "provenance", "These steps were not run by run_all.sh, so nothing proves that every result comes "
             "from the same genome and profile. Run run_all.sh to be sure.")
    else:
        note("pass", "provenance", "Every result shown was checked against the genome file, sample, profile and reference it came from")

    def folder(step):
        path = os.path.join(R, provenance.OUTPUTS[step][0])
        if step not in bad:
            return path
        if os.path.isdir(path):
            note("info" if "not part of" in bad[step] or "-x" in bad[step] else "warning", "provenance",
                 f"Step {step} results were left out of this report: {bad[step]}")
        return path + " (left out)"
    return folder


def slug(text):
    """A file-name-safe form that keeps letters of any language."""
    return re.sub(r"[^\w-]+", "_", text).strip("_") or "genome"


def report_path(owner, name, profile, R):
    """reports/<Full_Name>_<profile>_<id>.html

    The first name alone is shared by too many people. The ID is six letters
    of a one-way hash, so two people with the same full name stay apart and
    the sample ID does not travel in the file name.
    """
    own = provenance.owner_of(R) or {"genome": name, "sample": ""}
    tag = hashlib.sha256(f"{own['genome']}\t{own['sample']}".encode()).hexdigest()[:6]
    return os.path.join(REPO, "reports", f"{slug(owner)}_{profile}_{tag}.html")


def keep_previous(path):
    """Set an existing report aside instead of overwriting it."""
    if not os.path.exists(path):
        return None
    base, ext = os.path.splitext(path)
    when = dt.datetime.fromtimestamp(os.path.getmtime(path)).strftime("%Y-%m-%d_%H%M%S")
    old, n = f"{base}_{when}{ext}", 2
    while os.path.exists(old):
        old, n = f"{base}_{when}_{n}{ext}", n + 1
    os.rename(path, old)
    return old


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True, help="folder under results/")
    ap.add_argument("--owner", required=True, help='name shown in the report, e.g. "Ada Lovelace"')
    ap.add_argument("--profile", default="iran",
                    help="the profile the results were made with; it decides which regional panel "
                         "and qpAdm setup the results are read against (default: iran)")
    ap.add_argument("--exclude", default="", help="steps to leave out even if finished, as in run_all.sh -x")
    ap.add_argument("--json", help="default: results/NAME/ancestry_report.json, so two people never share a file")
    ap.add_argument("--html", help="default: reports/<Full_Name>_<profile>_<id>.html; an earlier report is kept, not overwritten")
    ap.add_argument("--template", default=os.path.join(REPO, "resources/report/template.html"))
    a = ap.parse_args()
    R = os.path.join(REPO, "results", a.name)
    if not os.path.isdir(R):
        sys.exit(f"ERROR: no results folder at {R}")
    FOLDER[0] = a.name
    a.json = a.json or os.path.join(R, "ancestry_report.json")
    ref = lambda p: os.path.join(REPO, "reference", p)
    # The global profile names no regional panel or qpAdm setup of its own. If
    # those results exist anyway, they came from the default ones.
    qpadm_cfg = os.path.join(REPO, read_profile(a.profile).get("QPADM_FILE") or "resources/qpadm/west_asia.tsv")
    qpadm_panel = "aadr_qpadm_" + os.path.basename(qpadm_cfg)[:-len(".tsv")]
    regional_panel = "aadr_iran" if a.profile == "global" else f"aadr_{a.profile}"
    j = lambda p: os.path.join(R, p)

    step = own_results(R, a.profile, a.exclude.split())
    d1, d8, d9, d11 = step("1"), step("8"), step("9"), step("11")
    d5 = step("5")
    qc = keyval(os.path.join(d1, "summary.tsv"))
    inventory(1, "VCF quality summary", os.path.join(d1, "summary.tsv"), bool(qc))
    if qc.get("build") == "GRCh38":
        note("pass", "assembly", f"The genome is on GRCh38 ({qc.get('build_evidence', 'step 1')})")
    else:
        note("error", "assembly", f"Genome build is '{qc.get('build', 'unknown')}', expected GRCh38")
    apath = anno_path("aadr_common", regional_panel, qpadm_panel, "aadr_archaic_neanderthal")
    anno = read_anno(apath)
    v = re.match(r"(v[\d.p]+)_(\w+?)\.", os.path.basename(apath or ""))
    version = f"AADR {v.group(1)}, Human Origins" if v else "AADR, version unknown"
    lp = local_panel()

    world = build_global(step("3"), "world", "HGDP + 1000 Genomes panel", "World panel", ref("hgdp1kgp"), step("7"), WORLD_NAMES, anno, lp, 3)
    regional = build_global(step("4b"), "regional", "AADR regional panel", "Regional panel", ref(regional_panel), step("7b"), {}, anno, lp, 4)
    local = build_local(d11, lp, (provenance.owner_of(R) or {}).get("sample") or qc.get("sample")) if os.path.isdir(d11) else None
    if local is None and not os.path.isdir(d11):
        inventory(11, "RFMix local ancestry", d11, False)
    # Step 5 records which source list it used; older results all used this one.
    used = os.path.join(d5, "source_list.txt")
    sources = open(used, encoding="utf-8").read().strip() if os.path.exists(used) else "west_eurasia_full"
    panels = [f"aadr_sources_{sources}"] + (["aadr_sources_full"] if sources == "west_eurasia_full" else [])
    mixture = build_mixture(d5, first_existing(*panels), anno, version)
    qpadm = build_qpadm(d8, ref(qpadm_panel), qpadm_cfg, anno, version)
    archaic = build_archaic(d9)

    not_run = ["unsupervised ADMIXTURE across a range of K", "runs of homozygosity"]
    if qc.get("records_MT") == "0":
        not_run.append("mitochondrial haplogroup (the VCF has no chrM records)")
    if local and not {"Iran", "Caucasus"} & set(local["codes"]):
        not_run.append("local ancestry with Iran or Caucasus reference groups (this RFMix run did not include them)")
    fixed = [p for p, c in overrides().items() if c[0] is not None]
    note("info", "coordinates", f"{len(fixed)} sampling locations come from resources/report/coordinates.tsv because AADR lacks them or gives a point that "
         "contradicts its own locality; each one is explained there and in the population details")
    q = lambda k: num(qc.get(k))
    first = a.owner.split()[0]
    report = {
        "schema": "ancestry-report", "schema_version": 1, "generated": dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "owner": {"name": a.owner, "first": first, "initials": "".join(w[0] for w in a.owner.split())[:2].upper()},
        "assembly": qc.get("build"), "demo": False,
        "qc": {"records": q("records"), "snvs": q("type_SNV"), "indels": q("type_indel"), "depth": q("dp_median"), "ts_tv": q("ts_tv"),
               "het_hom": q("het_hom_alt_ratio"), "gq": q("gq_median"), "source": rel(os.path.join(d1, "summary.tsv"))} if qc else None,
        "global": {"models": [m for m in (world, regional) if m]}, "local": local,
        "ancient": {"mixture": mixture, "qpadm": qpadm, "archaic": archaic}, "aadr": version,
        "not_run": not_run,
        "inventory": INVENTORY, "validation": ISSUES}

    # The lab's sample ID identifies a person, so it must not travel in the file.
    leaks = keep_private(report, qc.get("sample"), qc.get("input"))
    if leaks:
        sys.exit("ERROR: the report would name the sample or the VCF's location; stopping. Found in: " + ", ".join(leaks))
    text = json.dumps(report, separators=(",", ":"), ensure_ascii=False)
    os.makedirs(os.path.dirname(a.json), exist_ok=True)
    with open(a.json, "w") as fh:
        fh.write(text)

    html = os.path.abspath(a.html or report_path(a.owner, a.name, a.profile, R))
    os.makedirs(os.path.dirname(html), exist_ok=True)
    tpl = open(a.template, encoding="utf-8").read()
    assets = open(os.path.join(REPO, "resources/report/map_assets.json")).read()
    for k, v in (("__TITLE__", f"{first}’s Genome"), ("__REPORT_JSON__", text.replace("</", "<\\/")), ("__MAP_ASSETS__", assets)):
        if k not in tpl:
            sys.exit(f"ERROR: {k} not found in the template")
        tpl = tpl.replace(k, v)
    if qpadm and qpadm["highlight"]:
        script = open(os.path.join(REPO, "resources/report/highlight.js"), encoding="utf-8").read()
        head, end, tail = tpl.rpartition("</body>")
        tpl = f"{head}<script>\n{script}</script>\n{end}{tail}"
    with open(html + ".part", "w", encoding="utf-8") as fh:
        fh.write(tpl)
    old = keep_previous(html)
    os.replace(html + ".part", html)
    with open(os.path.join(R, "report_path.txt"), "w", encoding="utf-8") as fh:
        fh.write(os.path.relpath(html, REPO) + "\n")

    print("Analyses")
    for i in INVENTORY:
        print(f"  {i['status']:10}step {i['step']:<3}{i['name']}  {i['detail']}")
    print("Checks")
    for i in ISSUES:
        print(f"  {i['level']:8}{i['check']}: {i['message']}")
    print(f"\nData:   {a.json}\nReport: {html} ({os.path.getsize(html)/1e6:.1f} MB)")
    if old:
        print(f"Kept:   {old} (the previous report)")
    if any(i["level"] == "error" for i in ISSUES):
        print("There are errors above. The report was still written and lists them.", file=sys.stderr)


if __name__ == "__main__":
    main()
