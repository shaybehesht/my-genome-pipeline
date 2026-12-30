#!/usr/bin/env python3
"""Proof of which genome, sample, profile and reference each result came from.

A result may be reused only when all of these still match what is being asked
for now. "The output file exists" is not evidence: the folder may hold another
person's results, or yours made with another profile or panel.

  results/NAME/.provenance/owner.json     the genome this folder belongs to
  results/NAME/.provenance/step_N.json    written when step N finished

The genome is identified by the SHA-256 of the whole VCF plus the sample ID,
never by its name or path. Each step file also records the inputs it depended
on and the SHA-256 of the outputs it wrote, so results changed since then, for
example by running one step by hand, stop counting as proof.

Everything stays in results/, on this computer. Standard library only.

  provenance.py genome VCF [SAMPLE]         print SHA-256 <tab> sample ID
  provenance.py plan     ... --steps LIST   print step <tab> run|skip <tab> why
  provenance.py claim    ...                record the folder's owner
  provenance.py stamp    ... --step N       record that step N finished
  provenance.py invalid  ...                print result folders not to use
  provenance.py sums FILE...                SHA-256 of each file
  provenance.py missing-chroms DIR          chromosomes the local panel lacks
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
# Raise this whenever a change to the analysis makes earlier results wrong.
ANALYSIS_VERSION = 4
AUTOSOMES = [str(c) for c in range(1, 23)]

_FIT = ["ancestry_proportions.tsv", "results.json", "nearest_populations.tsv",
        "group_probabilities.tsv", "pca_global.tsv", "summary.txt"]
# step -> folder under results/NAME, and the files that prove it finished.
OUTPUTS = {
    "1": ("01_explore", ["summary.tsv", "summary.txt"]),
    "3": ("03_ancestry", _FIT),
    "4b": ("04_regional", _FIT),
    "5": ("05_deep_ancestry", ["deep_proportions.tsv", "results.json", "summary.txt", "source_list.txt"]),
    "7": ("07_countries", ["by_country.tsv", "by_population.tsv"]),
    "7b": ("07_countries_regional", ["by_country.tsv", "by_population.tsv"]),
    "8": ("08_qpadm", ["models.tsv"]),
    "9": ("09_archaic", ["neanderthal.tsv", "summary.txt"]),
    "11": ("11_local_ancestry", ["segments.tsv"] + [f"chr{c}.msp.tsv" for c in AUTOSOMES]),
    "12": ("12_maps", ["maps.html"]),
}
# Everything else a report reads. These may be absent, but one that was there
# when the step finished has to be there unchanged: a report takes confidence
# values, sample counts and gaps from them. tests/test_safety.py checks that
# the report opens no results file that is missing from these two lists.
_FIT_MORE = ["proportion_sources.tsv", "pca_global_variance.tsv"]
OPTIONAL = {
    "3": _FIT_MORE, "4b": _FIT_MORE,
    "8": ["weights.tsv", "about.txt"],
    "11": ["work/balanced.tsv"] + [f"chr{c}.fb.tsv" for c in AUTOSOMES] + [f"work/chr{c}.sites.ref" for c in AUTOSOMES],
}
REFERENCE_STEPS = ("2", "4", "10")
NEEDS = {"3": ["2"], "7": ["2"], "4b": ["4"], "5": ["4"], "7b": ["4"], "11": ["10"]}


class WrongGenome(Exception):
    """The results folder belongs to somebody else."""


# ------------------------------------------------------------------ files
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def write_json(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
    os.replace(path + ".part", path)


def filled(path):
    return os.path.isfile(path) and os.path.getsize(path) > 0


def fingerprint(*paths):
    """One hash for a set of public reference files; None if any is missing.

    The panels are large and shared, so their hashes are remembered by size
    and modification time. A personal genome is always read in full instead.
    """
    if not paths or not all(filled(p) for p in paths):
        return None
    store = os.path.join(REPO, "reference", ".fingerprints.json")
    known = read_json(store) or {}
    out, changed = [], False
    for p in paths:
        key, st = os.path.relpath(p, REPO), os.stat(p)
        seen = [st.st_size, st.st_mtime_ns]
        if known.get(key, [None])[:-1] != seen:
            known[key] = seen + [sha256(p)]
            changed = True
        out.append(f"{os.path.basename(p)}:{known[key][-1]}")
    if changed and os.path.isdir(os.path.dirname(store)):
        write_json(store, known)
    return hashlib.sha256("\n".join(out).encode()).hexdigest()


# ------------------------------------------------------------------ the genome
def samples_in(vcf):
    if not vcf.endswith(".bcf"):
        with open(vcf, "rb") as fh:
            opener = gzip.open if fh.read(2) == b"\x1f\x8b" else open
        with opener(vcf, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    return line.rstrip("\r\n").split("\t")[9:]
                if not line.startswith("#"):
                    break
        return []
    r = subprocess.run(["bcftools", "query", "-l", vcf], capture_output=True, text=True, check=True)
    return r.stdout.split("\n")[:-1]


def genome_id(vcf, sample=""):
    """(SHA-256 of the file, sample ID). The sample defaults to the first."""
    path, st = os.path.abspath(vcf), os.stat(vcf)
    # run_all.sh hashes the genome once and hands the answer to its steps.
    known = os.environ.get("PIPELINE_GENOME_ID", "").split("\t")
    if known[:3] == [path, str(st.st_size), str(st.st_mtime_ns)] and len(known) == 4:
        digest = known[3]
    else:
        digest = sha256(vcf)
    people = samples_in(vcf)
    if not people:
        sys.exit(f"ERROR: no samples in {vcf}")
    if sample and sample not in people:
        sys.exit(f"ERROR: sample '{sample}' is not in the VCF. It holds: {', '.join(people[:20])}")
    return digest, sample or people[0]


# ------------------------------------------------------------------ references
def read_profile(name):
    path = os.path.join(REPO, "resources/profiles", name + ".conf")
    with open(path, encoding="utf-8") as fh:
        return dict(re.findall(r'^([A-Z_]+)="([^"]*)"', fh.read(), re.M))


def panel(folder):
    return fingerprint(*[os.path.join(folder, f) for f in ("ref.bed", "ref.bim", "ref.fam", "labels.tsv")])


def global_panel():
    return panel(os.path.join(REPO, "reference/hgdp1kgp/prepared"))


def missing_chroms(folder):
    """Autosomes without a finished phased reference. The index is written
    last, so a chromosome without one was interrupted."""
    return [c for c in AUTOSOMES
            if not all(filled(os.path.join(folder, f"chr{c}{e}")) for e in (".phased.bcf", ".phased.bcf.csi", ".gmap"))]


def reference_ready(step, profile):
    """None if the shared panel this step builds is complete, else why not."""
    if step == "2":
        return None if global_panel() else "the global panel is missing or incomplete"
    if step == "10":
        d = os.path.join(REPO, "reference/local_ancestry")
        gone = missing_chroms(d)
        if len(gone) == 22 or not filled(os.path.join(d, "sample_map.tsv")):
            return "the local-ancestry panel is not built"
        return f"chromosome {', '.join(gone)} not finished" if gone else None
    d = os.path.join(REPO, "reference", "aadr_" + profile)
    if not (panel(os.path.join(d, "prepared")) and filled(os.path.join(d, "prepared/selection.tsv"))):
        return "the regional panel is missing or incomplete"
    region = os.path.join(REPO, read_profile(profile)["REGION_FILE"])
    built = os.path.join(d, "prepared/region_file.sha256")
    if filled(built) and open(built).read().split()[0] != sha256(region):
        return "the region file changed since the panel was built"
    return None


def inputs_of(step, profile, results, excluded=()):
    """What this step's answer depends on, besides the genome."""
    conf = read_profile(profile)
    res = lambda p: fingerprint(os.path.join(REPO, p)) if p else None
    with open(os.path.join(REPO, "scripts/lib/aadr_common.sh"), encoding="utf-8") as fh:
        aadr = re.search(r"AADR_VERSION:=([^}]+)", fh.read()).group(1)
    regional = lambda: panel(os.path.join(REPO, f"reference/aadr_{profile}/prepared"))
    if step == "3":
        return {"panel": global_panel()}
    if step == "4b":
        return {"profile": profile, "panel": regional()}
    if step == "5":
        return {"profile": profile, "panel": regional(), "aadr": aadr,
                "sources": res(f"resources/sources/{conf.get('SOURCES', 'west_eurasia_full')}.tsv")}
    if step == "7":
        return {"panel": global_panel(), "countries": res("resources/countries/hgdp1kgp.tsv")}
    if step == "7b":
        return {"profile": profile, "panel": regional()}
    if step == "8":
        return {"profile": profile, "setup": res(conf.get("QPADM_FILE")), "aadr": aadr}
    if step == "9":
        return {"setup": res("resources/archaic/neanderthal.tsv"), "aadr": aadr}
    if step == "11":
        d = os.path.join(REPO, "reference/local_ancestry")
        return {"panel": fingerprint(os.path.join(d, "sample_map.tsv"),
                                     *[os.path.join(d, f"chr{c}{e}") for c in AUTOSOMES for e in (".phased.bcf", ".gmap")])}
    if step == "12":
        # The maps are drawn from these steps, so they are only as good.
        drawn = {}
        for s in ("3", "8", "11"):
            st = read_json(stamp_path(results, s)) or {}
            drawn[s] = st.get("outputs") if s in conf["STEPS"].split() and s not in excluded else None
        return {"profile": profile, "drawn_from": hashlib.sha256(json.dumps(drawn, sort_keys=True).encode()).hexdigest()}
    return {}


# ------------------------------------------------------------------ stamps
def stamp_path(results, step):
    return os.path.join(results, ".provenance", f"step_{step}.json")


def outputs_of(step, results):
    """SHA-256 of each file that proves the step finished, or None."""
    folder, need = OUTPUTS[step]
    paths = {f: os.path.join(results, folder, f) for f in need}
    if not all(filled(p) for p in paths.values()):
        return None
    paths.update({f: os.path.join(results, folder, f) for f in OPTIONAL.get(step, [])
                  if filled(os.path.join(results, folder, f))})
    return {f: sha256(p) for f, p in paths.items()}


def why_not(step, results, genome, sample, profile, excluded=()):
    """None if this step's results can be reused, else the reason they cannot."""
    st = read_json(stamp_path(results, step))
    now = outputs_of(step, results)
    if st is None:
        return "not finished yet" if now is None else "results found, but nothing proves whose they are"
    if [st.get("genome"), st.get("sample")] != [genome, sample]:
        return "made from another genome or sample"
    if st.get("analysis_version") != ANALYSIS_VERSION:
        return "made by an older version of the analysis"
    want = inputs_of(step, profile, results, excluded)
    if st.get("inputs") != want or None in want.values():
        was = (st.get("inputs") or {}).get("profile", profile)
        return f"made with the {was} profile" if was != profile else "the reference it used has changed"
    if now != st.get("outputs"):
        return "the results changed or went missing since that step finished"
    return None


def check_owner(results, genome, sample, vcf):
    """Refuse a folder that holds another genome's results."""
    name = os.path.basename(os.path.normpath(results))
    advice = (f"Nothing was reused or changed. Give this genome a folder of its own with -n NEWNAME, "
              f"or pass -F to delete what is in results/{name} and start again.")
    own = read_json(os.path.join(results, ".provenance", "owner.json"))
    if own:
        if own.get("genome") != genome:
            raise WrongGenome(f"results/{name} belongs to a different genome file. {advice}")
        if own.get("sample") != sample:
            raise WrongGenome(f"results/{name} belongs to another sample in this VCF. {advice}")
        return
    # Folders from before ownership was recorded: step 1 noted the file and
    # sample. A mismatch is refused; a match is still not proof, so every step
    # is redone.
    old = os.path.join(results, "01_explore", "summary.tsv")
    if filled(old):
        with open(old, encoding="utf-8", errors="replace") as fh:
            qc = dict(l.rstrip("\n").split("\t", 1) for l in fh if "\t" in l)
        same_file = os.path.abspath(qc.get("input", vcf)) == os.path.abspath(vcf)
        if not same_file or qc.get("sample", sample) != sample:
            raise WrongGenome(f"results/{name} was made from another VCF or sample. {advice}")


def plan(results, genome, sample, profile, steps, force=False, force_refs=False, excluded=()):
    """[(step, 'run' or 'skip', reason)] in order."""
    out, running = [], set()
    for s in steps:
        if s in REFERENCE_STEPS:
            why = "asked for with -R" if force_refs else reference_ready(s, profile)
        elif force:
            why = "asked for with -F"
        elif any(r in running for r in NEEDS.get(s, [])):
            why = "its reference panel is being built"
        elif s == "12" and running:
            why = "a step it draws on is running"
        else:
            why = why_not(s, results, genome, sample, profile, excluded)
        if why:
            running.add(s)
        fine = "complete" if s in REFERENCE_STEPS else "verified: same genome, sample and reference"
        out.append((s, "run" if why else "skip", why or fine))
    return out


def stamp(results, genome, sample, profile, step, excluded=()):
    done = outputs_of(step, results)
    if done is None:
        folder, need = OUTPUTS[step]
        gone = [f for f in need if not filled(os.path.join(results, folder, f))]
        sys.exit(f"ERROR: step {step} did not write {', '.join(gone[:4])}"
                 + (f" and {len(gone) - 4} more" if len(gone) > 4 else ""))
    write_json(stamp_path(results, step), {
        "step": step, "genome": genome, "sample": sample, "analysis_version": ANALYSIS_VERSION,
        "inputs": inputs_of(step, profile, results, excluded), "outputs": done})


def owner_of(results):
    """The genome and sample a folder belongs to, or None if it was never
    recorded: the steps were run by hand and nothing in it can be verified."""
    return read_json(os.path.join(results, ".provenance", "owner.json"))


def unverified(results, profile, excluded=()):
    """{step: reason} for results a report must leave out.

    Empty does not mean verified: ask owner_of() whether there was anything to
    check against.
    """
    own = owner_of(results)
    if not own:
        return {s: "left out with -x" for s in excluded if s in OUTPUTS}
    steps = read_profile(profile)["STEPS"].split()
    bad = {}
    for s in OUTPUTS:
        if s in excluded:
            bad[s] = "left out with -x"
        elif s not in steps:
            bad[s] = f"not part of the {profile} profile"
        else:
            why = why_not(s, results, own["genome"], own["sample"], profile, excluded)
            if why:
                bad[s] = why
    return bad


# ------------------------------------------------------------------ command line
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["genome", "plan", "claim", "stamp", "invalid", "missing-chroms", "sums"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("--results")
    ap.add_argument("--input")
    ap.add_argument("--sample", default="")
    ap.add_argument("--profile", default="global")
    ap.add_argument("--steps", default="")
    ap.add_argument("--step", default="")
    ap.add_argument("--exclude", default="", help="steps the user left out with -x")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--force-references", action="store_true")
    a = ap.parse_args()
    out = a.exclude.split()

    if a.command == "genome":
        print("\t".join(genome_id(*a.args[:2])))
        return
    if a.command == "missing-chroms":
        print(" ".join(missing_chroms(a.args[0])))
        return
    if a.command == "sums":
        for path in a.args:
            print(sha256(path) if filled(path) else "missing", os.path.basename(path), sep="\t")
        return
    if a.command == "invalid":
        bad = unverified(a.results, a.profile, out)
        print(" ".join(OUTPUTS[s][0] for s in bad))
        return
    genome, sample = genome_id(a.input, a.sample)
    if a.command == "claim":
        write_json(os.path.join(a.results, ".provenance", "owner.json"), {"genome": genome, "sample": sample})
    elif a.command == "stamp":
        stamp(a.results, genome, sample, a.profile, a.step, out)
    elif a.command == "plan":
        try:
            if not a.force:
                check_owner(a.results, genome, sample, a.input)
        except WrongGenome as e:
            sys.exit(f"ERROR: {e}")
        for row in plan(a.results, genome, sample, a.profile, a.steps.split(), a.force, a.force_references, out):
            print("\t".join(row))


if __name__ == "__main__":
    main()
