#!/usr/bin/env bash
#
# Self-test with made-up data only. Run it after installing, before using a
# real genome or downloading the reference panel:
#
#   bash tests/run_tests.sh
#
# 1. Step 1 on tests/data/test_genome.vcf.gz (a synthetic VCF).
# 2. Step 3 on a simulated reference panel and a simulated genome whose
#    ancestry is known (70% GroupA, 30% GroupB): checks the estimate.
# 3. If plink2 and zstd are installed: step 2 on a small fake panel archive,
#    then step 3 on its output (checks the whole chain without the 15 GB download).
# 4. Step 4's AADR reader on a made-up AADR release: selection rules, hg19 to
#    GRCh38 liftover, allele coding and every genotype.
#
# 5. The safety tests: nobody gets another person's results, too little overlap
#    is an error, and record order does not matter (tests/test_safety.py, and
#    Test 14, which runs the whole pipeline for two made-up people).
#
# Everything goes to a temporary folder.

set -uo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
cd "$REPO_DIR"
PYTHON=${PYTHON:-python3}
FAILED=0
pass() { echo "PASS  $*"; }
fail() { echo "FAIL  $*"; FAILED=1; }
skip() { echo "SKIP  $*"; }
val() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$2"; }
between() { awk -v x="$1" -v lo="$2" -v hi="$3" 'BEGIN { exit !(x >= lo && x <= hi) }'; }

# ------------------------------------------------------------------ 1. step 1
echo "== Step 1: explore a synthetic VCF"
cp tests/data/test_genome.vcf.gz "$TMP/test_genome.vcf.gz"
if bash scripts/01_explore_vcf.sh -i "$TMP/test_genome.vcf.gz" -o "$TMP/explore" >"$TMP/step1.log" 2>&1; then
  S="$TMP/explore/summary.tsv"
  [[ $(val build "$S") == GRCh38 ]] && pass "build detected as GRCh38" || fail "build: $(val build "$S")"
  [[ $(val records "$S") == 3182 ]] && pass "3182 records counted" || fail "records: $(val records "$S")"
  [[ $(val sex_check "$S") == XY-like ]] && pass "chromosomal sex check" || fail "sex check: $(val sex_check "$S")"
  between "$(val ts_tv "$S")" 1.8 2.4 && pass "Ts/Tv $(val ts_tv "$S")" || fail "Ts/Tv $(val ts_tv "$S")"
  between "$(val het_ab_median "$S")" 0.45 0.55 && pass "het allele balance $(val het_ab_median "$S")" \
    || fail "het allele balance $(val het_ab_median "$S")"
else
  fail "step 1 exited with an error:"; tail -20 "$TMP/step1.log"
fi

# ------------------------------------------------------------------ 2. step 3 on a simulated panel
echo "== Step 3: ancestry on a simulated panel (truth: 70% GroupA, 30% GroupB)"
check_proportions() {
  local P=$1/ancestry_proportions.tsv
  local qa qb
  qa=$(awk -F'\t' '$1 == "GroupA" { print $2 }' "$P")
  qb=$(awk -F'\t' '$1 == "GroupB" { print $2 }' "$P")
  between "$qa" 0.62 0.78 && pass "GroupA estimated at $qa" || fail "GroupA estimated at $qa"
  between "$qb" 0.22 0.38 && pass "GroupB estimated at $qb" || fail "GroupB estimated at $qb"
  if "$PYTHON" -c "import matplotlib" 2>/dev/null; then
    [[ -s $1/report.html ]] && pass "HTML report written" || fail "no report.html"
  else
    skip "figures and HTML report (matplotlib not installed)"
  fi
}
if "$PYTHON" tests/simulate_reference.py "$TMP/sim" --mix A1:0.7,B2:0.3 >/dev/null \
   && bgzip "$TMP/sim/test_genome.vcf" \
   && bash scripts/03_ancestry.sh -i "$TMP/sim/test_genome.vcf.gz" -r "$TMP/sim" -o "$TMP/anc" \
        -x ADMX -b 20 >"$TMP/step3.log" 2>&1; then
  check_proportions "$TMP/anc"
else
  fail "step 3 exited with an error:"; tail -20 "$TMP/step3.log"
fi

# ------------------------------------------------------------------ 3. step 2 + 3 on a fake archive
echo "== Step 2 + 3: prepare a fake panel archive, then run ancestry on it"
if command -v plink2 >/dev/null && command -v zstd >/dev/null; then
  F="$TMP/fake"; mkdir -p "$F"
  plink2 --bfile "$TMP/sim/ref" --make-pgen vzs --out "$F/GRCh38_TEST_ALL" >"$TMP/fake.log" 2>&1
  awk -F'\t' 'BEGIN { OFS = "\t"; print "#IID", "SEX", "SuperPop", "Population" }
              NR > 1 { print $1, "NA", $2, $3 }' "$TMP/sim/labels.tsv" > "$F/GRCh38_TEST_ALL.psam"
  printf '#IID\nA1_1\nB1_1\n' > "$F/GRCh38_TEST.king.cutoff.out.id"
  (cd "$F" && tar -cf - GRCh38_TEST_ALL.pgen GRCh38_TEST_ALL.pvar.zst GRCh38_TEST_ALL.psam \
     GRCh38_TEST.king.cutoff.out.id | zstd -q -o "$TMP/fake_panel.tar.zst")
  if bash scripts/02_prepare_reference.sh -d "$TMP/refroot" -a "$TMP/fake_panel.tar.zst" -t 2 \
       >"$TMP/step2.log" 2>&1; then
    PREP="$TMP/refroot/hgdp1kgp/prepared"
    n_snps=$(wc -l < "$PREP/ref.bim" | tr -d ' ')
    n_samp=$(wc -l < "$PREP/ref.fam" | tr -d ' ')
    (( n_snps > 1000 )) && pass "step 2 kept $n_snps SNPs after QC and pruning" || fail "step 2 kept $n_snps SNPs"
    [[ $n_samp == 638 ]] && pass "step 2 removed the 2 related samples" || fail "step 2 kept $n_samp samples (expected 638)"
    if bash scripts/03_ancestry.sh -i "$TMP/sim/test_genome.vcf.gz" -r "$PREP" -o "$TMP/anc2" \
         -x ADMX -b 20 >"$TMP/step3b.log" 2>&1; then
      check_proportions "$TMP/anc2"
    else
      fail "step 3 on the prepared fake panel:"; tail -20 "$TMP/step3b.log"
    fi
  else
    fail "step 2 exited with an error:"; tail -30 "$TMP/step2.log"
  fi
else
  skip "plink2 or zstd not installed (conda env create -f environment.yml)"
fi

# ------------------------------------------------- 4. step 4 (AADR reader)
echo
echo "== Step 4: build a regional panel from a made-up AADR release"
if "$PYTHON" -c "import numpy" >/dev/null 2>&1; then
  # The fake release puts chr1 on a plus-strand chain and chr2 on a minus-strand
  # one, so the two runs below cover both the default (minus-strand variants
  # dropped) and --keep-minus-strand (kept and complemented).
  if "$PYTHON" -I tests/simulate_aadr.py --out "$TMP/fake_aadr" >"$TMP/sim_aadr.log" 2>&1 \
     && "$PYTHON" -I scripts/lib/aadr_build.py \
          --anno "$TMP/fake_aadr/test.anno" --ind "$TMP/fake_aadr/test.ind" \
          --snp "$TMP/fake_aadr/test.snp" --geno "$TMP/fake_aadr/test.geno" \
          --region-file "$TMP/fake_aadr/test_regions.tsv" \
          --chain "$TMP/fake_aadr/test.chain" --out "$TMP/fake_default" \
          >"$TMP/step4default.log" 2>&1 \
     && "$PYTHON" -I scripts/lib/aadr_build.py \
          --anno "$TMP/fake_aadr/test.anno" --ind "$TMP/fake_aadr/test.ind" \
          --snp "$TMP/fake_aadr/test.snp" --geno "$TMP/fake_aadr/test.geno" \
          --region-file "$TMP/fake_aadr/test_regions.tsv" --keep-minus-strand \
          --chain "$TMP/fake_aadr/test.chain" --out "$TMP/fake_panel" \
          >"$TMP/step4.log" 2>&1; then
    n_chr2=$(awk '$1 == 2' "$TMP/fake_default/ref.bim" | wc -l | tr -d ' ')
    n_chr1=$(awk '$1 == 1' "$TMP/fake_default/ref.bim" | wc -l | tr -d ' ')
    if [[ $n_chr2 -eq 0 && $n_chr1 -gt 0 ]]; then
      pass "minus-strand variants dropped by default ($n_chr1 kept, $n_chr2 on the minus strand)"
    else
      fail "default run kept $n_chr2 minus-strand variants and $n_chr1 plus-strand ones"
    fi
    if "$PYTHON" -I tests/check_aadr_panel.py --fake "$TMP/fake_aadr" \
         --panel "$TMP/fake_panel" >"$TMP/step4check.log" 2>&1; then
      n_checks=$(grep -c "^  PASS" "$TMP/step4check.log" || true)
      pass "AADR reader: $n_checks checks (selection, liftover, alleles, genotypes)"
    else
      fail "AADR panel checks:"; grep -E "^  (FAIL|PASS)" "$TMP/step4check.log" | tail -20
    fi
  else
    fail "building the fake AADR panel:"; tail -20 "$TMP/step4.log" "$TMP/sim_aadr.log"
  fi

  # The region files that ship with the repo must parse and be self-consistent.
  for rf in resources/regions/*.tsv; do
    if "$PYTHON" - "$rf" <<'EOF' >"$TMP/region.log" 2>&1
import sys
bad = []
for n, line in enumerate(open(sys.argv[1], encoding="utf-8"), 1):
    line = line.rstrip("\n")
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    f = line.split("\t")
    if len(f) < 3 or f[0] not in ("group", "country", "locality"):
        bad.append(n)
    elif f[0] == "locality" and (len(f) < 5 or not f[4].strip()):
        bad.append(n)
if bad:
    sys.exit("bad rules on lines: " + ", ".join(map(str, bad)))
EOF
    then
      pass "region file $(basename "$rf") parses"
    else
      fail "region file $(basename "$rf"): $(cat "$TMP/region.log")"
    fi
  done
  # ---------------------------------------------------------------- test 5
  echo
  echo "Test 5: deep (ancient) ancestry, end to end on the fake release"
  echo "---------------------------------------------------------------"
  D="$TMP/deep"
  mkdir -p "$D"
  BUILD=(--anno "$TMP/aadr/test.anno" --ind "$TMP/aadr/test.ind"
         --snp "$TMP/aadr/test.snp" --geno "$TMP/aadr/test.geno"
         --chain "$TMP/aadr/test.chain")
  if "$PYTHON" -I "$REPO_DIR/tests/simulate_aadr.py" --out "$D/fake" --snps 6000 \
       >"$D/sim.log" 2>&1; then
    pass "fake release with ancient populations and a target genome"
  else
    fail "simulate_aadr.py with ancient populations: $(tail -3 "$D/sim.log")"
  fi
  BUILD=(--anno "$D/fake/test.anno" --ind "$D/fake/test.ind"
         --snp "$D/fake/test.snp" --geno "$D/fake/test.geno"
         --chain "$D/fake/test.chain")
  "$PYTHON" -I "$REPO_DIR/scripts/lib/aadr_build.py" "${BUILD[@]}" \
    --region-file "$D/fake/test_regions.tsv" --out "$D/present" \
    >"$D/present.log" 2>&1 \
    && pass "present-day panel built" || fail "present-day panel: $(tail -3 "$D/present.log")"
  "$PYTHON" -I "$REPO_DIR/scripts/lib/aadr_build.py" "${BUILD[@]}" \
    --region-file "$D/fake/test_sources.tsv" --max-date-bp inf \
    --min-per-population 2 --max-per-population 0 --out "$D/sources" \
    >"$D/sources.log" 2>&1 \
    && pass "ancient source panel built" || fail "source panel: $(tail -3 "$D/sources.log")"

  if "$PYTHON" -I "$REPO_DIR/scripts/lib/deep_ancestry.py" --ref "$D/present" \
       --sources "$D/sources" --calls "$D/fake/target_calls.tsv" --out "$D/out" \
       --bootstrap 40 --min-alleles 4 --block-mb 0.4 >"$D/deep.log" 2>&1; then
    pass "deep_ancestry.py ran"
    # The target was drawn as 70% Oldland_N + 30% Steppeland_BA. The two other
    # sources are decoys and should take nothing.
    if "$PYTHON" - "$D/out/deep_proportions.tsv" <<'EOF' >"$D/check.log" 2>&1
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t").set_index("source")["proportion"]
want = {"Oldland_N": 0.70, "Steppeland_BA": 0.30}
for k, v in want.items():
    got = float(d.get(k, 0.0))
    if abs(got - v) > 0.08:
        sys.exit(f"{k}: got {got:.3f}, expected {v:.2f} +/- 0.08")
for k in ("Coldland_HG", "Gamman"):
    got = float(d.get(k, 0.0))
    if got > 0.05:
        sys.exit(f"decoy source {k} took {got:.3f}")
EOF
    then
      pass "proportions recover the 70/30 mixture and reject both decoys"
    else
      fail "proportions: $(cat "$D/check.log")"
    fi
    for f in deep_proportions.tsv pca_deep.tsv nearest_sources.tsv summary.txt; do
      [[ -s "$D/out/$f" ]] && pass "wrote $f" || fail "missing $f"
    done
    grep -q "Model fit" "$D/out/summary.txt" \
      && pass "summary reports the model-fit diagnostic" \
      || fail "summary has no model-fit section"
  else
    fail "deep_ancestry.py: $(tail -5 "$D/deep.log")"
  fi

  # ---------------------------------------------------------------- test 6
  echo
  echo "Test 6: combined report"
  echo "---------------------------------------------------------------"
  if "$PYTHON" -c "import pandas" 2>/dev/null; then
    cp "$D/present/selection.tsv" "$D/out/" 2>/dev/null || true
    if "$PYTHON" -I "$REPO_DIR/scripts/lib/combined_report.py" \
         --deep-dir "$D/out" --panel "$D/present" --panel "$D/sources" \
         --world "$REPO_DIR/resources/world_land.json" --sample TEST \
         --out "$D/report.html" >"$D/report.log" 2>&1; then
      pass "combined_report.py ran"
      grep -q "<svg" "$D/report.html" && pass "map drawn" || fail "no map in the report"
      grep -q "Deep ancestry" "$D/report.html" \
        && pass "deep section present" || fail "no deep section"
      grep -q "How to read this" "$D/report.html" \
        && pass "caveats present" || fail "no caveats"
    else
      fail "combined_report.py: $(tail -3 "$D/report.log")"
    fi
  else
    skip "pandas not installed, skipping the combined report"
  fi
  # ---------------------------------------------------------------- test 7
  echo
  echo "Test 7: ancestry by country and by population"
  echo "---------------------------------------------------------------"
  # The synthetic panel's selection.tsv carries a country per individual, so
  # this also exercises the path that needs no mapping file.
  if "$PYTHON" -c "import pandas" 2>/dev/null && [[ -s "$D/present/selection.tsv" ]]; then
    if "$PYTHON" -I "$REPO_DIR/scripts/lib/country_ancestry.py" \
         --ref "$D/present" --calls "$D/fake/target_calls.tsv" \
         --out "$D/countries" --bootstrap 20 --min-samples 4 \
         >"$D/countries.log" 2>&1; then
      pass "country_ancestry.py ran"
      if "$PYTHON" - "$D/countries/by_country.tsv" "$D/countries/by_population.tsv" \
           <<'EOF' >"$D/ccheck.log" 2>&1
import sys, pandas as pd
for path in sys.argv[1:]:
    d = pd.read_csv(path, sep="\t")
    total = d["proportion"].sum()
    if abs(total - 1.0) > 0.01:
        sys.exit(f"{path}: proportions sum to {total:.4f}, not 1")
    if (d["proportion"] < -1e-9).any():
        sys.exit(f"{path}: a proportion is negative")
    bad = d[(d["ci_low"] > d["proportion"] + 1e-6)
            | (d["ci_high"] < d["proportion"] - 1e-6)]
    if len(bad):
        sys.exit(f"{path}: {len(bad)} interval(s) exclude the estimate")
EOF
      then
        pass "proportions sum to 1 and sit inside their intervals"
      else
        fail "proportions: $(cat "$D/ccheck.log")"
      fi
      grep -q "<svg\|By country" "$D/countries/report.html" \
        && pass "country report written" || fail "country report looks empty"
    else
      fail "country_ancestry.py: $(tail -3 "$D/countries.log")"
    fi

    # Every population in a shipped map must exist, and vice versa, or someone
    # cloning this repo gets a country breakdown with silent holes in it.
    if [[ -s "$REPO_DIR/reference/hgdp1kgp/prepared/labels.tsv" ]]; then
      if "$PYTHON" - "$REPO_DIR/reference/hgdp1kgp/prepared/labels.tsv" \
           "$REPO_DIR/resources/countries/hgdp1kgp.tsv" <<'EOF' >"$D/map.log" 2>&1
import sys, pandas as pd
panel = set(pd.read_csv(sys.argv[1], sep="\t", dtype=str)["population"])
mapped = set()
for line in open(sys.argv[2], encoding="utf-8"):
    line = line.rstrip("\n")
    if not line.strip() or line.startswith("#") or line.startswith("population\t"):
        continue
    mapped.add(line.split("\t")[0])
missing = sorted(panel - mapped)
extra = sorted(mapped - panel)
if missing:
    sys.exit("no country for: " + ", ".join(missing))
if extra:
    sys.exit("map names populations the panel lacks: " + ", ".join(extra))
EOF
      then
        pass "every panel population has a country, and no strays"
      else
        fail "country map: $(cat "$D/map.log")"
      fi
    else
      skip "global panel not prepared, skipping the country-map check"
    fi
  else
    skip "pandas missing or test 5 did not run, skipping the country test"
  fi

  # ---------------------------------------------------------------- test 9
  echo
  echo "Test 9: qpAdm setup and genotype packing"
  echo "---------------------------------------------------------------"
  # The packer writes PLINK1 .bed by hand. Bit order is the classic place for a
  # silent error -- genotypes come out transposed or allele-swapped and every
  # downstream number is quietly wrong -- so round-trip it through the reader
  # the rest of the pipeline uses.
  if "$PYTHON" -I - "$REPO_DIR" "$D/pack" <<'EOF' >"$D/pack.log" 2>&1
import os, sys
import numpy as np, pandas as pd
repo, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(repo, "scripts", "lib"))
from qpadm_prep import pack_variant, BED_MAGIC
from ancestry import Bed

rng = np.random.default_rng(7)
n_snp, n_ind = 97, 23
truth = rng.integers(0, 3, size=(n_snp, n_ind)).astype(np.int16)
truth[rng.random((n_snp, n_ind)) < 0.08] = -1      # scatter some missing calls

os.makedirs(out, exist_ok=True)
pref = os.path.join(out, "ref")
with open(pref + ".bed", "wb") as fh:
    fh.write(BED_MAGIC)
    for i in range(n_snp):
        fh.write(pack_variant(truth[i]))
pd.DataFrame({"chrom": 1, "id": [f"1:{i}:A:G" for i in range(n_snp)],
              "cm": 0, "pos": range(n_snp), "a1": "G", "a2": "A"}
             ).to_csv(pref + ".bim", sep="\t", header=False, index=False)
pd.DataFrame({"fid": [f"P{i%3}" for i in range(n_ind)],
              "iid": [f"s{i}" for i in range(n_ind)],
              "pat": 0, "mat": 0, "sex": 0, "phe": -9}
             ).to_csv(pref + ".fam", sep=" ", header=False, index=False)

back = Bed(pref).genotypes(np.arange(n_snp))
if back.shape != truth.shape:
    sys.exit(f"shape changed: wrote {truth.shape}, read {back.shape}")
bad = int((back != truth).sum())
if bad:
    where = np.argwhere(back != truth)[:3]
    sys.exit(f"{bad} genotype(s) changed, e.g. at {where.tolist()}")
EOF
  then
    pass "genotypes survive a .bed write/read round-trip, missing calls included"
  else
    fail "bed packing: $(tail -2 "$D/pack.log")"
  fi

  # A setup file that silently loses a population would be reported as a test
  # of sources it never used, so check the parse and the generated rules.
  for SETUP in "$REPO_DIR"/resources/qpadm/*.tsv; do
  if "$PYTHON" -I - "$REPO_DIR" "$SETUP" <<'EOF' >"$D/setup.log" 2>&1
import os, sys
repo = sys.argv[1]
sys.path.insert(0, os.path.join(repo, "scripts", "lib"))
from qpadm_prep import read_model
path = sys.argv[2]
rights, lefts, models = read_model(path)
if len(rights) < 4:
    sys.exit(f"only {len(rights)} right populations parsed")
if not models:
    sys.exit("no models parsed")
for m in models:
    unknown = [x for x in m["left"] if x not in lefts]
    if unknown:
        sys.exit(f"model {m['name']} names undefined source(s): {unknown}")
    # One source is a different question (does this genome descend from that
    # group alone?), so it has to be asked for by name, and it is only worth
    # asking with outgroups close enough to say no.
    if len(m["left"]) < 2 and not (m["name"].startswith("1way_") and m["add_right"]):
        sys.exit(f"model {m['name']} has fewer than two sources")
    wrong = [x for x in m["add_right"] if x not in lefts or x in m["left"]]
    if wrong:
        sys.exit(f"model {m['name']} cannot add as right: {wrong}")
    stray = [x for x in m["drop_right"] if x not in rights]
    if stray:
        sys.exit(f"model {m['name']} drops right pop(s) that do not exist: {stray}")
    # Dropping every outgroup would leave nothing to test against.
    if len(rights) - len(m["drop_right"]) < 3:
        sys.exit(f"model {m['name']} leaves fewer than three outgroups")
# A population used as both an outgroup and a source cannot carry two labels
# in one .fam, so the setup must not ask for that.
for name, groups in lefts.items():
    for g in groups:
        for rname, rgroups in rights.items():
            if g in rgroups:
                sys.exit(f"AADR group {g} is both right '{rname}' and left '{name}'")
EOF
  then
    pass "qpAdm setup $(basename "$SETUP") parses and every model is well formed"
  else
    fail "qpAdm setup $(basename "$SETUP"): $(cat "$D/setup.log")"
  fi
  done

  # The real end-to-end run needs R, ADMIXTOOLS2 and a built panel.
  if [[ -s "$REPO_DIR/results/SIM_QPADM/08_qpadm/models.tsv" ]] \
     || [[ -s "$REPO_DIR/reference/aadr_qpadm_west_asia/raw/ref.bed" ]]; then
    if command -v Rscript >/dev/null 2>&1 && R_LIBS_USER="$(source scripts/lib/files.sh; r_library "$REPO_DIR")" Rscript -e \
         '.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); quit(status = if (requireNamespace("admixtools", quietly = TRUE)) 0 else 1)' \
         >/dev/null 2>&1; then
      pass "ADMIXTOOLS2 is installed and loadable"
    else
      skip "ADMIXTOOLS2 not installed (bash scripts/08_qpadm.sh -I)"
    fi
  else
    skip "no qpAdm panel built, skipping the ADMIXTOOLS2 check"
  fi

  # --------------------------------------------------------------- test 11
  echo
  echo "Test 11: the qpAdm report flags broken fits"
  echo "---------------------------------------------------------------"
  # A model can clear p = 0.05 and still be nonsense, with weights like 155%
  # and -242%. Those have to read as broken, not as a rival explanation, so
  # feed the report a model of each kind and check what it says about them.
  mkdir -p "$D/qrep"
  cat > "$D/qrep/models.tsv" <<'EOF'
model	n_sources	n_outgroups	p_value	chisq	verdict	weights_in_range	left	note
good	2	8	0.40	2.1	not rejected	TRUE	A;B	a sound fit
blown	2	8	0.30	3.0	not rejected	TRUE	A;B	weights far outside 0-1
dead	2	8	0.000001	44.0	rejected	TRUE	A;B	rejected outright
EOF
  cat > "$D/qrep/weights.tsv" <<'EOF'
model	source	weight	se	p_value	verdict
good	A	0.60	0.05	0.40	not rejected
good	B	0.40	0.05	0.40	not rejected
blown	A	1.55	0.61	0.30	not rejected
blown	B	-2.42	1.62	0.30	not rejected
dead	A	0.70	0.07	0.000001	rejected
dead	B	0.30	0.07	0.000001	rejected
EOF
  if "$PYTHON" -I "$REPO_DIR/scripts/lib/qpadm_report.py" --indir "$D/qrep" \
       --sample TESTER >"$D/qrep.log" 2>&1; then
    H="$D/qrep/report.html"
    if grep -q "above 100%" "$H" && grep -q "below zero" "$H"; then
      pass "weights above 100% and below zero are both called out"
    else
      fail "the report does not flag out-of-range weights"
    fi
    # "One model stands up" is the test: the blown model must not be counted
    # among the survivors even though its p-value passes.
    if grep -q "One model stands up" "$H"; then
      pass "a model with broken weights is not counted as surviving"
    else
      fail "survivor count includes a model with broken weights: $(grep -o 'models stand up' "$H" | head -1)"
    fi
    if grep -q "rejected, so these numbers" "$H"; then
      pass "the rejected model's weights carry a warning"
    else
      fail "rejected weights are shown without a warning"
    fi
  else
    fail "qpadm_report.py: $(tail -2 "$D/qrep.log")"
  fi

  # --------------------------------------------------------------- test 10
  echo
  echo "Test 10: Neanderthal setup is well formed"
  echo "---------------------------------------------------------------"
  # The f4 ratio is only meaningful if the two Neanderthals in it are separate
  # genomes. Putting one individual in both the anchor and the denominator
  # position produces a number near 1 that looks like an answer, so the shape
  # of the setup is worth checking even without running it.
  if "$PYTHON" -I - "$REPO_DIR" <<'EOF' >"$D/arch.log" 2>&1
import os, sys
repo = sys.argv[1]
sys.path.insert(0, os.path.join(repo, "scripts", "lib"))
from qpadm_prep import read_model
path = os.path.join(repo, "resources", "archaic", "neanderthal.tsv")
pops, _, _ = read_model(path)

tests, templates = [], []
for line in open(path, encoding="utf-8"):
    line = line.rstrip("\n")
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    p = line.split("\t")
    if len(p) < 3:
        continue
    if p[0] == "test":
        tests.append(p[1].strip())
    elif p[0] == "template":
        templates.append((p[1].strip(), [x.strip() for x in p[2].split(";")]))

if not templates:
    sys.exit("no template rows")
if not tests:
    sys.exit("no test populations")

for name, five in templates:
    if len(five) != 5:
        sys.exit(f"template {name} names {len(five)} populations, not 5")
    if five.count("@TEST") != 1:
        sys.exit(f"template {name} must use @TEST exactly once")
    named = [x for x in five if x != "@TEST"]
    missing = [x for x in named if x not in pops]
    if missing:
        sys.exit(f"template {name} names undeclared population(s): {missing}")
    # Positions 1 and 5 are the two archaic anchors; they must differ.
    if five[0] == five[4]:
        sys.exit(f"template {name} uses {five[0]} as both anchor and denominator")
    if len(set(named)) != len(named):
        sys.exit(f"template {name} repeats a population: {five}")

# Each published anchor has to be a declared population too, or it is silently
# dropped and the sanity checks in the report quietly stop checking anything.
for t in tests:
    if t not in pops:
        sys.exit(f"test population {t} is not declared")
for need in ("Yoruba", "French", "Han"):
    if need not in tests:
        sys.exit(f"{need} must stay in the test list: the report's sanity checks use it")
EOF
  then
    pass "every ratio uses two distinct archaic genomes and declared populations"
  else
    fail "archaic setup: $(cat "$D/arch.log")"
  fi

  if [[ -s "$REPO_DIR/reference/aadr_archaic_neanderthal/raw/labels.tsv" ]]; then
    miss=""
    for need in Altai Vindija Chimp Mbuti; do
      n=$(awk -F'\t' -v p="$need" 'NR > 1 && $3 == p {c++} END {print c + 0}' \
            "$REPO_DIR/reference/aadr_archaic_neanderthal/raw/labels.tsv")
      [[ $n -gt 0 ]] || miss="$miss $need"
    done
    if [[ -z $miss ]]; then
      pass "built archaic panel has Altai, Vindija, Chimp and Mbuti"
    else
      fail "archaic panel is missing:$miss"
    fi
  else
    skip "no archaic panel built, skipping its contents check"
  fi

  # ---------------------------------------------------------------- test 8
  echo
  echo "Test 8: a big VCF header does not abort the scripts"
  echo "---------------------------------------------------------------"
  # A real whole-genome VCF header is a few hundred KB, far more than the 64 KB
  # pipe buffer. Any `bcftools ... | <reader that exits early>` then leaves
  # bcftools writing to a closed pipe: it dies of SIGPIPE, the pipeline returns
  # 141, and `set -o pipefail` aborts the script with no message at all. The
  # small VCFs in these tests never trigger it, so this builds a big one.
  if command -v bcftools >/dev/null 2>&1 && command -v bgzip >/dev/null 2>&1; then
    BH="$TMP/bighead"
    mkdir -p "$BH"
    {
      echo "##fileformat=VCFv4.2"
      echo "##contig=<ID=chr1,length=248956422>"
      for i in $(seq 0 4000); do
        echo "##contig=<ID=chrUn_scaffold$i,length=$((100000 + i))>"
      done
      echo '##FILTER=<ID=PASS,Description="All filters passed">'
      echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
      printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tBIGHEAD\n'
      printf 'chr1\t100000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
    } > "$BH/big.vcf"
    bgzip -f "$BH/big.vcf" && bcftools index -ft "$BH/big.vcf.gz" 2>/dev/null
    HDR_BYTES=$(bcftools view -h "$BH/big.vcf.gz" | wc -c | tr -d " ")
    if (( HDR_BYTES > 65536 )); then
      pass "test header is $HDR_BYTES bytes, over the 64 KB pipe buffer"
    else
      fail "test header is only $HDR_BYTES bytes, too small to catch this"
    fi

    # The two readers the scripts use, exactly as written there.
    if ( set -euo pipefail
         S=$(bcftools query -l "$BH/big.vcf.gz" | awk 'NR == 1 {print}')
         [[ $S == "BIGHEAD" ]] ) 2>/dev/null; then
      pass "sample detection survives a big header"
    else
      fail "sample detection aborted on a big header"
    fi
    if ( set -euo pipefail
         C=$(bcftools view -h "$BH/big.vcf.gz" \
             | awk -F'[=,]' '/^##contig/ && !seen {print $3; seen = 1}')
         [[ $C == "chr1" ]] ) 2>/dev/null; then
      pass "chromosome-style detection survives a big header"
    else
      fail "chromosome-style detection aborted on a big header"
    fi

    # And the form that caused it, to prove the test can actually fail.
    if ( set -euo pipefail
         bcftools view -h "$BH/big.vcf.gz" \
           | awk -F'[=,]' '/^##contig/ {print $3; exit}' >/dev/null ) 2>/dev/null; then
      skip "the early-exit form did not abort on this system (it depends on timing)"
    else
      pass "the early-exit form still aborts, so the test is meaningful"
    fi
  else
    skip "bcftools/bgzip not installed, skipping the big-header test"
  fi
else
  skip "numpy not installed (conda env create -f environment.yml)"
fi


# ---------------------------------------------------------------- Test 12
# Local ancestry: the pieces that are easy to get silently wrong.
echo
echo "Test 12: local ancestry setup and scoring"

GRP="$REPO_DIR/resources/rfmix/regional.tsv"
if [[ -s $GRP ]]; then
  # Every population must belong to exactly one group, or RFMix trains one
  # class on another's haplotypes.
  dupes=$(awk -F'\t' '!/^#/ && NF==2 {print $2}' "$GRP" | sort | uniq -d)
  if [[ -n $dupes ]]; then
    fail "populations in more than one group: $(echo "$dupes" | tr '\n' ' ')"
  else
    pass "each reference population belongs to exactly one group"
  fi

  ngroups=$(awk -F'\t' '!/^#/ && NF==2 {print $1}' "$GRP" | sort -u | wc -l | tr -d ' ')
  if (( ngroups >= 2 )); then
    pass "group file defines $ngroups ancestry groups"
  else
    fail "group file defines only $ngroups group"
  fi
else
  fail "no resources/rfmix/regional.tsv"
fi

# The msp header spells its sixth column "n snps", with a space. Splitting the
# header on whitespace instead of tabs shifts every sample column one place and
# scores each haplotype against its neighbour's calls -- which looks like a
# terrible but plausible accuracy rather than like a bug.
MSPD="$TMP/msp"
mkdir -p "$MSPD"
printf '#Subpopulation order/codes: A=0\tB=1\n' > "$MSPD/chr1.msp.tsv"
printf '#chm\tspos\tepos\tsgpos\tegpos\tn snps\tS1.0\tS1.1\tS2.0\tS2.1\n' >> "$MSPD/chr1.msp.tsv"
printf '1\t100\t200\t0.0\t1.0\t10\t0\t0\t1\t1\n' >> "$MSPD/chr1.msp.tsv"
printf '1\t200\t300\t1.0\t2.0\t10\t1\t1\t0\t0\n' >> "$MSPD/chr1.msp.tsv"

if "$PYTHON" -I - "$MSPD" <<'PYEOF'
import sys, importlib.util
spec = importlib.util.spec_from_file_location("sc", "tests/score_local_ancestry.py")
sc = importlib.util.module_from_spec(spec); spec.loader.exec_module(sc)
codes, segs = sc.load_calls(sys.argv[1] + "/chr1.msp.tsv")
assert set(segs) == {"S1", "S2"}, f"samples parsed wrong: {sorted(segs)}"
# S1 is A then B; S2 is B then A. If the columns were shifted these swap.
assert [s[2] for s in segs["S1"]] == [0, 1], f"S1 hap0 wrong: {segs['S1']}"
assert [s[2] for s in segs["S2"]] == [1, 0], f"S2 hap0 wrong: {segs['S2']}"
assert codes == {0: "A", 1: "B"}, codes
PYEOF
then
  pass "msp columns parse correctly despite the space in 'n snps'"
else
  fail "msp parsing assigns the wrong columns to samples"
fi

# The report must mark a group the accuracy table calls unreliable, rather than
# drawing it as confidently as a group that scored 99%.
ACC="$REPO_DIR/resources/rfmix/accuracy.tsv"
if [[ -s $ACC ]]; then
  weak=$(awk -F'\t' '!/^#/ && NF>=2 && $2+0 < 0.70 {print $1}' "$ACC")
  if [[ -n $weak ]]; then
    RPT="$TMP/rep"
    mkdir -p "$RPT"
    cp "$MSPD/chr1.msp.tsv" "$RPT/chr1.msp.tsv"
    if "$PYTHON" -I "$REPO_DIR/scripts/lib/local_ancestry_report.py" \
         --indir "$RPT" --out "$RPT" --sample S1 >/dev/null 2>&1; then
      pass "report builds from msp files"
    else
      fail "report failed to build"
    fi
  fi
  # Anything the table rates below 70% must be named in the file, so the number
  # and the warning cannot drift apart.
  if awk -F'\t' '!/^#/ && NF>=3 && $2+0 < 0.70 && $3 == "-" {exit 1}' "$ACC"; then
    pass "every unreliable group records what it is confused with"
  else
    fail "an unreliable group does not say what it is confused with"
  fi
else
  fail "no resources/rfmix/accuracy.tsv"
fi

# GROUPS is a bash built-in array; assigning to it fails silently and takes the
# rest of its line with it. Step 10 must not use that name.
if grep -qE '^[[:space:]]*GROUPS=' "$REPO_DIR/scripts/10_prepare_local_ref.sh" 2>/dev/null; then
  fail "step 10 assigns to GROUPS, which bash will silently ignore"
else
  pass "step 10 avoids the GROUPS built-in"
fi

# A VCF that spells the chromosome "chr22" against a reference that spells it
# "22" is the failure that cost a run: positions line up, bcftools merge emits a
# file that looks correct, and phasing only then reports "No variants to be
# phased". Step 11 must rename before merging, and must check the result.
if command -v bcftools >/dev/null 2>&1 && command -v bgzip >/dev/null 2>&1; then
  ND="$TMP/naming"
  mkdir -p "$ND"
  {
    echo '##fileformat=VCFv4.2'
    echo '##contig=<ID=22,length=50818468>'
    echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR1\tR2\n'
    printf '22\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t1|0\n'
    printf '22\t200\t.\tC\tT\t.\tPASS\t.\tGT\t1|1\t0|0\n'
    printf '22\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0|0\t1|1\n'
  } > "$ND/ref.vcf"
  {
    echo '##fileformat=VCFv4.2'
    echo '##contig=<ID=chr22,length=50818468>'
    echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tYOU\n'
    printf 'chr22\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n'
    printf 'chr22\t300\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n'
  } > "$ND/you.vcf"
  bgzip -f "$ND/ref.vcf" && bcftools index -f -t "$ND/ref.vcf.gz"
  bgzip -f "$ND/you.vcf" && bcftools index -f -t "$ND/you.vcf.gz"

  # Rename, then merge, exactly as step 11 does.
  printf 'chr22\t22\n' > "$ND/map.txt"
  bcftools annotate --rename-chrs "$ND/map.txt" -Oz -o "$ND/named.vcf.gz" \
    "$ND/you.vcf.gz" 2>/dev/null
  bcftools index -f -t "$ND/named.vcf.gz"
  bcftools merge --missing-to-ref -Oz -o "$ND/merged.vcf.gz" \
    "$ND/ref.vcf.gz" "$ND/named.vcf.gz" 2>/dev/null
  bcftools view -s YOU -Oz -o "$ND/q.vcf.gz" "$ND/merged.vcf.gz" 2>/dev/null
  bcftools index -f -t "$ND/q.vcf.gz"

  got=$(bcftools query -f '%CHROM\n' "$ND/q.vcf.gz" 2>/dev/null | sort -u | tr -d ' ')
  if [[ $got == "22" ]]; then
    pass "renamed query records carry the reference's chromosome name"
  else
    fail "query records say '$got', not '22' -- phasing would find no variants"
  fi

  n=$(bcftools index -n "$ND/q.vcf.gz" 2>/dev/null)
  if [[ $n -eq 3 ]]; then
    pass "the site absent from your VCF is filled in as homozygous reference"
  else
    fail "query has $n of 3 reference sites"
  fi

  # And prove the unrenamed form really does fail, so the test means something.
  bcftools merge --missing-to-ref -Oz -o "$ND/bad.vcf.gz" \
    "$ND/ref.vcf.gz" "$ND/you.vcf.gz" >/dev/null 2>&1
  if [[ -s "$ND/bad.vcf.gz" ]] && \
     [[ $(bcftools query -f '%CHROM\n' "$ND/bad.vcf.gz" 2>/dev/null | sort -u | wc -l | tr -d ' ') -gt 1 ]]; then
    pass "the unrenamed form mixes chromosome names, so the test is meaningful"
  else
    skip "could not demonstrate the unrenamed failure on this bcftools"
  fi

else
  skip "bcftools/bgzip not installed, skipping the chromosome-naming test"
fi

for sh in 10_prepare_local_ref.sh 11_local_ancestry.sh; do
  if bash -n "$REPO_DIR/scripts/$sh" 2>/dev/null; then
    pass "$sh parses"
  else
    fail "$sh has a syntax error"
  fi
done

# ------------------------------------------------------------------- test 13
echo
echo "Test 13: the shared pieces every step leans on"
echo "---------------------------------------------------------------"
# Step 5 once called the shared AADR cache without the variables it needed and
# died on its first line. Nothing caught it, because no test ran a real step.
# So source it the way a step does, with nothing but REPO_DIR and log() set.
AC="$TMP/aadr_cache"; mkdir -p "$AC"
for f in v66.p1_HO.aadr.PUB.anno v66.p1_HO.aadr.patch.PUB.ind \
         v66.p1_HO.aadr.patch.PUB.snp hg19ToHg38.over.chain.gz; do echo x > "$AC/$f"; done
GOT=$(env -i PATH="$PATH" REPO_DIR="$REPO_DIR" AADR_CACHE="$AC" bash -c '
  set -euo pipefail; log() { echo "$@"; }
  source "$REPO_DIR/scripts/lib/aadr_common.sh"; aadr_meta_dir' 2>"$TMP/aadr_cache.log")
if [[ $GOT == "$AC" ]]; then
  pass "the shared AADR cache needs nothing from the step that calls it"
else
  fail "shared AADR cache: $(tail -1 "$TMP/aadr_cache.log")"
fi

# With the full genotype file in the cache the steps read it; a cut-off copy
# has to be refused, not read as people with no data.
geno_source() {
  env -i PATH="$PATH" REPO_DIR="$REPO_DIR" GENO_BYTES=4 bash -c '
    set -euo pipefail; log() { echo "$@"; }
    source "$REPO_DIR/scripts/lib/aadr_common.sh"; aadr_geno_source "$1"' _ "$AC" 2>/dev/null
}
GF="$AC/v66.p1_HO.aadr.patch.PUB.geno"
NONE=$(geno_source); printf 'full' > "$GF"; FULL=$(geno_source)
printf 'cu' > "$GF"; if geno_source >/dev/null; then CUT=read; else CUT=refused; fi
if [[ $NONE == https://* && $FULL == "$GF" && $CUT == refused ]]; then
  pass "genotypes come from a complete local file, else the web; a cut-off file is refused"
else
  fail "genotype source: none='$NONE' full='$FULL' cut-off=$CUT"
fi

# Two terminals can sort one list differently. Step 8 once took that for a
# changed setup and tried to download a panel it already had.
printf 'group\tIreland_N\ngroup\tIreland_EN\ngroup\tIreland_EN_MN\n' > "$TMP/l1"
printf 'group\tIreland_EN_MN\ngroup\tIreland_EN\ngroup\tIreland_N\n' > "$TMP/l2"
{ cat "$TMP/l1"; printf 'group\tIreland_BA\n'; } > "$TMP/l3"
if bash -c 'source scripts/lib/files.sh; same_lines "$1" "$2" && ! same_lines "$1" "$3"' _ "$TMP/l1" "$TMP/l2" "$TMP/l3"; then
  pass "a population list in another order is not a change; an added one is"
else
  fail "population lists are compared by order"
fi

# Plain gzip cannot be indexed, and step 11 has to jump between chromosomes.
# It once failed on such a file although step 1 had made a usable copy.
PG="$TMP/plain"; mkdir -p "$PG"
gzip -dc tests/data/test_genome.vcf.gz | gzip > "$PG/g.vcf.gz"
pick() { bash -c 'log() { echo "$@"; }; source scripts/lib/files.sh; indexed_vcf "$@"' _ "$PG/g.vcf.gz" "$PG/step1.vcf.gz" "$PG/new.vcf.gz" 2>>"$TMP/plain.log"; }
P1=$(pick)
cp "$PG/new.vcf.gz" "$PG/step1.vcf.gz"; cp "$PG/new.vcf.gz.from" "$PG/step1.vcf.gz.from"
bcftools index -t "$PG/step1.vcf.gz"; P2=$(pick)
N0=$(gzip -dc "$PG/g.vcf.gz" | grep -vc '^#'); N1=$(bcftools view -H "$P1" | wc -l | tr -d ' ')
# Another person's file with the same name, sample ID and an older date.
gzip -dc tests/data/test_genome.vcf.gz | sed '$d' | gzip > "$PG/g.vcf.gz"; touch -t 200001010000 "$PG/g.vcf.gz"
P3=$(pick); N3=$(bcftools view -H "$P3" | wc -l | tr -d ' ')
if [[ $P1 == "$PG/new.vcf.gz" && $N0 == "$N1" && $P2 == "$PG/step1.vcf.gz" && $P3 == "$PG/new.vcf.gz" && $N3 -eq $((N0 - 1)) ]]; then
  pass "a plain gzip VCF gets an indexed copy; it is reused for that file and never for another one"
else
  fail "plain gzip VCF: first='$P1' ($N1 of $N0 records) reuse='$P2' other person='$P3' ($N3)"
fi

# Step 5 once used the West Asian source list for every profile, which gave
# Europeans a share of Iranian and Central Asian ancestry.
bad=""
for p in iran europe; do
  src=$(bash -c 'source "resources/profiles/$1.conf"; echo "${SOURCES:-}"' _ $p)
  [[ -n $src && -s resources/sources/$src.tsv ]] || bad="$bad $p"
  awk -F'\t' '/^#/ || NF == 0 {next} NF != 5 || $1 != "group" {exit 1}' "resources/sources/$src.tsv" || bad="$bad $p-format"
done
grep -E '^group' resources/sources/europe.tsv | grep -qE 'Iran|Pakistan|Turkmenistan|Uzbekistan' && bad="$bad europe-has-asian-sources"
[[ -z $bad ]] && pass "each regional profile has its own ancient source list" || fail "ancient source lists:$bad"
# A highlighted test the setup does not define would never show in the report.
if "$PYTHON" -I - "$REPO_DIR" >"$TMP/hl.log" 2>&1 <<'EOF'
import glob, os, sys
repo = sys.argv[1]
sys.path.insert(0, repo + "/scripts")
from build_ancestry_report import read_highlight
for path in glob.glob(repo + "/resources/report/highlights/*.tsv"):
    cfg = os.path.join(repo, "resources/qpadm", os.path.basename(path))
    models = {l.split("\t")[1] for l in open(cfg, encoding="utf-8") if l.startswith("model\t")}
    named = {l.split("\t")[1] for l in open(path, encoding="utf-8") if l.startswith("test\t")}
    h = read_highlight(cfg, models)
    if named - models or len(h["tests"]) != len(named) or not all(len(t) == 6 and all(t.values()) for t in h["tests"]):
        sys.exit(f"{os.path.basename(path)}: undefined {sorted(named - models)} or incomplete tests")
    if not {"title", "intro", "global_note", "global_link"} <= set(h) or read_highlight(cfg, set()) is not None:
        sys.exit(f"{os.path.basename(path)}: missing text, or shown without results")
EOF
then
  pass "highlighted report sections name real models and have all their text"
else
  fail "highlights: $(tail -1 "$TMP/hl.log")"
fi

# A package missing from environment.yml only shows up on someone else's
# machine, so compare it with what the scripts actually import.
if "$PYTHON" -I - "$REPO_DIR" >"$TMP/env.log" 2>&1 <<'EOF'
import ast, glob, os, re, sys
repo = sys.argv[1]
files = glob.glob(repo + "/scripts/*.py") + glob.glob(repo + "/scripts/lib/*.py")
own = {os.path.basename(f)[:-3] for f in files}
used = {}
for f in files:
    for n in ast.walk(ast.parse(open(f, encoding="utf-8").read())):
        names = [a.name for a in n.names] if isinstance(n, ast.Import) else \
                [n.module] if isinstance(n, ast.ImportFrom) and n.module and not n.level else []
        for m in names:
            m = m.split(".")[0]
            if m not in sys.stdlib_module_names and m not in own:
                used.setdefault(m, os.path.basename(f))
package = {"sklearn": "scikit-learn", "PIL": "pillow", "matplotlib": "matplotlib-base"}
listed = set(re.findall(r"^\s*- ([A-Za-z0-9_-]+)", open(repo + "/environment.yml").read(), re.M))
lost = [f"{package.get(m, m)} (imported by {f})" for m, f in used.items() if package.get(m, m) not in listed]
if lost:
    sys.exit("environment.yml lacks " + ", ".join(lost))
EOF
then
  pass "environment.yml lists every package the scripts import"
else
  fail "$(tail -1 "$TMP/env.log")"
fi

# ------------------------------------------------------------------- test 14
echo
echo "Test 14: nobody gets another person's results"
echo "---------------------------------------------------------------"
if "$PYTHON" tests/test_safety.py >"$TMP/safety.log" 2>&1; then
  pass "$(grep -oE 'Ran [0-9]+ tests' "$TMP/safety.log") on genotypes, overlap, provenance and report names"
else
  fail "tests/test_safety.py:"; grep -E '^(FAIL|ERROR|[A-Za-z]*Error)' "$TMP/safety.log" | head
fi

# The real run_all.sh, for two made-up people whose files share a name, a
# sample ID and a first name, in a copy of the repo with a simulated panel.
W="$TMP/repo"; mkdir -p "$W/reference/hgdp1kgp/prepared" "$TMP/p1" "$TMP/p2" "$TMP/p3"
cp -r scripts resources "$W/"
cp "$TMP"/sim/ref.* "$TMP"/sim/labels.tsv "$TMP"/sim/panel_info.tsv "$W/reference/hgdp1kgp/prepared/"
awk -F'\t' 'BEGIN {print "population\tcountry\texclude"} NR > 1 && !($3 in s) {s[$3]; print $3 "\tLand_" $3 "\t" ($3 == "ADMX" ? 1 : 0)}' \
  "$TMP/sim/labels.tsv" > "$W/resources/countries/hgdp1kgp.tsv"
"$PYTHON" tests/simulate_reference.py "$TMP/sim2" --mix C1:1.0 >/dev/null && bgzip -f "$TMP/sim2/test_genome.vcf"
cp "$TMP/sim/test_genome.vcf.gz" "$TMP/p1/genome.vcf.gz"
cp "$TMP/sim2/test_genome.vcf.gz" "$TMP/p2/genome.vcf.gz"
bcftools view -h "$TMP/p1/genome.vcf.gz" | bgzip > "$TMP/p3/genome.vcf.gz"
go() { (cd "$W" && bash scripts/run_all.sh -x "9 10 11 12" "$@") >"$TMP/go.log" 2>&1; }
top() { awk -F'\t' 'NR == 2 {print $1}' "$W/results/$1/03_ancestry/ancestry_proportions.tsv" 2>/dev/null; }

if go -i "$TMP/p1/genome.vcf.gz" -o "Ada One" && [[ $(top genome) == GroupA ]]; then
  pass "run_all.sh works for the first person (mostly GroupA)"
else
  fail "run_all.sh, first person: $(tail -3 "$TMP/go.log")"
fi
before=$(cat "$W"/results/genome/*/*.tsv | cksum)
if ! go -i "$TMP/p2/genome.vcf.gz" -o "Ada Two" && grep -q "belongs to a different genome" "$TMP/go.log" \
   && [[ $(cat "$W"/results/genome/*/*.tsv | cksum) == "$before" && $(ls "$W/reports" | wc -l) -eq 1 ]]; then
  pass "a second person with the same file name is stopped, and nothing is changed"
else
  fail "a second person reached the first one's folder: $(tail -3 "$TMP/go.log")"
fi
if go -i "$TMP/p2/genome.vcf.gz" -o "Ada Two" -n two && [[ $(top two) == GroupC && $(top genome) == GroupA && $(ls "$W/reports" | wc -l) -eq 2 ]]; then
  pass "with a folder of their own they get their own answer, and both reports are kept"
else
  fail "second person: top=$(top two), reports: $(ls "$W/reports" | tr '\n' ' ')"
fi
if go -i "$TMP/p1/genome.vcf.gz" -o "Ada One" && ! grep -qE '\[run \] step' "$TMP/go.log" && grep -q "verified" "$TMP/go.log"; then
  pass "the first person's own finished steps are reused"
else
  fail "a repeat run redid: $(grep -E '\[run \] step' "$TMP/go.log" | tr '\n' ';')"
fi
# Poison the cached genotypes: -F has to throw them away, not feed them in.
cp "$W/results/two/03_ancestry/work/"calls* "$W/results/genome/03_ancestry/work/"
if go -i "$TMP/p1/genome.vcf.gz" -o "Ada One" -F && [[ $(top genome) == GroupA ]] \
   && [[ $(awk -F'\t' 'NR == 2 {print $1}' "$W/results/genome/07_countries/by_country.tsv") == Land_A1 ]]; then
  pass "-F clears intermediate files as well as results"
else
  fail "-F kept something: $(tail -3 "$TMP/go.log")"
fi
if go -i "$TMP/p1/genome.vcf.gz" -o "Ada One" -F -d && [[ -s "$W/results/genome/03_ancestry/summary.txt" ]]; then
  pass "-F with -d deletes nothing"
else
  fail "a dry run with -F touched the results"
fi
if ! go -i "$TMP/p3/genome.vcf.gz" -o "No Body" -n empty && grep -q "No ancestry was estimated" "$TMP/go.log" \
   && [[ ! -e "$W/results/empty/03_ancestry/ancestry_proportions.tsv" && ! -e "$W/results/empty/07_countries/by_country.tsv" ]]; then
  pass "a VCF with nothing in common gets an error and no percentages"
else
  fail "a VCF with no variants produced: $(cat "$W/results/empty/03_ancestry/ancestry_proportions.tsv" 2>/dev/null | head -3)"
fi

# Packages built for another R must not be loaded: that crashes R itself.
if command -v Rscript >/dev/null 2>&1; then
  mkdir -p "$TMP/rl/.rlib/admixtools/R"
  printf 'Package: admixtools\nVersion: 0\nBuilt: R 4.0.0; ; 2020-01-01; unix\n' > "$TMP/rl/.rlib/admixtools/DESCRIPTION"
  L1=$(source scripts/lib/files.sh; r_library "$TMP/rl")
  seen=$(R_LIBS_USER="$L1" Rscript --vanilla -e 'cat(any(startsWith(.libPaths(), commandArgs(TRUE)[1])))' "$TMP/rl" 2>/dev/null)
  if [[ $L1 == "$TMP/rl/.rlib/R-"* && $seen == FALSE ]]; then
    pass "packages left by another R are not seen (this R uses ${L1##*/})"
  else
    fail "R library: '$L1', old packages seen: $seen"
  fi
else
  skip "R not installed, skipping the package folder check"
fi

# Labs often name the VCF after the sample, and the folder is named after the
# VCF. The report must still be written, without that ID in it.
cp "$TMP/p1/genome.vcf.gz" "$TMP/p1/SIMULATED.vcf.gz"
if go -i "$TMP/p1/SIMULATED.vcf.gz" -o "Cy Three" && ls "$W"/reports/Cy_Three_* >/dev/null 2>&1 \
   && ! grep -q SIMULATED "$W"/reports/Cy_Three_*; then
  pass "a VCF named after its sample gets a report, and the sample ID is not in it"
else
  fail "VCF named after its sample: $(tail -4 "$TMP/go.log" | tr '\n' ' ')"
fi

# A genotype at every site, and every one of them 0/0: plenty of overlap, and
# nobody there. The sample is called "1", which once set off the privacy check.
mkdir -p "$TMP/p4"
{ bcftools view -h "$TMP/p1/genome.vcf.gz"
  awk 'BEGIN {OFS="\t"} {split($2, v, ":"); print "chr" $1, $4, ".", v[3], v[4], 50, "PASS", ".", "GT", "0/0"}' "$TMP/sim/ref.bim"
} | bgzip > "$TMP/p4/allref.vcf.gz"
if ! go -i "$TMP/p4/allref.vcf.gz" -o "No Body" && grep -q "do not look like a person" "$TMP/go.log" \
   && [[ ! -e "$W/results/allref/03_ancestry/ancestry_proportions.tsv" && ! -e "$W/results/allref/07_countries/by_country.tsv" ]]; then
  pass "20,000 homozygous-reference calls get an error and no percentages"
else
  fail "all-reference genotypes were accepted: $(tail -3 "$TMP/go.log" | tr '\n' ' ')"
fi
# Every site passes, but this person's own genotype fails at each one. Tried
# with FT declared in the header and, as some callers leave it, not declared.
gzip -dc "$TMP/p1/genome.vcf.gz" | awk -F'\t' 'BEGIN {OFS=FS}
  /^#CHROM/ {print "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"x\">"}
  /^#/ {print; next} {$9 = $9 ":FT"; $10 = $10 ":LowQual"; print}' > "$TMP/p4/ft.vcf"
grep -v '^##FORMAT=<ID=FT' "$TMP/p4/ft.vcf" | bgzip > "$TMP/p4/ftundeclared.vcf.gz"
sed '/^#/!s/:LowQual$/:PASS/' "$TMP/p4/ft.vcf" | bgzip > "$TMP/p4/ftpass.vcf.gz"; bgzip -f "$TMP/p4/ft.vcf"
refused=0
for v in ft ftundeclared; do
  if ! go -i "$TMP/p4/$v.vcf.gz" -o "Low Quality" && grep -q "only 0 of" "$TMP/go.log" \
     && [[ ! -e "$W/results/$v/03_ancestry/ancestry_proportions.tsv" && ! -e "$W/results/$v/07_countries/by_country.tsv" ]]; then
    refused=$((refused + 1))
  fi
done
if [[ $refused -eq 2 ]] && go -i "$TMP/p4/ftpass.vcf.gz" -o "Good Quality" \
   && cmp -s "$W/results/ftpass/03_ancestry/ancestry_proportions.tsv" "$W/results/genome/03_ancestry/ancestry_proportions.tsv"; then
  pass "genotypes that fail their own FT are refused, and FT=PASS changes nothing"
else
  fail "FORMAT/FT: refused $refused of 2; $(tail -2 "$TMP/go.log" | tr '\n' ' ')"
fi
bcftools reheader -s <(echo 1) -o "$TMP/p4/one.vcf.gz" "$TMP/p1/genome.vcf.gz"
if go -i "$TMP/p4/one.vcf.gz" -o "Di Four" && ls "$W"/reports/Di_Four_* >/dev/null 2>&1; then
  pass "a sample named 1 gets a report"
else
  fail "sample named 1: $(tail -3 "$TMP/go.log" | tr '\n' ' ')"
fi
# Finished step 7, then left out: its results must not be in the next report.
had=$(grep -c Land_A1 "$W"/reports/Di_Four_*.html)
(cd "$W" && bash scripts/run_all.sh -x "7 9 10 11 12" -i "$TMP/p4/one.vcf.gz" -o "Eve Five") >"$TMP/go.log" 2>&1
if [[ $had -gt 0 ]] && ls "$W"/reports/Eve_Five_* >/dev/null 2>&1 && ! grep -q Land_A1 "$W"/reports/Eve_Five_*.html; then
  pass "a step left out with -x is left out of the report too"
else
  fail "-x 7 still shows step 7 (had=$had): $(tail -3 "$TMP/go.log" | tr '\n' ' ')"
fi

# Step 11 has to refuse a partial reference unless chromosomes are named.
L="$W/reference/local_ancestry"; mkdir -p "$L"; echo "x	Europe" > "$L/sample_map.tsv"
for c in $(seq 1 22); do for e in phased.bcf phased.bcf.csi gmap; do echo x > "$L/chr$c.$e"; done; done
rm "$L/chr8.phased.bcf.csi"
if command -v rfmix >/dev/null 2>&1; then
  if ! (cd "$W" && bash scripts/11_local_ancestry.sh -i "$TMP/p1/genome.vcf.gz" -n genome) >"$TMP/s11.log" 2>&1 && grep -q "unfinished: chromosome 8" "$TMP/s11.log"; then
    pass "step 11 names the unfinished chromosome and stops"
  else
    fail "step 11 on a partial reference: $(tail -2 "$TMP/s11.log")"
  fi
else
  skip "rfmix not installed, skipping step 11's reference check"
fi

# ------------------------------------------------------------------- test 15
echo
echo "Test 15: local ancestry end to end, on a tiny made-up chromosome 22"
echo "---------------------------------------------------------------"
if command -v rfmix >/dev/null 2>&1 && command -v SHAPEIT5_phase_common >/dev/null 2>&1; then
  Q="$TMP/local"
  "$PYTHON" tests/simulate_local_reference.py "$Q"
  bcftools view -Ob -o "$Q/ref/chr22.phased.bcf" "$Q/ref/chr22.vcf" 2>/dev/null; bcftools index -f "$Q/ref/chr22.phased.bcf"
  awk -F'\t' 'BEGIN {OFS=FS} /^#/ {print; next} {$7 = "LowQual"; print}' "$Q/me.vcf" | bgzip > "$Q/failed.vcf.gz"
  # One call in ten fails.
  awk -F'\t' 'BEGIN {OFS=FS} /^#/ {print; next} ++n % 10 == 0 {$7 = "LowQual"} {print}' "$Q/me.vcf" | bgzip > "$Q/tenth.vcf.gz"
  awk -F'\t' 'BEGIN {OFS=FS} /^#/ {print; next} {$9 = "GT:FT"; $10 = $10 ":LowQual"; print}' "$Q/me.vcf" | bgzip > "$Q/ft.vcf.gz"
  bgzip -f "$Q/me.vcf"
  local11() { bash scripts/11_local_ancestry.sh -i "$Q/$1.vcf.gz" -o "$Q/$2" -n "zz_selftest_$$" -r "$Q/ref" -c 22 -t 2 >"$Q/$2.log" 2>&1; }

  if local11 me out && [[ $(awk -F'\t' '$1 == "GroupX" || $1 == "GroupY" {s += $2} END {print (s > 90)}' "$Q/out/segments.tsv") -eq 1 ]]; then
    pass "a GroupX and GroupY genome is painted as those two groups, chr22 matched to 22"
  else
    fail "local ancestry: $(tail -3 "$Q/out.log" | tr '\n' ' ') $(cut -f1,2 "$Q/out/segments.tsv" 2>/dev/null | tr '\n' ' ')"
  fi
  if ! local11 failed bad && grep -q "only 0 of" "$Q/bad.log" && [[ ! -e "$Q/bad/segments.tsv" && ! -e "$Q/bad/chr22.msp.tsv" ]]; then
    pass "a file whose calls all fail their FILTER is refused, not painted"
  else
    fail "failed-quality calls were painted: $(tail -2 "$Q/bad.log" | tr '\n' ' ')"
  fi
  if ! local11 ft badft && grep -q "only 0 of" "$Q/badft.log" && [[ ! -e "$Q/badft/chr22.msp.tsv" ]]; then
    pass "a file whose genotypes all fail their own FT is refused too"
  else
    fail "FT=LowQual genotypes were painted: $(tail -2 "$Q/badft.log" | tr '\n' ' ')"
  fi
  local11 tenth part
  asked=$(gzip -dc "$Q/tenth.vcf.gz" | grep -v "^#" | grep -c LowQual)
  masked=$(bcftools query -f '[%GT]\n' "$Q/part/work/chr22.query.vcf.gz" 2>/dev/null | grep -c '^\./\.$')
  if [[ $asked -gt 50 && $masked -eq $asked && -s "$Q/part/segments.tsv" ]]; then
    pass "$masked failed calls are masked as missing, not dropped to reference, and the rest is painted"
  else
    fail "masked $masked of $asked failed calls: $(tail -2 "$Q/part.log" | tr '\n' ' ')"
  fi

  M="$Q/out/chr22.msp.tsv"; cp "$M" "$Q/good.msp"
  local11 me out; again=$(grep -c "running RFMix" "$Q/out.log")
  # Swap in somebody else's chromosome, once under their own ID and once
  # disguised under this one.
  sed 's/ME\./OTHER./g' "$Q/part/chr22.msp.tsv" > "$M"
  if ! "$PYTHON" -I scripts/lib/local_ancestry_report.py --indir "$Q/out" --out "$Q/x" --sample ME >"$Q/x.log" 2>&1 && grep -q "does not hold sample ME" "$Q/x.log"; then
    pass "the report refuses a chromosome that belongs to another sample"
  else
    fail "the report accepted another sample's chromosome"
  fi
  local11 me out; swapped=$(grep -c "running RFMix" "$Q/out.log"); cmp -s "$M" "$Q/good.msp" && fixed=yes || fixed=no
  awk -F'\t' 'BEGIN {OFS=FS} NR > 2 {$7 = 2; $8 = 2} {print}' "$Q/good.msp" > "$M"
  local11 me out; hidden=$(grep -c "running RFMix" "$Q/out.log"); cmp -s "$M" "$Q/good.msp" || fixed=no
  if [[ $again -eq 0 && $swapped -eq 1 && $hidden -eq 1 && $fixed == yes ]]; then
    pass "a finished chromosome is reused only while its checksum matches; a swapped one is redone"
  else
    fail "reuse: repeat ran $again times, swapped $swapped, disguised $hidden, right result back: $fixed"
  fi
else
  skip "rfmix or SHAPEIT5 not installed, skipping the local ancestry run"
fi

echo
if (( FAILED )); then echo "Some tests FAILED."; exit 1; else echo "All tests passed."; fi