#!/usr/bin/env python3
"""Regression tests for the failures that would hand someone a wrong answer
that looks right. Synthetic data only.

  python3 tests/test_safety.py
"""
import itertools
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(REPO, "scripts"), os.path.join(REPO, "scripts", "lib")]
import ancestry  # noqa: E402
import provenance as prov  # noqa: E402


def write(path, text="x\n"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


class Genotypes(unittest.TestCase):
    """One site, panel alleles A (reference) and G, counting copies of G."""

    def every_order(self, *records):
        got = {repr(ancestry.genotype_from_records(list(p), "G", "A", "A")) for p in itertools.permutations(records)}
        self.assertEqual(len(got), 1, f"the answer depends on record order: {got}")
        return ancestry.genotype_from_records(list(records), "G", "A", "A")

    def test_plain_calls(self):
        for gt, n in (("0/0", 0), ("0/1", 1), ("1|0", 1), ("1/1", 2)):
            self.assertEqual(self.every_order(("A", "G", "PASS", gt)), (n, "called"))

    def test_split_site_does_not_depend_on_order(self):
        # G on one chromosome, T on the other: T is not in the panel, so the
        # genotype is not G/A and not A/A. It is missing, in either order.
        joined = self.every_order(("A", "G,T", "PASS", "1/2"))
        split = self.every_order(("A", "G", "PASS", "0/1"), ("A", "T", "PASS", "1/0"))
        dots = self.every_order(("A", "G", "PASS", "./1"), ("A", "T", "PASS", "1/."))
        for value, status in (joined, split, dots):
            self.assertTrue(np.isnan(value))
            self.assertEqual(status, "missing: allele not in the panel")

    def test_empty_half_of_a_split_site(self):
        self.assertEqual(self.every_order(("A", "T", "PASS", "0/0"), ("A", "G", "PASS", "1/1")), (2, "called"))
        self.assertEqual(self.every_order(("A", "C", "PASS", "0/0"), ("A", "T", "PASS", "0/0"),
                                          ("A", "G", "PASS", "0/1")), (1, "called"))
        # The same two genotypes as `bcftools norm -m - --multi-overlaps .` writes them.
        self.assertEqual(self.every_order(("A", "T", "PASS", "./."), ("A", "G", "PASS", "1/1")), (2, "called"))
        self.assertEqual(self.every_order(("A", "T", "PASS", "0/."), ("A", "G", "PASS", "0/1")), (1, "called"))

    def test_allele_outside_the_panel_is_not_counted_as_reference(self):
        self.assertTrue(np.isnan(self.every_order(("A", "T", "PASS", "1/1"))[0]))

    def test_records_that_cannot_both_be_true(self):
        for records in ([("A", "G", "PASS", "0/1"), ("A", "G", "PASS", "1/1")],
                        [("A", "G", "PASS", "1/1"), ("A", "T", "PASS", "0/1")],
                        [("A", "G", "PASS", "./1"), ("A", "T", "PASS", "0/0")],
                        [("A", "G", "PASS", "0/1"), ("A", "T", "PASS", "./.")]):
            self.assertEqual(self.every_order(*records)[1], "missing: records disagree")

    def test_repeated_record_counts_once(self):
        self.assertEqual(self.every_order(("A", "G", "PASS", "0/1"), ("A", "G", "PASS", "0/1")), (1, "called"))

    def test_filters_indels_and_no_calls(self):
        self.assertEqual(self.every_order(("AT", "A", "LowQual", "0/1"), ("A", "G", "PASS", "0/1")), (1, "called"))
        self.assertEqual(self.every_order(("AT", "A", "PASS", "0/1")), (0, "called"))
        self.assertEqual(self.every_order(("A", "G", "LowQual", "0/1"))[1], "missing: not PASS")
        self.assertEqual(self.every_order(("A", "G", "PASS", "./1"))[1], "missing: no call or not diploid")
        self.assertEqual(self.every_order(("A", "G,*", "PASS", "1/2"))[1], "missing: symbolic allele")
        self.assertEqual(self.every_order(("C", "G", "PASS", "0/1"))[1], "missing: REF does not match reference")


class Overlap(unittest.TestCase):
    def setUp(self):
        self.chroms = np.repeat([str(c) for c in range(1, 23)], 200)
        self.status = np.array([ancestry.ABSENT] * len(self.chroms), dtype=object)

    def test_nothing_in_common_is_refused(self):
        self.assertIn("only 0 of 4,400", ancestry.overlap_problem(self.chroms, self.status))
        with self.assertRaises(SystemExit) as e:
            ancestry.require_overlap(self.chroms, self.status)
        self.assertIn("No ancestry was estimated", str(e.exception))

    def test_an_ordinary_genome_passes(self):
        self.status[::2] = "called"
        self.assertIsNone(ancestry.overlap_problem(self.chroms, self.status))

    def test_just_under_the_line_is_refused(self):
        self.status[:439] = "called"
        self.assertIn("at least 10%", ancestry.overlap_problem(self.chroms, self.status))

    def test_a_missing_chromosome_is_refused(self):
        self.status[::2] = "called"
        self.status[self.chroms == "7"] = ancestry.ABSENT
        self.assertIn("chromosome 7", ancestry.overlap_problem(self.chroms, self.status))

    def test_sex_chromosomes_do_not_count(self):
        self.status[::2] = "called"
        chroms = np.append(self.chroms, np.repeat("X", 200))
        self.assertIsNone(ancestry.overlap_problem(chroms, np.append(self.status, np.repeat(ancestry.ABSENT, 200))))

    def test_the_wrong_build_is_refused(self):
        self.status[::2] = "called"
        self.status[1::4] = "missing: REF does not match reference"
        self.assertIn("different genome build", ancestry.overlap_problem(self.chroms, self.status))


class Plausible(unittest.TestCase):
    """The amount of variation has to be a person's, by the panel's own standard."""

    def setUp(self):
        self.chroms = np.repeat(np.array([str(c) for c in range(1, 23)], dtype=object), 200)
        self.panel = (np.array([0.45, 0.50, 0.52]), np.full((22, 3), 0.40))

    def says(self, share):
        carries = (np.arange(len(self.chroms)) % 100 < share * 100).astype(float)
        return ancestry.variant_problem(self.chroms, carries, *self.panel)

    def test_all_reference_is_refused(self):
        self.assertIn("0.0%", self.says(0))
        self.assertIn("Far too few", self.says(0.30))

    def test_all_variant_is_refused(self):
        self.assertIn("Far too many", self.says(1.0))

    def test_people_pass(self):
        for share in (0.40, 0.45, 0.52, 0.60):
            self.assertIsNone(self.says(share))

    def test_missing_genotypes_are_not_reference(self):
        carries = np.tile([1.0, 0.0, np.nan, np.nan], len(self.chroms) // 4)
        self.assertIsNone(ancestry.variant_problem(self.chroms, carries, *self.panel))

    def test_one_flat_chromosome(self):
        carries = np.tile([1.0, 0.0], len(self.chroms) // 2)
        carries[self.chroms == "7"] = 0
        self.assertIn("chromosome 7 ", ancestry.variant_problem(self.chroms, carries, *self.panel))


class Provenance(unittest.TestCase):
    """A made-up repository, with files standing in for panels and results."""

    ALL = "1 2 3 4 4b 5 7 7b 8 9 10 11 12".split()

    def setUp(self):
        self.repo = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.repo)
        self.addCleanup(setattr, prov, "REPO", prov.REPO)
        shutil.copytree(os.path.join(REPO, "resources"), os.path.join(self.repo, "resources"))
        os.makedirs(os.path.join(self.repo, "scripts/lib"))
        shutil.copy(os.path.join(REPO, "scripts/lib/aadr_common.sh"), os.path.join(self.repo, "scripts/lib"))
        prov.REPO = self.repo
        self.ref = os.path.join(self.repo, "reference")
        for p in ("hgdp1kgp", "aadr_iran", "aadr_europe"):
            for f in ("ref.bed", "ref.bim", "ref.fam", "labels.tsv", "selection.tsv"):
                write(os.path.join(self.ref, p, "prepared", f), p + f)
        write(os.path.join(self.ref, "local_ancestry/sample_map.tsv"))
        for c in prov.AUTOSOMES:
            for e in (".phased.bcf", ".phased.bcf.csi", ".gmap"):
                write(os.path.join(self.ref, "local_ancestry", f"chr{c}{e}"), c + e)
        self.results = os.path.join(self.repo, "results/x")

    def plan(self, who=("gA", "s1"), profile="iran", **kw):
        steps = prov.read_profile(profile)["STEPS"].split()
        return {s: (what, why) for s, what, why in prov.plan(self.results, *who, profile, steps, **kw)}

    def run_all(self, who=("gA", "s1"), profile="iran"):
        """What run_all.sh does, with every step writing a placeholder."""
        ran = [s for s, (what, _) in self.plan(who, profile).items() if what == "run"]
        prov.write_json(os.path.join(self.results, ".provenance/owner.json"), {"genome": who[0], "sample": who[1]})
        for s in ran:
            if s in prov.REFERENCE_STEPS:
                continue
            folder, files = prov.OUTPUTS[s]
            for f in files + prov.OPTIONAL.get(s, []):
                write(os.path.join(self.results, folder, f), f"{who} {profile} {s}")
            prov.stamp(self.results, *who, profile, s)
        return ran

    def test_finished_work_is_reused(self):
        self.assertEqual(self.run_all(), [s for s in self.ALL if s not in prov.REFERENCE_STEPS])
        self.assertEqual(self.run_all(), [])
        self.assertEqual({s for s in prov.unverified(self.results, "iran")}, set())

    def test_another_person_never_gets_these_results(self):
        self.run_all(("gA", "s1"))
        for other in (("gB", "s1"), ("gA", "s2")):
            self.assertFalse([s for s, (w, _) in self.plan(other).items() if w == "skip" and s not in prov.REFERENCE_STEPS])
            with self.assertRaises(prov.WrongGenome):
                prov.check_owner(self.results, *other, "/any.vcf.gz")

    def test_results_without_proof_are_not_reused(self):
        self.run_all()
        shutil.rmtree(os.path.join(self.results, ".provenance"))
        self.assertIn("nothing proves whose", self.plan()["3"][1])
        write(os.path.join(self.results, "01_explore/summary.tsv"), "input\t/a/one.vcf.gz\nsample\ts1\n")
        prov.check_owner(self.results, "gA", "s1", "/a/one.vcf.gz")
        with self.assertRaises(prov.WrongGenome):
            prov.check_owner(self.results, "gA", "s1", "/b/one.vcf.gz")

    def test_switching_profile_redoes_the_regional_steps_only(self):
        self.run_all(profile="iran")
        self.assertEqual(self.run_all(profile="europe"), ["4b", "5", "7b", "8", "12"])
        self.assertIn("europe profile", self.plan(profile="iran")["5"][1])

    def test_a_report_leaves_out_another_profile(self):
        self.run_all(profile="europe")
        self.assertEqual(set(prov.unverified(self.results, "global")), {"4b", "5", "7b", "8", "12"})
        self.assertEqual(set(prov.unverified(self.results, "iran")), {"4b", "5", "7b", "8", "12"})

    def test_a_new_reference_panel_redoes_what_used_it(self):
        self.run_all()
        write(os.path.join(self.ref, "hgdp1kgp/prepared/ref.bim"), "a newer panel")
        self.assertEqual({s for s, (w, _) in self.plan().items() if w == "run"}, {"3", "7", "12"})

    def test_results_changed_by_hand_are_redone(self):
        self.run_all()
        write(os.path.join(self.results, "03_ancestry/ancestry_proportions.tsv"), "somebody else")
        self.assertEqual({s for s, (w, _) in self.plan().items() if w == "run"}, {"3", "12"})

    def test_changed_confidence_values_are_redone(self):
        self.run_all()
        self.assertEqual(self.run_all(), [])
        for f in ("chr4.fb.tsv", "work/chr4.sites.ref", "work/balanced.tsv"):
            write(os.path.join(self.results, "11_local_ancestry", f), "0% instead of 100%")
            self.assertIn("11", prov.unverified(self.results, "iran"), f)
            self.assertIn("11", self.run_all(), f)
        os.remove(os.path.join(self.results, "11_local_ancestry/chr4.fb.tsv"))
        self.assertIn("11", prov.unverified(self.results, "iran"))

    def test_every_chromosome_is_checked(self):
        for c, e in (("5", ".phased.bcf"), ("9", ".phased.bcf.csi"), ("14", ".gmap")):
            os.remove(os.path.join(self.ref, "local_ancestry", f"chr{c}{e}"))
        self.assertEqual(prov.plan(self.results, "gA", "s1", "iran", ["10"])[0][1:], ("run", "chromosome 5, 9, 14 not finished"))
        self.assertEqual(self.plan()["11"][0], "run")

    def test_a_new_genetic_map_redoes_local_ancestry(self):
        self.run_all()
        write(os.path.join(self.ref, "local_ancestry/chr12.gmap"), "a better map")
        self.assertEqual({s for s, (w, _) in self.plan().items() if w == "run"}, {"11", "12"})

    def test_a_step_left_out_stays_out_of_the_report(self):
        self.run_all()
        bad = prov.unverified(self.results, "iran", ["8", "9"])
        self.assertEqual({bad.get("8"), bad.get("9")}, {"left out with -x"})
        self.assertNotIn("3", bad)
        # The maps draw on step 8, so they have to be redrawn without it.
        self.assertEqual({s for s, (w, _) in self.plan(excluded=["8"]).items() if w == "run"}, {"12"})

    def test_local_ancestry_needs_all_22(self):
        self.run_all()
        os.remove(os.path.join(self.results, "11_local_ancestry/chr3.msp.tsv"))
        self.assertEqual(self.plan()["11"][0], "run")
        with self.assertRaises(SystemExit):
            prov.stamp(self.results, "gA", "s1", "iran", "11")

    def test_force(self):
        self.run_all()
        forced = self.plan(force=True)
        self.assertEqual({s for s, (w, _) in forced.items() if w == "skip"}, set(prov.REFERENCE_STEPS))

    def test_the_genome_is_known_by_its_contents(self):
        a, b = os.path.join(self.repo, "a.vcf"), os.path.join(self.repo, "b.vcf")
        head = "##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\ttwo\n"
        write(a, head + "1\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n")
        write(b, head + "1\t1\t.\tA\tG\t.\t.\t.\tGT\t1/1\t0/0\n")
        os.utime(b, (os.stat(a).st_atime, os.stat(a).st_mtime))
        self.assertNotEqual(prov.genome_id(a), prov.genome_id(b))
        self.assertEqual(prov.genome_id(a)[1], "one")
        self.assertEqual(prov.genome_id(a, "two")[1], "two")
        with self.assertRaises(SystemExit):
            prov.genome_id(a, "three")


class GitIgnore(unittest.TestCase):
    def test_no_genome_can_be_committed_by_accident(self):
        names = ["me.vcf", "me.vcf.gz", "me.vcf.bgz", "me.bcf", "me.pgen", "me.pvar", "me.pvar.zst", "me.psam",
                 "me.bed", "me.bim", "me.fam", "me.bam", "me.cram"]
        paths = [d + n for d in ("", "tests/data/", "docs/") for n in names]
        try:
            r = subprocess.run(["git", "check-ignore", "--no-index", *paths, "tests/data/test_genome.vcf.gz"],
                               cwd=REPO, capture_output=True, text=True)
        except FileNotFoundError:
            self.skipTest("git not installed")
        if r.returncode > 1:
            self.skipTest("not a git checkout")
        self.assertEqual(sorted(r.stdout.split()), sorted(paths))


class ReportNames(unittest.TestCase):
    def setUp(self):
        import build_ancestry_report as rep
        self.rep = rep
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)

    def person(self, folder, genome):
        prov.write_json(os.path.join(self.tmp, folder, ".provenance/owner.json"), {"genome": genome, "sample": "s"})
        return os.path.join(self.tmp, folder)

    def test_same_first_name_or_full_name(self):
        a, b = self.person("a", "g1"), self.person("b", "g2")
        names = {self.rep.report_path("Ada Lovelace", "a", "global", a), self.rep.report_path("Ada Byron", "b", "global", b),
                 self.rep.report_path("Ada Lovelace", "b", "global", b), self.rep.report_path("Ada Lovelace", "a", "iran", a)}
        self.assertEqual(len(names), 4)
        self.assertEqual(self.rep.report_path("Ada Lovelace", "a", "iran", a), self.rep.report_path("Ada Lovelace", "a", "iran", a))
        self.assertIn("شقایق", self.rep.report_path("شقایق", "a", "iran", a))

    def test_unverified_results_are_never_called_verified(self):
        os.makedirs(os.path.join(self.tmp, "hand"))
        for exclude in ([], ["9"]):
            self.rep.ISSUES.clear()
            self.rep.own_results(os.path.join(self.tmp, "hand"), "iran", exclude)
            self.assertEqual([i["level"] for i in self.rep.ISSUES if i["check"] == "provenance"], ["warning"])
        self.rep.ISSUES.clear()
        self.rep.own_results(self.person("run", "g1"), "iran", ["9"])
        self.assertIn("pass", [i["level"] for i in self.rep.ISSUES if i["check"] == "provenance"])

    def test_no_local_path_reaches_the_report(self):
        home, repo = os.path.expanduser("~"), self.rep.REPO
        self.rep.FOLDER[0] = "NU12"
        self.addCleanup(self.rep.FOLDER.__setitem__, 0, None)
        for text, want in (
                (f"{repo}/results/NU12/11_local_ancestry/chr1.msp.tsv: bad", "results/NAME/11_local_ancestry/chr1.msp.tsv: bad"),
                ("/data/clinic/smith/chr1.msp.tsv: holds another", "chr1.msp.tsv: holds another"),
                (f"in {home}/my genome/Jane Doe/x.tsv, line 2", "in x.tsv, line 2"),
                ("see https://doi.org/10.7910/DVN/FFIDCW and/or HGDP/1kGP", "see https://doi.org/10.7910/DVN/FFIDCW and/or HGDP/1kGP")):
            report = {"validation": [{"message": text}], "inventory": [{"detail": text}]}
            self.rep.keep_private(report, "NU12", None)
            self.assertEqual(report["validation"][0]["message"], want)
            self.assertEqual(report["inventory"][0]["detail"], want)

    def test_every_results_file_the_report_opens_is_verified(self):
        known = {f for s in prov.OUTPUTS for f in prov.OUTPUTS[s][1] + prov.OPTIONAL.get(s, [])}
        opened = set()
        for script in ("build_ancestry_report.py", "parse_rfmix.py"):
            with open(os.path.join(REPO, "scripts", script), encoding="utf-8") as fh:
                for parts in re.findall(r'os\.path\.join\((?:folder|d\d+|countries_dir), ([^()]*?)\)', fh.read()):
                    opened.add("/".join(re.findall(r'f?"([^"]+)"', parts)).replace("{c}", "1"))
        self.assertIn("chr1.fb.tsv", opened)
        self.assertEqual(opened - known, set())

    def test_another_samples_chromosome_is_not_reported(self):
        import parse_rfmix
        write(os.path.join(self.tmp, "chr22.msp.tsv"),
              "#Subpopulation order/codes: A=0\tB=1\n#chm\tspos\tepos\tsgpos\tegpos\tn snps\tTHEM.0\tTHEM.1\n"
              "22\t17000000\t20000000\t0.0\t5.0\t10\t0\t1\n")
        self.assertIsNotNone(parse_rfmix.parse_folder(self.tmp, "THEM")[0])
        data, issues = parse_rfmix.parse_folder(self.tmp, "ME")
        self.assertIsNone(data)
        self.assertIn("another sample", issues[0]["message"])

    def test_short_or_common_sample_ids_are_not_a_false_alarm(self):
        for sample in ("1", "French", "results", "Ada"):
            report = {"owner": {"name": "Ada French"}, "x": 1, "groups": [{"id": "French", "n": 1}],
                      "global": {"models": [{"sources": {"labels": "reference/p/labels.tsv"}}]},
                      "local": {"source": "results/NAME/11_local_ancestry"}, "validation": [{"message": "chr1, 1 of 22"}]}
            self.assertEqual(self.rep.keep_private(report, sample, "/home/ada/1.vcf.gz"), [])
            self.assertEqual(report["groups"][0]["id"], "French")

    def test_real_leaks_are_caught(self):
        report = {"local": {"source": "../../home/ada/NU123456/x.tsv"},
                  "global": {"models": [{"sources": {"labels": "results/NU123456/labels.tsv"}}]},
                  "validation": [{"message": "sample NU123456 in /home/ada/NU.vcf.gz"}]}
        leaks = self.rep.keep_private(report, "NU123456", "/home/ada/NU.vcf.gz")
        self.assertEqual(sorted(leaks), ["global.models[0].sources.labels", "local.source"])
        self.assertEqual(report["validation"][0]["message"], "sample your sample in your VCF")

    def test_an_earlier_report_is_kept(self):
        path = os.path.join(self.tmp, "r.html")
        for text in ("first", "second", "third"):
            self.rep.keep_previous(path)
            write(path, text)
        found = set()
        for f in os.listdir(self.tmp):
            with open(os.path.join(self.tmp, f)) as fh:
                found.add(fh.read())
        self.assertEqual(found, {"first", "second", "third"})


if __name__ == "__main__":
    unittest.main()
