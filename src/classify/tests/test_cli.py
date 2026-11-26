"""The command line, end to end: evidence -> classify -> benchmark -> lod.

This is the path the Nextflow workflow drives, so it is exercised as a
whole rather than only in pieces.
"""

from __future__ import annotations

import io
import json
import os
import tempfile
import textwrap
import unittest
from contextlib import redirect_stderr, redirect_stdout

from vscan_classify.cli import main
from vscan_classify.schema import (
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    LABEL_UNRESOLVED,
    read_calls,
    read_loci,
)

# Three ORFs: a fossil, a live episome and one with nothing structural.
PROFILE_HITS = textwrap.dedent(
    """\
    # target name accession tlen query name accession qlen E-value score bias # of c-Evalue i-Evalue score bias from to from to from to acc description
    ctg1_3 - 620 caulimovirid_rt PF07727 240 3.2e-54 187.4 0.1 1 1 4e-58 2e-54 184.0 0.1 3 238 41 279 38 282 0.95 -
    read7_1 - 300 cress_rep PF02407 180 1.0e-30 199.5 0.0 1 1 2e-34 1e-30 197.1 0.0 4 176 20 195 17 198 0.94 -
    ctg9_2 - 400 caulimovirid_rt PF07727 240 1.0e-25 150.0 0.0 1 1 2e-29 1e-25 148.0 0.0 4 176 20 195 17 198 0.94 -
    """
)

DECOY_HITS = textwrap.dedent(
    """\
    ctg1_3 - 620 metaviridae_rt PF00078 240 1e-20 66.0 0.0 1 1 1e-24 1e-20 64.0 0.0 3 238 41 279 38 282 0.9 -
    ctg9_2 - 400 ty3_gypsy_rt PF00078 240 1e-24 148.0 0.0 1 1 1e-28 1e-24 146.0 0.0 4 176 20 195 17 198 0.9 -
    """
)

ORF_FAA = (
    ">ctg1_3 # 8000 # 11000 # 1 # ID=1_3;partial=00\nM\n"
    ">read7_1 # 100 # 2800 # 1 # ID=7_1;partial=00\nM\n"
    ">ctg9_2 # 500 # 1500 # 1 # ID=9_2;partial=00\nM\n"
)

# ctg1: host alignment either side of the element -> integration.
FLANKS = (
    "ctg1\t20000\t0\t8000\t+\tchr1\t3000000\t500000\t508000\t8000\t8000\t60\n"
    "ctg1\t20000\t11000\t20000\t+\tchr1\t3000000\t511000\t520000\t9000\t9000\t60\n"
)

# read7: a 2.7 kb unit repeated head to tail -> rolling-circle replication.
SELF_ALIGN = "read7\t20000\t0\t17300\t+\tread7\t20000\t2700\t20000\t17300\t17300\t60\n"

PROFILE_SPEC = "marker_id\tbaltimore_class\ncaulimovirid_rt\tVII\ncress_rep\tII\n"
DECOY_SPEC = (
    "marker_id\tdecoy_family\nmetaviridae_rt\tmetaviridae_rt\nty3_gypsy_rt\tty3_gypsy_rt\n"
)

TRUTH = textwrap.dedent(
    """\
    locus_id\tlabel\tspecies\taccession\tbaltimore_class\tdecoy_family\tsource\tcitation
    S1:ctg1_3\tintegrated_silenced\tMusa balbisiana\tGCA_0\tVII\t\tsurvey\tdoi:10.0/x
    S1:read7_1\tepisomal\tBeta vulgaris\tGCA_1\tII\t\tICTV exemplar\tdoi:10.0/y
    S1:ctg9_2\tdecoy\tArabidopsis thaliana\tGCA_2\t\tty3_gypsy_rt\tgypsy RT\tdoi:10.0/z
    """
)

SPIKE_INS = textwrap.dedent(
    """\
    abundance_molecules_per_gb\tn_spiked\tn_recovered
    1\t200\t0
    10\t200\t4
    30\t200\t26
    100\t200\t100
    300\t200\t174
    1000\t200\t196
    3000\t200\t200
    """
)


def _complete_truth_tsv(n_per_class: int = 10) -> str:
    """A truth set with every scored class and some decoys represented."""
    header = (
        "locus_id\tlabel\tspecies\taccession\tbaltimore_class\tdecoy_family"
        "\tsource\tcitation\n"
    )
    lines = [header]
    for label, baltimore in (
        ("integrated_silenced", "VII"),
        ("integrated_reactivatable", "VII"),
        ("episomal", "II"),
    ):
        for i in range(n_per_class):
            lines.append(
                f"{label}_{i}\t{label}\tMusa balbisiana\tGCA_{i}\t{baltimore}\t"
                f"\tpublished locus\tdoi:10.0/x\n"
            )
    for i in range(n_per_class):
        lines.append(
            f"decoy_{i}\tdecoy\tArabidopsis thaliana\tGCA_d{i}\t\tmetaviridae_rt\t"
            f"Metaviridae RT\tdoi:10.0/z\n"
        )
    lines.append(
        "class_i_1\tintegrated_silenced\tMytilus edulis\tGCA_i1\tI\t\t"
        "dsDNA element survey\tdoi:10.0/w\n"
    )
    return "".join(lines)


def write(directory: str, name: str, text: str) -> str:
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def run(argv) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


class TestPipeline(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name
        self.addCleanup(self._tmp.cleanup)
        self.hits = write(self.dir, "profiles.tbl", PROFILE_HITS)
        self.decoys = write(self.dir, "decoys.tbl", DECOY_HITS)
        self.faa = write(self.dir, "orfs.faa", ORF_FAA)
        self.flanks = write(self.dir, "flanks.paf", FLANKS)
        self.self_align = write(self.dir, "self.paf", SELF_ALIGN)
        self.orfs = write(
            self.dir,
            "orf_integrity.tsv",
            "orf_id\tframeshifts\tpremature_stops\torf_coverage\n"
            "ctg1_3\t3\t2\t0.55\n"
            "read7_1\t0\t0\t0.98\n",
        )
        self.profile_spec = write(self.dir, "profile_spec.tsv", PROFILE_SPEC)
        self.decoy_spec = write(self.dir, "decoy_spec.tsv", DECOY_SPEC)
        self.truth = write(self.dir, "truth.tsv", TRUTH)

    def build_evidence(self) -> str:
        candidates = os.path.join(self.dir, "candidates.tsv")
        code, _out, err = run(
            [
                "evidence",
                "--hits", self.hits,
                "--decoys", self.decoys,
                "--orf-faa", self.faa,
                "--flanks", self.flanks,
                "--self-align", self.self_align,
                "--orfs", self.orfs,
                "--profile-spec", self.profile_spec,
                "--decoy-spec", self.decoy_spec,
                "--sample-id", "S1",
                "--arm", "read",
                "--out", candidates,
            ]
        )
        self.assertEqual(code, 0, err)
        return candidates

    def test_evidence_builds_one_candidate_per_hallmark_hit(self):
        candidates = self.build_evidence()
        loci = {locus.locus_id: locus for locus in read_loci(candidates)}
        self.assertEqual(set(loci), {"S1:ctg1_3", "S1:read7_1", "S1:ctg9_2"})
        self.assertEqual(loci["S1:ctg1_3"].evidence.host_flank, "both_flanks")
        self.assertEqual(loci["S1:read7_1"].evidence.circularity, "concatemer")
        self.assertEqual(loci["S1:ctg1_3"].baltimore_class, "VII")
        self.assertEqual(loci["S1:ctg9_2"].decoy_family, "ty3_gypsy_rt")
        # The gypsy RT decoy beats its profile hit by only 2 bits.
        self.assertAlmostEqual(loci["S1:ctg9_2"].margin, 2.0, places=4)

    def test_classify_resolves_the_two_real_loci_and_drops_the_decoy(self):
        candidates = self.build_evidence()
        calls_path = os.path.join(self.dir, "calls.tsv")
        rejected_path = os.path.join(self.dir, "rejected.tsv")
        summary_path = os.path.join(self.dir, "classify.json")
        code, _out, err = run(
            [
                "classify",
                "--candidates", candidates,
                "--out", calls_path,
                "--rejected", rejected_path,
                "--summary", summary_path,
            ]
        )
        self.assertEqual(code, 0, err)

        calls = {call.locus_id: call for call in read_calls(calls_path)}
        self.assertEqual(calls["S1:ctg1_3"].label, LABEL_INTEGRATED_SILENCED)
        self.assertEqual(calls["S1:read7_1"].label, LABEL_EPISOMAL)
        self.assertNotIn("S1:ctg9_2", calls, "the decoy did not clear the margin")

        rejected = read_loci(rejected_path)
        self.assertEqual([locus.locus_id for locus in rejected], ["S1:ctg9_2"])

        with open(summary_path, encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(summary["n_candidates"], 3)
        self.assertEqual(summary["n_rejected_by_margin"], 1)
        self.assertEqual(summary["counts"][LABEL_EPISOMAL], 1)
        self.assertIn("resolved", err)

    def test_a_lower_margin_lets_the_decoy_through(self):
        candidates = self.build_evidence()
        calls_path = os.path.join(self.dir, "loose.tsv")
        code, _out, _err = run(
            ["classify", "--candidates", candidates, "--out", calls_path, "--min-margin", "0"]
        )
        self.assertEqual(code, 0)
        calls = {call.locus_id: call for call in read_calls(calls_path)}
        self.assertIn("S1:ctg9_2", calls)
        # It has host flanks but no ORF measurement, so its activity is open.
        self.assertEqual(calls["S1:ctg9_2"].label, LABEL_UNRESOLVED)

    def test_benchmark_writes_every_table_and_the_sweep(self):
        candidates = self.build_evidence()
        calls_path = os.path.join(self.dir, "calls.tsv")
        run(["classify", "--candidates", candidates, "--out", calls_path])

        baseline = write(self.dir, "caulifinder.tsv", "locus_id\nS1:ctg1_3\n")
        out_dir = os.path.join(self.dir, "results")
        markdown = os.path.join(self.dir, "table.md")
        code, out, _err = run(
            [
                "benchmark",
                "--calls", calls_path,
                "--truth", self.truth,
                "--out-dir", out_dir,
                "--candidates", candidates,
                "--sweep-margin", "0:20:5",
                "--baseline", f"caulifinder={baseline}",
                "--markdown", markdown,
            ]
        )
        self.assertEqual(code, 0)
        self.assertIn("| Class |", out)
        for name in (
            "metrics.tsv",
            "confusion.tsv",
            "summary.json",
            "pr_curve.tsv",
            "baselines.tsv",
        ):
            self.assertTrue(os.path.exists(os.path.join(out_dir, name)), name)

        with open(os.path.join(out_dir, "summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(summary["n_decoy"], 1)
        self.assertEqual(summary["decoy_false_positives"], 0)
        self.assertEqual(summary["micro_precision"], 1.0)
        self.assertEqual(summary["n_calls_not_in_truth"], 0)

        with open(os.path.join(out_dir, "pr_curve.tsv"), encoding="utf-8") as handle:
            sweep_rows = handle.read().splitlines()
        self.assertEqual(len(sweep_rows), 6, "header plus five margins")

        self.assertTrue(os.path.exists(markdown))

    def test_the_baseline_table_shows_what_the_other_tools_miss(self):
        candidates = self.build_evidence()
        calls_path = os.path.join(self.dir, "calls.tsv")
        run(["classify", "--candidates", candidates, "--out", calls_path])
        baseline = write(self.dir, "caulifinder.tsv", "locus_id\nS1:ctg1_3\n")
        out_dir = os.path.join(self.dir, "results")
        run(
            [
                "benchmark",
                "--calls", calls_path,
                "--truth", self.truth,
                "--out-dir", out_dir,
                "--baseline", f"caulifinder={baseline}",
            ]
        )
        with open(os.path.join(out_dir, "baselines.tsv"), encoding="utf-8") as handle:
            rows = [line.split("\t") for line in handle.read().splitlines()[1:]]
        header_free = {(r[0], r[1], r[2]): r for r in rows}
        # The reverse-transcriptase tool does not see the class II episome.
        self.assertEqual(header_free[("caulifinder", "baltimore_class", "II")][5], "0")
        self.assertEqual(header_free[("vscan", "baltimore_class", "II")][5], "1")


class TestLodCommand(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name
        self.addCleanup(self._tmp.cleanup)
        self.spike_ins = write(self.dir, "spikeins.tsv", SPIKE_INS)

    def test_the_limit_and_the_depth_plan_are_reported(self):
        out_dir = os.path.join(self.dir, "lod")
        code, out, _err = run(
            [
                "lod",
                "--spike-ins", self.spike_ins,
                "--out-dir", out_dir,
                "--target-recall", "0.95",
                "--pilot-depth-gb", "30",
                "--expected-abundance", "50",
                "--cost-per-gb", "25",
                "--budget", "8900",
            ]
        )
        self.assertEqual(code, 0)
        self.assertIn("limit of detection", out)
        self.assertIn("Gb per sample is required", out)
        self.assertIn("the budget buys", out)
        for name in ("lod_curve.tsv", "lod_summary.json", "depth_plan.tsv"):
            self.assertTrue(os.path.exists(os.path.join(out_dir, name)), name)

        with open(os.path.join(out_dir, "lod_summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(summary["n_spiked_total"], 1400)
        self.assertIn("optimistic", summary["caveat"])

    def test_a_depth_plan_without_a_pilot_depth_is_skipped_with_a_warning(self):
        out_dir = os.path.join(self.dir, "lod2")
        code, _out, err = run(
            [
                "lod",
                "--spike-ins", self.spike_ins,
                "--out-dir", out_dir,
                "--expected-abundance", "50",
            ]
        )
        self.assertEqual(code, 0)
        self.assertIn("needs --pilot-depth-gb", err)
        self.assertFalse(os.path.exists(os.path.join(out_dir, "depth_plan.tsv")))


class TestTruthsetCommand(unittest.TestCase):
    def test_the_written_template_fails_validation_until_filled(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "truth.template.tsv")
            code, _out, err = run(["truthset", "template", "--out", path])
            self.assertEqual(code, 0)
            self.assertIn("Fill every TODO", err)

            code, out, _err = run(["truthset", "validate", path])
            self.assertEqual(code, 1, "a template is not a truth set")
            self.assertIn("FAILED", out)

    def test_a_complete_set_validates(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write(directory, "truth.tsv", _complete_truth_tsv())
            code, out, _err = run(["truthset", "validate", path])
            self.assertEqual(code, 0, out)
            self.assertIn("OK", out)

    def test_a_truth_set_missing_a_scored_class_is_refused(self):
        # The pipeline fixture has no reactivatable loci, so it cannot be
        # benchmarked against: that is an error, not a warning.
        with tempfile.TemporaryDirectory() as directory:
            path = write(directory, "truth.tsv", TRUTH)
            code, out, _err = run(["truthset", "validate", path])
            self.assertEqual(code, 1)
            self.assertIn("integrated_reactivatable", out)

    def test_warnings_as_errors_turns_a_thin_set_into_a_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            # Complete, but far short of the few hundred rows the plan calls
            # ample, so it passes normally and fails under --warnings-as-errors.
            path = write(directory, "truth.tsv", _complete_truth_tsv())
            code, out, _err = run(["truthset", "validate", path])
            self.assertEqual(code, 0, out)
            code, _out, _err = run(
                ["truthset", "validate", path, "--warnings-as-errors"]
            )
            self.assertEqual(code, 1)


class TestPlotCommand(unittest.TestCase):
    def test_both_figures_render(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:  # pragma: no cover
            self.skipTest("matplotlib is not installed")

        with tempfile.TemporaryDirectory() as directory:
            pr_curve = write(
                directory,
                "pr_curve.tsv",
                "min_margin\tmicro_precision\tmicro_recall\tmicro_f1\n"
                "0\t0.6\t1.0\t0.75\n"
                "10\t0.9\t0.9\t0.9\n"
                "20\t1.0\t0.6\t0.75\n"
                "30\t1.0\t0.4\t0.57\n",
            )
            pr_png = os.path.join(directory, "pr.png")
            code, _out, _err = run(["plot", "pr", "--metrics", pr_curve, "--out", pr_png])
            self.assertEqual(code, 0)
            self.assertGreater(os.path.getsize(pr_png), 5000)

            lod_curve = write(
                directory,
                "lod_curve.tsv",
                "abundance_molecules_per_gb\tn_spiked\tn_recovered\tn_replicates\n"
                "1\t200\t0\t1\n10\t200\t4\t1\n30\t200\t26\t1\n"
                "100\t200\t100\t1\n300\t200\t174\t1\n1000\t200\t196\t1\n",
            )
            lod_png = os.path.join(directory, "lod.png")
            code, _out, _err = run(["plot", "lod", "--curve", lod_curve, "--out", lod_png])
            self.assertEqual(code, 0)
            self.assertGreater(os.path.getsize(lod_png), 5000)

            # The dark theme is a selected set of steps, not an automatic flip.
            dark_png = os.path.join(directory, "lod_dark.png")
            code, _out, _err = run(
                ["plot", "lod", "--curve", lod_curve, "--out", dark_png, "--dark"]
            )
            self.assertEqual(code, 0)
            self.assertGreater(os.path.getsize(dark_png), 5000)


if __name__ == "__main__":
    unittest.main()
