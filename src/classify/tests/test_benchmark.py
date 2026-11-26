"""Scoring semantics.

The claims these tests pin down, because the headline numbers depend on
them: abstaining costs recall and never flatters precision; a decoy
called as a virus is a false positive for that class; and macro averages
run over the classes the truth set actually represents.
"""

from __future__ import annotations

import io
import os
import tempfile
import unittest

from vscan_classify.benchmark import (
    NOT_CALLED,
    parse_margin_sweep,
    read_detections,
    render_markdown,
    score,
    score_baselines,
    sweep_margin,
    write_results,
)
from vscan_classify.classify import ClassifierConfig
from vscan_classify.schema import (
    CIRC_CONCATEMER,
    FLANK_BOTH,
    LABEL_DECOY,
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    LABEL_UNRESOLVED,
    MET_HEAVY,
    MET_LOW,
    ORF_DISRUPTED,
    ORF_INTACT,
    Call,
    Evidence,
    Locus,
    TruthLocus,
)


def call(locus_id: str, label: str, margin: float = 50.0) -> Call:
    return Call(
        locus_id=locus_id,
        label=label,
        structure="integrated" if label.startswith("integrated") else "free",
        activity="silenced",
        confidence=0.8,
        structure_confidence=0.9,
        activity_confidence=0.8,
        margin=margin,
    )


def truth(locus_id: str, label: str, **kwargs) -> TruthLocus:
    if label == LABEL_DECOY:
        kwargs.setdefault("decoy_family", "metaviridae_rt")
    return TruthLocus(locus_id=locus_id, label=label, **kwargs)


class TestAbstention(unittest.TestCase):
    def test_an_unresolved_call_costs_recall_not_precision(self):
        truth_set = [
            truth("a", LABEL_INTEGRATED_SILENCED),
            truth("b", LABEL_INTEGRATED_SILENCED),
        ]
        calls = [call("a", LABEL_INTEGRATED_SILENCED), call("b", LABEL_UNRESOLVED)]
        result = score(calls, truth_set)
        silenced = result.per_class[0]
        self.assertEqual(silenced.stratum, LABEL_INTEGRATED_SILENCED)
        self.assertEqual(silenced.tp, 1)
        self.assertEqual(silenced.fp, 0)
        self.assertEqual(silenced.fn, 1)
        self.assertEqual(silenced.precision, 1.0)
        self.assertEqual(silenced.recall, 0.5)

    def test_a_missing_call_row_is_also_an_abstention(self):
        truth_set = [truth("a", LABEL_EPISOMAL), truth("b", LABEL_EPISOMAL)]
        result = score([call("a", LABEL_EPISOMAL)], truth_set)
        episomal = [m for m in result.per_class if m.stratum == LABEL_EPISOMAL][0]
        self.assertEqual(episomal.recall, 0.5)
        self.assertEqual(episomal.precision, 1.0)
        self.assertEqual(result.confusion[LABEL_EPISOMAL][NOT_CALLED], 1)

    def test_abstaining_everywhere_gives_no_precision_rather_than_perfect(self):
        truth_set = [truth("a", LABEL_EPISOMAL), truth("b", LABEL_EPISOMAL)]
        result = score([call("a", LABEL_UNRESOLVED)], truth_set)
        episomal = [m for m in result.per_class if m.stratum == LABEL_EPISOMAL][0]
        self.assertIsNone(episomal.precision, "no calls means precision is undefined")
        self.assertEqual(episomal.recall, 0.0)
        self.assertEqual(result.resolution_rate, 0.0)

    def test_the_resolution_rate_sits_next_to_the_headline(self):
        truth_set = [truth(str(i), LABEL_EPISOMAL) for i in range(4)]
        calls = [call("0", LABEL_EPISOMAL), call("1", LABEL_EPISOMAL)]
        result = score(calls, truth_set)
        self.assertEqual(result.resolution_rate, 0.5)
        self.assertEqual(result.n_truth_scored, 4)


class TestDecoys(unittest.TestCase):
    def test_a_decoy_called_as_a_virus_is_a_false_positive(self):
        truth_set = [
            truth("v", LABEL_INTEGRATED_SILENCED),
            truth("d1", LABEL_DECOY),
            truth("d2", LABEL_DECOY),
        ]
        calls = [
            call("v", LABEL_INTEGRATED_SILENCED),
            call("d1", LABEL_INTEGRATED_SILENCED),
        ]
        result = score(calls, truth_set)
        silenced = result.per_class[0]
        self.assertEqual(silenced.tp, 1)
        self.assertEqual(silenced.fp, 1)
        self.assertEqual(silenced.precision, 0.5)
        self.assertEqual(result.decoy_false_positives, 1)
        self.assertEqual(result.decoy_fpr, 0.5)

    def test_a_decoy_left_unresolved_is_a_correct_rejection(self):
        truth_set = [truth("d1", LABEL_DECOY), truth("v", LABEL_EPISOMAL)]
        result = score([call("d1", LABEL_UNRESOLVED), call("v", LABEL_EPISOMAL)], truth_set)
        self.assertEqual(result.decoy_false_positives, 0)
        self.assertEqual(result.decoy_fpr, 0.0)

    def test_decoys_do_not_count_towards_the_resolution_rate(self):
        truth_set = [truth("d1", LABEL_DECOY), truth("v", LABEL_EPISOMAL)]
        result = score([call("v", LABEL_EPISOMAL)], truth_set)
        self.assertEqual(result.n_truth_scored, 1)
        self.assertEqual(result.resolution_rate, 1.0)


class TestConfusionAndAverages(unittest.TestCase):
    def test_a_misclassification_is_a_false_negative_and_a_false_positive(self):
        truth_set = [truth("a", LABEL_INTEGRATED_SILENCED)]
        result = score([call("a", LABEL_EPISOMAL)], truth_set)
        silenced = [m for m in result.per_class if m.stratum == LABEL_INTEGRATED_SILENCED][0]
        episomal = [m for m in result.per_class if m.stratum == LABEL_EPISOMAL][0]
        self.assertEqual(silenced.fn, 1)
        self.assertEqual(episomal.fp, 1)
        self.assertEqual(result.confusion[LABEL_INTEGRATED_SILENCED][LABEL_EPISOMAL], 1)

    def test_macro_averages_only_over_represented_classes(self):
        # No reactivatable loci in the truth set: that is a gap in the truth
        # set, and averaging a zero in would hide it.
        truth_set = [
            truth("a", LABEL_INTEGRATED_SILENCED),
            truth("b", LABEL_EPISOMAL),
        ]
        calls = [call("a", LABEL_INTEGRATED_SILENCED), call("b", LABEL_EPISOMAL)]
        result = score(calls, truth_set)
        self.assertEqual(result.macro_recall, 1.0)
        self.assertEqual(result.macro_precision, 1.0)
        reactivatable = [
            m for m in result.per_class if m.stratum == LABEL_INTEGRATED_REACTIVATABLE
        ][0]
        self.assertEqual(reactivatable.n_truth, 0)
        self.assertIsNone(reactivatable.recall)

    def test_micro_pools_across_classes(self):
        truth_set = [
            truth("a", LABEL_INTEGRATED_SILENCED),
            truth("b", LABEL_INTEGRATED_SILENCED),
            truth("c", LABEL_EPISOMAL),
        ]
        calls = [
            call("a", LABEL_INTEGRATED_SILENCED),
            call("b", LABEL_EPISOMAL),
            call("c", LABEL_EPISOMAL),
        ]
        result = score(calls, truth_set)
        self.assertEqual(result.micro.tp, 2)
        self.assertEqual(result.micro.fp, 1)
        self.assertEqual(result.micro.fn, 1)
        self.assertAlmostEqual(result.micro.precision, 2 / 3)
        self.assertAlmostEqual(result.micro.recall, 2 / 3)

    def test_confusion_rows_cover_every_truth_label(self):
        result = score([], [truth("a", LABEL_EPISOMAL)])
        labels = {row["truth"] for row in result.confusion_rows()}
        self.assertEqual(
            labels,
            {
                LABEL_INTEGRATED_SILENCED,
                LABEL_INTEGRATED_REACTIVATABLE,
                LABEL_EPISOMAL,
                LABEL_DECOY,
            },
        )


class TestUnscorableCalls(unittest.TestCase):
    def test_calls_without_a_truth_row_are_counted_not_dropped(self):
        result = score(
            [call("a", LABEL_EPISOMAL), call("surprise", LABEL_EPISOMAL)],
            [truth("a", LABEL_EPISOMAL)],
        )
        self.assertEqual(result.n_calls_not_in_truth, 1)
        episomal = [m for m in result.per_class if m.stratum == LABEL_EPISOMAL][0]
        self.assertEqual(episomal.tp, 1)
        self.assertEqual(episomal.fp, 0, "an unscorable call is not a false positive")
        self.assertIn("were not scored", render_markdown(result))


class TestMarginSweep(unittest.TestCase):
    def loci(self):
        integrated = Evidence(
            host_flank=FLANK_BOTH, orf_integrity=ORF_DISRUPTED, orf_frameshifts=2
        )
        episomal = Evidence(circularity=CIRC_CONCATEMER, tandem_copies=5.0)
        reactivatable = Evidence(
            host_flank=FLANK_BOTH, orf_integrity=ORF_INTACT, methylation_state=MET_LOW
        )
        decoy_like = Evidence(
            host_flank=FLANK_BOTH, orf_integrity=ORF_INTACT, methylation_state=MET_HEAVY
        )
        return [
            Locus("a", profile_bitscore=200.0, decoy_bitscore=10.0, evidence=integrated),
            Locus("b", profile_bitscore=150.0, decoy_bitscore=100.0, evidence=episomal),
            Locus(
                "c", profile_bitscore=120.0, decoy_bitscore=115.0, evidence=reactivatable
            ),
            Locus("d", profile_bitscore=100.0, decoy_bitscore=98.0, evidence=decoy_like),
        ]

    def truth(self):
        return [
            truth("a", LABEL_INTEGRATED_SILENCED),
            truth("b", LABEL_EPISOMAL),
            truth("c", LABEL_INTEGRATED_REACTIVATABLE),
            truth("d", LABEL_DECOY),
        ]

    def test_raising_the_margin_removes_candidates(self):
        rows = sweep_margin(self.loci(), self.truth(), [0.0, 10.0, 60.0])
        called = [int(row["n_called"]) for row in rows]
        self.assertEqual(called, sorted(called, reverse=True))
        self.assertEqual(called[0], 4)
        # At a margin of 60 only the clean candidate survives.
        self.assertEqual(called[-1], 1)

    def test_a_high_margin_removes_the_decoy_false_positive(self):
        rows = {row["min_margin"]: row for row in sweep_margin(self.loci(), self.truth(), [0.0, 10.0])}
        self.assertEqual(int(rows["0"]["decoy_fp"]), 1)
        self.assertEqual(int(rows["10"]["decoy_fp"]), 0)

    def test_the_sweep_reports_the_resolution_rate_at_each_margin(self):
        rows = sweep_margin(self.loci(), self.truth(), [0.0])
        self.assertIn("resolution_rate", rows[0])
        self.assertTrue(rows[0]["resolution_rate"])

    def test_the_sweep_honours_the_classifier_config(self):
        config = ClassifierConfig(require_orf_for_activity=False)
        rows = sweep_margin(self.loci(), self.truth(), [0.0], config)
        self.assertEqual(len(rows), 1)


class TestMarginSweepSpec(unittest.TestCase):
    def test_start_stop_step_is_inclusive_of_the_stop(self):
        self.assertEqual(parse_margin_sweep("0:4:1"), [0.0, 1.0, 2.0, 3.0, 4.0])

    def test_a_fractional_step_does_not_lose_the_last_point(self):
        values = parse_margin_sweep("0:1:0.25")
        self.assertEqual(values[-1], 1.0)
        self.assertEqual(len(values), 5)

    def test_two_part_specs_default_to_a_step_of_one(self):
        self.assertEqual(parse_margin_sweep("8:10"), [8.0, 9.0, 10.0])

    def test_a_comma_list_works_too(self):
        self.assertEqual(parse_margin_sweep("0,10,25"), [0.0, 10.0, 25.0])

    def test_a_zero_step_is_refused(self):
        with self.assertRaises(ValueError):
            parse_margin_sweep("0:10:0")

    def test_a_malformed_spec_is_refused(self):
        with self.assertRaises(ValueError):
            parse_margin_sweep("0:1:2:3")


class TestBaselines(unittest.TestCase):
    def test_detection_recall_is_reported_per_class(self):
        truth_set = [
            truth("a", LABEL_INTEGRATED_SILENCED, baltimore_class="VII"),
            truth("b", LABEL_EPISOMAL, baltimore_class="II"),
            truth("d", LABEL_DECOY),
        ]
        rows = score_baselines(
            truth_set,
            {"caulifinder": {"a"}},
            vscan_detections={"a", "b"},
        )
        by_key = {(r["tool"], r["stratum_kind"], r["stratum"]): r for r in rows}
        # The published tool is reverse-transcriptase based: it finds the
        # class VII element and not the single-stranded DNA virus.
        self.assertEqual(by_key[("caulifinder", "baltimore_class", "VII")]["recall"], "1")
        self.assertEqual(by_key[("caulifinder", "baltimore_class", "II")]["recall"], "0")
        self.assertEqual(by_key[("vscan", "baltimore_class", "II")]["recall"], "1")

    def test_an_unresolved_call_still_counts_as_a_detection(self):
        # Detection is all the baselines attempt, so the comparison has to be
        # made on detection or it is not a comparison.
        truth_set = [truth("a", LABEL_EPISOMAL, baltimore_class="II")]
        rows = score_baselines(truth_set, {}, vscan_detections={"a"})
        overall = [r for r in rows if r["stratum"] == "all_non_decoy"][0]
        self.assertEqual(overall["recall"], "1")

    def test_empty_strata_are_omitted(self):
        rows = score_baselines([truth("a", LABEL_EPISOMAL)], {"x": set()})
        self.assertFalse(any(r["stratum"] == LABEL_DECOY for r in rows))

    def test_detections_file_honours_a_detected_flag(self):
        tsv = "locus_id\tdetected\na\t1\nb\t0\nc\ttrue\nd\tfalse\n"
        self.assertEqual(read_detections(io.StringIO(tsv)), {"a", "c"})

    def test_a_bare_locus_id_column_means_detected(self):
        self.assertEqual(read_detections(io.StringIO("locus_id\na\nb\n")), {"a", "b"})


class TestOutput(unittest.TestCase):
    def test_every_table_is_written(self):
        truth_set = [truth("a", LABEL_EPISOMAL), truth("d", LABEL_DECOY)]
        result = score([call("a", LABEL_EPISOMAL)], truth_set)
        with tempfile.TemporaryDirectory() as directory:
            written = write_results(
                directory,
                result,
                pr_curve=[{"min_margin": "10", "micro_f1": "1"}],
                baselines=[{"tool": "vscan", "stratum": "all_non_decoy"}],
            )
            for name in ("metrics", "confusion", "summary", "pr_curve", "baselines"):
                self.assertIn(name, written)
                self.assertTrue(os.path.exists(written[name]), name)
            with open(written["metrics"], encoding="utf-8") as handle:
                text = handle.read()
            self.assertIn("macro", text)
            self.assertIn("micro", text)

    def test_the_markdown_table_carries_the_caveats(self):
        truth_set = [truth("a", LABEL_EPISOMAL), truth("d", LABEL_DECOY)]
        result = score([call("a", LABEL_EPISOMAL)], truth_set)
        markdown = render_markdown(result)
        self.assertIn("| Class |", markdown)
        self.assertIn("Resolution rate", markdown)
        self.assertIn("decoy false positives", markdown)


if __name__ == "__main__":
    unittest.main()
