"""The data contract: coercion, round trips, and what it refuses."""

from __future__ import annotations

import io
import unittest

from vscan_classify.schema import (
    CALL_COLUMNS,
    CIRC_CONCATEMER,
    FLANK_BOTH,
    LABEL_DECOY,
    LABEL_EPISOMAL,
    LOCUS_COLUMNS,
    MET_HEAVY,
    ORF_INTACT,
    TRUTH_COLUMNS,
    Call,
    Evidence,
    Locus,
    SchemaError,
    TruthLocus,
    call_from_row,
    call_to_row,
    loci_to_tsv_string,
    locus_from_row,
    locus_to_row,
    read_loci,
    read_truth,
    read_tsv,
    truth_from_row,
    truth_to_row,
    write_tsv,
)


class TestLocusRoundTrip(unittest.TestCase):
    def test_a_fully_populated_locus_survives_a_round_trip(self):
        original = Locus(
            locus_id="S1:ctg1_7",
            sample_id="S1",
            species="Arabidopsis thaliana",
            taxid="3702",
            assembly_accession="GCA_000001735.2",
            arm="read",
            seq_id="ctg1",
            start=1200,
            end=4100,
            strand="+",
            baltimore_class="VII",
            profile_id="caulimovirid_rt",
            profile_bitscore=187.4,
            profile_evalue=3.2e-54,
            decoy_id="metaviridae_rt",
            decoy_family="metaviridae_rt",
            decoy_bitscore=96.1,
            evidence=Evidence(
                host_flank=FLANK_BOTH,
                host_flank_bp_left=2400,
                host_flank_bp_right=3100,
                circularity=CIRC_CONCATEMER,
                tandem_copies=3.5,
                coverage_ratio=0.98,
                orf_integrity=ORF_INTACT,
                orf_frameshifts=0,
                orf_premature_stops=0,
                orf_coverage=0.97,
                methylation_state=MET_HEAVY,
                methylation_5mc=0.82,
                individuals_present=8,
                individuals_tested=8,
                srna_24nt_fraction=0.77,
            ),
        )
        restored = locus_from_row(locus_to_row(original))
        self.assertEqual(restored.locus_id, original.locus_id)
        self.assertEqual(restored.start, 1200)
        self.assertEqual(restored.evidence.host_flank, FLANK_BOTH)
        self.assertEqual(restored.evidence.host_flank_bp_left, 2400)
        self.assertAlmostEqual(restored.evidence.tandem_copies, 3.5)
        self.assertAlmostEqual(restored.profile_evalue, 3.2e-54)
        self.assertAlmostEqual(restored.margin, 91.3, places=4)

    def test_empty_cells_become_none_not_zero(self):
        row = {name: "" for name in LOCUS_COLUMNS}
        row["locus_id"] = "L1"
        locus = locus_from_row(row)
        self.assertIsNone(locus.start)
        self.assertIsNone(locus.profile_bitscore)
        self.assertIsNone(locus.evidence.coverage_ratio)
        self.assertIsNone(locus.evidence.host_flank)
        self.assertEqual(locus.species, "")

    def test_na_spellings_are_treated_as_missing(self):
        for spelling in ("NA", "n/a", ".", "  "):
            locus = locus_from_row({"locus_id": "L1", "coverage_ratio": spelling})
            self.assertIsNone(locus.evidence.coverage_ratio, spelling)

    def test_a_missing_locus_id_column_is_refused(self):
        with self.assertRaises(SchemaError):
            locus_from_row({"species": "Arabidopsis thaliana"})

    def test_an_unparseable_number_is_refused_rather_than_silently_zero(self):
        with self.assertRaises(SchemaError):
            locus_from_row({"locus_id": "L1", "profile_bitscore": "high"})

    def test_unknown_columns_are_ignored(self):
        locus = locus_from_row({"locus_id": "L1", "something_else": "x"})
        self.assertEqual(locus.locus_id, "L1")


class TestValidation(unittest.TestCase):
    def test_an_impossible_channel_state_is_refused(self):
        with self.assertRaises(SchemaError) as caught:
            Locus("L1", evidence=Evidence(host_flank="mostly")).validate()
        self.assertIn("host_flank", str(caught.exception))

    def test_an_unknown_baltimore_class_is_refused(self):
        with self.assertRaises(SchemaError):
            Locus("L1", baltimore_class="IV").validate()

    def test_an_unknown_arm_is_refused(self):
        with self.assertRaises(SchemaError):
            Locus("L1", arm="transcriptome").validate()

    def test_measured_channels_lists_only_what_was_measured(self):
        evidence = Evidence(host_flank=FLANK_BOTH, coverage_ratio=1.0)
        # coverage_ratio is a raw value, not a state: it does not count.
        self.assertEqual(evidence.measured_channels, ("host_flank",))

    def test_has_structural_evidence_needs_a_positive_structural_state(self):
        self.assertTrue(Evidence(host_flank=FLANK_BOTH).has_structural_evidence)
        self.assertTrue(Evidence(circularity=CIRC_CONCATEMER).has_structural_evidence)
        self.assertFalse(Evidence(host_flank="one_flank").has_structural_evidence)
        self.assertFalse(Evidence(circularity="linear").has_structural_evidence)
        self.assertFalse(Evidence(coverage_ratio=12.0).has_structural_evidence)


class TestCallRoundTrip(unittest.TestCase):
    def test_lists_round_trip_through_the_semicolon_separator(self):
        call = Call(
            locus_id="L1",
            label=LABEL_EPISOMAL,
            structure="free",
            activity="active",
            confidence=0.9,
            structure_confidence=0.9,
            activity_confidence=0.9,
            margin=91.3,
            channels_used=("circularity", "coverage_state"),
            conflicts=(),
            reasons=("a reason, with a comma", "another one"),
        )
        restored = call_from_row(call_to_row(call))
        self.assertEqual(restored.channels_used, ("circularity", "coverage_state"))
        self.assertEqual(restored.conflicts, ())
        self.assertEqual(
            restored.reasons, ("a reason, with a comma", "another one")
        )
        self.assertAlmostEqual(restored.margin, 91.3)

    def test_an_unknown_label_is_refused(self):
        with self.assertRaises(SchemaError):
            Call(
                locus_id="L1",
                label="probably_viral",
                structure="free",
                activity="active",
                confidence=0.5,
                structure_confidence=0.5,
                activity_confidence=0.5,
                margin=1.0,
            ).validate()

    def test_every_call_column_is_written(self):
        call = Call("L1", LABEL_EPISOMAL, "free", "active", 0.9, 0.9, 0.9, 10.0)
        row = call_to_row(call)
        self.assertEqual(set(row), set(CALL_COLUMNS))


class TestTruthRows(unittest.TestCase):
    def test_a_decoy_row_must_name_its_family(self):
        with self.assertRaises(SchemaError) as caught:
            TruthLocus("d1", LABEL_DECOY).validate()
        self.assertIn("decoy_family", str(caught.exception))

    def test_a_decoy_row_with_a_family_is_fine(self):
        TruthLocus("d1", LABEL_DECOY, decoy_family="metaviridae_rt").validate()

    def test_truth_rows_round_trip(self):
        original = TruthLocus(
            locus_id="t1",
            label=LABEL_EPISOMAL,
            species="Beta vulgaris",
            baltimore_class="II",
            accession="GCA_000000000.1",
            source="ICTV exemplar",
            citation="doi:10.0000/example",
        )
        restored = truth_from_row(truth_to_row(original))
        self.assertEqual(restored, original)

    def test_duplicate_locus_ids_are_refused_on_read(self):
        text = "locus_id\tlabel\tdecoy_family\nd1\tdecoy\tx\nd1\tdecoy\tx\n"
        with self.assertRaises(SchemaError) as caught:
            read_truth(io.StringIO(text))
        self.assertIn("duplicate", str(caught.exception))

    def test_every_truth_column_is_written(self):
        row = truth_to_row(TruthLocus("t1", LABEL_EPISOMAL))
        self.assertEqual(set(row), set(TRUTH_COLUMNS))


class TestTsvIo(unittest.TestCase):
    def test_comments_and_blank_lines_are_skipped(self):
        text = (
            "# a header comment\n"
            "\n"
            "locus_id\tprofile_bitscore\n"
            "# mid-file comment\n"
            "L1\t100\n"
            "\n"
            "L2\t50\n"
        )
        loci = read_loci(io.StringIO(text))
        self.assertEqual([locus.locus_id for locus in loci], ["L1", "L2"])

    def test_an_empty_file_yields_nothing(self):
        self.assertEqual(list(read_tsv(io.StringIO(""))), [])

    def test_write_tsv_returns_the_row_count_and_fills_missing_columns(self):
        buffer = io.StringIO()
        n = write_tsv(buffer, ("a", "b"), [{"a": "1"}, {"a": "2", "b": "3"}])
        self.assertEqual(n, 2)
        self.assertEqual(buffer.getvalue().splitlines()[0], "a\tb")
        self.assertEqual(buffer.getvalue().splitlines()[1], "1\t")

    def test_loci_to_tsv_string_is_readable_back(self):
        text = loci_to_tsv_string(
            [Locus("L1", profile_bitscore=12.0, evidence=Evidence(host_flank=FLANK_BOTH))]
        )
        restored = read_loci(io.StringIO(text))
        self.assertEqual(len(restored), 1)
        self.assertEqual(restored[0].evidence.host_flank, FLANK_BOTH)

    def test_infinities_render_without_breaking_the_round_trip(self):
        row = locus_to_row(Locus("L1"))
        self.assertEqual(row["profile_bitscore"], "")
        # margin is a property, not a column, so an -inf margin is never written.
        self.assertNotIn("margin", row)


if __name__ == "__main__":
    unittest.main()
