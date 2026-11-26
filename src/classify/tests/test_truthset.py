"""The truth-set template and the validator that refuses a half-filled one."""

from __future__ import annotations

import os
import tempfile
import unittest

from vscan_classify.schema import (
    LABEL_DECOY,
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    TruthLocus,
    read_truth,
)
from vscan_classify.truthset import (
    MIN_ROWS_PER_CLASS,
    TODO,
    template,
    validate,
    write_template,
)


def filled(locus_id: str, label: str, **kwargs) -> TruthLocus:
    """A row with everything the validator requires."""
    defaults = {
        "species": "Musa balbisiana",
        "taxid": "214687",
        "accession": "GCA_000000000.1",
        "baltimore_class": "VII",
        "source": "a published locus",
        "citation": "doi:10.0000/example",
        "curator": "MCB",
        "date_added": "2026-11-26",
    }
    if label == LABEL_DECOY:
        defaults["decoy_family"] = "metaviridae_rt"
        defaults.pop("baltimore_class")
    defaults.update(kwargs)
    return TruthLocus(locus_id=locus_id, label=label, **defaults)


def complete_set(n_per_class: int = MIN_ROWS_PER_CLASS) -> list[TruthLocus]:
    rows: list[TruthLocus] = []
    for label, baltimore in (
        (LABEL_INTEGRATED_SILENCED, "VII"),
        (LABEL_INTEGRATED_REACTIVATABLE, "VII"),
        (LABEL_EPISOMAL, "II"),
    ):
        for i in range(n_per_class):
            rows.append(filled(f"{label}_{i}", label, baltimore_class=baltimore))
    for i in range(n_per_class):
        rows.append(filled(f"decoy_{i}", LABEL_DECOY))
    # One class I positive, so the class-coverage warning does not fire.
    rows.append(
        filled("class_i_1", LABEL_INTEGRATED_SILENCED, baltimore_class="I")
    )
    return rows


class TestTemplate(unittest.TestCase):
    def test_the_template_covers_every_label(self):
        labels = {row.label for row in template()}
        self.assertEqual(
            labels,
            {
                LABEL_INTEGRATED_SILENCED,
                LABEL_INTEGRATED_REACTIVATABLE,
                LABEL_EPISOMAL,
                LABEL_DECOY,
            },
        )

    def test_the_template_names_the_hard_decoy_families(self):
        families = {row.decoy_family for row in template() if row.label == LABEL_DECOY}
        self.assertIn("metaviridae_rt", families)
        self.assertIn("ty1_copia_rt", families)
        self.assertIn("ty3_gypsy_rt", families)
        self.assertIn("helitron_huh", families)
        self.assertIn("polinton_capsid", families)

    def test_no_accession_is_invented(self):
        # An unverified accession is worse than a visible gap.
        for row in template():
            self.assertEqual(row.accession, TODO, row.locus_id)
            self.assertEqual(row.citation, TODO, row.locus_id)

    def test_the_template_flags_the_missing_class_i_positives(self):
        notes = " ".join(row.notes for row in template())
        self.assertIn("no class I positives", notes)

    def test_the_template_does_not_validate_until_it_is_filled(self):
        report = validate(template())
        self.assertFalse(report.ok)
        self.assertTrue(any(TODO in error for error in report.errors))

    def test_writing_the_template_produces_a_readable_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "truth.template.tsv")
            n = write_template(path)
            self.assertGreater(n, 5)
            rows = read_truth(path)
            self.assertEqual(len(rows), n)
            with open(path, encoding="utf-8") as handle:
                text = handle.read()
            self.assertTrue(text.startswith("#"), "instructions lead the file")
            self.assertIn("Fill every TODO", text)


class TestValidator(unittest.TestCase):
    def test_a_complete_set_passes_without_warnings_that_matter(self):
        report = validate(complete_set(n_per_class=60))
        self.assertTrue(report.ok, report.render())
        self.assertEqual(report.counts_by_label[LABEL_DECOY], 60)
        self.assertIn("OK", report.render())

    def test_an_empty_set_is_an_error(self):
        report = validate([])
        self.assertFalse(report.ok)
        self.assertIn("empty", report.errors[0])

    def test_a_todo_in_a_required_field_is_an_error(self):
        rows = complete_set()
        rows[0].citation = TODO
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(any("citation" in error for error in report.errors))

    def test_an_empty_required_field_is_an_error(self):
        rows = complete_set()
        rows[0].accession = ""
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(any("accession is empty" in error for error in report.errors))

    def test_a_todo_in_an_optional_field_is_only_a_warning(self):
        rows = complete_set()
        rows[0].notes = TODO
        report = validate(rows)
        self.assertTrue(report.ok)
        self.assertTrue(any("notes" in warning for warning in report.warnings))

    def test_a_missing_scored_class_is_an_error(self):
        rows = [row for row in complete_set() if row.label != LABEL_EPISOMAL]
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(
            any(LABEL_EPISOMAL in error for error in report.errors), report.errors
        )

    def test_no_decoys_at_all_is_an_error(self):
        rows = [row for row in complete_set() if row.label != LABEL_DECOY]
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(
            any("specificity test" in error for error in report.errors), report.errors
        )

    def test_a_thin_class_is_a_warning_not_an_error(self):
        rows = complete_set(n_per_class=3)
        report = validate(rows)
        self.assertTrue(report.ok, report.render())
        self.assertTrue(any("too noisy to quote" in w for w in report.warnings))

    def test_duplicate_locus_ids_are_an_error(self):
        rows = complete_set()
        rows.append(rows[0])
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(any("duplicate" in error for error in report.errors))

    def test_coordinates_are_required_once_a_sequence_is_named(self):
        rows = complete_set()
        rows[0].seq_id = "chr3"
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(any("start/end" in error for error in report.errors))

    def test_reversed_coordinates_are_an_error(self):
        rows = complete_set()
        rows[0].seq_id = "chr3"
        rows[0].start = 900
        rows[0].end = 100
        report = validate(rows)
        self.assertFalse(report.ok)
        self.assertTrue(any("not after start" in error for error in report.errors))

    def test_a_baltimore_class_with_no_positives_is_a_warning(self):
        rows = [row for row in complete_set() if row.baltimore_class != "I"]
        report = validate(rows)
        self.assertTrue(report.ok)
        self.assertTrue(
            any("Baltimore class I" in w for w in report.warnings), report.warnings
        )

    def test_a_small_set_warns_that_the_tables_will_be_thin(self):
        report = validate(complete_set(n_per_class=MIN_ROWS_PER_CLASS))
        self.assertTrue(any("thin" in w for w in report.warnings))

    def test_the_report_counts_by_label_class_and_decoy_family(self):
        report = validate(complete_set(n_per_class=12))
        self.assertEqual(report.counts_by_label[LABEL_EPISOMAL], 12)
        self.assertEqual(report.counts_by_class["II"], 12)
        self.assertEqual(report.counts_by_decoy_family["metaviridae_rt"], 12)
        rendered = report.render()
        self.assertIn("by label:", rendered)
        self.assertIn("decoy families:", rendered)


if __name__ == "__main__":
    unittest.main()
