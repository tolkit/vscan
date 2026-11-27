"""Recovering a closed circular genome from one read's tandem copies.

The test that carries the weight is
`TestEndToEnd.test_sequencing_errors_average_out_across_copies`: build a
known circular genome, make a concatemeric read from it with scattered
errors, and check the recovered sequence is the original exactly.  That
is the claim the step is for.
"""

from __future__ import annotations

import argparse
import io
import os
import random
import tempfile
import unittest

from vscan_classify.recover import (
    CRESS_ORIGIN_MOTIF,
    Consensus,
    canonical_rotation,
    consensus_from_records,
    copies_from_self_overlap,
    eligible_loci,
    least_rotation,
    read_fasta,
    recover_from_copies,
    refine_unit_length,
    reverse_complement,
    rotate,
    rotate_to_motif,
    safe_stem,
    score_unit_length,
    split_into_copies,
    unit_length_from_paf,
    write_fasta,
    write_genomes,
)


def random_genome(length: int, seed: int = 1) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def concatemer(genome: str, copies: float, start_offset: int = 0) -> str:
    """A read across a rolling-circle product, starting mid-genome."""
    rotated = rotate(genome, start_offset)
    whole = int(copies)
    fraction = copies - whole
    return rotated * whole + rotated[: int(len(genome) * fraction)]


def corrupt(sequence: str, n_errors: int, seed: int = 7) -> str:
    """Scatter substitutions, as a sequencer would."""
    rng = random.Random(seed)
    bases = list(sequence)
    for position in rng.sample(range(len(bases)), n_errors):
        bases[position] = rng.choice([b for b in "ACGT" if b != bases[position]])
    return "".join(bases)


class TestFasta(unittest.TestCase):
    def test_round_trip(self):
        records = [("one len=4", "ACGT"), ("two", "GGGGCCCC")]
        buffer = io.StringIO()
        write_fasta(buffer, records, width=3)
        back = list(read_fasta(io.StringIO(buffer.getvalue())))
        # The name is the header up to the first space.
        self.assertEqual(back, [("one", "ACGT"), ("two", "GGGGCCCC")])

    def test_multiline_sequences_are_joined(self):
        text = ">a\nACGT\nACGT\n>b\nTTTT\n"
        self.assertEqual(
            list(read_fasta(io.StringIO(text))), [("a", "ACGTACGT"), ("b", "TTTT")]
        )

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ACGTN"), "NACGT")
        self.assertEqual(reverse_complement("AAAA"), "TTTT")


class TestUnitLength(unittest.TestCase):
    def test_the_period_scores_highest(self):
        genome = random_genome(900, seed=3)
        read = concatemer(genome, 4.5)
        self.assertAlmostEqual(score_unit_length(read, 900), 1.0)
        self.assertLess(score_unit_length(read, 901), 0.5)
        self.assertLess(score_unit_length(read, 450), 0.5)

    def test_a_near_miss_hint_is_refined_to_the_true_period(self):
        genome = random_genome(1200, seed=5)
        read = concatemer(genome, 5.0)
        # The alignment offset comes from an alignment with its own indels,
        # so it lands near the period rather than on it.
        length, identity = refine_unit_length(read, 1193)
        self.assertEqual(length, 1200)
        self.assertAlmostEqual(identity, 1.0)

    def test_refinement_survives_sequencing_error(self):
        genome = random_genome(1000, seed=11)
        read = corrupt(concatemer(genome, 6.0), n_errors=30)
        length, identity = refine_unit_length(read, 1008)
        self.assertEqual(length, 1000)
        self.assertGreater(identity, 0.9)

    def test_a_nonsense_hint_is_returned_untouched(self):
        self.assertEqual(refine_unit_length("ACGT", 0), (0, 0.0))
        self.assertEqual(refine_unit_length("ACGT", 99), (99, 0.0))

    def test_the_period_is_read_off_a_self_alignment(self):
        paf = (
            "locus1\t20000\t0\t17300\t+\tlocus1\t20000\t2700\t20000\t"
            "17300\t17300\t60\n"
            "locus1\t20000\t0\t400\t+\tlocus1\t20000\t5400\t5800\t400\t400\t60\n"
        )
        # The longest alignment gives the most reliable offset.
        self.assertEqual(unit_length_from_paf("locus1", io.StringIO(paf)), 2700)

    def test_another_locus_in_the_same_paf_is_ignored(self):
        paf = "other\t20000\t0\t17300\t+\tother\t20000\t2700\t20000\t17300\t17300\t60\n"
        self.assertIsNone(unit_length_from_paf("locus1", io.StringIO(paf)))


class TestSplitting(unittest.TestCase):
    def test_whole_copies_are_cut_and_the_partial_end_is_counted(self):
        genome = random_genome(500, seed=2)
        read = concatemer(genome, 3.4)
        copies = split_into_copies(read, 500, "L1")
        self.assertEqual(copies.n_copies, 3)
        self.assertEqual(copies.n_partial, 1)
        self.assertTrue(all(len(c) == 500 for c in copies.copies))
        self.assertEqual(copies.closure_evidence, "tandem_junction")

    def test_two_copies_are_what_demonstrate_the_circle(self):
        genome = random_genome(400, seed=4)
        one = split_into_copies(concatemer(genome, 1.0), 400, "L1")
        two = split_into_copies(concatemer(genome, 2.0), 400, "L1")
        self.assertEqual(one.n_copies, 1)
        self.assertEqual(one.closure_evidence, "", "one copy shows no junction")
        self.assertEqual(two.closure_evidence, "tandem_junction")

    def test_copies_share_a_phase_so_they_stack(self):
        genome = random_genome(300, seed=6)
        copies = split_into_copies(concatemer(genome, 3.0, start_offset=120), 300, "L1")
        self.assertEqual(len(set(copies.copies)), 1, "identical copies stack exactly")

    def test_a_self_overlapping_read_closes_with_one_copy(self):
        genome = random_genome(700, seed=8)
        # Read runs once round the circle plus 120 bp of overlap.
        read = genome + genome[:120]
        copies = copies_from_self_overlap(read, 120, "L1")
        self.assertEqual(copies.n_copies, 1)
        self.assertEqual(copies.copies[0], genome)
        self.assertEqual(copies.closure_evidence, "self_overlap")

    def test_a_sequence_shorter_than_the_unit_yields_nothing(self):
        self.assertEqual(split_into_copies("ACGT", 100, "L1").n_copies, 0)
        self.assertEqual(split_into_copies("ACGT", 0, "L1").n_copies, 0)


class TestConsensus(unittest.TestCase):
    def test_majority_wins_each_column(self):
        result = consensus_from_records(["ACGT", "ACGT", "ACCT"])
        self.assertEqual(result.sequence, "ACGT")
        self.assertEqual(result.n_copies, 3)
        self.assertAlmostEqual(result.min_support, 2 / 3)
        self.assertEqual(result.n_ambiguous, 0)

    def test_a_tie_is_counted_not_hidden(self):
        result = consensus_from_records(["AAAA", "AATA"])
        self.assertEqual(result.n_ambiguous, 1)
        self.assertEqual(result.sequence, "AAAA", "ties break alphabetically")

    def test_a_gap_majority_column_is_dropped(self):
        # An alignment column present in only one copy is an insertion in
        # that copy, not part of the genome.
        result = consensus_from_records(["AC-GT", "AC-GT", "ACTGT"])
        self.assertEqual(result.sequence, "ACGT")
        self.assertEqual(result.n_gap_columns, 1)

    def test_unequal_lengths_are_refused_with_a_useful_message(self):
        with self.assertRaises(ValueError) as caught:
            consensus_from_records(["ACGT", "ACG"])
        self.assertIn("align the copies first", str(caught.exception))

    def test_no_records_is_an_empty_consensus_not_a_crash(self):
        result = consensus_from_records([])
        self.assertEqual(result.sequence, "")
        self.assertEqual(result.n_copies, 0)

    def test_support_is_reported_per_position(self):
        result = consensus_from_records(["AC", "AC", "AT", "AC"])
        self.assertEqual(result.per_position_support[0], 1.0)
        self.assertAlmostEqual(result.per_position_support[1], 0.75)
        self.assertAlmostEqual(result.mean_support, 0.875)


class TestRotation(unittest.TestCase):
    def test_booths_algorithm_finds_the_least_rotation(self):
        for sequence in ("CGTA", "AAAB", "BANANA", "TTTT", "GCGCGC"):
            offset = least_rotation(sequence)
            rotations = [rotate(sequence, i) for i in range(len(sequence))]
            self.assertEqual(rotate(sequence, offset), min(rotations), sequence)

    def test_every_rotation_of_a_genome_gives_one_canonical_form(self):
        genome = random_genome(400, seed=9)
        forms = {canonical_rotation(rotate(genome, i))[0] for i in range(0, 400, 37)}
        self.assertEqual(len(forms), 1, "all rotations collapse to one spelling")

    def test_the_reverse_strand_collapses_to_the_same_form(self):
        genome = random_genome(300, seed=10)
        forward, _offset, _strand = canonical_rotation(genome)
        reverse, _offset, strand = canonical_rotation(reverse_complement(genome))
        self.assertEqual(forward, reverse)
        self.assertIn(strand, ("+", "-"))

    def test_rotation_preserves_length_and_content(self):
        genome = random_genome(250, seed=12)
        rotated, _offset, strand = canonical_rotation(genome)
        self.assertEqual(len(rotated), len(genome))
        # The canonical form may be the reverse strand, which is the point:
        # a double-stranded circle has no preferred strand, so the content
        # matches the genome or its reverse complement, not always the former.
        expected = genome if strand == "+" else reverse_complement(genome)
        self.assertEqual(sorted(rotated), sorted(expected))

    def test_a_motif_can_be_put_at_the_origin(self):
        genome = "GGGG" + CRESS_ORIGIN_MOTIF + "CCCCAAAA"
        placed = rotate_to_motif(genome, CRESS_ORIGIN_MOTIF)
        self.assertIsNotNone(placed)
        sequence, offset, strand = placed
        self.assertTrue(sequence.startswith(CRESS_ORIGIN_MOTIF))
        self.assertEqual(offset, 4)
        self.assertEqual(strand, "+")

    def test_a_motif_on_the_other_strand_is_found(self):
        # Deliberately NOT the CRESS nonanucleotide here: its AATATT core is
        # its own reverse complement (it sits in a stem-loop), so a genome
        # built to carry it on one strand can carry it on both.
        motif = "ACGGACGTT"
        genome = reverse_complement("CCCC" + motif + "GGGG")
        self.assertNotIn(motif, genome, "precondition: forward strand is clean")

        placed = rotate_to_motif(genome, motif)
        self.assertIsNotNone(placed)
        self.assertTrue(placed[0].startswith(motif))
        self.assertEqual(placed[2], "-")

    def test_the_cress_nonanucleotide_has_a_palindromic_core(self):
        # Worth pinning down, because it means a hit on one strand says
        # less about orientation than it looks like it does.
        self.assertEqual(reverse_complement("AATATT"), "AATATT")
        self.assertIn("AATATT", CRESS_ORIGIN_MOTIF)

    def test_an_absent_motif_returns_nothing_rather_than_guessing(self):
        self.assertIsNone(rotate_to_motif(random_genome(200, seed=13), "TTTTTTTTTTTT"))


class TestRecoverFromCopies(unittest.TestCase):
    def test_a_recovered_genome_carries_its_evidence(self):
        genome = random_genome(600, seed=14)
        copies = [genome] * 4
        recovered = recover_from_copies(
            "L1", copies, unit_length_hint=600, closure_evidence="tandem_junction"
        )
        self.assertEqual(len(recovered.sequence), 600)
        self.assertTrue(recovered.closed)
        self.assertEqual(recovered.consensus.n_copies, 4)
        self.assertEqual(recovered.rotation, "canonical")
        self.assertEqual(recovered.consensus.mean_support, 1.0)

    def test_a_single_copy_is_flagged_as_unaveraged(self):
        recovered = recover_from_copies("L1", [random_genome(300, seed=15)])
        self.assertIn("one copy only", recovered.notes)

    def test_a_missing_origin_motif_falls_back_and_says_so(self):
        recovered = recover_from_copies(
            "L1", [random_genome(300, seed=16)] * 3, origin_motif="TTTTTTTTTTTTTT"
        )
        self.assertEqual(recovered.rotation, "canonical")
        self.assertIn("not found", recovered.notes)

    def test_an_unclosed_genome_is_reported_as_such(self):
        recovered = recover_from_copies("L1", [random_genome(300, seed=17)] * 2)
        self.assertFalse(recovered.closed)
        self.assertEqual(recovered.to_row()["closed"], "no")

    def test_the_fasta_header_carries_the_numbers_a_reader_needs(self):
        recovered = recover_from_copies(
            "L1", [random_genome(500, seed=18)] * 5, closure_evidence="tandem_junction"
        )
        recovered.label = "episomal"
        recovered.baltimore_class = "II"
        recovered.species = "Beta vulgaris"
        header = recovered.fasta_header()
        self.assertIn("len=500", header)
        self.assertIn("copies=5", header)
        self.assertIn("closed=yes", header)
        self.assertIn("call=episomal", header)
        self.assertIn("host=Beta_vulgaris", header)


class TestEndToEnd(unittest.TestCase):
    def test_sequencing_errors_average_out_across_copies(self):
        """The whole point: a noisy concatemer yields the exact genome."""
        truth = random_genome(2700, seed=21)          # a CRESS-sized genome
        read = concatemer(truth, 6.0, start_offset=931)
        # ~0.1% error, which is about what a HiFi read carries.
        noisy = corrupt(read, n_errors=int(len(read) * 0.001), seed=22)

        length, _identity = refine_unit_length(noisy, 2700)
        self.assertEqual(length, 2700)
        copies = split_into_copies(noisy, length, "L1")
        self.assertEqual(copies.n_copies, 6)

        recovered = recover_from_copies(
            "L1", copies.copies, closure_evidence=copies.closure_evidence
        )
        expected, _offset, _strand = canonical_rotation(truth)
        self.assertEqual(
            recovered.sequence,
            expected,
            "consensus over six copies should recover the genome exactly",
        )
        self.assertTrue(recovered.closed)
        self.assertGreater(recovered.consensus.min_support, 0.5)

    def test_one_noisy_copy_does_not_recover_the_genome(self):
        # The contrast that shows the averaging is doing the work.
        truth = random_genome(2000, seed=23)
        noisy = corrupt(truth, n_errors=20, seed=24)
        recovered = recover_from_copies("L1", [noisy])
        expected, _offset, _strand = canonical_rotation(truth)
        self.assertNotEqual(recovered.sequence, expected)

    def test_a_pararetrovirus_sized_genome_works_too(self):
        truth = random_genome(7800, seed=25)          # class VII, fits a HiFi read
        read = concatemer(truth, 2.5, start_offset=4001)
        noisy = corrupt(read, n_errors=15, seed=26)
        length, _identity = refine_unit_length(noisy, 7805)
        copies = split_into_copies(noisy, length, "L1")
        recovered = recover_from_copies(
            "L1", copies.copies, closure_evidence=copies.closure_evidence
        )
        self.assertEqual(recovered.length, 7800)
        self.assertEqual(recovered.consensus.n_copies, 2)


class TestEligibility(unittest.TestCase):
    CANDIDATES = (
        "locus_id\tcircularity\ttandem_copies\tbaltimore_class\tsample_id\tspecies\n"
        "L1\tconcatemer\t6.2\tII\tS1\tBeta vulgaris\n"
        "L2\tcircular\t\tVII\tS1\tBeta vulgaris\n"
        "L3\tlinear\t\tVII\tS1\tBeta vulgaris\n"
        "L4\t\t\tI\tS1\tBeta vulgaris\n"
    )
    CALLS = (
        "locus_id\tlabel\n"
        "L1\tepisomal\n"
        "L2\tintegrated_reactivatable\n"
        "L3\tintegrated_silenced\n"
    )

    def test_only_circular_and_concatemeric_loci_qualify(self):
        selected = eligible_loci(io.StringIO(self.CANDIDATES), io.StringIO(self.CALLS))
        self.assertEqual(set(selected), {"L1", "L2"})

    def test_an_integrated_locus_releasing_circles_still_qualifies(self):
        # The reactivatable case is where a recovered genome is most
        # interesting, so selection is on the measurement, not the label.
        selected = eligible_loci(io.StringIO(self.CANDIDATES), io.StringIO(self.CALLS))
        self.assertEqual(selected["L2"]["label"], "integrated_reactivatable")

    def test_the_call_is_carried_through_for_the_report(self):
        selected = eligible_loci(io.StringIO(self.CANDIDATES), io.StringIO(self.CALLS))
        self.assertEqual(selected["L1"]["label"], "episomal")

    def test_calls_are_optional(self):
        selected = eligible_loci(io.StringIO(self.CANDIDATES))
        self.assertEqual(set(selected), {"L1", "L2"})


class TestOutput(unittest.TestCase):
    def test_the_fasta_and_the_metrics_table_are_written(self):
        genome = random_genome(900, seed=27)
        recovered = recover_from_copies(
            "L1", [genome] * 3, unit_length_hint=900, closure_evidence="tandem_junction"
        )
        with tempfile.TemporaryDirectory() as directory:
            fasta = os.path.join(directory, "genomes.fa")
            table = os.path.join(directory, "genomes.tsv")
            n_fasta, n_rows = write_genomes(fasta, table, [recovered])
            self.assertEqual((n_fasta, n_rows), (1, 1))
            back = list(read_fasta(fasta))
            self.assertEqual(len(back[0][1]), 900)
            with open(table, encoding="utf-8") as handle:
                header = handle.readline().strip().split("\t")
            self.assertIn("closure_evidence", header)
            self.assertIn("mean_support", header)
            self.assertIn("identity_between_copies", header)

    def test_an_empty_genome_is_not_written_to_the_fasta(self):
        empty = recover_from_copies("L1", [])
        with tempfile.TemporaryDirectory() as directory:
            fasta = os.path.join(directory, "genomes.fa")
            table = os.path.join(directory, "genomes.tsv")
            n_fasta, n_rows = write_genomes(fasta, table, [empty])
            self.assertEqual(n_fasta, 0)
            self.assertEqual(n_rows, 1, "it is still reported in the table")


class TestSpuriousPeriodsAreRefused(unittest.TestCase):
    """A period the sequence itself contradicts must not become a genome.

    The pilot's first run reported 39 closed circular genomes with
    `closure_evidence=tandem_junction`, every one of which had
    `identity_between_copies` between 0.28 and 0.34 -- chance, for DNA.  The
    number was computed, written into the output table, and never acted on.
    """

    def namespace(self, directory, sequence, extra_loci=0, **over):
        candidates = os.path.join(directory, "candidates.tsv")
        with open(candidates, "w", encoding="utf-8") as handle:
            handle.write("locus_id\tcircularity\ttandem_copies\n")
            handle.write("L1\tconcatemer\t3\n")
            for i in range(extra_loci):
                handle.write(f"L{i + 2}\tconcatemer\t3\n")
        fasta = os.path.join(directory, "candidates.fa")
        with open(fasta, "w", encoding="utf-8") as handle:
            handle.write(f">L1\n{sequence}\n")
            for i in range(extra_loci):
                handle.write(f">L{i + 2}\n{sequence}\n")
        args = dict(
            recover_command="copies",
            candidates=candidates,
            candidate_fasta=fasta,
            calls=None,
            self_align=None,
            out_dir=os.path.join(directory, "copies"),
            min_copies=2,
            min_unit_bp=300,
            max_unit_bp=50000,
        )
        args.update(over)
        return argparse.Namespace(**args)

    def prepared(self, sequence, **over):
        from vscan_classify import cli

        with tempfile.TemporaryDirectory() as directory:
            return cli._prepare_copies(self.namespace(directory, sequence, **over))

    def test_random_sequence_yields_no_copies(self):
        # No period exists, so whatever period is hinted, the copies cut on it
        # agree at chance and the locus must be refused.
        self.assertEqual(self.prepared(random_genome(12000, seed=5)), [])

    def test_a_real_tandem_array_still_yields_copies(self):
        genome = random_genome(1200, seed=11)
        self.assertEqual(len(self.prepared(genome * 6)), 1)

    def test_more_than_one_locus_takes_the_fallback_period(self):
        # Regression: with no self-alignment every locus falls back to the
        # tandem_copies column, and the name that fallback binds collided with
        # the per-sample lookup table, so the SECOND locus raised
        # AttributeError.  One locus per test hid it.
        genome = random_genome(1200, seed=11)
        self.assertEqual(len(self.prepared(genome * 6, extra_loci=2)), 3)

    def test_the_floor_can_be_lowered_explicitly(self):
        # Below chance the check is off, which keeps the old behaviour
        # available rather than making it unreachable.
        self.assertEqual(
            len(self.prepared(random_genome(12000, seed=5), min_copy_identity=0.0)), 1
        )


class TestPerLocusFilenames(unittest.TestCase):
    """A locus_id is a join key, not a filename.

    Every read set in the five-species pilot is PacBio CCS, so every read is
    named `m64097e_210221_172213/3344643/ccs` and every read-arm locus_id
    therefore contains two slashes.  Writing `copies/<locus_id>.copies.fa`
    asked the filesystem for a path three directories deep that nobody had
    created, and RECOVER_GENOME died with ENOENT on the first locus it had
    anything to recover from -- after the whole pipeline had run.
    """

    PACBIO = "lpJunEffu1_read__m64097e_210221_172213/3344643/ccs__1_12418"

    def test_a_pacbio_locus_id_becomes_one_legal_path_component(self):
        stem = safe_stem(self.PACBIO)
        self.assertNotIn("/", stem)
        self.assertEqual(stem, os.path.basename(stem))
        # Still readable: the read name survives, only the separators change.
        self.assertIn("m64097e_210221_172213", stem)
        self.assertIn("12418", stem)

    def test_ids_that_sanitise_alike_do_not_share_a_file(self):
        taken: set[str] = set()
        first = safe_stem("S1__read/1__1_900", taken)
        second = safe_stem("S1__read_1__1_900", taken)
        self.assertNotEqual(
            first, second, "one locus would have overwritten the other's copies"
        )

    def test_a_stem_is_short_enough_to_be_a_filename(self):
        stem = safe_stem("S1__" + "x" * 500 + "__1_900")
        self.assertLessEqual(len(stem), 200)

    def test_copies_and_consensus_round_trip_a_slashed_locus_id(self):
        """The end-to-end regression: write the copies, then find them again."""
        from vscan_classify import cli

        genome = random_genome(900, seed=31)
        with tempfile.TemporaryDirectory() as directory:
            candidates = os.path.join(directory, "candidates.tsv")
            with open(candidates, "w", encoding="utf-8") as handle:
                handle.write("locus_id\tcircularity\ttandem_copies\n")
                handle.write(f"{self.PACBIO}\tconcatemer\t3\n")
            fasta = os.path.join(directory, "candidates.fa")
            with open(fasta, "w", encoding="utf-8") as handle:
                handle.write(f">{self.PACBIO}\n{genome * 3}\n")

            out_dir = os.path.join(directory, "copies")
            cli.cmd_recover(
                argparse.Namespace(
                    recover_command="copies",
                    candidates=candidates,
                    candidate_fasta=fasta,
                    calls=None,
                    self_align=None,
                    out_dir=out_dir,
                    min_copies=2,
                    min_unit_bp=300,
                    max_unit_bp=50000,
                )
            )

            index = os.path.join(out_dir, "index.tsv")
            with open(index, encoding="utf-8") as handle:
                header = handle.readline().rstrip("\n").split("\t")
                row = dict(zip(header, handle.readline().rstrip("\n").split("\t")))
            # The locus_id itself is untouched; only the filename is sanitised.
            self.assertEqual(row["locus_id"], self.PACBIO)
            self.assertNotIn("/", row["copies_fasta"])
            self.assertTrue(os.path.exists(os.path.join(out_dir, row["copies_fasta"])))

            # The consensus step has to find that file again from the index.
            out_fasta = os.path.join(directory, "genomes.fa")
            out_table = os.path.join(directory, "genomes.tsv")
            cli.cmd_recover(
                argparse.Namespace(
                    recover_command="consensus",
                    alignments=out_dir,
                    index=index,
                    out_fasta=out_fasta,
                    out_table=out_table,
                    origin_motif=None,
                )
            )
            recovered = list(read_fasta(out_fasta))
            self.assertEqual(len(recovered), 1)
            self.assertEqual(len(recovered[0][1]), 900)


if __name__ == "__main__":
    unittest.main()
