"""Parsing tool output, and the thresholds that turn it into channel states."""

from __future__ import annotations

import io
import textwrap
import unittest

from vscan_classify.evidence import (
    DEFAULT_THRESHOLDS,
    EvidenceInputs,
    PafRecord,
    Thresholds,
    best_hit_per_target,
    build_candidates,
    circularity_state,
    coverage_state,
    flank_state,
    group_paf_by_query,
    inverted_repeat_state,
    load_library_spec,
    mean_depth,
    mean_methylation,
    methylation_state,
    orf_state,
    parse_depth,
    parse_domtblout,
    parse_methylation_bed,
    parse_orf_map,
    parse_paf,
    parse_prodigal_faa,
    presence_absence_state,
    srna_state,
)
from vscan_classify.schema import (
    CIRC_CIRCULAR,
    CIRC_CONCATEMER,
    CIRC_LINEAR,
    COV_DECOUPLED,
    COV_HOST_LIKE,
    FLANK_BOTH,
    FLANK_NONE,
    FLANK_ONE,
    IR_ABSENT,
    IR_PRESENT,
    MET_HEAVY,
    MET_INTERMEDIATE,
    MET_LOW,
    ORF_DISRUPTED,
    ORF_INTACT,
    PA_FIXED,
    PA_SEGREGATING,
    SRNA_ANTIVIRAL_21_22NT,
    SRNA_NONE,
    SRNA_RDDM_24NT,
    SchemaError,
)

# A two-row domtblout: the same ORF hit by a profile and, later, by a decoy.
DOMTBLOUT = textwrap.dedent(
    """\
    # target name        accession   tlen query name   accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias from   to  from    to  from    to  acc description
    ctg1_3               -            620 caulimovirid_rt PF07727    240  3.2e-54  187.4   0.1   1   1   4.1e-58   2.2e-54  184.0   0.1    3  238     41   279     38   282 0.95 -
    ctg1_3               -            620 rnase_h         PF17917     95  7.0e-20   66.2   0.0   1   1   9.0e-24   5.0e-20   64.0   0.0    2   94    300   392    297   395 0.93 -
    ctg2_1               -            410 cress_rep       PF02407    180  1.0e-30   99.5   0.0   1   1   2.0e-34   1.0e-30   97.1   0.0    4  176     20   195     17   198 0.94 -
    """
)


class TestDomtblout(unittest.TestCase):
    def test_rows_parse_into_hits(self):
        hits = list(parse_domtblout(io.StringIO(DOMTBLOUT)))
        self.assertEqual(len(hits), 3)
        first = hits[0]
        self.assertEqual(first.target, "ctg1_3")
        self.assertEqual(first.query, "caulimovirid_rt")
        self.assertEqual(first.query_accession, "PF07727")
        self.assertAlmostEqual(first.full_bitscore, 187.4)
        self.assertAlmostEqual(first.domain_bitscore, 184.0)
        self.assertAlmostEqual(first.full_evalue, 3.2e-54)
        # env coordinates on the target
        self.assertEqual((first.target_start, first.target_end), (38, 282))
        self.assertEqual(first.span, 245)

    def test_the_best_hit_per_target_wins_on_full_sequence_score(self):
        best = best_hit_per_target(parse_domtblout(io.StringIO(DOMTBLOUT)))
        self.assertEqual(set(best), {"ctg1_3", "ctg2_1"})
        self.assertEqual(best["ctg1_3"].query, "caulimovirid_rt")

    def test_a_truncated_row_is_refused(self):
        with self.assertRaises(SchemaError):
            list(parse_domtblout(io.StringIO("a b c\n")))


class TestOrfLocations(unittest.TestCase):
    def test_prodigal_headers_give_position_strand_and_truncation(self):
        faa = textwrap.dedent(
            """\
            >ctg1_3 # 1200 # 4100 # 1 # ID=1_3;partial=00;start_type=ATG;rbs_motif=None
            MAAAA
            >ctg1_9 # 9000 # 9500 # -1 # ID=1_9;partial=10;start_type=Edge
            MBBBB
            >plain_name
            MCCCC
            """
        )
        locations = parse_prodigal_faa(io.StringIO(faa))
        self.assertEqual(locations["ctg1_3"].seq_id, "ctg1")
        self.assertEqual((locations["ctg1_3"].start, locations["ctg1_3"].end), (1200, 4100))
        self.assertEqual(locations["ctg1_3"].strand, "+")
        self.assertEqual(locations["ctg1_3"].partial, "00")
        self.assertEqual(locations["ctg1_9"].strand, "-")
        self.assertEqual(locations["ctg1_9"].partial, "10")
        # A plain header keeps the ORF but loses its coordinates.
        self.assertEqual(locations["plain_name"].start, 0)

    def test_an_orf_map_tsv_is_an_alternative(self):
        tsv = "orf_id\tseq_id\tstart\tend\tstrand\nx_1\tread_7\t10\t900\t+\n"
        locations = parse_orf_map(io.StringIO(tsv))
        self.assertEqual(locations["x_1"].seq_id, "read_7")
        self.assertEqual(locations["x_1"].end, 900)


class TestFlankState(unittest.TestCase):
    def paf(self, query_start, query_end, target="chr1", query="read1"):
        return PafRecord(
            query=query,
            query_len=20000,
            query_start=query_start,
            query_end=query_end,
            strand="+",
            target=target,
            target_len=30_000_000,
            target_start=1_000_000 + query_start,
            target_end=1_000_000 + query_end,
            matches=query_end - query_start,
            block_len=query_end - query_start,
            mapq=60,
        )

    def test_host_alignment_on_both_sides_shows_integration(self):
        state, left, right = flank_state(
            8000, 11000, [self.paf(0, 8000), self.paf(11000, 20000)]
        )
        self.assertEqual(state, FLANK_BOTH)
        self.assertEqual(left, 8000)
        self.assertEqual(right, 9000)

    def test_one_side_only_is_one_flank(self):
        state, left, right = flank_state(8000, 11000, [self.paf(0, 8000)])
        self.assertEqual(state, FLANK_ONE)
        self.assertEqual(left, 8000)
        self.assertIsNone(right)

    def test_an_alignment_running_through_the_element_counts_as_both(self):
        # The element is in the assembly at the same locus, host context intact.
        state, left, right = flank_state(8000, 11000, [self.paf(0, 20000)])
        self.assertEqual(state, FLANK_BOTH)
        self.assertEqual(left, 8000)
        self.assertEqual(right, 9000)

    def test_flanks_on_two_different_contigs_do_not_count(self):
        # As easily a chimeric read as an integration.
        state, _left, _right = flank_state(
            8000,
            11000,
            [self.paf(0, 8000, target="chr1"), self.paf(11000, 20000, target="chr5")],
        )
        self.assertEqual(state, FLANK_ONE)

    def test_short_flanks_are_no_flank(self):
        thresholds = Thresholds(min_flank_bp=500)
        state, _l, _r = flank_state(
            8000, 11000, [self.paf(7900, 8000), self.paf(11000, 11050)], thresholds
        )
        self.assertEqual(state, FLANK_NONE)

    def test_no_alignments_means_not_measured(self):
        state, left, right = flank_state(8000, 11000, [])
        self.assertIsNone(state)
        self.assertIsNone(left)
        self.assertIsNone(right)

    def test_a_distant_alignment_does_not_flank_the_segment(self):
        thresholds = Thresholds(min_flank_bp=200, max_flank_gap_bp=500)
        state, _l, _r = flank_state(
            8000, 11000, [self.paf(0, 3000), self.paf(11000, 20000)], thresholds
        )
        # The left alignment stops 5 kb short of the element: too far to flank it.
        self.assertEqual(state, FLANK_ONE)


class TestCircularity(unittest.TestCase):
    def self_paf(self, qs, qe, ts, te, read="read1", length=20000):
        return PafRecord(
            query=read,
            query_len=length,
            query_start=qs,
            query_end=qe,
            strand="+",
            target=read,
            target_len=length,
            target_start=ts,
            target_end=te,
            matches=qe - qs,
            block_len=qe - qs,
            mapq=60,
        )

    def test_a_constant_offset_self_alignment_is_a_concatemer(self):
        # A 2.7 kb unit repeated inside a 20 kb read: copies at +2700.
        circ = circularity_state("read1", [self.self_paf(0, 17300, 2700, 20000)])
        self.assertEqual(circ.state, CIRC_CONCATEMER)
        self.assertGreater(circ.copies, 7.0)
        self.assertEqual(circ.unit_bp, 2700)

    def test_the_trivial_diagonal_is_not_a_concatemer(self):
        circ = circularity_state("read1", [self.self_paf(0, 20000, 0, 20000)])
        self.assertEqual(circ.state, CIRC_LINEAR)

    def test_a_trimmed_diagonal_is_not_closure(self):
        # The pilot bug, minimal.  The read against itself at offset 0 was
        # skipped only when its block covered 95% of the read; a diagonal
        # trimmed to 91.8% fell through to the closure test, where
        # query_start=481 <= max_flank_gap_bp=500 and the target ran to the
        # end, and came back `circular`.  One of the 14 positive calls on the
        # five-species pilot was this and nothing else.
        full = self.self_paf(0, 5876, 0, 5876, length=5876)
        trimmed = self.self_paf(481, 5876, 481, 5876, length=5876)
        self.assertEqual(
            circularity_state("read1", [full], read_len=5876).state, CIRC_LINEAR
        )
        self.assertEqual(
            circularity_state("read1", [full, trimmed], read_len=5876).state,
            CIRC_LINEAR,
        )

    def test_a_suffix_matching_a_prefix_closes_the_molecule(self):
        circ = circularity_state("read1", [self.self_paf(18800, 20000, 0, 1200)])
        self.assertEqual(circ.state, CIRC_CIRCULAR)
        self.assertEqual(circ.unit_bp, 18800)

    def test_closure_that_misses_the_viral_segment_is_the_array_period(self):
        # [host ... viral ... host] with the same host repeat at both ends:
        # the suffix matches the prefix, and none of it is the virus.  Ten of
        # the pilot's 15 non-linear verdicts were this shape, including the
        # read that produced its one `episomal` call.
        closure = self.self_paf(18800, 20000, 0, 1200)
        self.assertEqual(
            circularity_state(
                "read1", [closure], viral_segment=(9000, 9400)
            ).state,
            CIRC_LINEAR,
        )

    def test_closure_over_the_viral_segment_is_still_a_circle(self):
        # The control for the test above: if the molecule really carries the
        # unit twice, the hallmark is inside the repeated block.
        closure = self.self_paf(18800, 20000, 0, 1200)
        self.assertEqual(
            circularity_state(
                "read1", [closure], viral_segment=(19000, 19600)
            ).state,
            CIRC_CIRCULAR,
        )

    def test_a_satellite_period_is_not_a_viral_genome(self):
        # 344 bp at 30 copies inside a 15.5 kb read: arithmetically a tandem
        # array, biologically a satellite monomer.  Two of the pilot's
        # concatemer verdicts were this, at 344 bp and 383 bp.
        circ = circularity_state(
            "read1",
            [self.self_paf(0, 10107, 344, 10451, length=15546)],
            read_len=15546,
            baltimore_class="VII",
        )
        self.assertEqual(circ.state, CIRC_LINEAR)
        # The period is still reported: refused, not hidden.
        self.assertEqual(circ.unit_bp, 344)

    def test_a_caulimovirid_period_is_accepted(self):
        circ = circularity_state(
            "read1",
            [self.self_paf(0, 12500, 7500, 20000)],
            baltimore_class="VII",
        )
        self.assertEqual(circ.state, CIRC_CONCATEMER)
        self.assertEqual(circ.unit_bp, 7500)

    def test_a_class_i_genome_cannot_close_inside_a_read(self):
        # 100 kb and up does not fit in a HiFi read, so circularity can never
        # show a free class I molecule.  The pilot made one such call, on a
        # host B-family polymerase in a 12 kb read.
        circ = circularity_state(
            "read1",
            [self.self_paf(0, 10161, 383, 10544, length=12418)],
            read_len=12418,
            baltimore_class="I",
        )
        self.assertEqual(circ.state, CIRC_LINEAR)

    def test_an_alignment_to_another_read_is_ignored(self):
        other = self.self_paf(0, 17300, 2700, 20000)
        other.target = "read2"
        self.assertEqual(circularity_state("read1", [other]).state, CIRC_LINEAR)

    def test_no_alignments_at_all_means_not_measured(self):
        circ = circularity_state("read1", [])
        self.assertIsNone(circ.state)
        self.assertIsNone(circ.copies)
        self.assertIsNone(circ.unit_bp)

    def test_a_reverse_strand_self_alignment_is_not_a_concatemer(self):
        # An inverted repeat, not a tandem one.  Head-to-tail orientation is
        # the entire content of the rolling-circle claim, and a hairpin is the
        # opposite arrangement.  The pilot's first run counted these: 62-80%
        # of the non-trivial self-alignments in two of five species were
        # reverse strand, which turned 7 concatemeric reads into 40 and fed 39
        # fabricated "recovered genomes" whose copies agreed at 28-34%.
        inverted = self.self_paf(0, 17300, 2700, 20000)
        inverted.strand = "-"
        self.assertNotEqual(
            circularity_state("read1", [inverted]).state, CIRC_CONCATEMER
        )

    def test_a_local_repeat_is_not_a_concatemer(self):
        # The real shape of the second false-positive class: a 694 bp
        # alignment at a 511 bp offset inside a 13.5 kb read.  span/offset is
        # 2.36 and that is arithmetically true of the 1.2 kb it covers, but a
        # rolling-circle concatemer IS the molecule, so the array has to
        # account for most of the read.
        self.assertNotEqual(
            circularity_state(
                "read1", [self.self_paf(0, 693, 511, 1204, length=13490)]
            ).state,
            CIRC_CONCATEMER,
        )

    def test_an_array_spanning_the_read_is_still_a_concatemer(self):
        # The guard above must not reject the real thing: same offset and
        # unit, but the array now runs the length of the molecule.
        circ = circularity_state(
            "read1", [self.self_paf(0, 12979, 511, 13490, length=13490)]
        )
        self.assertEqual(circ.state, CIRC_CONCATEMER)
        self.assertGreater(circ.copies, 7.0)

    def test_the_copy_threshold_is_respected(self):
        thresholds = Thresholds(min_tandem_copies=20.0)
        self.assertNotEqual(
            circularity_state(
                "read1", [self.self_paf(0, 17300, 2700, 20000)], thresholds=thresholds
            ).state,
            CIRC_CONCATEMER,
        )


class TestStateFunctions(unittest.TestCase):
    def test_coverage_near_one_or_a_half_is_host_like(self):
        self.assertEqual(coverage_state(1.0), COV_HOST_LIKE)
        self.assertEqual(coverage_state(0.52), COV_HOST_LIKE)
        self.assertEqual(coverage_state(1.3), COV_HOST_LIKE)
        self.assertEqual(coverage_state(18.0), COV_DECOUPLED)
        self.assertEqual(coverage_state(0.05), COV_DECOUPLED)
        self.assertIsNone(coverage_state(None))
        self.assertIsNone(coverage_state(float("nan")))

    def test_the_coverage_tolerance_is_tunable(self):
        tight = Thresholds(coverage_tolerance=0.05)
        self.assertEqual(coverage_state(1.3, tight), COV_DECOUPLED)

    def test_methylation_bands(self):
        self.assertEqual(methylation_state(0.9, 40), MET_HEAVY)
        self.assertEqual(methylation_state(0.05, 40), MET_LOW)
        self.assertEqual(methylation_state(0.4, 40), MET_INTERMEDIATE)
        self.assertIsNone(methylation_state(0.9, 1), "too few CpG sites to score")
        self.assertIsNone(methylation_state(None))

    def test_orf_integrity(self):
        self.assertEqual(orf_state(0, 0, 0.95), ORF_INTACT)
        self.assertEqual(orf_state(1, 0, 0.95), ORF_DISRUPTED)
        self.assertEqual(orf_state(0, 3, 0.95), ORF_DISRUPTED)
        self.assertEqual(orf_state(0, 0, 0.4), ORF_DISRUPTED)
        self.assertEqual(orf_state(partial="10"), ORF_DISRUPTED)
        self.assertEqual(orf_state(0, 0, 0.95, "00"), ORF_INTACT)
        self.assertIsNone(orf_state(), "nothing measured")

    def test_presence_absence_needs_enough_individuals(self):
        self.assertEqual(presence_absence_state(9, 9), PA_FIXED)
        self.assertEqual(presence_absence_state(4, 9), PA_SEGREGATING)
        self.assertIsNone(presence_absence_state(1, 1), "only one individual")

    def test_srna_profile(self):
        state, fraction = srna_state(10, 400)
        self.assertEqual(state, SRNA_RDDM_24NT)
        self.assertAlmostEqual(fraction, 400 / 410)
        state, _f = srna_state(400, 10)
        self.assertEqual(state, SRNA_ANTIVIRAL_21_22NT)
        state, _f = srna_state(100, 100)
        self.assertEqual(state, SRNA_NONE, "an even split votes for nothing")
        state, fraction = srna_state(2, 3)
        self.assertIsNone(state, "too few reads to score")
        self.assertIsNone(fraction)

    def test_inverted_repeats(self):
        self.assertEqual(inverted_repeat_state(400), IR_PRESENT)
        self.assertEqual(inverted_repeat_state(10), IR_ABSENT)
        self.assertIsNone(inverted_repeat_state(None))


class TestDepthAndMethylationFiles(unittest.TestCase):
    def test_mean_depth_counts_uncovered_positions_as_zero(self):
        depths = parse_depth(io.StringIO("ctg1\t10\t30\nctg1\t11\t30\nctg1\t12\t30\n"))
        self.assertAlmostEqual(mean_depth(depths, "ctg1", 10, 12), 30.0)
        # Positions 13 and 14 are absent from the file, so they are zero.
        self.assertAlmostEqual(mean_depth(depths, "ctg1", 10, 14), 18.0)
        self.assertIsNone(mean_depth(depths, "missing", 1, 10))

    def test_percentage_methylation_scores_are_normalised_to_fractions(self):
        bed = "ctg1\t100\t101\t92.5\nctg1\t120\t121\t88.0\n"
        sites = parse_methylation_bed(io.StringIO(bed))
        fraction, n = mean_methylation(sites, "ctg1", 50, 200)
        self.assertEqual(n, 2)
        self.assertAlmostEqual(fraction, (0.925 + 0.88) / 2)

    def test_already_fractional_scores_are_left_alone(self):
        sites = parse_methylation_bed(io.StringIO("ctg1\t100\t101\t0.8\n"))
        fraction, _n = mean_methylation(sites, "ctg1", 50, 200)
        self.assertAlmostEqual(fraction, 0.8)

    def test_bed_track_lines_are_skipped(self):
        bed = "track name=cpg\nctg1\t100\t101\t50\n"
        sites = parse_methylation_bed(io.StringIO(bed))
        self.assertEqual(len(sites["ctg1"]), 1)


class TestPaf(unittest.TestCase):
    def test_a_short_paf_row_is_refused(self):
        with self.assertRaises(SchemaError):
            list(parse_paf(io.StringIO("a\t1\t2\n")))

    def test_records_group_by_query(self):
        line = "r1\t100\t0\t50\t+\tchr1\t900\t0\t50\t50\t50\t60\n"
        grouped = group_paf_by_query(parse_paf(io.StringIO(line + line)))
        self.assertEqual(len(grouped["r1"]), 2)

    def test_extra_tag_columns_do_not_break_parsing(self):
        line = "r1\t100\t0\t50\t+\tchr1\t900\t0\t50\t50\t50\t60\ttp:A:P\tcm:i:9\n"
        records = list(parse_paf(io.StringIO(line)))
        self.assertEqual(records[0].mapq, 60)


class TestBuildCandidates(unittest.TestCase):
    def test_channels_join_onto_one_candidate_per_hallmark_hit(self):
        faa = ">ctg1_3 # 8000 # 11000 # 1 # ID=1_3;partial=00\nM\n>ctg2_1 # 100 # 900 # 1 # ID=2_1;partial=00\nM\n"
        decoys = textwrap.dedent(
            """\
            ctg1_3 - 620 metaviridae_rt PF00078 240 1e-20 66.0 0.0 1 1 1e-24 1e-20 64.0 0.0 3 238 41 279 38 282 0.9 -
            """
        )
        flanks = (
            "ctg1\t20000\t0\t8000\t+\tchr1\t3000000\t500000\t508000\t8000\t8000\t60\n"
            "ctg1\t20000\t11000\t20000\t+\tchr1\t3000000\t511000\t520000\t9000\t9000\t60\n"
        )
        depth = "".join(f"ctg1\t{p}\t40\n" for p in range(8000, 11001))
        orfs = "orf_id\tframeshifts\tpremature_stops\torf_coverage\nctg1_3\t0\t0\t0.96\n"
        methyl = "".join(f"ctg1\t{p}\t{p + 1}\t95\n" for p in range(8000, 8100, 10))
        genotype = "locus_id\tindividuals_present\tindividuals_tested\nS1:ctg1_3\t8\t8\n"
        srna = "locus_id\treads_21_22nt\treads_24nt\nS1:ctg1_3\t20\t380\n"
        spec = "marker_id\tbaltimore_class\ncaulimovirid_rt\tVII\ncress_rep\tII\n"
        decoy_spec = "marker_id\tdecoy_family\nmetaviridae_rt\tmetaviridae_rt\n"

        classes, _ = load_library_spec(io.StringIO(spec))
        _, families = load_library_spec(io.StringIO(decoy_spec))

        loci = build_candidates(
            EvidenceInputs(
                hits=io.StringIO(DOMTBLOUT),
                decoys=io.StringIO(decoys),
                orf_faa=io.StringIO(faa),
                flanks=io.StringIO(flanks),
                depth=io.StringIO(depth),
                host_median=40.0,
                orfs=io.StringIO(orfs),
                methyl=io.StringIO(methyl),
                genotype=io.StringIO(genotype),
                srna=io.StringIO(srna),
            ),
            sample_id="S1",
            species="Musa balbisiana",
            arm="read",
            profile_classes=classes,
            decoy_families=families,
        )

        self.assertEqual([locus.locus_id for locus in loci], ["S1:ctg1_3", "S1:ctg2_1"])
        first = loci[0]
        self.assertEqual(first.baltimore_class, "VII")
        self.assertEqual(first.profile_id, "caulimovirid_rt")
        self.assertEqual(first.decoy_family, "metaviridae_rt")
        self.assertAlmostEqual(first.margin, 187.4 - 66.0, places=4)
        self.assertEqual(first.evidence.host_flank, FLANK_BOTH)
        self.assertEqual(first.evidence.coverage_state, COV_HOST_LIKE)
        self.assertEqual(first.evidence.orf_integrity, ORF_INTACT)
        self.assertEqual(first.evidence.methylation_state, MET_HEAVY)
        self.assertEqual(first.evidence.presence_absence, PA_FIXED)
        self.assertEqual(first.evidence.srna_profile, SRNA_RDDM_24NT)
        self.assertEqual(first.arm, "read")

        # The second ORF had no decoy hit, so its margin is the full score.
        self.assertAlmostEqual(loci[1].margin, 99.5)
        self.assertEqual(loci[1].baltimore_class, "II")

    def test_hits_alone_still_produce_candidates_with_empty_channels(self):
        loci = build_candidates(EvidenceInputs(hits=io.StringIO(DOMTBLOUT)))
        self.assertEqual(len(loci), 2)
        for locus in loci:
            self.assertEqual(locus.evidence.measured_channels, ())
            self.assertFalse(locus.evidence.has_structural_evidence)


if __name__ == "__main__":
    unittest.main()


class TestLibraryOverlap(unittest.TestCase):
    """A model in both libraries scores margin zero and vanishes silently."""

    PROFILE = (
        "marker_id\tbaltimore_class\tsource_accession\n"
        "vii_rt\tVII\tPF00078\n"
        "vii_coat\tVII\tPF22909\n"
        "i_polb\tI\tPF00136\n"
        "todo_marker\tVII\tTODO\n"
    )
    DECOY = (
        "marker_id\tdecoy_family\tsource_accession\n"
        "decoy_gypsy_rt\tty3_gypsy_rt\tPF00078\n"
        "decoy_copia_rt\tty1_copia_rt\tPF07727\n"
        "decoy_host_polb\thost_polymerase\tPF00136\n"
        "decoy_polinton\tpolinton_capsid\tTODO\n"
    )

    def test_shared_accessions_are_found(self):
        from vscan_classify.evidence import library_overlap

        overlap = library_overlap(
            [io.StringIO(self.PROFILE)], [io.StringIO(self.DECOY)]
        )
        self.assertEqual(set(overlap), {"PF00078", "PF00136"})
        self.assertEqual(overlap["PF00078"][0], ["vii_rt"])
        self.assertEqual(overlap["PF00078"][1], ["decoy_gypsy_rt"])

    def test_todo_accessions_never_count_as_shared(self):
        from vscan_classify.evidence import library_overlap

        overlap = library_overlap(
            [io.StringIO(self.PROFILE)], [io.StringIO(self.DECOY)]
        )
        self.assertNotIn("TODO", overlap)

    def test_disjoint_libraries_overlap_in_nothing(self):
        from vscan_classify.evidence import describe_overlap, library_overlap

        profile = "marker_id\tsource_accession\nvii_coat\tPF22909\n"
        overlap = library_overlap([io.StringIO(profile)], [io.StringIO(self.DECOY)])
        self.assertEqual(overlap, {})
        self.assertEqual(describe_overlap(overlap), "")

    def test_the_warning_names_the_consequence(self):
        from vscan_classify.evidence import describe_overlap, library_overlap

        text = describe_overlap(
            library_overlap([io.StringIO(self.PROFILE)], [io.StringIO(self.DECOY)])
        )
        self.assertIn("margin is always zero", text)
        self.assertIn("PF00078", text)
        self.assertIn("vii_rt", text)

    def test_a_zero_margin_candidate_is_indeed_rejected(self):
        # The mechanism the warning is about, demonstrated end to end.
        from vscan_classify.classify import filter_candidates
        from vscan_classify.schema import Locus

        shared = Locus("shared", profile_bitscore=187.4, decoy_bitscore=187.4)
        kept, rejected = filter_candidates([shared], min_margin=10.0)
        self.assertEqual(kept, [])
        self.assertEqual(len(rejected), 1)
        self.assertEqual(shared.margin, 0.0)


class TestLociTablePath(unittest.TestCase):
    """The workflow owns locus identity; this module consumes it."""

    LOCI = (
        "locus_id\tsample_id\tspecies\ttaxid\tassembly_accession\tarm\tseq_id\t"
        "start\tend\tstrand\tbaltimore_class\tprofile_id\tprofile_bitscore\t"
        "profile_evalue\thit_start\thit_end\n"
        "S1__ctg1__7000_12000\tS1\tMusa balbisiana\t214687\tGCA_9\tread\tctg1\t"
        "7000\t12000\t+\tVII\tcaulimovirid_rt\t187.4\t3.2e-54\t8000\t11000\n"
    )

    def window_paf(self, qs, qe, target, ts, te, query="S1__ctg1__7000_12000"):
        return (
            f"{query}\t5001\t{qs}\t{qe}\t+\t{target}\t3000000\t{ts}\t{te}\t"
            f"{qe - qs}\t{qe - qs}\t60\n"
        )

    def build(self, **kwargs):
        from vscan_classify.evidence import EvidenceInputs, build_candidates_from_loci

        inputs = EvidenceInputs(
            hits=io.StringIO(DOMTBLOUT), loci=io.StringIO(self.LOCI), **kwargs
        )
        return build_candidates_from_loci(inputs)

    def test_the_loci_table_supplies_identity_and_metadata(self):
        loci = self.build()
        self.assertEqual(len(loci), 1)
        locus = loci[0]
        self.assertEqual(locus.locus_id, "S1__ctg1__7000_12000")
        self.assertEqual(locus.sample_id, "S1")
        self.assertEqual(locus.taxid, "214687")
        self.assertEqual(locus.assembly_accession, "GCA_9")
        self.assertEqual(locus.arm, "read")
        self.assertEqual(locus.baltimore_class, "VII")
        self.assertAlmostEqual(locus.profile_bitscore, 187.4)

    def test_the_viral_segment_is_placed_inside_the_window(self):
        from vscan_classify.evidence import parse_loci_table

        window = parse_loci_table(io.StringIO(self.LOCI))[0]
        # hit 8000-11000 inside a window starting at 7000 -> 1001-4001
        self.assertEqual(window.viral_segment_in_window(), (1001, 4001))
        self.assertEqual(window.window_length, 5001)

    def test_flanks_are_measured_on_the_window(self):
        # Host alignment either side of the segment at 1001-4001.
        flanks = self.window_paf(0, 1001, "chr7", 500000, 501001) + self.window_paf(
            4001, 5001, "chr7", 504001, 505001
        )
        loci = self.build(flanks=io.StringIO(flanks))
        self.assertEqual(loci[0].evidence.host_flank, FLANK_BOTH)

    def test_the_windows_own_source_position_is_discounted(self):
        # The assembly arm cuts the window out of the assembly it then maps
        # back to, so it always hits its own position, flanks and all.
        self_hit = self.window_paf(0, 5001, "ctg1", 7000, 12000)
        loci = self.build(flanks=io.StringIO(self_hit))
        self.assertNotEqual(
            loci[0].evidence.host_flank,
            FLANK_BOTH,
            "a window aligning to where it came from is not evidence of integration",
        )

    def orf_map(self, *rows):
        out = "orf_id\tseq_id\tstart\tend\n"
        for orf_id, start, end in rows:
            out += f"{orf_id}\tctg1\t{start}\t{end}\n"
        return out

    def decoy_tbl(self, *rows):
        head = (
            "# target name accession tlen query name accession qlen E-value "
            "score bias # of c-Evalue i-Evalue score bias from to from to "
            "from to acc description\n"
        )
        body = "".join(
            f"{orf_id} - 620 gypsy_rt PF00078 240 1e-50 {score} 0.1 1 1 "
            f"1e-54 1e-50 {score} 0.1 3 238 41 279 38 282 0.95 -\n"
            for orf_id, score in rows
        )
        return head + body

    def test_a_decoy_elsewhere_in_the_window_is_not_the_competing_hit(self):
        # The window is 7000-12000; the hallmark hit is 8000-11000.  A strong
        # decoy on an ORF at 7100-7400 sits inside the flank but is not the
        # ORF that produced the hallmark.  A plant genome puts a Ty3/gypsy RT
        # there almost always, and for a pararetrovirus it is the virus's own
        # RT scoring through a shared model.  Counting it rejected 91-100% of
        # the caulimovirid coat calls on the five-species pilot while keeping
        # host B-family polymerase: the gate inverted.
        loci = self.build(
            decoys=io.StringIO(self.decoy_tbl(("ctg1_9", 200.0))),
            orf_map=io.StringIO(self.orf_map(("ctg1_9", 7100, 7400))),
        )
        self.assertIsNone(
            loci[0].decoy_bitscore,
            "a decoy inside the flank but off the hallmark ORF is not the "
            "comparison the margin is meant to be",
        )

    def test_a_decoy_on_the_hallmark_orf_is_the_competing_hit(self):
        loci = self.build(
            decoys=io.StringIO(self.decoy_tbl(("ctg1_10", 180.0))),
            orf_map=io.StringIO(self.orf_map(("ctg1_10", 8500, 9000))),
        )
        self.assertAlmostEqual(
            loci[0].decoy_bitscore,
            180.0,
            msg="a decoy on the ORF carrying the hallmark must still count",
        )

    def test_a_second_insertion_on_the_same_contig_still_counts(self):
        # Same contig, far from the source window: a real independent locus.
        elsewhere = self.window_paf(0, 1001, "ctg1", 2000000, 2001001) + self.window_paf(
            4001, 5001, "ctg1", 2004001, 2005001
        )
        loci = self.build(flanks=io.StringIO(elsewhere))
        self.assertEqual(loci[0].evidence.host_flank, FLANK_BOTH)

    def test_a_renamed_self_copy_is_still_read_as_a_self_alignment(self):
        # SELF_ALIGN maps the window against a renamed copy of itself, so the
        # name test has to accept the copy -- and it does: the period and the
        # copy count are both measured off it.  The verdict is still `linear`,
        # because a 700 bp period is not a class VII genome (this fixture is
        # class VII in a 5 kb window, where one cannot fit).
        renamed = (
            "S1__ctg1__7000_12000\t5001\t0\t4301\t+\tS1__ctg1__7000_12000__copy\t"
            "5001\t700\t5001\t4301\t4301\t60\n"
        )
        evidence = self.build(self_align=io.StringIO(renamed))[0].evidence
        self.assertEqual(evidence.tandem_unit_bp, 700)
        self.assertGreater(evidence.tandem_copies, 7.0)
        self.assertEqual(evidence.circularity, CIRC_LINEAR)

    def test_a_period_the_class_allows_is_a_concatemer(self):
        # The same shape with a class the period fits: a 1.2 kb unit in a
        # 5 kb window, which a CRESS virus can be.
        loci = self.LOCI.replace("\tVII\t", "\tII\t")
        renamed = (
            "S1__ctg1__7000_12000\t5001\t0\t3801\t+\tS1__ctg1__7000_12000__copy\t"
            "5001\t1200\t5001\t3801\t3801\t60\n"
        )
        from vscan_classify.evidence import EvidenceInputs, build_candidates_from_loci

        built = build_candidates_from_loci(
            EvidenceInputs(
                hits=io.StringIO(DOMTBLOUT),
                loci=io.StringIO(loci),
                self_align=io.StringIO(renamed),
            )
        )
        self.assertEqual(built[0].evidence.circularity, CIRC_CONCATEMER)
        self.assertEqual(built[0].evidence.tandem_unit_bp, 1200)

    def test_the_workflow_column_spellings_are_accepted(self):
        orfs = (
            "locus_id\torf_frameshifts\torf_premature_stops\torf_coverage\n"
            "S1__ctg1__7000_12000\t2\t3\t0.61\n"
        )
        repeats = (
            "locus_id\tir_count\tir_best_score\tir_best_arms\tir_gaps\n"
            "S1__ctg1__7000_12000\t2\t340\t120\t4\n"
        )
        loci = self.build(orfs=io.StringIO(orfs), repeats=io.StringIO(repeats))
        self.assertEqual(loci[0].evidence.orf_integrity, ORF_DISRUPTED)
        self.assertEqual(loci[0].evidence.orf_frameshifts, 2)
        self.assertEqual(loci[0].evidence.inverted_repeat, IR_PRESENT)

    def test_no_inverted_repeats_found_is_a_measured_absence(self):
        repeats = (
            "locus_id\tir_count\tir_best_score\tir_best_arms\tir_gaps\n"
            "S1__ctg1__7000_12000\t0\t\t\t\n"
        )
        loci = self.build(repeats=io.StringIO(repeats))
        self.assertEqual(loci[0].evidence.inverted_repeat, IR_ABSENT)

    def test_the_decoy_hit_comes_from_an_orf_inside_the_window(self):
        decoys = (
            "ctg1_3 - 620 metaviridae_rt PF00078 240 1e-20 66.0 0.0 1 1 1e-24 "
            "1e-20 64.0 0.0 3 238 41 279 38 282 0.9 -\n"
            "ctg1_9 - 620 ty3_gypsy_rt PF07727 240 1e-40 140.0 0.0 1 1 1e-44 "
            "1e-40 138.0 0.0 3 238 41 279 38 282 0.9 -\n"
        )
        # ctg1_3 sits inside the window; ctg1_9 is far away on the same contig.
        faa = (
            ">ctg1_3 # 8000 # 11000 # 1 # ID=1_3;partial=00\nM\n"
            ">ctg1_9 # 900000 # 901000 # 1 # ID=1_9;partial=00\nM\n"
        )
        loci = self.build(decoys=io.StringIO(decoys), orf_faa=io.StringIO(faa))
        self.assertEqual(loci[0].decoy_id, "metaviridae_rt")
        self.assertAlmostEqual(loci[0].margin, 187.4 - 66.0, places=4)
