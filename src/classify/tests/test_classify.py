"""The decision procedure, channel by channel.

The test that matters most is `TestUnresolvedRule`: a locus with a full
panel of coverage, methylation and ORF evidence but nothing structural
must come back ``unresolved``.  That is the rule that stops the method
producing confident calls on thin evidence, so it is tested directly
rather than inferred from an end-to-end run.
"""

from __future__ import annotations

import unittest

from vscan_classify.classify import (
    ClassifierConfig,
    classify_locus,
    classify_loci,
    filter_candidates,
    label_for,
    resolve_activity,
    resolve_structure,
)
from vscan_classify.schema import (
    ACTIVITY_ACTIVE,
    ACTIVITY_REACTIVATABLE,
    ACTIVITY_SILENCED,
    ACTIVITY_UNRESOLVED,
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
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    LABEL_UNRESOLVED,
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
    STRUCTURE_FREE,
    STRUCTURE_INTEGRATED,
    STRUCTURE_UNRESOLVED,
    Evidence,
    Locus,
)


def locus(evidence: Evidence, *, margin: float = 50.0, **kwargs) -> Locus:
    """A candidate whose profile hit clears the decoy margin by default."""
    return Locus(
        locus_id=kwargs.pop("locus_id", "L1"),
        profile_bitscore=kwargs.pop("profile_bitscore", margin),
        decoy_bitscore=kwargs.pop("decoy_bitscore", 0.0),
        evidence=evidence,
        **kwargs,
    )


class TestUnresolvedRule(unittest.TestCase):
    """Only host flanks and circularity may settle integrated versus free."""

    def test_full_soft_panel_without_structure_is_unresolved(self):
        # Everything a reviewer might find suggestive, and nothing structural.
        evidence = Evidence(
            coverage_state=COV_HOST_LIKE,
            coverage_ratio=1.02,
            orf_integrity=ORF_DISRUPTED,
            orf_frameshifts=3,
            orf_premature_stops=2,
            methylation_state=MET_HEAVY,
            methylation_5mc=0.91,
            presence_absence=PA_FIXED,
            individuals_present=12,
            individuals_tested=12,
            srna_profile=SRNA_RDDM_24NT,
            srna_24nt_fraction=0.88,
            inverted_repeat=IR_PRESENT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertEqual(result.structure.state, STRUCTURE_UNRESOLVED)
        self.assertEqual(result.activity.state, ACTIVITY_UNRESOLVED)
        self.assertEqual(result.confidence, 0.0)
        self.assertTrue(
            any("no structural evidence" in reason for reason in result.reasons),
            result.reasons,
        )

    def test_measured_negative_structure_is_still_unresolved(self):
        # We looked and found no flank and a linear read: that excludes one
        # possibility without establishing the other.
        evidence = Evidence(
            host_flank=FLANK_NONE,
            circularity=CIRC_LINEAR,
            coverage_state=COV_DECOUPLED,
            coverage_ratio=14.0,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_LOW,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertEqual(result.structure.state, STRUCTURE_UNRESOLVED)

    def test_one_flank_alone_does_not_establish_integration(self):
        evidence = Evidence(host_flank=FLANK_ONE, host_flank_bp_left=4000)
        verdict = resolve_structure(evidence)
        self.assertEqual(verdict.state, STRUCTURE_UNRESOLVED)

    def test_soft_channels_are_named_in_the_reasons(self):
        evidence = Evidence(coverage_state=COV_DECOUPLED, methylation_state=MET_LOW)
        verdict = resolve_structure(evidence)
        joined = " ".join(verdict.reasons)
        self.assertIn("cannot settle structure", joined)
        self.assertIn("coverage_state", joined)
        self.assertIn("methylation_state", joined)


class TestStructure(unittest.TestCase):
    def test_both_flanks_shows_integration(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH, host_flank_bp_left=3100, host_flank_bp_right=2800
        )
        verdict = resolve_structure(evidence)
        self.assertEqual(verdict.state, STRUCTURE_INTEGRATED)
        self.assertGreaterEqual(verdict.confidence, 0.9)
        self.assertIn("3100 bp left", " ".join(verdict.reasons))

    def test_concatemer_shows_a_free_replicating_molecule(self):
        evidence = Evidence(circularity=CIRC_CONCATEMER, tandem_copies=7.4)
        verdict = resolve_structure(evidence)
        self.assertEqual(verdict.state, STRUCTURE_FREE)
        self.assertIn("rolling-circle", " ".join(verdict.reasons))

    def test_circular_read_alone_is_free_but_less_certain(self):
        concatemer = resolve_structure(Evidence(circularity=CIRC_CONCATEMER))
        circular = resolve_structure(Evidence(circularity=CIRC_CIRCULAR))
        self.assertEqual(circular.state, STRUCTURE_FREE)
        self.assertLess(circular.confidence, concatemer.confidence)

    def test_a_measured_absence_of_flanks_leaves_the_free_call_standing(self):
        # The flank channel is only decisive against a free call when it found
        # a junction.  Having looked and found none is what a free molecule
        # should look like.
        verdict = resolve_structure(
            Evidence(circularity=CIRC_CIRCULAR, host_flank=FLANK_NONE)
        )
        self.assertEqual(verdict.state, STRUCTURE_FREE)
        self.assertIn("host_flank", verdict.channels)
        self.assertFalse(verdict.conflicts)

    def test_an_unmeasured_flank_channel_leaves_the_free_call_standing(self):
        verdict = resolve_structure(Evidence(circularity=CIRC_CIRCULAR))
        self.assertEqual(verdict.state, STRUCTURE_FREE)
        self.assertNotIn("host_flank", verdict.channels)

    def test_one_flank_blocks_a_free_call(self):
        # A free molecule has no host junction at all, so one junction is
        # enough to refuse `episomal` -- while still not being enough to claim
        # integration, which needs both flanks.  The two channels contradict
        # each other and neither wins.
        for circ in (CIRC_CIRCULAR, CIRC_CONCATEMER):
            with self.subTest(circularity=circ):
                evidence = Evidence(
                    circularity=circ,
                    tandem_copies=1.77,
                    host_flank=FLANK_ONE,
                    host_flank_bp_left=3466,
                )
                verdict = resolve_structure(evidence)
                self.assertEqual(verdict.state, STRUCTURE_UNRESOLVED)
                self.assertEqual(verdict.confidence, 0.0)
                self.assertTrue(verdict.conflicts)
                self.assertIn("structural channels disagree", verdict.conflicts[0])
                # Both channels are reported: the disagreement is the finding.
                self.assertIn("host_flank", verdict.channels)
                self.assertIn("circularity", verdict.channels)

    def test_one_flank_with_a_circular_read_is_labelled_unresolved(self):
        # End to end, because the label is what the report carries.
        evidence = Evidence(
            circularity=CIRC_CIRCULAR,
            host_flank=FLANK_ONE,
            host_flank_bp_left=3466,
            coverage_state=COV_DECOUPLED,
            coverage_ratio=18.0,
            orf_integrity=ORF_INTACT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertEqual(result.structure.state, STRUCTURE_UNRESOLVED)
        self.assertEqual(result.activity.state, ACTIVITY_UNRESOLVED)
        self.assertEqual(result.confidence, 0.0)
        # Not the "no structural evidence" path: we had structural evidence
        # and it disagreed with itself.
        joined = " ".join(result.reasons)
        self.assertNotIn("no structural evidence", joined)
        self.assertIn("a free molecule has no host junction", joined)

    def test_both_flanks_with_a_circular_read_is_still_integrated(self):
        # Integration is shown either way, and that must not change.
        verdict = resolve_structure(
            Evidence(
                host_flank=FLANK_BOTH,
                host_flank_bp_left=3100,
                host_flank_bp_right=2800,
                circularity=CIRC_CONCATEMER,
            )
        )
        self.assertEqual(verdict.state, STRUCTURE_INTEGRATED)

    def test_a_concatemer_on_the_integrated_molecule_is_a_conflict_not_a_free_copy(self):
        # One molecule cannot be both.  The self-alignment of a read that
        # carries host sequence on both sides is a repeat in that read -- on
        # the pilot, 10 of 15 closed in the host flank at the array period --
        # so it is the channels disagreeing, and it must not raise confidence.
        both = resolve_structure(
            Evidence(
                host_flank=FLANK_BOTH,
                host_flank_bp_left=3100,
                host_flank_bp_right=2800,
                circularity=CIRC_CONCATEMER,
                tandem_copies=3.4,
            )
        )
        flank_only = resolve_structure(Evidence(host_flank=FLANK_BOTH))
        self.assertEqual(both.state, STRUCTURE_INTEGRATED)
        # Not a bonus: a recorded disagreement, which costs confidence like
        # every other conflict rather than raising it to the maximum.
        self.assertLess(both.confidence, flank_only.confidence)
        self.assertTrue(both.conflicts)
        self.assertIn("different read", " ".join(both.conflicts))
        self.assertNotIn("free molecule alongside", " ".join(both.reasons))

    def test_coverage_agreeing_raises_confidence_and_disagreeing_lowers_it(self):
        bare = resolve_structure(Evidence(host_flank=FLANK_BOTH))
        agreeing = resolve_structure(
            Evidence(host_flank=FLANK_BOTH, coverage_state=COV_HOST_LIKE, coverage_ratio=0.98)
        )
        disagreeing = resolve_structure(
            Evidence(host_flank=FLANK_BOTH, coverage_state=COV_DECOUPLED, coverage_ratio=22.0)
        )
        self.assertGreater(agreeing.confidence, bare.confidence)
        self.assertLess(disagreeing.confidence, bare.confidence)
        # The call itself does not move: corroboration is not a verdict.
        for verdict in (bare, agreeing, disagreeing):
            self.assertEqual(verdict.state, STRUCTURE_INTEGRATED)
        self.assertTrue(disagreeing.conflicts)

    def test_corroboration_is_capped(self):
        # Three agreeing soft channels must not add more than two would.
        two = resolve_structure(
            Evidence(
                host_flank=FLANK_BOTH,
                coverage_state=COV_HOST_LIKE,
                presence_absence=PA_FIXED,
                individuals_present=9,
                individuals_tested=9,
            )
        )
        self.assertLessEqual(two.confidence, 0.99)
        self.assertGreater(two.confidence, 0.9)


class TestActivity(unittest.TestCase):
    def test_disrupted_orf_is_a_fossil_whatever_the_methylation_says(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_DISRUPTED,
            orf_frameshifts=2,
            orf_premature_stops=5,
            methylation_state=MET_LOW,
            methylation_5mc=0.04,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_SILENCED)
        self.assertIn("necessary for", " ".join(result.reasons))

    def test_intact_orf_with_low_methylation_is_reactivatable(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_LOW,
            methylation_5mc=0.08,
            inverted_repeat=IR_PRESENT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_REACTIVATABLE)
        self.assertIn("inverted repeats", " ".join(result.reasons))

    def test_intact_orf_with_heavy_methylation_is_silenced(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH, orf_integrity=ORF_INTACT, methylation_state=MET_HEAVY
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_SILENCED)

    def test_two_agreeing_activity_channels_beat_one(self):
        one = classify_locus(
            locus(
                Evidence(
                    host_flank=FLANK_BOTH,
                    orf_integrity=ORF_INTACT,
                    methylation_state=MET_HEAVY,
                )
            )
        )
        two = classify_locus(
            locus(
                Evidence(
                    host_flank=FLANK_BOTH,
                    orf_integrity=ORF_INTACT,
                    methylation_state=MET_HEAVY,
                    srna_profile=SRNA_RDDM_24NT,
                )
            )
        )
        self.assertEqual(one.label, two.label)
        self.assertGreater(two.activity.confidence, one.activity.confidence)

    def test_disagreeing_repression_channels_are_unresolved(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_LOW,
            srna_profile=SRNA_RDDM_24NT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertEqual(result.structure.state, STRUCTURE_INTEGRATED)
        self.assertTrue(result.conflicts)
        # Structure is still reported, so the locus is not lost to the report.
        self.assertGreater(result.structure.confidence, 0.5)

    def test_no_repression_evidence_leaves_activity_open(self):
        evidence = Evidence(host_flank=FLANK_BOTH, orf_integrity=ORF_INTACT)
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertEqual(result.activity.state, ACTIVITY_UNRESOLVED)

    def test_intermediate_methylation_votes_for_nothing(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_INTERMEDIATE,
            methylation_5mc=0.42,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.activity.state, ACTIVITY_UNRESOLVED)

    def test_uninformative_srna_votes_for_nothing(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH, orf_integrity=ORF_INTACT, srna_profile=SRNA_NONE
        )
        self.assertEqual(
            resolve_activity(evidence, STRUCTURE_INTEGRATED).state, ACTIVITY_UNRESOLVED
        )

    def test_unmeasured_orf_blocks_an_activity_call_by_default(self):
        evidence = Evidence(host_flank=FLANK_BOTH, methylation_state=MET_HEAVY)
        strict = classify_locus(locus(evidence))
        self.assertEqual(strict.label, LABEL_UNRESOLVED)
        self.assertIn("ORF integrity was not measured", " ".join(strict.reasons))

        relaxed = classify_locus(
            locus(evidence), ClassifierConfig(require_orf_for_activity=False)
        )
        self.assertEqual(relaxed.label, LABEL_INTEGRATED_SILENCED)

    def test_missing_inverted_repeats_conflict_with_reactivation(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_LOW,
            inverted_repeat=IR_ABSENT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_REACTIVATABLE)
        self.assertTrue(result.conflicts)
        self.assertIn("release mechanism", " ".join(result.conflicts))


class TestEpisomal(unittest.TestCase):
    def test_free_molecule_is_episomal_and_active(self):
        evidence = Evidence(
            circularity=CIRC_CONCATEMER,
            tandem_copies=6.1,
            coverage_state=COV_DECOUPLED,
            coverage_ratio=31.0,
            orf_integrity=ORF_INTACT,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_EPISOMAL)
        self.assertEqual(result.activity.state, ACTIVITY_ACTIVE)
        # Activity is definitional here, so it inherits structural confidence
        # rather than claiming independent support.
        self.assertEqual(result.activity.confidence, result.structure.confidence)
        self.assertEqual(result.confidence, result.structure.confidence)

    def test_a_free_molecule_with_a_broken_unit_is_flagged(self):
        evidence = Evidence(circularity=CIRC_CIRCULAR, orf_integrity=ORF_DISRUPTED)
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_EPISOMAL)
        self.assertTrue(result.conflicts)
        self.assertIn("chimeric read", " ".join(result.conflicts))

    def test_segregating_locus_corroborates_a_free_molecule(self):
        bare = classify_locus(locus(Evidence(circularity=CIRC_CONCATEMER)))
        with_genotype = classify_locus(
            locus(
                Evidence(
                    circularity=CIRC_CONCATEMER,
                    presence_absence=PA_SEGREGATING,
                    individuals_present=2,
                    individuals_tested=11,
                )
            )
        )
        self.assertGreater(with_genotype.confidence, bare.confidence)


class TestIntegratedAndReplicating(unittest.TestCase):
    """The endogenous banana streak virus case: integrated and releasing virus."""

    def test_flanks_plus_a_free_copy_on_another_read_is_reactivatable(self):
        # The free copy is a *different* molecule from the integrated one.
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            host_flank_bp_left=2600,
            host_flank_bp_right=3400,
            circularity=CIRC_CONCATEMER,
            tandem_copies=3.2,
            free_copy_read_id="m64125e/42/ccs",
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_REACTIVATABLE)
        self.assertEqual(result.structure.state, STRUCTURE_INTEGRATED)
        self.assertIn("m64125e/42/ccs", " ".join(result.reasons))

    def test_flanks_plus_a_concatemer_on_the_same_read_is_not_reactivatable(self):
        # The pilot's 14 positive calls, all of this shape: nothing says the
        # unit was ever free, so `reactivatable` is unsupported and the ORF
        # channel -- unmeasured here -- is what is left to decide activity.
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            host_flank_bp_left=2600,
            host_flank_bp_right=3400,
            circularity=CIRC_CONCATEMER,
            tandem_copies=3.2,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.structure.state, STRUCTURE_INTEGRATED)
        self.assertEqual(result.activity.state, ACTIVITY_UNRESOLVED)
        self.assertEqual(result.label, LABEL_UNRESOLVED)
        self.assertTrue(result.conflicts)

    def test_observed_replication_outranks_a_disrupted_orf_prediction(self):
        # Replication is observed on another molecule; an ORF prediction
        # saying otherwise does not get to overrule a molecule that
        # demonstrably exists.
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            circularity=CIRC_CONCATEMER,
            tandem_copies=4.0,
            free_copy_read_id="m64125e/43/ccs",
            orf_integrity=ORF_DISRUPTED,
            orf_frameshifts=1,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(result.label, LABEL_INTEGRATED_REACTIVATABLE)

    def test_structural_confidence_is_highest_when_both_channels_speak(self):
        both = resolve_structure(
            Evidence(
                host_flank=FLANK_BOTH,
                circularity=CIRC_CONCATEMER,
                free_copy_read_id="m64125e/44/ccs",
            )
        )
        flank_only = resolve_structure(Evidence(host_flank=FLANK_BOTH))
        self.assertGreater(both.confidence, flank_only.confidence)


class TestLabelMapping(unittest.TestCase):
    def test_every_pair_maps_somewhere_sensible(self):
        self.assertEqual(
            label_for(STRUCTURE_FREE, ACTIVITY_ACTIVE), LABEL_EPISOMAL
        )
        self.assertEqual(
            label_for(STRUCTURE_INTEGRATED, ACTIVITY_SILENCED),
            LABEL_INTEGRATED_SILENCED,
        )
        self.assertEqual(
            label_for(STRUCTURE_INTEGRATED, ACTIVITY_REACTIVATABLE),
            LABEL_INTEGRATED_REACTIVATABLE,
        )
        self.assertEqual(
            label_for(STRUCTURE_INTEGRATED, ACTIVITY_UNRESOLVED), LABEL_UNRESOLVED
        )
        self.assertEqual(
            label_for(STRUCTURE_UNRESOLVED, ACTIVITY_UNRESOLVED), LABEL_UNRESOLVED
        )

    def test_confidence_of_an_integrated_call_is_the_weaker_axis(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_LOW,
        )
        result = classify_locus(locus(evidence))
        self.assertEqual(
            result.confidence,
            min(result.structure.confidence, result.activity.confidence),
        )


class TestMarginFilter(unittest.TestCase):
    def test_a_candidate_must_beat_its_best_decoy_by_the_margin(self):
        clear = Locus("clear", profile_bitscore=120.0, decoy_bitscore=40.0)
        marginal = Locus("marginal", profile_bitscore=120.0, decoy_bitscore=115.0)
        kept, rejected = filter_candidates([clear, marginal], min_margin=10.0)
        self.assertEqual([locus.locus_id for locus in kept], ["clear"])
        self.assertEqual([locus.locus_id for locus in rejected], ["marginal"])

    def test_no_decoy_hit_means_the_full_profile_score_counts(self):
        self.assertEqual(Locus("x", profile_bitscore=42.0).margin, 42.0)

    def test_no_profile_hit_can_never_survive(self):
        self.assertEqual(Locus("x").margin, float("-inf"))
        kept, rejected = filter_candidates([Locus("x")], min_margin=0.0)
        self.assertEqual(kept, [])
        self.assertEqual(len(rejected), 1)

    def test_classify_loci_reports_what_the_margin_removed(self):
        loci = [
            locus(Evidence(host_flank=FLANK_BOTH), locus_id="keep"),
            locus(
                Evidence(host_flank=FLANK_BOTH),
                locus_id="drop",
                profile_bitscore=100.0,
                decoy_bitscore=99.0,
            ),
        ]
        classifications, rejected = classify_loci(loci)
        self.assertEqual([c.locus.locus_id for c in classifications], ["keep"])
        self.assertEqual([r.locus_id for r in rejected], ["drop"])


class TestCallRecord(unittest.TestCase):
    def test_call_carries_both_axes_channels_and_reasons(self):
        evidence = Evidence(
            host_flank=FLANK_BOTH,
            orf_integrity=ORF_INTACT,
            methylation_state=MET_HEAVY,
            coverage_state=COV_HOST_LIKE,
            coverage_ratio=1.01,
        )
        call = classify_locus(
            locus(evidence, baltimore_class="VII", sample_id="S1", species="Musa balbisiana")
        ).to_call()
        self.assertEqual(call.label, LABEL_INTEGRATED_SILENCED)
        self.assertEqual(call.structure, STRUCTURE_INTEGRATED)
        self.assertEqual(call.activity, ACTIVITY_SILENCED)
        self.assertEqual(call.baltimore_class, "VII")
        self.assertEqual(call.species, "Musa balbisiana")
        self.assertIn("host_flank", call.channels_used)
        self.assertIn("orf_integrity", call.channels_used)
        self.assertTrue(call.reasons)
        self.assertTrue(call.resolved)
        call.validate()

    def test_unresolved_calls_report_zero_confidence(self):
        call = classify_locus(locus(Evidence(coverage_state=COV_HOST_LIKE))).to_call()
        self.assertEqual(call.label, LABEL_UNRESOLVED)
        self.assertEqual(call.confidence, 0.0)
        self.assertFalse(call.resolved)


if __name__ == "__main__":
    unittest.main()
