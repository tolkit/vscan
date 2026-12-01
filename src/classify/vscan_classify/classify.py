"""Three-way classification of candidate viral loci.

A candidate locus is called ``integrated_silenced``,
``integrated_reactivatable`` or ``episomal`` — or ``unresolved``.

The classification runs on two axes, and the split matters:

**Structure** (integrated vs free) is settled by two channels only:
host sequence flanking the viral segment *within one read*, and read
circularity.  Both are structural demonstrations contained in a single
HiFi molecule: a read carrying host sequence on both flanks shows
integration at that locus in that individual, and a read carrying
head-to-tail tandem copies of one unit shows rolling-circle replication.

The two channels are weighed asymmetrically, which is deliberate.  Host
sequence on *both* sides is required to claim integration, because one
junction could be a chimeric read or the end of the molecule.  But a
single junction is still a junction, and a free molecule has none, so
one host flank is enough to *block* a free call: the locus comes back
``unresolved`` rather than ``episomal``.  Claiming a molecule is free
while looking at evidence that it is not is the worse error of the two.

Coverage ratio, 5mC, ORF integrity, inverted repeats, presence/absence
and small-RNA profile are *corroboration*.  They move the confidence and
they are reported, but they can never settle structure.  A locus with no
structural evidence comes back ``unresolved`` however suggestive the rest
of the panel looks.  That rule is the reason the method does not produce
confident calls on thin evidence, and it is the first thing a hostile
reviewer will probe, so it is enforced in one place
(`resolve_structure`) and tested directly.

**Activity** (silenced vs reactivatable) only applies to integrated
loci.  Intact ORFs are necessary for reactivation, so a disrupted unit is
a fossil whatever else it shows; among intact units, read-level 5mC and
the small-RNA profile separate repressed from de-repressed.  Observed
replication at an integrated locus — a concatemeric or circular read for
the same unit — outranks both: that is the endogenous banana streak
virus situation, where an integrated element releases infectious virus.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable, Sequence

from .schema import (
    ACTIVITY_ACTIVE,
    ACTIVITY_REACTIVATABLE,
    ACTIVITY_SILENCED,
    ACTIVITY_UNRESOLVED,
    CIRC_CIRCULAR,
    CIRC_CONCATEMER,
    COV_DECOUPLED,
    COV_HOST_LIKE,
    FLANK_BOTH,
    FLANK_ONE,
    IR_ABSENT,
    IR_PRESENT,
    LABEL_EPISOMAL,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_INTEGRATED_SILENCED,
    LABEL_UNRESOLVED,
    MET_HEAVY,
    MET_LOW,
    ORF_DISRUPTED,
    ORF_INTACT,
    PA_FIXED,
    PA_SEGREGATING,
    SRNA_ANTIVIRAL_21_22NT,
    SRNA_RDDM_24NT,
    STRUCTURE_FREE,
    STRUCTURE_INTEGRATED,
    STRUCTURE_UNRESOLVED,
    Call,
    Evidence,
    Locus,
)

#: The bit-score margin a candidate must beat its best decoy hit by.  Set
#: empirically at 10 by the published recommendation on endogenous viral
#: elements in transcriptomic data; swept in the benchmark rather than
#: trusted.
DEFAULT_MIN_MARGIN = 10.0

#: Coverage within this factor of the host median (or of half the host
#: median, for a heterozygous insertion) counts as host-like.
DEFAULT_COVERAGE_TOLERANCE = 0.35

#: Confidence floors for each decisive route.
CONF_FLANK = 0.90
CONF_CONCATEMER = 0.90
CONF_CIRCULAR = 0.80
CONF_BOTH_STRUCTURAL = 0.95
CONF_REPLICATION_OBSERVED = 0.90
CONF_ORF_DISRUPTED = 0.85
CONF_TWO_ACTIVITY_CHANNELS = 0.80
CONF_ONE_ACTIVITY_CHANNEL = 0.65

#: How much a corroborating channel adds, and how much a contradicting one
#: takes away.  Corroboration is capped: no pile of soft signals should be
#: able to lift a call to near-certainty on its own.
CORROBORATION_BONUS = 0.04
MAX_CORROBORATION = 0.08
CONFLICT_PENALTY = 0.20


@dataclass(frozen=True)
class ClassifierConfig:
    """Everything tunable about a classification run."""

    min_margin: float = DEFAULT_MIN_MARGIN
    coverage_tolerance: float = DEFAULT_COVERAGE_TOLERANCE
    #: Require a measured ORF integrity before any integrated locus may be
    #: called.  On by default: without it, a silent locus and an unexamined
    #: one are indistinguishable.
    require_orf_for_activity: bool = True


@dataclass
class Verdict:
    """One axis of a call: the state, its confidence, and why."""

    state: str
    confidence: float = 0.0
    reasons: tuple[str, ...] = ()
    conflicts: tuple[str, ...] = ()
    channels: tuple[str, ...] = ()


@dataclass
class Classification:
    """A classified locus, kept alongside the axes that produced it."""

    locus: Locus
    structure: Verdict
    activity: Verdict
    label: str
    confidence: float
    reasons: tuple[str, ...] = field(default_factory=tuple)
    conflicts: tuple[str, ...] = field(default_factory=tuple)
    channels_used: tuple[str, ...] = field(default_factory=tuple)

    def to_call(self) -> Call:
        call = Call(
            locus_id=self.locus.locus_id,
            label=self.label,
            structure=self.structure.state,
            activity=self.activity.state,
            confidence=round(self.confidence, 4),
            structure_confidence=round(self.structure.confidence, 4),
            activity_confidence=round(self.activity.confidence, 4),
            margin=self.locus.margin,
            baltimore_class=self.locus.baltimore_class,
            sample_id=self.locus.sample_id,
            species=self.locus.species,
            arm=self.locus.arm,
            channels_used=self.channels_used,
            conflicts=self.conflicts,
            reasons=self.reasons,
        )
        call.validate()
        return call


def _clamp(value: float, low: float = 0.0, high: float = 1.0) -> float:
    return max(low, min(high, value))


def _apply_support(
    base: float, corroborations: Sequence[str], conflicts: Sequence[str]
) -> float:
    bonus = min(len(corroborations) * CORROBORATION_BONUS, MAX_CORROBORATION)
    penalty = len(conflicts) * CONFLICT_PENALTY
    return _clamp(base + bonus - penalty)


# --------------------------------------------------------------------------
# structure
# --------------------------------------------------------------------------


def resolve_structure(
    evidence: Evidence, config: ClassifierConfig = ClassifierConfig()
) -> Verdict:
    """Decide integrated vs free from the structural channels alone.

    Only `schema.STRUCTURAL_CHANNELS` can produce a verdict here.  Every
    other channel may corroborate or contradict, which moves the
    confidence and is recorded, but cannot turn ``unresolved`` into a
    call.
    """
    flank = evidence.host_flank
    circ = evidence.circularity

    integration_shown = flank == FLANK_BOTH
    free_molecule_shown = circ in (CIRC_CONCATEMER, CIRC_CIRCULAR)
    # A single host-virus junction is not enough to CLAIM integration -- one
    # side could be a chimeric read or the end of the molecule -- but it is
    # still a junction, and a genuinely free molecule has none.  So it blocks
    # the free call without licensing the integrated one.  Asymmetric on
    # purpose: `integration_shown` stays `both_flanks`.
    junction_shown = flank == FLANK_ONE

    reasons: list[str] = []
    channels: list[str] = []

    if not integration_shown and not free_molecule_shown:
        # The whole point of the rule.  Name what was missing so the
        # report can say why, and list what was looked at anyway.
        soft = [c for c in evidence.measured_channels if c not in ("host_flank", "circularity")]
        reasons.append(
            "no structural evidence: neither host flanks on both sides of the "
            "viral segment within one read nor a circular/concatemeric read"
        )
        if soft:
            reasons.append(
                "coverage, methylation and ORF channels cannot settle structure "
                f"(measured: {', '.join(soft)})"
            )
        return Verdict(STRUCTURE_UNRESOLVED, 0.0, tuple(reasons), (), ())

    if free_molecule_shown and junction_shown and not integration_shown:
        # The two structural channels contradict each other, and neither
        # wins: report both and resolve nothing.  The alternative -- calling
        # `episomal` over a host-virus junction in the same read -- asserts a
        # free molecule while looking at evidence that it is not free.
        copies = evidence.tandem_copies
        detail = f" ({copies:g} tandem copies)" if copies is not None else ""
        return Verdict(
            STRUCTURE_UNRESOLVED,
            0.0,
            (
                f"a {circ} read for this unit shows a free molecule{detail}, but the "
                "same locus carries host sequence on one side: a free molecule has no "
                "host junction at all",
            ),
            (
                "structural channels disagree: circularity says free, a single host "
                "flank says integrated; neither is decisive on its own",
            ),
            ("host_flank", "circularity"),
        )

    own_conflicts: list[str] = []

    if integration_shown:
        state = STRUCTURE_INTEGRATED
        base = CONF_FLANK
        channels.append("host_flank")
        left, right = evidence.host_flank_bp_left, evidence.host_flank_bp_right
        span = ""
        if left is not None and right is not None:
            span = f" ({left} bp left, {right} bp right)"
        reasons.append(f"host sequence flanks the viral segment on both sides{span}")
        if evidence.free_copy_read_id:
            # Integration is demonstrated here and a free copy of the same
            # unit is on another molecule: the replication-competent
            # endogenous element case, the one the pilot is looking for.
            channels.append("circularity")
            base = CONF_BOTH_STRUCTURAL
            reasons.append(
                f"read {evidence.free_copy_read_id} carries a free copy of the same "
                "unit alongside the integrated one"
            )
        elif free_molecule_shown:
            # No free copy on another read, and `circularity` was measured on
            # THIS molecule -- the one carrying
            # host sequence on both sides.  One molecule is either free or
            # integrated, so this is the two structural channels disagreeing,
            # not an integrated copy plus a free one.  Reading it as a free
            # copy is what gave the pilot 14 confident `reactivatable` calls
            # on reads whose self-alignment closes in the host flank.  A real
            # free copy is a different read, and arrives as `free_copy_read_id`.
            channels.append("circularity")
            own_conflicts.append(
                f"structural channels disagree on one molecule: it self-aligns as "
                f"{circ} while carrying host sequence on both sides; a free copy "
                f"would have to be a different read"
            )
    else:
        state = STRUCTURE_FREE
        channels.append("circularity")
        if circ == CIRC_CONCATEMER:
            base = CONF_CONCATEMER
            copies = evidence.tandem_copies
            detail = f" ({copies:g} tandem copies)" if copies is not None else ""
            reasons.append(f"head-to-tail concatemeric read: rolling-circle replication{detail}")
        else:
            base = CONF_CIRCULAR
            reasons.append("read self-alignment closes the unit into a circle")
        if evidence.host_flank is not None:
            # By here the flank channel can only be `no_flank`: `both_flanks`
            # took the branch above and `one_flank` returned unresolved.  That
            # is a measured absence of a junction, which is what corroborates
            # a free molecule -- an unmeasured flank channel says nothing and
            # is left out.
            channels.append("host_flank")
            reasons.append(f"no integration demonstrated at this locus ({evidence.host_flank})")

    corroborations, conflicts, soft_channels = _structural_support(evidence, state, config)
    conflicts = own_conflicts + conflicts
    channels.extend(soft_channels)
    reasons.extend(corroborations)
    return Verdict(
        state,
        _apply_support(base, corroborations, conflicts),
        tuple(reasons),
        tuple(conflicts),
        tuple(dict.fromkeys(channels)),
    )


def _structural_support(
    evidence: Evidence, state: str, config: ClassifierConfig
) -> tuple[list[str], list[str], list[str]]:
    """Corroboration for a structural call.  Never changes the call itself."""
    corroborations: list[str] = []
    conflicts: list[str] = []
    channels: list[str] = []

    if evidence.coverage_state is not None:
        channels.append("coverage_state")
        ratio = evidence.coverage_ratio
        shown = f" ({ratio:.2f}x host median)" if ratio is not None else ""
        if state == STRUCTURE_INTEGRATED:
            if evidence.coverage_state == COV_HOST_LIKE:
                corroborations.append(f"coverage tracks the host genome{shown}")
            else:
                conflicts.append(
                    f"coverage is decoupled from the host median{shown}, which fits a "
                    "free molecule, not the integration the read structure shows"
                )
        else:
            if evidence.coverage_state == COV_DECOUPLED:
                corroborations.append(f"coverage is decoupled from the host median{shown}")
            else:
                conflicts.append(
                    f"coverage tracks the host genome{shown}, which fits integration, "
                    "not the free molecule the read structure shows"
                )

    if evidence.presence_absence is not None:
        channels.append("presence_absence")
        tested = evidence.individuals_tested
        present = evidence.individuals_present
        shown = (
            f" ({present}/{tested} individuals)"
            if present is not None and tested is not None
            else ""
        )
        if state == STRUCTURE_INTEGRATED and evidence.presence_absence == PA_FIXED:
            corroborations.append(f"the locus is fixed across sampled individuals{shown}")
        elif state == STRUCTURE_FREE and evidence.presence_absence == PA_SEGREGATING:
            corroborations.append(f"the locus is not fixed across individuals{shown}")

    if state == STRUCTURE_FREE and evidence.orf_integrity == ORF_DISRUPTED:
        channels.append("orf_integrity")
        conflicts.append(
            "a free molecule carrying a disrupted unit is unexpected; check for a "
            "chimeric read or a defective interfering molecule"
        )

    return corroborations, conflicts, channels


# --------------------------------------------------------------------------
# activity
# --------------------------------------------------------------------------


def resolve_activity(
    evidence: Evidence, structure: str, config: ClassifierConfig = ClassifierConfig()
) -> Verdict:
    """Decide silenced vs reactivatable for an integrated locus."""
    if structure == STRUCTURE_UNRESOLVED:
        return Verdict(
            ACTIVITY_UNRESOLVED,
            0.0,
            ("activity is not assessed while structure is unresolved",),
            (),
            (),
        )

    if structure == STRUCTURE_FREE:
        return Verdict(
            ACTIVITY_ACTIVE,
            0.0,  # set by the caller from the structural confidence
            ("a free circular or concatemeric viral molecule is by definition replicating",),
            (),
            (),
        )

    reasons: list[str] = []
    channels: list[str] = []

    # Observed replication at an integrated locus outranks the predictive
    # channels: the element is not merely intact, it is producing molecules.
    #
    # The observation has to be a *different* molecule from the one that
    # carries the host junctions, because this locus's own read is integrated
    # by the evidence that got us here -- it cannot also be the free copy.
    # `resolve_structure` records the same-molecule case as a conflict, and
    # this branch deliberately does not fire on it: that is what turned 14
    # host-flanked reads whose self-alignment closes in the host repeat into
    # confident `integrated_reactivatable` calls on the five-species pilot.
    if evidence.free_copy_read_id:
        channels.append("circularity")
        reasons.append(
            f"read {evidence.free_copy_read_id} carries a free copy of this unit, so "
            "the integrated element is releasing free molecules"
        )
        corroborations, conflicts, soft = _activity_support(
            evidence, ACTIVITY_REACTIVATABLE
        )
        channels.extend(soft)
        reasons.extend(corroborations)
        return Verdict(
            ACTIVITY_REACTIVATABLE,
            _apply_support(CONF_REPLICATION_OBSERVED, corroborations, conflicts),
            tuple(reasons),
            tuple(conflicts),
            tuple(dict.fromkeys(channels)),
        )

    if evidence.orf_integrity is None:
        if config.require_orf_for_activity:
            return Verdict(
                ACTIVITY_UNRESOLVED,
                0.0,
                (
                    "ORF integrity was not measured; intact ORFs are necessary for "
                    "reactivation, so neither fossil nor reactivatable can be claimed",
                ),
                (),
                (),
            )
    elif evidence.orf_integrity == ORF_DISRUPTED:
        channels.append("orf_integrity")
        frameshifts = evidence.orf_frameshifts
        stops = evidence.orf_premature_stops
        detail = ""
        if frameshifts is not None or stops is not None:
            detail = f" ({frameshifts or 0} frameshifts, {stops or 0} premature stops)"
        reasons.append(
            f"the viral unit is disrupted{detail}; intact ORFs are necessary for "
            "reactivation, so this is a fossil"
        )
        corroborations, conflicts, soft = _activity_support(evidence, ACTIVITY_SILENCED)
        channels.extend(soft)
        reasons.extend(corroborations)
        return Verdict(
            ACTIVITY_SILENCED,
            _apply_support(CONF_ORF_DISRUPTED, corroborations, conflicts),
            tuple(reasons),
            tuple(conflicts),
            tuple(dict.fromkeys(channels)),
        )
    else:
        channels.append("orf_integrity")
        reasons.append("the viral unit has intact ORFs, so reactivation is not excluded")

    # Intact (or unmeasured, when the requirement is relaxed): the
    # repression channels decide.
    votes: list[tuple[str, str, str]] = []  # (state, channel, reason)
    if evidence.methylation_state == MET_HEAVY:
        votes.append(
            (
                ACTIVITY_SILENCED,
                "methylation_state",
                _methylation_reason(evidence, "heavy read-level 5mC fits silenced integrated material"),
            )
        )
    elif evidence.methylation_state == MET_LOW:
        votes.append(
            (
                ACTIVITY_REACTIVATABLE,
                "methylation_state",
                _methylation_reason(evidence, "low read-level 5mC fits an active, de-repressed locus"),
            )
        )

    if evidence.srna_profile == SRNA_RDDM_24NT:
        votes.append(
            (
                ACTIVITY_SILENCED,
                "srna_profile",
                "a 24 nt small-RNA profile fits RNA-directed DNA methylation of an "
                "integrated element",
            )
        )
    elif evidence.srna_profile == SRNA_ANTIVIRAL_21_22NT:
        votes.append(
            (
                ACTIVITY_REACTIVATABLE,
                "srna_profile",
                "a 21-22 nt small-RNA profile fits an antiviral response to active virus",
            )
        )

    if not votes:
        reasons.append(
            "no repression evidence: neither read-level 5mC nor a small-RNA profile "
            "was informative, so silenced and reactivatable cannot be separated"
        )
        return Verdict(
            ACTIVITY_UNRESOLVED, 0.0, tuple(reasons), (), tuple(dict.fromkeys(channels))
        )

    states = {state for state, _, _ in votes}
    if len(states) > 1:
        conflict = (
            "repression channels disagree: "
            + "; ".join(reason for _, _, reason in votes)
        )
        channels.extend(channel for _, channel, _ in votes)
        return Verdict(
            ACTIVITY_UNRESOLVED,
            0.0,
            tuple(reasons),
            (conflict,),
            tuple(dict.fromkeys(channels)),
        )

    state = votes[0][0]
    channels.extend(channel for _, channel, _ in votes)
    reasons.extend(reason for _, _, reason in votes)
    base = CONF_TWO_ACTIVITY_CHANNELS if len(votes) > 1 else CONF_ONE_ACTIVITY_CHANNEL
    corroborations, conflicts, soft = _activity_support(evidence, state)
    channels.extend(soft)
    reasons.extend(corroborations)
    return Verdict(
        state,
        _apply_support(base, corroborations, conflicts),
        tuple(reasons),
        tuple(conflicts),
        tuple(dict.fromkeys(channels)),
    )


def _methylation_reason(evidence: Evidence, text: str) -> str:
    if evidence.methylation_5mc is None:
        return text
    return f"{text} ({evidence.methylation_5mc:.0%} 5mC)"


def _activity_support(
    evidence: Evidence, state: str
) -> tuple[list[str], list[str], list[str]]:
    """Corroboration for an activity call."""
    corroborations: list[str] = []
    conflicts: list[str] = []
    channels: list[str] = []

    if evidence.inverted_repeat is not None:
        channels.append("inverted_repeat")
        if state == ACTIVITY_REACTIVATABLE and evidence.inverted_repeat == IR_PRESENT:
            corroborations.append(
                "inverted repeats flank the locus, as the recombination model for "
                "endogenous banana streak virus release requires"
            )
        elif state == ACTIVITY_REACTIVATABLE and evidence.inverted_repeat == IR_ABSENT:
            conflicts.append(
                "no inverted repeats at the locus, which the known release mechanism "
                "requires; the route to reactivation is unaccounted for"
            )
        elif state == ACTIVITY_SILENCED and evidence.inverted_repeat == IR_ABSENT:
            corroborations.append("no inverted repeats to support element release")

    if state == ACTIVITY_SILENCED and evidence.presence_absence == PA_FIXED:
        channels.append("presence_absence")
        corroborations.append("fixed across individuals, which fits ancient integration")

    return corroborations, conflicts, channels


# --------------------------------------------------------------------------
# the label
# --------------------------------------------------------------------------


def label_for(structure: str, activity: str) -> str:
    """Collapse the two axes into the published label."""
    if structure == STRUCTURE_FREE:
        return LABEL_EPISOMAL
    if structure == STRUCTURE_INTEGRATED:
        if activity == ACTIVITY_SILENCED:
            return LABEL_INTEGRATED_SILENCED
        if activity == ACTIVITY_REACTIVATABLE:
            return LABEL_INTEGRATED_REACTIVATABLE
    return LABEL_UNRESOLVED


def classify_locus(
    locus: Locus, config: ClassifierConfig = ClassifierConfig()
) -> Classification:
    """Classify one candidate locus.

    The margin filter is *not* applied here: `filter_candidates` does that,
    so that a benchmark can sweep the margin without re-deriving evidence.
    """
    structure = resolve_structure(locus.evidence, config)
    activity = resolve_activity(locus.evidence, structure.state, config)

    if structure.state == STRUCTURE_FREE:
        # A free molecule's activity is definitional, so it inherits the
        # confidence of the structural demonstration rather than claiming
        # independent support.
        activity = replace(activity, confidence=structure.confidence)

    label = label_for(structure.state, activity.state)
    if label == LABEL_UNRESOLVED:
        confidence = 0.0
    elif structure.state == STRUCTURE_FREE:
        confidence = structure.confidence
    else:
        # A chain is as strong as its weakest link: the label asserts both axes.
        confidence = min(structure.confidence, activity.confidence)

    reasons = structure.reasons + activity.reasons
    conflicts = structure.conflicts + activity.conflicts
    channels = tuple(dict.fromkeys(structure.channels + activity.channels))

    return Classification(
        locus=locus,
        structure=structure,
        activity=activity,
        label=label,
        confidence=confidence,
        reasons=reasons,
        conflicts=conflicts,
        channels_used=channels,
    )


def filter_candidates(
    loci: Iterable[Locus], min_margin: float = DEFAULT_MIN_MARGIN
) -> tuple[list[Locus], list[Locus]]:
    """Split loci into those that beat the decoy margin and those that do not.

    A candidate must beat its best decoy hit by ``min_margin`` bits before
    it is classified at all.  This is the specificity gate: the host
    sequences that mimic viral hallmarks — LTR retrotransposon and
    Metaviridae reverse transcriptases, helitron HUH endonucleases,
    Polinton capsid and packaging genes — are rejected here, not argued
    about later.
    """
    kept: list[Locus] = []
    rejected: list[Locus] = []
    for locus in loci:
        (kept if locus.margin >= min_margin else rejected).append(locus)
    return kept, rejected


def classify_loci(
    loci: Iterable[Locus], config: ClassifierConfig = ClassifierConfig()
) -> tuple[list[Classification], list[Locus]]:
    """Filter on the decoy margin, then classify what survives.

    Returns the classifications and the loci the margin filter rejected.
    """
    kept, rejected = filter_candidates(loci, config.min_margin)
    return [classify_locus(locus, config) for locus in kept], rejected
