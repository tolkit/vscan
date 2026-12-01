"""Data contracts for the `vscan` DNA-virus locus classifier.

The pilot moves three tab-separated tables between its stages:

``candidates.tsv``
    One row per candidate viral locus: where it is, the profile hit that
    found it, the best competing decoy hit, and the eight evidence
    channels.  Written by the workflow, read by ``vscan-classify``.
``calls.tsv``
    One row per classified locus: the structural call, the activity call,
    the label the two imply, a confidence and the reasons behind it.
``truth.tsv``
    One row per labelled locus in the benchmark truth set.

The vocabulary is deliberately small, and it is split across two axes
because the two are decided by different evidence:

*structure*
    ``integrated`` / ``free`` / ``unresolved``.  Decided **only** by
    host-flanking context and read circularity.  See `classify`.
*activity*
    ``silenced`` / ``reactivatable`` / ``active`` / ``unresolved``.

The published label is whatever the pair implies, with ``unresolved``
whenever either axis is open.  A record always carries both axes, so a
locus that is demonstrably integrated but whose activity cannot be
settled still reports ``structure=integrated`` rather than vanishing
into an undifferentiated "unknown" bucket.
"""

from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field, fields
from typing import Any, Iterable, Iterator, Sequence

# --------------------------------------------------------------------------
# labels
# --------------------------------------------------------------------------

#: An integrated element with no evidence that it can reactivate: a fossil.
LABEL_INTEGRATED_SILENCED = "integrated_silenced"
#: An integrated element intact enough, and de-repressed enough, to release virus.
LABEL_INTEGRATED_REACTIVATABLE = "integrated_reactivatable"
#: A free, replicating viral molecule.
LABEL_EPISOMAL = "episomal"
#: Structure or activity could not be settled on the evidence present.
LABEL_UNRESOLVED = "unresolved"
#: Truth-set only: a host sequence that mimics a viral hallmark and must not be called.
LABEL_DECOY = "decoy"

#: The three labels the classifier is scored on.
SCORED_LABELS: tuple[str, ...] = (
    LABEL_INTEGRATED_SILENCED,
    LABEL_INTEGRATED_REACTIVATABLE,
    LABEL_EPISOMAL,
)
#: Everything the classifier may emit.
CALL_LABELS: tuple[str, ...] = SCORED_LABELS + (LABEL_UNRESOLVED,)
#: Everything the truth set may assert.
TRUTH_LABELS: tuple[str, ...] = SCORED_LABELS + (LABEL_DECOY,)

STRUCTURE_INTEGRATED = "integrated"
STRUCTURE_FREE = "free"
STRUCTURE_UNRESOLVED = "unresolved"
STRUCTURES: tuple[str, ...] = (
    STRUCTURE_INTEGRATED,
    STRUCTURE_FREE,
    STRUCTURE_UNRESOLVED,
)

ACTIVITY_SILENCED = "silenced"
ACTIVITY_REACTIVATABLE = "reactivatable"
ACTIVITY_ACTIVE = "active"
ACTIVITY_UNRESOLVED = "unresolved"
ACTIVITIES: tuple[str, ...] = (
    ACTIVITY_SILENCED,
    ACTIVITY_REACTIVATABLE,
    ACTIVITY_ACTIVE,
    ACTIVITY_UNRESOLVED,
)

#: Baltimore classes the profile library covers.  I: large dsDNA viruses;
#: II: single-stranded DNA viruses (CRESS and friends); VII: pararetroviruses.
BALTIMORE_CLASSES: tuple[str, ...] = ("I", "II", "VII")

#: Which arm of the pipeline a locus came from.  ``assembly`` repeats what
#: published surveys do; ``read`` is the arm that can still see sequence the
#: assembly process curated away.
ARMS: tuple[str, ...] = ("assembly", "read")

#: Plausible genome length per Baltimore class, in bp, generous at both ends.
#: A circular or concatemeric read implies a repeat period, and that period is
#: the length of the molecule being claimed — so it has to be a length the
#: claimed virus can have.  Without this check a 344 bp satellite period inside
#: a 15 kb read reports "30 tandem copies" of a caulimovirid, which is
#: arithmetically true and biologically impossible; the pilot produced two.
#:
#: I: nucleocytoplasmic large DNA viruses, 100 kb to 2.5 Mb, which cannot
#: close inside a HiFi read at all, so the same test refuses them.
#: II: CRESS and friends — Nanoviridae segments ~1 kb, Circoviridae 1.7-2.1 kb,
#: Genomoviridae ~2.2 kb, Geminiviridae 2.5-3.1 kb, Smacoviridae 2.3-2.9 kb.
#: VII: Caulimoviridae, 7.2-9.8 kb.
VIRAL_UNIT_BP: dict[str, tuple[int, int]] = {
    "I": (100_000, 2_500_000),
    "II": (800, 4_500),
    "VII": (6_000, 11_000),
}


def unit_length_fits_class(baltimore_class: str | None, unit_bp: int | None) -> bool | None:
    """Can a virus of this class have a genome this long?

    ``None`` when the question cannot be asked — an unknown class or an
    unmeasured period — which is different from ``False``, a measured period
    that no virus of that class could have.
    """
    if not baltimore_class or unit_bp is None:
        return None
    bounds = VIRAL_UNIT_BP.get(baltimore_class)
    if bounds is None:
        return None
    return bounds[0] <= unit_bp <= bounds[1]

# --------------------------------------------------------------------------
# evidence channel states
# --------------------------------------------------------------------------

# 1. host sequence flanking the viral segment within one read
FLANK_BOTH = "both_flanks"
FLANK_ONE = "one_flank"
FLANK_NONE = "no_flank"
FLANK_STATES: tuple[str, ...] = (FLANK_BOTH, FLANK_ONE, FLANK_NONE)

# 2. circular or head-to-tail concatemeric read
CIRC_CONCATEMER = "concatemer"
CIRC_CIRCULAR = "circular"
CIRC_LINEAR = "linear"
CIRC_STATES: tuple[str, ...] = (CIRC_CONCATEMER, CIRC_CIRCULAR, CIRC_LINEAR)

# 3. coverage at the locus against the host genome median
COV_HOST_LIKE = "host_like"
COV_DECOUPLED = "decoupled"
COV_STATES: tuple[str, ...] = (COV_HOST_LIKE, COV_DECOUPLED)

# 4. ORF integrity across the viral unit
ORF_INTACT = "intact"
ORF_DISRUPTED = "disrupted"
ORF_STATES: tuple[str, ...] = (ORF_INTACT, ORF_DISRUPTED)

# 5. inverted repeat structure at the locus
IR_PRESENT = "present"
IR_ABSENT = "absent"
IR_STATES: tuple[str, ...] = (IR_PRESENT, IR_ABSENT)

# 6. read-level 5mC at the locus
MET_HEAVY = "heavy"
MET_INTERMEDIATE = "intermediate"
MET_LOW = "low"
MET_STATES: tuple[str, ...] = (MET_HEAVY, MET_INTERMEDIATE, MET_LOW)

# 7. presence or absence across individuals of one species
PA_FIXED = "fixed"
PA_SEGREGATING = "segregating"
PA_STATES: tuple[str, ...] = (PA_FIXED, PA_SEGREGATING)

# 8. 21-24 nt small RNA profile at the locus
SRNA_RDDM_24NT = "rddm_24nt"
SRNA_ANTIVIRAL_21_22NT = "antiviral_21_22nt"
SRNA_NONE = "none"
SRNA_STATES: tuple[str, ...] = (SRNA_RDDM_24NT, SRNA_ANTIVIRAL_21_22NT, SRNA_NONE)

#: Channel name -> the states it may take.  ``None`` (an empty cell) always
#: means "no data for this channel", which is distinct from a negative state:
#: ``no_flank`` says we looked and found no host flank, while an empty cell
#: says we never looked.
CHANNEL_STATES: dict[str, tuple[str, ...]] = {
    "host_flank": FLANK_STATES,
    "circularity": CIRC_STATES,
    "coverage_state": COV_STATES,
    "orf_integrity": ORF_STATES,
    "inverted_repeat": IR_STATES,
    "methylation_state": MET_STATES,
    "presence_absence": PA_STATES,
    "srna_profile": SRNA_STATES,
}

#: The two channels allowed to settle the structural axis.  Named here
#: because the restriction is the point: coverage, methylation, ORF
#: integrity and the rest are corroboration, never a verdict.
STRUCTURAL_CHANNELS: tuple[str, ...] = ("host_flank", "circularity")


class SchemaError(ValueError):
    """A row does not satisfy the contract."""


# --------------------------------------------------------------------------
# evidence
# --------------------------------------------------------------------------


@dataclass
class Evidence:
    """The eight evidence channels for one locus.

    Each channel carries a *state* the classifier reasons over, and the
    numeric channels additionally carry the raw measurement so the call is
    auditable from the table alone.  ``None`` means the channel was not
    measured.
    """

    # 1. align the read to the host assembly; host match required on both flanks
    host_flank: str | None = None
    host_flank_bp_left: int | None = None
    host_flank_bp_right: int | None = None

    # 2. self-alignment of the read; tandem repeats of one unit
    circularity: str | None = None
    tandem_copies: float | None = None
    #: The repeat period the self-alignment implies, in bp: the length of the
    #: molecule a `circular` or `concatemer` verdict is claiming.  Written out
    #: so the claim can be checked against `VIRAL_UNIT_BP` by eye as well as
    #: by `unit_length_fits_class`.
    tandem_unit_bp: int | None = None
    #: The id of a *different* read carrying a free copy of this unit.  A
    #: free copy alongside an integrated one is the endogenous banana streak
    #: virus case, and it cannot be shown by the molecule that carries the
    #: host junctions: one molecule is either free or integrated.  No process
    #: computes this yet, so it is always unmeasured; see `src/classify/README.md`.
    free_copy_read_id: str | None = None

    # 3. depth of mapped HiFi reads against the host genome median
    coverage_state: str | None = None
    coverage_ratio: float | None = None

    # 4. ORF prediction plus reference alignment
    orf_integrity: str | None = None
    orf_frameshifts: int | None = None
    orf_premature_stops: int | None = None
    orf_coverage: float | None = None

    # 5. repeat annotation of the flanking sequence
    inverted_repeat: str | None = None

    # 6. MM and ML tags in the HiFi BAM, summarised with pb-CpG-tools
    methylation_state: str | None = None
    methylation_5mc: float | None = None

    # 7. genotype the locus across the sampled plants
    presence_absence: str | None = None
    individuals_present: int | None = None
    individuals_tested: int | None = None

    # 8. sRNA-seq, or public RNA-seq from the same individual
    srna_profile: str | None = None
    srna_24nt_fraction: float | None = None

    def validate(self) -> None:
        """Raise `SchemaError` if any channel holds a state it cannot take."""
        for channel, allowed in CHANNEL_STATES.items():
            value = getattr(self, channel)
            if value is not None and value not in allowed:
                raise SchemaError(
                    f"channel {channel!r} cannot be {value!r}; "
                    f"expected one of {', '.join(allowed)} or an empty cell"
                )

    @property
    def measured_channels(self) -> tuple[str, ...]:
        """The channels that carry a state, in table order."""
        return tuple(c for c in CHANNEL_STATES if getattr(self, c) is not None)

    @property
    def has_structural_evidence(self) -> bool:
        """True when at least one channel that may settle structure is informative.

        A measured-but-negative structural channel (``no_flank``,
        ``linear``) is not informative on its own: it excludes one
        possibility without establishing the other.
        """
        return (
            self.host_flank == FLANK_BOTH
            or self.circularity in (CIRC_CONCATEMER, CIRC_CIRCULAR)
        )


# --------------------------------------------------------------------------
# loci
# --------------------------------------------------------------------------


@dataclass
class Locus:
    """A candidate viral locus, as the workflow hands it to the classifier."""

    locus_id: str
    sample_id: str = ""
    species: str = ""
    taxid: str = ""
    assembly_accession: str = ""
    arm: str = ""
    seq_id: str = ""
    start: int | None = None
    end: int | None = None
    strand: str = ""
    baltimore_class: str = ""
    profile_id: str = ""
    profile_bitscore: float | None = None
    profile_evalue: float | None = None
    decoy_id: str = ""
    decoy_family: str = ""
    decoy_bitscore: float | None = None
    evidence: Evidence = field(default_factory=Evidence)

    @property
    def margin(self) -> float:
        """Profile bit score minus the best competing decoy bit score.

        A locus with no decoy hit at all scores its full profile bit score:
        nothing in the host mimics it.  A locus with no profile hit scores
        ``-inf`` and can never survive a filter, which is the intended
        behaviour for a row the hallmark search never supported.
        """
        if self.profile_bitscore is None:
            return float("-inf")
        return self.profile_bitscore - (self.decoy_bitscore or 0.0)

    @property
    def length(self) -> int | None:
        if self.start is None or self.end is None:
            return None
        return abs(self.end - self.start)

    def validate(self) -> None:
        if not self.locus_id:
            raise SchemaError("locus_id is required")
        if self.baltimore_class and self.baltimore_class not in BALTIMORE_CLASSES:
            raise SchemaError(
                f"baltimore_class {self.baltimore_class!r} is not one of "
                f"{', '.join(BALTIMORE_CLASSES)}"
            )
        if self.arm and self.arm not in ARMS:
            raise SchemaError(f"arm {self.arm!r} is not one of {', '.join(ARMS)}")
        self.evidence.validate()


@dataclass
class Call:
    """The classifier's verdict on one locus."""

    locus_id: str
    label: str
    structure: str
    activity: str
    confidence: float
    structure_confidence: float
    activity_confidence: float
    margin: float
    baltimore_class: str = ""
    sample_id: str = ""
    species: str = ""
    arm: str = ""
    channels_used: tuple[str, ...] = ()
    conflicts: tuple[str, ...] = ()
    reasons: tuple[str, ...] = ()

    def validate(self) -> None:
        if self.label not in CALL_LABELS:
            raise SchemaError(f"label {self.label!r} is not one of {', '.join(CALL_LABELS)}")
        if self.structure not in STRUCTURES:
            raise SchemaError(f"structure {self.structure!r} is not valid")
        if self.activity not in ACTIVITIES:
            raise SchemaError(f"activity {self.activity!r} is not valid")

    @property
    def resolved(self) -> bool:
        return self.label != LABEL_UNRESOLVED


@dataclass
class TruthLocus:
    """A labelled locus in the benchmark truth set."""

    locus_id: str
    label: str
    species: str = ""
    taxid: str = ""
    accession: str = ""
    seq_id: str = ""
    start: int | None = None
    end: int | None = None
    baltimore_class: str = ""
    decoy_family: str = ""
    source: str = ""
    citation: str = ""
    curator: str = ""
    date_added: str = ""
    notes: str = ""

    def validate(self) -> None:
        if not self.locus_id:
            raise SchemaError("locus_id is required")
        if self.label not in TRUTH_LABELS:
            raise SchemaError(
                f"label {self.label!r} is not one of {', '.join(TRUTH_LABELS)}"
            )
        if self.label == LABEL_DECOY and not self.decoy_family:
            raise SchemaError(f"{self.locus_id}: a decoy row must name its decoy_family")
        if self.baltimore_class and self.baltimore_class not in BALTIMORE_CLASSES:
            raise SchemaError(
                f"{self.locus_id}: baltimore_class {self.baltimore_class!r} is not valid"
            )


# --------------------------------------------------------------------------
# tab-separated IO
# --------------------------------------------------------------------------

LOCUS_COLUMNS: tuple[str, ...] = (
    "locus_id",
    "sample_id",
    "species",
    "taxid",
    "assembly_accession",
    "arm",
    "seq_id",
    "start",
    "end",
    "strand",
    "baltimore_class",
    "profile_id",
    "profile_bitscore",
    "profile_evalue",
    "decoy_id",
    "decoy_family",
    "decoy_bitscore",
    # evidence
    "host_flank",
    "host_flank_bp_left",
    "host_flank_bp_right",
    "circularity",
    "tandem_copies",
    "tandem_unit_bp",
    "free_copy_read_id",
    "coverage_state",
    "coverage_ratio",
    "orf_integrity",
    "orf_frameshifts",
    "orf_premature_stops",
    "orf_coverage",
    "inverted_repeat",
    "methylation_state",
    "methylation_5mc",
    "presence_absence",
    "individuals_present",
    "individuals_tested",
    "srna_profile",
    "srna_24nt_fraction",
)

CALL_COLUMNS: tuple[str, ...] = (
    "locus_id",
    "label",
    "structure",
    "activity",
    "confidence",
    "structure_confidence",
    "activity_confidence",
    "margin",
    "baltimore_class",
    "sample_id",
    "species",
    "arm",
    "channels_used",
    "conflicts",
    "reasons",
)

TRUTH_COLUMNS: tuple[str, ...] = (
    "locus_id",
    "label",
    "species",
    "taxid",
    "accession",
    "seq_id",
    "start",
    "end",
    "baltimore_class",
    "decoy_family",
    "source",
    "citation",
    "curator",
    "date_added",
    "notes",
)

_EVIDENCE_FIELDS = frozenset(f.name for f in fields(Evidence))
_INT_FIELDS = frozenset(
    {
        "start",
        "end",
        "host_flank_bp_left",
        "host_flank_bp_right",
        "tandem_unit_bp",
        "orf_frameshifts",
        "orf_premature_stops",
        "individuals_present",
        "individuals_tested",
    }
)
_FLOAT_FIELDS = frozenset(
    {
        "profile_bitscore",
        "profile_evalue",
        "decoy_bitscore",
        "tandem_copies",
        "coverage_ratio",
        "orf_coverage",
        "methylation_5mc",
        "srna_24nt_fraction",
        "confidence",
        "structure_confidence",
        "activity_confidence",
        "margin",
    }
)
_LIST_FIELDS = frozenset({"channels_used", "conflicts", "reasons"})

#: Separator for the multi-valued columns (``reasons`` and friends).  Semicolons
#: because reason text contains commas and spaces.
LIST_SEP = "; "


def _coerce(name: str, raw: str) -> Any:
    text = (raw or "").strip()
    if name in _LIST_FIELDS:
        return tuple(p.strip() for p in text.split(";") if p.strip())
    if text == "" or text.upper() in {"NA", "N/A", "."}:
        return None
    if name in _INT_FIELDS:
        try:
            return int(float(text))
        except ValueError as exc:
            raise SchemaError(f"{name}: {text!r} is not an integer") from exc
    if name in _FLOAT_FIELDS:
        try:
            return float(text)
        except ValueError as exc:
            raise SchemaError(f"{name}: {text!r} is not a number") from exc
    return text


def _render(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, (tuple, list)):
        return LIST_SEP.join(str(v) for v in value)
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if value != value:  # NaN
            return ""
        if value in (float("inf"), float("-inf")):
            return "inf" if value > 0 else "-inf"
        return f"{value:.6g}"
    return str(value)


def _string_fields(cls: type) -> frozenset[str]:
    return frozenset(
        f.name for f in fields(cls) if f.default == "" and f.name not in _LIST_FIELDS
    )


_LOCUS_STRINGS = _string_fields(Locus)
_TRUTH_STRINGS = _string_fields(TruthLocus)


def locus_from_row(row: dict[str, str]) -> Locus:
    """Build a `Locus` (with its `Evidence`) from one TSV row."""
    if "locus_id" not in row:
        raise SchemaError("candidate table needs a locus_id column")
    locus_kwargs: dict[str, Any] = {}
    evidence_kwargs: dict[str, Any] = {}
    for name, raw in row.items():
        if name is None or name not in LOCUS_COLUMNS:
            continue
        value = _coerce(name, raw)
        if name in _EVIDENCE_FIELDS:
            evidence_kwargs[name] = value
        else:
            if value is None and name in _LOCUS_STRINGS:
                value = ""
            locus_kwargs[name] = value
    locus = Locus(evidence=Evidence(**evidence_kwargs), **locus_kwargs)
    locus.validate()
    return locus


def locus_to_row(locus: Locus) -> dict[str, str]:
    row: dict[str, str] = {}
    for name in LOCUS_COLUMNS:
        if name in _EVIDENCE_FIELDS:
            row[name] = _render(getattr(locus.evidence, name))
        else:
            row[name] = _render(getattr(locus, name))
    return row


def call_to_row(call: Call) -> dict[str, str]:
    return {name: _render(getattr(call, name)) for name in CALL_COLUMNS}


def call_from_row(row: dict[str, str]) -> Call:
    kwargs: dict[str, Any] = {}
    for name in CALL_COLUMNS:
        if name not in row:
            continue
        value = _coerce(name, row[name])
        if value is None and name in {"baltimore_class", "sample_id", "species", "arm"}:
            value = ""
        kwargs[name] = value
    for required, default in (
        ("confidence", 0.0),
        ("structure_confidence", 0.0),
        ("activity_confidence", 0.0),
        ("margin", 0.0),
    ):
        if kwargs.get(required) is None:
            kwargs[required] = default
    call = Call(**kwargs)
    call.validate()
    return call


def truth_from_row(row: dict[str, str]) -> TruthLocus:
    kwargs: dict[str, Any] = {}
    for name in TRUTH_COLUMNS:
        if name not in row:
            continue
        value = _coerce(name, row[name])
        if value is None and name in _TRUTH_STRINGS:
            value = ""
        kwargs[name] = value
    truth = TruthLocus(**kwargs)
    truth.validate()
    return truth


def truth_to_row(truth: TruthLocus) -> dict[str, str]:
    return {name: _render(getattr(truth, name)) for name in TRUTH_COLUMNS}


def read_tsv(path_or_handle: Any) -> Iterator[dict[str, str]]:
    """Yield rows of a TSV as dicts, skipping blank and ``#`` comment lines."""
    handle, needs_close = _open_read(path_or_handle)
    try:
        lines = (line for line in handle if line.strip() and not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t")
        if reader.fieldnames is None:
            return
        for row in reader:
            yield {(k or ""): (v if v is not None else "") for k, v in row.items()}
    finally:
        if needs_close:
            handle.close()


def write_tsv(
    path_or_handle: Any, columns: Sequence[str], rows: Iterable[dict[str, str]]
) -> int:
    """Write ``rows`` as a TSV with ``columns`` as the header.  Returns the row count."""
    handle, needs_close = _open_write(path_or_handle)
    try:
        writer = csv.DictWriter(
            handle, fieldnames=list(columns), delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        count = 0
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in columns})
            count += 1
        return count
    finally:
        if needs_close:
            handle.close()


def read_loci(path_or_handle: Any) -> list[Locus]:
    return [locus_from_row(row) for row in read_tsv(path_or_handle)]


def read_calls(path_or_handle: Any) -> list[Call]:
    return [call_from_row(row) for row in read_tsv(path_or_handle)]


def read_truth(path_or_handle: Any) -> list[TruthLocus]:
    truth = [truth_from_row(row) for row in read_tsv(path_or_handle)]
    seen: set[str] = set()
    for row in truth:
        if row.locus_id in seen:
            raise SchemaError(f"duplicate locus_id in truth set: {row.locus_id}")
        seen.add(row.locus_id)
    return truth


def _open_read(path_or_handle: Any) -> tuple[Any, bool]:
    if hasattr(path_or_handle, "read"):
        return path_or_handle, False
    if str(path_or_handle) == "-":
        import sys

        return sys.stdin, False
    return open(path_or_handle, "r", newline="", encoding="utf-8"), True


def _open_write(path_or_handle: Any) -> tuple[Any, bool]:
    if hasattr(path_or_handle, "write"):
        return path_or_handle, False
    if str(path_or_handle) == "-":
        import sys

        return sys.stdout, False
    return open(path_or_handle, "w", newline="", encoding="utf-8"), True


def loci_to_tsv_string(loci: Iterable[Locus]) -> str:
    """Render loci as a TSV string.  Handy in tests and for ``--dry-run``."""
    buffer = io.StringIO()
    write_tsv(buffer, LOCUS_COLUMNS, (locus_to_row(locus) for locus in loci))
    return buffer.getvalue()
