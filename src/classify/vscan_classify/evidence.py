"""Turn tool output into the eight evidence channels.

The classifier reasons over channel *states* (``both_flanks``,
``concatemer``, ``heavy``, ...).  This module is where raw measurements
become states, and it is deliberately the only place that happens: every
numeric cutoff in the pilot lives in `Thresholds`, so the whole panel can
be re-derived with one changed number and the provenance of a call is
readable from a single table.

Input formats, all as the tools emit them:

``--hits`` / ``--decoys``
    ``hmmsearch --domtblout`` against the profile and decoy libraries.
    The search runs on predicted proteins, so one candidate locus is one
    ORF with a hallmark hit, and the competing decoy hit is the best
    decoy hit **on that same ORF** — which is the comparison the
    bit-score margin is meant to be.
``--orf-faa`` / ``--orf-map``
    Where each ORF sits on its parent read or contig.  Prodigal's own
    FASTA headers carry this, so the ``.faa`` can be read directly.
``--flanks``
    Reads or contigs mapped to the host assembly, minimap2 PAF.
``--self-align``
    Reads aligned against themselves, minimap2 PAF, for circularity and
    head-to-tail concatemers.
``--depth`` / ``--host-median``
    ``samtools depth`` over the candidate loci, against the host genome
    median depth.
``--orfs``, ``--repeats``, ``--methyl``, ``--genotype``, ``--srna``
    The remaining channels; see each parser for its columns.

Every input but ``--hits`` is optional.  A channel with no input is left
empty, which the classifier reads as "not measured" and which is
different from a measured negative.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Iterable, Iterator, NamedTuple, Sequence

from .schema import (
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
    Evidence,
    Locus,
    SchemaError,
    read_tsv,
    unit_length_fits_class,
)


@dataclass(frozen=True)
class Thresholds:
    """Every numeric cutoff that turns a measurement into a channel state.

    The defaults are starting points, not results.  The benchmark sweeps
    the bit-score margin; the rest should be revisited once the truth set
    is scored, and the values that were actually used belong in the
    methods text.
    """

    # --- host flanking context -------------------------------------------
    #: Host alignment required on each side of the viral segment, in bp.
    min_flank_bp: int = 200
    #: How far a flanking alignment may start from the edge of the viral
    #: segment before it stops counting as flanking that segment.
    max_flank_gap_bp: int = 500

    # --- circularity ------------------------------------------------------
    #: Tandem copies of one unit needed before a read counts as concatemeric.
    min_tandem_copies: float = 1.8
    #: Shortest self-alignment taken seriously, in bp.
    min_self_align_bp: int = 300
    #: How much two candidate unit lengths may differ and still be one unit.
    unit_length_tolerance: float = 0.1
    #: Fraction of the read the tandem array must account for before the read
    #: counts as concatemeric.  A rolling-circle concatemer IS the molecule:
    #: the array runs end to end, give or take the partial copies at the two
    #: ends.  Without this, a 694 bp local repeat at a 511 bp offset inside a
    #: 13.5 kb read reports "2.36 tandem copies" -- arithmetically true of the
    #: 1.2 kb it covers, and no evidence at all about the read it came from.
    min_tandem_span_fraction: float = 0.5

    # --- coverage ---------------------------------------------------------
    #: Coverage within this fraction of 1x or 0.5x of the host median counts
    #: as host-like.  0.5x is there for a heterozygous insertion.
    coverage_tolerance: float = 0.35
    #: Loci with less than this depth are not scored on coverage at all.
    min_coverage_depth: float = 3.0

    # --- ORF integrity ----------------------------------------------------
    #: Fraction of the reference unit the ORFs must cover to count as intact.
    min_orf_coverage: float = 0.8
    #: Frameshifts and premature stops tolerated in an intact unit.
    max_frameshifts: int = 0
    max_premature_stops: int = 0

    # --- 5mC --------------------------------------------------------------
    #: Mean 5mC fraction at or above this is heavy methylation.
    heavy_5mc: float = 0.60
    #: At or below this is low methylation.  Between the two is intermediate,
    #: which votes for nothing.
    low_5mc: float = 0.20
    #: CpG sites needed before the locus is scored on methylation.
    min_cpg_sites: int = 5

    # --- presence/absence across individuals ------------------------------
    #: Individuals that must be genotyped before fixed/segregating is claimed.
    min_individuals: int = 3

    # --- small RNA --------------------------------------------------------
    #: 24 nt fraction at or above this fits RNA-directed DNA methylation.
    rddm_24nt_fraction: float = 0.60
    #: At or below this fits a 21-22 nt antiviral response.
    antiviral_24nt_fraction: float = 0.35
    #: Small RNA reads needed before the locus is scored at all.
    min_srna_reads: int = 50

    # --- inverted repeats -------------------------------------------------
    min_inverted_repeat_bp: int = 50


DEFAULT_THRESHOLDS = Thresholds()


# --------------------------------------------------------------------------
# state calling
# --------------------------------------------------------------------------


def coverage_state(
    ratio: float | None, thresholds: Thresholds = DEFAULT_THRESHOLDS
) -> str | None:
    """Host-like (~1x or ~0.5x of the host median) or decoupled from it."""
    if ratio is None or not math.isfinite(ratio):
        return None
    tol = thresholds.coverage_tolerance
    for expected in (1.0, 0.5):
        if abs(ratio - expected) <= tol * expected:
            return COV_HOST_LIKE
    return COV_DECOUPLED


def methylation_state(
    fraction: float | None,
    n_sites: int | None = None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> str | None:
    if fraction is None or not math.isfinite(fraction):
        return None
    if n_sites is not None and n_sites < thresholds.min_cpg_sites:
        return None
    if fraction >= thresholds.heavy_5mc:
        return MET_HEAVY
    if fraction <= thresholds.low_5mc:
        return MET_LOW
    return MET_INTERMEDIATE


def orf_state(
    frameshifts: int | None = None,
    premature_stops: int | None = None,
    orf_coverage: float | None = None,
    partial: str | None = None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> str | None:
    """Intact or disrupted across the viral unit.

    ``partial`` is prodigal's flag: anything other than ``00`` means the
    ORF ran off the end of the sequence, which disrupts the unit as
    observed even if the element itself is whole.
    """
    if (
        frameshifts is None
        and premature_stops is None
        and orf_coverage is None
        and partial is None
    ):
        return None
    if partial is not None and partial not in ("00", ""):
        return ORF_DISRUPTED
    if frameshifts is not None and frameshifts > thresholds.max_frameshifts:
        return ORF_DISRUPTED
    if premature_stops is not None and premature_stops > thresholds.max_premature_stops:
        return ORF_DISRUPTED
    if orf_coverage is not None and orf_coverage < thresholds.min_orf_coverage:
        return ORF_DISRUPTED
    return ORF_INTACT


def presence_absence_state(
    present: int | None,
    tested: int | None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> str | None:
    if present is None or tested is None or tested < thresholds.min_individuals:
        return None
    return PA_FIXED if present >= tested else PA_SEGREGATING


def srna_state(
    reads_21_22nt: int | None,
    reads_24nt: int | None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> tuple[str | None, float | None]:
    """Return the small-RNA state and the 24 nt fraction behind it."""
    if reads_21_22nt is None and reads_24nt is None:
        return None, None
    n21 = reads_21_22nt or 0
    n24 = reads_24nt or 0
    total = n21 + n24
    if total < thresholds.min_srna_reads:
        return None, None
    fraction = n24 / total
    if fraction >= thresholds.rddm_24nt_fraction:
        return SRNA_RDDM_24NT, fraction
    if fraction <= thresholds.antiviral_24nt_fraction:
        return SRNA_ANTIVIRAL_21_22NT, fraction
    return SRNA_NONE, fraction


def inverted_repeat_state(
    repeat_bp: int | None, thresholds: Thresholds = DEFAULT_THRESHOLDS
) -> str | None:
    if repeat_bp is None:
        return None
    return IR_PRESENT if repeat_bp >= thresholds.min_inverted_repeat_bp else IR_ABSENT


# --------------------------------------------------------------------------
# hmmsearch --domtblout
# --------------------------------------------------------------------------


@dataclass
class DomainHit:
    """One row of ``hmmsearch --domtblout``."""

    target: str
    target_len: int
    query: str
    query_accession: str
    full_evalue: float
    full_bitscore: float
    domain_bitscore: float
    target_start: int
    target_end: int

    @property
    def span(self) -> int:
        return abs(self.target_end - self.target_start) + 1


def parse_domtblout(path_or_handle: object) -> Iterator[DomainHit]:
    """Parse ``hmmsearch --domtblout``: whitespace-separated, ``#`` comments.

    The locus score is the **full-sequence** bit score (column 8), because
    that is the number the profile and the decoy are compared on for the
    same ORF.  Env coordinates (columns 20-21) give the span on the target.
    """
    handle, needs_close = _open(path_or_handle)
    try:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 22:
                raise SchemaError(
                    f"domtblout row has {len(parts)} fields, expected at least 22: "
                    f"{line[:120]!r}"
                )
            yield DomainHit(
                target=parts[0],
                target_len=int(parts[2]),
                query=parts[3],
                query_accession=parts[4],
                full_evalue=float(parts[6]),
                full_bitscore=float(parts[7]),
                domain_bitscore=float(parts[13]),
                target_start=int(parts[19]),
                target_end=int(parts[20]),
            )
    finally:
        if needs_close:
            handle.close()


def best_hit_per_target(hits: Iterable[DomainHit]) -> dict[str, DomainHit]:
    """Keep the highest-scoring hit for each target sequence."""
    best: dict[str, DomainHit] = {}
    for hit in hits:
        current = best.get(hit.target)
        if current is None or hit.full_bitscore > current.full_bitscore:
            best[hit.target] = hit
    return best


# --------------------------------------------------------------------------
# where each ORF sits
# --------------------------------------------------------------------------


@dataclass
class OrfLocation:
    """An ORF's position on its parent read or contig."""

    orf_id: str
    seq_id: str
    start: int
    end: int
    strand: str = ""
    partial: str | None = None


_PRODIGAL_HEADER = re.compile(
    r"^>(?P<orf>\S+)\s+#\s+(?P<start>\d+)\s+#\s+(?P<end>\d+)\s+#\s+(?P<strand>-?1)\s+#\s*(?P<attrs>.*)$"
)
_TRAILING_INDEX = re.compile(r"_\d+$")


def parse_prodigal_faa(path_or_handle: object) -> dict[str, OrfLocation]:
    """Read ORF positions straight out of prodigal's protein FASTA headers.

    Prodigal writes ``>seqid_3 # 1234 # 2345 # 1 # ID=1_3;partial=00;...``,
    which carries the parent sequence, the nucleotide span, the strand and
    whether the ORF is truncated.
    """
    locations: dict[str, OrfLocation] = {}
    handle, needs_close = _open(path_or_handle)
    try:
        for line in handle:
            if not line.startswith(">"):
                continue
            match = _PRODIGAL_HEADER.match(line.strip())
            if match is None:
                # A plain ``>name`` header: keep the ORF, lose the coordinates.
                orf_id = line[1:].split()[0]
                locations[orf_id] = OrfLocation(
                    orf_id=orf_id, seq_id=_parent_seq_id(orf_id), start=0, end=0
                )
                continue
            attrs = dict(
                part.split("=", 1)
                for part in match.group("attrs").split(";")
                if "=" in part
            )
            orf_id = match.group("orf")
            locations[orf_id] = OrfLocation(
                orf_id=orf_id,
                seq_id=_parent_seq_id(orf_id),
                start=int(match.group("start")),
                end=int(match.group("end")),
                strand="+" if match.group("strand") == "1" else "-",
                partial=attrs.get("partial"),
            )
    finally:
        if needs_close:
            handle.close()
    return locations


def parse_orf_map(path_or_handle: object) -> dict[str, OrfLocation]:
    """Read ORF positions from a TSV.

    Columns: ``orf_id``, ``seq_id``, ``start``, ``end``, and optionally
    ``strand`` and ``partial``.
    """
    locations: dict[str, OrfLocation] = {}
    for row in read_tsv(path_or_handle):
        orf_id = row.get("orf_id", "").strip()
        if not orf_id:
            continue
        locations[orf_id] = OrfLocation(
            orf_id=orf_id,
            seq_id=row.get("seq_id", "").strip() or _parent_seq_id(orf_id),
            start=int(row.get("start") or 0),
            end=int(row.get("end") or 0),
            strand=row.get("strand", "").strip(),
            partial=(row.get("partial") or "").strip() or None,
        )
    return locations


def _parent_seq_id(orf_id: str) -> str:
    """Strip prodigal's ``_N`` ORF index to recover the parent sequence name."""
    return _TRAILING_INDEX.sub("", orf_id)


# --------------------------------------------------------------------------
# PAF: host flanks and circularity
# --------------------------------------------------------------------------


@dataclass
class PafRecord:
    """The twelve mandatory PAF columns."""

    query: str
    query_len: int
    query_start: int
    query_end: int
    strand: str
    target: str
    target_len: int
    target_start: int
    target_end: int
    matches: int
    block_len: int
    mapq: int


def parse_paf(path_or_handle: object) -> Iterator[PafRecord]:
    handle, needs_close = _open(path_or_handle)
    try:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                raise SchemaError(
                    f"PAF row has {len(parts)} fields, expected at least 12: {line[:120]!r}"
                )
            yield PafRecord(
                query=parts[0],
                query_len=int(parts[1]),
                query_start=int(parts[2]),
                query_end=int(parts[3]),
                strand=parts[4],
                target=parts[5],
                target_len=int(parts[6]),
                target_start=int(parts[7]),
                target_end=int(parts[8]),
                matches=int(parts[9]),
                block_len=int(parts[10]),
                mapq=int(parts[11]),
            )
    finally:
        if needs_close:
            handle.close()


def group_paf_by_query(records: Iterable[PafRecord]) -> dict[str, list[PafRecord]]:
    grouped: dict[str, list[PafRecord]] = {}
    for record in records:
        grouped.setdefault(record.query, []).append(record)
    return grouped


def flank_state(
    viral_start: int,
    viral_end: int,
    alignments: Sequence[PafRecord],
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> tuple[str | None, int | None, int | None]:
    """Is there host sequence on both sides of the viral segment in one read?

    ``viral_start``/``viral_end`` are the viral segment's coordinates on the
    read (or contig).  ``alignments`` are that read's alignments to the host
    assembly.  Returns the state and the flanking length found on each side.

    A single alignment that runs straight through the viral segment with
    enough host sequence on both sides counts as both flanks: that is an
    element present at the same locus in the assembly, with host context
    intact around it.  Otherwise the two flanks must be covered by
    alignments to the *same* host contig, since alignments to two
    different contigs are as easily a chimeric read as an integration.
    """
    if not alignments:
        return None, None, None

    lo, hi = min(viral_start, viral_end), max(viral_start, viral_end)
    gap = thresholds.max_flank_gap_bp
    need = thresholds.min_flank_bp

    by_target: dict[str, list[PafRecord]] = {}
    for aln in alignments:
        by_target.setdefault(aln.target, []).append(aln)

    best: tuple[int, int] = (0, 0)
    for target_alignments in by_target.values():
        left = 0
        right = 0
        for aln in target_alignments:
            # Host sequence to the left of the viral segment, within reach of it.
            if aln.query_start < lo and aln.query_end >= lo - gap:
                left = max(left, min(aln.query_end, lo) - aln.query_start)
            # ... and to the right.
            if aln.query_end > hi and aln.query_start <= hi + gap:
                right = max(right, aln.query_end - max(aln.query_start, hi))
        if (left, right) > best:
            best = (left, right)

    left, right = best
    if left >= need and right >= need:
        return FLANK_BOTH, left, right
    if left >= need or right >= need:
        return FLANK_ONE, left or None, right or None
    return FLANK_NONE, left or None, right or None


class Circularity(NamedTuple):
    """What a read's self-alignment shows about the molecule it came from."""

    #: `CIRC_CONCATEMER`, `CIRC_CIRCULAR`, `CIRC_LINEAR`, or `None` when the
    #: read was never self-aligned.
    state: str | None = None
    #: Tandem copies of the unit, ``span / offset``.
    copies: float | None = None
    #: The repeat period, in bp: the length of the molecule being claimed.
    unit_bp: int | None = None


def circularity_state(
    read_id: str,
    alignments: Sequence[PafRecord],
    read_len: int | None = None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
    viral_segment: tuple[int, int] | None = None,
    baltimore_class: str | None = None,
) -> Circularity:
    """Circular, concatemeric or linear, from a read's self-alignment.

    A rolling-circle product aligns to itself at a constant offset: the
    copy at ``[a, b]`` matches the copy at ``[a + L, b + L]``, where ``L``
    is one unit length.  The number of tandem copies is then the aligned
    span divided by that offset.  A read that merely closes on itself —
    its suffix matching its prefix — is circular without being
    concatemeric.

    Five things that look like this and are not.  All five were found in the
    pilot's own output, and between them they produced every positive call it
    made, so each one is refused here rather than reported and left to the
    reader:

    * **A reverse-strand self-alignment is an inverted repeat, not a tandem
      one.**  Head-to-tail orientation is the whole content of the
      rolling-circle claim — a hairpin is the opposite arrangement, and it
      belongs to the inverted-repeat channel.  On the five-species pilot
      62-80% of the non-trivial self-alignments in two species were reverse
      strand, and counting them turned 7 concatemeric reads into 40.
    * **A local repeat is not a concatemer.**  ``span / offset`` counts copies
      inside the aligned block, which says nothing about the rest of the
      molecule, so the array also has to account for most of the read.
    * **The read's own diagonal is not closure.**  An ``offset == 0``
      alignment is the sequence against itself whatever its length, and a
      near-zero offset is that diagonal plus an indel.  Skipping it only when
      its block covered 95% of the read let a diagonal trimmed to 91.8% fall
      through to the closure test and return `circular`; one of the pilot's
      14 positive calls rested on exactly that.
    * **Closure in the host flank is the array period, not a circle.**  When
      ``viral_segment`` is given, the repeated block has to overlap the viral
      segment on one side or the other: if a molecule really carries the unit
      twice, the hallmark is in both copies.  A host repeat either side of a
      single integrated copy also makes the read's suffix match its prefix,
      and that is what 10 of the pilot's 15 non-linear verdicts were.
    * **The period has to be a length the claimed virus can have.**  With
      ``baltimore_class`` given, the implied unit is checked against
      `VIRAL_UNIT_BP`: a 344 bp period is a satellite monomer, not a
      caulimovirid, and a class I genome cannot close inside a HiFi read.

    The two gates that need the locus — ``viral_segment`` and
    ``baltimore_class`` — are optional so that the channel can still be asked
    about a bare read, but the pipeline always passes both.
    """
    # A self-alignment is the sequence against itself.  Some pipelines align
    # it to a renamed copy (``<name>__copy``) rather than to the identical
    # name, so a same-length copy whose name extends this one counts too.
    # A different molecule of the same length does not, however suggestive:
    # it says nothing about this one's circularity.
    def is_self(aln: PafRecord) -> bool:
        if aln.query != read_id:
            return False
        if aln.target == read_id:
            return True
        same_stem = aln.target.startswith(read_id) or read_id.startswith(aln.target)
        return same_stem and aln.target_len == aln.query_len

    self_alignments = [
        aln
        for aln in alignments
        if is_self(aln) and aln.block_len >= thresholds.min_self_align_bp
    ]
    if not self_alignments:
        return Circularity(CIRC_LINEAR) if alignments else Circularity()

    length = read_len or max(aln.query_len for aln in self_alignments)

    def touches_viral_segment(aln: PafRecord) -> bool:
        """Does either copy of the repeated block cover the viral segment?

        Asked of both sides because the two blocks are the two copies: the
        hallmark need only sit in one of them for the repeat to be a repeat
        of the viral unit rather than of its host surroundings.
        """
        if viral_segment is None:
            return True
        # The segment is 1-based inclusive (`viral_segment_in_window`); PAF
        # blocks are 0-based half-open, so shift the start to compare them.
        lo, hi = min(viral_segment) - 1, max(viral_segment)
        return any(
            min(end, hi) > max(start, lo)
            for start, end in (
                (aln.query_start, aln.query_end),
                (aln.target_start, aln.target_end),
            )
        )

    best_copies = 0.0
    best_offset = 0
    best_span = 0
    close_offset = 0

    for aln in self_alignments:
        # Same strand only: see the docstring.  An inverted repeat tells us
        # about a hairpin, not about a circle.
        if aln.strand != "+":
            continue
        offset = abs(aln.target_start - aln.query_start)
        # The diagonal, and the diagonal plus an indel.  Neither is a second
        # copy of anything, at any block length.
        if offset < thresholds.min_self_align_bp:
            continue
        if not touches_viral_segment(aln):
            continue
        span = aln.query_end - aln.query_start + offset
        copies = span / offset
        if copies > best_copies:
            best_copies = copies
            best_offset = offset
            best_span = span
        # Suffix matching prefix: the molecule closes on itself.
        if (
            aln.query_end >= length - thresholds.max_flank_gap_bp
            and aln.target_start <= thresholds.max_flank_gap_bp
        ):
            close_offset = max(close_offset, offset)

    copies_out = round(best_copies, 2) if best_copies else None
    spans_the_read = length <= 0 or best_span >= thresholds.min_tandem_span_fraction * length
    concatemeric = (
        best_copies >= thresholds.min_tandem_copies and best_offset and spans_the_read
    )

    # The period is the length of the molecule being claimed, so it is only a
    # claim worth making if a virus of this class can be that long.
    unit_bp = best_offset if concatemeric else close_offset
    unit_bp = unit_bp or None
    if unit_length_fits_class(baltimore_class, unit_bp) is False:
        return Circularity(CIRC_LINEAR, copies_out, unit_bp)

    if concatemeric:
        return Circularity(CIRC_CONCATEMER, copies_out, unit_bp)
    if close_offset:
        return Circularity(CIRC_CIRCULAR, copies_out, unit_bp)
    return Circularity(CIRC_LINEAR, copies_out, None)


# --------------------------------------------------------------------------
# depth, methylation and the plain per-locus tables
# --------------------------------------------------------------------------


def parse_depth(path_or_handle: object) -> dict[str, dict[int, float]]:
    """Parse ``samtools depth``: ``seq_id``, ``position``, ``depth``."""
    depths: dict[str, dict[int, float]] = {}
    handle, needs_close = _open(path_or_handle)
    try:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            depths.setdefault(parts[0], {})[int(parts[1])] = float(parts[2])
    finally:
        if needs_close:
            handle.close()
    return depths


def mean_depth(
    depths: dict[str, dict[int, float]], seq_id: str, start: int, end: int
) -> float | None:
    """Mean depth over ``[start, end]``, counting uncovered positions as zero."""
    positions = depths.get(seq_id)
    if not positions:
        return None
    lo, hi = min(start, end), max(start, end)
    if hi < lo:
        return None
    width = hi - lo + 1
    total = sum(positions.get(p, 0.0) for p in range(lo, hi + 1))
    return total / width if width else None


def parse_methylation_bed(path_or_handle: object) -> dict[str, list[tuple[int, float]]]:
    """Parse pb-CpG-tools output: ``chrom start end score`` per CpG site.

    The score column is a percentage in pb-CpG-tools' own output; anything
    above 1 is divided by 100 so the channel is always a fraction.
    """
    sites: dict[str, list[tuple[int, float]]] = {}
    handle, needs_close = _open(path_or_handle)
    try:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            try:
                position = int(parts[1])
                score = float(parts[3])
            except ValueError:
                continue
            sites.setdefault(parts[0], []).append(
                (position, score / 100.0 if score > 1.0 else score)
            )
    finally:
        if needs_close:
            handle.close()
    return sites


def mean_methylation(
    sites: dict[str, list[tuple[int, float]]], seq_id: str, start: int, end: int
) -> tuple[float | None, int]:
    """Mean 5mC fraction over a locus, and how many CpG sites it rests on."""
    entries = sites.get(seq_id)
    if not entries:
        return None, 0
    lo, hi = min(start, end), max(start, end)
    selected = [score for position, score in entries if lo <= position <= hi]
    if not selected:
        return None, 0
    return sum(selected) / len(selected), len(selected)


def _index_by_key(
    path_or_handle: object, key_columns: Sequence[str]
) -> dict[str, dict[str, str]]:
    """Index a per-locus TSV by the first of ``key_columns`` that it carries."""
    rows: dict[str, dict[str, str]] = {}
    for row in read_tsv(path_or_handle):
        key = ""
        for column in key_columns:
            key = (row.get(column) or "").strip()
            if key:
                break
        if key:
            rows[key] = row
    return rows


def _first(row: dict[str, str], *names: str) -> str:
    """The first of ``names`` the row carries with a non-empty value.

    Derived tables are written by whichever tool produced them, so a column
    has more than one spelling in practice: ``orf_integrity.py`` writes
    ``orf_frameshifts`` where a hand-made table writes ``frameshifts``.
    Accepting both is cheaper than forcing one side to rename.
    """
    for name in names:
        value = (row.get(name) or "").strip()
        if value:
            return value
    return ""


def _int(row: dict[str, str], name: str, *aliases: str) -> int | None:
    raw = _first(row, name, *aliases)
    if not raw:
        return None
    try:
        return int(float(raw))
    except ValueError:
        return None


def _float(row: dict[str, str], name: str, *aliases: str) -> float | None:
    raw = _first(row, name, *aliases)
    if not raw:
        return None
    try:
        return float(raw)
    except ValueError:
        return None


# --------------------------------------------------------------------------
# the loci table: the workflow owns locus identity
# --------------------------------------------------------------------------


@dataclass
class CandidateWindow:
    """One row of the workflow's ``loci.tsv``.

    The workflow defines a candidate locus before this module runs, because
    the depth, flanking and repeat channels all need an interval to work
    over.  So the workflow owns locus identity and this module consumes it,
    rather than both deriving an id and hoping the two agree.

    ``start``/``end`` are the extracted window on ``seq_id``, already
    widened by the workflow's flank setting; ``hit_start``/``hit_end`` are
    the hallmark hit inside it.
    """

    locus_id: str
    seq_id: str = ""
    start: int | None = None
    end: int | None = None
    strand: str = ""
    sample_id: str = ""
    species: str = ""
    taxid: str = ""
    assembly_accession: str = ""
    arm: str = ""
    baltimore_class: str = ""
    profile_id: str = ""
    profile_bitscore: float | None = None
    profile_evalue: float | None = None
    hit_start: int | None = None
    hit_end: int | None = None

    @property
    def window_length(self) -> int | None:
        if self.start is None or self.end is None:
            return None
        return abs(self.end - self.start) + 1

    def viral_segment_in_window(self) -> tuple[int, int] | None:
        """The hallmark hit's coordinates *within the extracted window*.

        The flanking test asks whether host sequence sits on both sides of
        the viral segment inside one molecule, so it needs the segment's
        position in the window that was aligned, not on the source contig.
        """
        if self.start is None or self.hit_start is None or self.hit_end is None:
            return None
        lo = min(self.hit_start, self.hit_end) - self.start + 1
        hi = max(self.hit_start, self.hit_end) - self.start + 1
        return max(1, lo), hi

    def overlaps(self, seq_id: str, start: int | None, end: int | None) -> bool:
        if seq_id != self.seq_id or self.start is None or self.end is None:
            return False
        if start is None or end is None:
            return False
        lo, hi = min(start, end), max(start, end)
        return not (hi < self.start or lo > self.end)


def parse_loci_table(path_or_handle: object) -> list[CandidateWindow]:
    """Read the workflow's ``loci.tsv``."""
    windows: list[CandidateWindow] = []
    for row in read_tsv(path_or_handle):
        locus_id = (row.get("locus_id") or "").strip()
        if not locus_id:
            continue
        windows.append(
            CandidateWindow(
                locus_id=locus_id,
                seq_id=(row.get("seq_id") or "").strip(),
                start=_int(row, "start"),
                end=_int(row, "end"),
                strand=(row.get("strand") or "").strip(),
                sample_id=(row.get("sample_id") or "").strip(),
                species=(row.get("species") or "").strip(),
                taxid=(row.get("taxid") or "").strip(),
                assembly_accession=(row.get("assembly_accession") or "").strip(),
                arm=(row.get("arm") or "").strip(),
                baltimore_class=(row.get("baltimore_class") or "").strip(),
                profile_id=(row.get("profile_id") or "").strip(),
                profile_bitscore=_float(row, "profile_bitscore"),
                profile_evalue=_float(row, "profile_evalue"),
                hit_start=_int(row, "hit_start"),
                hit_end=_int(row, "hit_end"),
            )
        )
    return windows


def drop_self_alignments(
    window: CandidateWindow, alignments: Sequence[PafRecord]
) -> list[PafRecord]:
    """Remove a candidate window's alignment to its own source position.

    In the assembly arm the window was cut out of the very assembly it is
    then mapped back to, so it always aligns to where it came from, flanks
    and all.  That hit is not evidence of integration -- it is the same
    sequence twice -- and counting it would make every assembly-arm
    candidate look integrated.  Alignments to the same contig *elsewhere*
    are kept: a second, independent insertion is real evidence.
    """
    if window.start is None or window.end is None or not window.seq_id:
        return list(alignments)
    kept: list[PafRecord] = []
    for aln in alignments:
        if aln.target == window.seq_id and not (
            aln.target_end < window.start or aln.target_start > window.end
        ):
            continue
        kept.append(aln)
    return kept


# --------------------------------------------------------------------------
# assembling candidates.tsv
# --------------------------------------------------------------------------


@dataclass
class EvidenceInputs:
    """Paths (or open handles) for each channel.  Only ``hits`` is required."""

    hits: object
    loci: object | None = None
    decoys: object | None = None
    orf_faa: object | None = None
    orf_map: object | None = None
    flanks: object | None = None
    self_align: object | None = None
    depth: object | None = None
    host_median: float | None = None
    orfs: object | None = None
    repeats: object | None = None
    methyl: object | None = None
    genotype: object | None = None
    srna: object | None = None


def build_candidates(
    inputs: EvidenceInputs,
    sample_id: str = "",
    species: str = "",
    taxid: str = "",
    assembly_accession: str = "",
    arm: str = "",
    profile_classes: dict[str, str] | None = None,
    decoy_families: dict[str, str] | None = None,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
) -> list[Locus]:
    """Join every available channel into one candidate locus per hallmark hit.

    ``profile_classes`` maps a profile name to its Baltimore class and
    ``decoy_families`` maps a decoy profile name to its decoy family; both
    come from the library spec tables and are used only for reporting.
    """
    profile_classes = profile_classes or {}
    decoy_families = decoy_families or {}

    profile_hits = best_hit_per_target(parse_domtblout(inputs.hits))
    decoy_hits = (
        best_hit_per_target(parse_domtblout(inputs.decoys)) if inputs.decoys else {}
    )

    locations: dict[str, OrfLocation] = {}
    if inputs.orf_map is not None:
        locations.update(parse_orf_map(inputs.orf_map))
    if inputs.orf_faa is not None:
        for orf_id, location in parse_prodigal_faa(inputs.orf_faa).items():
            locations.setdefault(orf_id, location)

    host_alignments = (
        group_paf_by_query(parse_paf(inputs.flanks)) if inputs.flanks else {}
    )
    self_alignments = (
        group_paf_by_query(parse_paf(inputs.self_align)) if inputs.self_align else {}
    )
    depths = parse_depth(inputs.depth) if inputs.depth else {}
    methyl_sites = parse_methylation_bed(inputs.methyl) if inputs.methyl else {}
    orf_rows = _index_by_key(inputs.orfs, ("orf_id", "locus_id")) if inputs.orfs else {}
    repeat_rows = (
        _index_by_key(inputs.repeats, ("locus_id", "orf_id", "seq_id"))
        if inputs.repeats
        else {}
    )
    genotype_rows = (
        _index_by_key(inputs.genotype, ("locus_id", "orf_id")) if inputs.genotype else {}
    )
    srna_rows = _index_by_key(inputs.srna, ("locus_id", "orf_id")) if inputs.srna else {}

    loci: list[Locus] = []
    for orf_id, hit in sorted(profile_hits.items()):
        location = locations.get(orf_id)
        seq_id = location.seq_id if location else _parent_seq_id(orf_id)
        start = location.start if location else None
        end = location.end if location else None
        locus_id = _locus_id(sample_id, orf_id)

        decoy = decoy_hits.get(orf_id)
        evidence = Evidence()

        # 1. host flanking context
        if start and end:
            state, left, right = flank_state(
                start, end, host_alignments.get(seq_id, ()), thresholds
            )
            evidence.host_flank = state
            evidence.host_flank_bp_left = left
            evidence.host_flank_bp_right = right

        # 2. circularity.  The viral segment and the class are both passed:
        #    a repeat that misses the hallmark, or whose period no virus of
        #    this class could have, is not evidence about a viral molecule.
        if self_alignments:
            circ = circularity_state(
                seq_id,
                self_alignments.get(seq_id, ()),
                thresholds=thresholds,
                viral_segment=(start, end) if start and end else None,
                baltimore_class=profile_classes.get(hit.query) or None,
            )
            evidence.circularity = circ.state
            evidence.tandem_copies = circ.copies
            evidence.tandem_unit_bp = circ.unit_bp

        # 3. coverage against the host median
        if depths and start and end and inputs.host_median:
            locus_depth = mean_depth(depths, seq_id, start, end)
            if locus_depth is not None and locus_depth >= thresholds.min_coverage_depth:
                ratio = locus_depth / inputs.host_median
                evidence.coverage_ratio = round(ratio, 4)
                evidence.coverage_state = coverage_state(ratio, thresholds)

        # 4. ORF integrity
        orf_row = orf_rows.get(orf_id) or orf_rows.get(locus_id)
        frameshifts = _int(orf_row, "frameshifts", "orf_frameshifts") if orf_row else None
        stops = (
            _int(orf_row, "premature_stops", "orf_premature_stops") if orf_row else None
        )
        coverage = _float(orf_row, "orf_coverage", "coverage") if orf_row else None
        partial = location.partial if location else None
        evidence.orf_frameshifts = frameshifts
        evidence.orf_premature_stops = stops
        evidence.orf_coverage = coverage
        evidence.orf_integrity = orf_state(
            frameshifts, stops, coverage, partial, thresholds
        )

        # 5. inverted repeats
        repeat_row = repeat_rows.get(locus_id) or repeat_rows.get(orf_id) or repeat_rows.get(seq_id)
        if repeat_row is not None:
            evidence.inverted_repeat = _repeat_state_from_row(repeat_row, thresholds)

        # 6. read-level 5mC
        if methyl_sites and start and end:
            fraction, n_sites = mean_methylation(methyl_sites, seq_id, start, end)
            evidence.methylation_5mc = round(fraction, 4) if fraction is not None else None
            evidence.methylation_state = methylation_state(fraction, n_sites, thresholds)

        # 7. presence/absence across individuals
        genotype_row = genotype_rows.get(locus_id) or genotype_rows.get(orf_id)
        if genotype_row is not None:
            present = _int(genotype_row, "individuals_present")
            tested = _int(genotype_row, "individuals_tested")
            evidence.individuals_present = present
            evidence.individuals_tested = tested
            evidence.presence_absence = presence_absence_state(present, tested, thresholds)

        # 8. small RNA
        srna_row = srna_rows.get(locus_id) or srna_rows.get(orf_id)
        if srna_row is not None:
            state, fraction = srna_state(
                _int(srna_row, "reads_21_22nt"), _int(srna_row, "reads_24nt"), thresholds
            )
            evidence.srna_profile = state
            evidence.srna_24nt_fraction = round(fraction, 4) if fraction is not None else None

        locus = Locus(
            locus_id=locus_id,
            sample_id=sample_id,
            species=species,
            taxid=taxid,
            assembly_accession=assembly_accession,
            arm=arm,
            seq_id=seq_id,
            start=start,
            end=end,
            strand=location.strand if location else "",
            baltimore_class=profile_classes.get(hit.query, ""),
            profile_id=hit.query,
            profile_bitscore=hit.full_bitscore,
            profile_evalue=hit.full_evalue,
            decoy_id=decoy.query if decoy else "",
            decoy_family=decoy_families.get(decoy.query, "") if decoy else "",
            decoy_bitscore=decoy.full_bitscore if decoy else None,
            evidence=evidence,
        )
        locus.validate()
        loci.append(locus)
    return loci


def _locus_id(sample_id: str, orf_id: str) -> str:
    return f"{sample_id}:{orf_id}" if sample_id else orf_id


def _repeat_state_from_row(row: dict[str, str], thresholds: Thresholds) -> str | None:
    """Inverted-repeat state from a repeats table.

    Accepts either a plain ``inverted_repeat_bp`` column or the
    ``einverted`` reducer's output, where ``ir_count`` of zero is a measured
    absence and ``ir_best_arms`` is the arm length of the best repeat found.
    """
    explicit = _int(row, "inverted_repeat_bp")
    if explicit is not None:
        return inverted_repeat_state(explicit, thresholds)
    count = _int(row, "ir_count")
    if count is not None and count == 0:
        return IR_ABSENT
    return inverted_repeat_state(_int(row, "ir_best_arms"), thresholds)


def build_candidates_from_loci(
    inputs: EvidenceInputs,
    thresholds: Thresholds = DEFAULT_THRESHOLDS,
    profile_classes: dict[str, str] | None = None,
    decoy_families: dict[str, str] | None = None,
    sample_id: str = "",
    species: str = "",
    taxid: str = "",
    assembly_accession: str = "",
    arm: str = "",
) -> list[Locus]:
    """Build candidates from the workflow's own loci table.

    The workflow defines the candidate windows, extracts them, and keys
    every per-locus channel on their ids, so here the loci table is the
    spine: one output row per window, with the decoy hit taken from the
    ORFs that fall inside it and every channel joined on ``locus_id``.
    """
    profile_classes = profile_classes or {}
    decoy_families = decoy_families or {}

    windows = parse_loci_table(inputs.loci)
    decoy_hits = (
        best_hit_per_target(parse_domtblout(inputs.decoys)) if inputs.decoys else {}
    )

    locations: dict[str, OrfLocation] = {}
    if inputs.orf_map is not None:
        locations.update(parse_orf_map(inputs.orf_map))
    if inputs.orf_faa is not None:
        for orf_id, location in parse_prodigal_faa(inputs.orf_faa).items():
            locations.setdefault(orf_id, location)

    host_alignments = (
        group_paf_by_query(parse_paf(inputs.flanks)) if inputs.flanks else {}
    )
    self_alignments = (
        group_paf_by_query(parse_paf(inputs.self_align)) if inputs.self_align else {}
    )
    depths = parse_depth(inputs.depth) if inputs.depth else {}
    methyl_sites = parse_methylation_bed(inputs.methyl) if inputs.methyl else {}
    orf_rows = _index_by_key(inputs.orfs, ("locus_id", "orf_id")) if inputs.orfs else {}
    repeat_rows = _index_by_key(inputs.repeats, ("locus_id",)) if inputs.repeats else {}
    genotype_rows = _index_by_key(inputs.genotype, ("locus_id",)) if inputs.genotype else {}
    srna_rows = _index_by_key(inputs.srna, ("locus_id",)) if inputs.srna else {}

    loci: list[Locus] = []
    for window in windows:
        evidence = Evidence()

        # 1. host flanks, measured on the extracted window, with the window's
        #    alignment to its own source position discounted.
        segment = window.viral_segment_in_window()
        alignments = host_alignments.get(window.locus_id, ())
        if alignments and segment is not None:
            state, left, right = flank_state(
                segment[0], segment[1], drop_self_alignments(window, alignments), thresholds
            )
            evidence.host_flank = state
            evidence.host_flank_bp_left = left
            evidence.host_flank_bp_right = right

        # 2. circularity, from the window against itself.  The viral segment
        #    and the class are both passed: a repeat that misses the hallmark,
        #    or whose period no virus of this class could have, says nothing
        #    about a viral molecule.  Note that this is the *same* window the
        #    flanks were measured on, so what it can show is limited —
        #    `classify.resolve_structure` is where that is weighed.
        if self_alignments:
            circ = circularity_state(
                window.locus_id,
                self_alignments.get(window.locus_id, ()),
                read_len=window.window_length,
                thresholds=thresholds,
                viral_segment=segment,
                baltimore_class=(
                    window.baltimore_class
                    or profile_classes.get(window.profile_id)
                    or None
                ),
            )
            evidence.circularity = circ.state
            evidence.tandem_copies = circ.copies
            evidence.tandem_unit_bp = circ.unit_bp

        # 3. coverage against the host median
        if depths and window.start and window.end and inputs.host_median:
            locus_depth = mean_depth(depths, window.seq_id, window.start, window.end)
            if locus_depth is not None and locus_depth >= thresholds.min_coverage_depth:
                ratio = locus_depth / inputs.host_median
                evidence.coverage_ratio = round(ratio, 4)
                evidence.coverage_state = coverage_state(ratio, thresholds)

        # 4. ORF integrity
        orf_row = orf_rows.get(window.locus_id)
        if orf_row is not None:
            evidence.orf_frameshifts = _int(orf_row, "frameshifts", "orf_frameshifts")
            evidence.orf_premature_stops = _int(
                orf_row, "premature_stops", "orf_premature_stops"
            )
            evidence.orf_coverage = _float(orf_row, "orf_coverage", "coverage")
            evidence.orf_integrity = orf_state(
                evidence.orf_frameshifts,
                evidence.orf_premature_stops,
                evidence.orf_coverage,
                thresholds=thresholds,
            )

        # 5. inverted repeats
        repeat_row = repeat_rows.get(window.locus_id)
        if repeat_row is not None:
            evidence.inverted_repeat = _repeat_state_from_row(repeat_row, thresholds)

        # 6. read-level 5mC
        if methyl_sites and window.start and window.end:
            fraction, n_sites = mean_methylation(
                methyl_sites, window.seq_id, window.start, window.end
            )
            evidence.methylation_5mc = (
                round(fraction, 4) if fraction is not None else None
            )
            evidence.methylation_state = methylation_state(fraction, n_sites, thresholds)

        # 7. presence/absence across individuals
        genotype_row = genotype_rows.get(window.locus_id)
        if genotype_row is not None:
            present = _int(genotype_row, "individuals_present")
            tested = _int(genotype_row, "individuals_tested")
            evidence.individuals_present = present
            evidence.individuals_tested = tested
            evidence.presence_absence = presence_absence_state(present, tested, thresholds)

        # 8. small RNA
        srna_row = srna_rows.get(window.locus_id)
        if srna_row is not None:
            state, fraction = srna_state(
                _int(srna_row, "reads_21_22nt"), _int(srna_row, "reads_24nt"), thresholds
            )
            evidence.srna_profile = state
            evidence.srna_24nt_fraction = (
                round(fraction, 4) if fraction is not None else None
            )

        # The competing decoy hit: the best one on the ORF that carries the
        # hallmark, NOT the best one anywhere in the padded window.  See the
        # helper's docstring for what the window comparison did to the pilot.
        decoy = _best_decoy_on_hallmark_orf(window, decoy_hits, locations)

        locus = Locus(
            locus_id=window.locus_id,
            sample_id=window.sample_id or sample_id,
            species=window.species or species,
            taxid=window.taxid or taxid,
            assembly_accession=window.assembly_accession or assembly_accession,
            arm=window.arm or arm,
            seq_id=window.seq_id,
            start=window.start,
            end=window.end,
            strand=window.strand,
            baltimore_class=window.baltimore_class
            or profile_classes.get(window.profile_id, ""),
            profile_id=window.profile_id,
            profile_bitscore=window.profile_bitscore,
            profile_evalue=window.profile_evalue,
            decoy_id=decoy.query if decoy else "",
            decoy_family=decoy_families.get(decoy.query, "") if decoy else "",
            decoy_bitscore=decoy.full_bitscore if decoy else None,
            evidence=evidence,
        )
        locus.validate()
        loci.append(locus)
    return loci


def _best_decoy_on_hallmark_orf(
    window: CandidateWindow,
    decoy_hits: dict[str, DomainHit],
    locations: dict[str, OrfLocation],
) -> DomainHit | None:
    """The strongest decoy hit on the ORF carrying the hallmark hit.

    Deliberately NOT the best decoy anywhere in the locus window.  The window
    is the hallmark hit padded by the workflow's ``flank_bp`` -- 20 kb each
    side by default -- and in a plant genome that padding almost always covers
    a Ty3/gypsy reverse transcriptase.  Worse, for a pararetrovirus the RT
    inside the window is the virus's OWN reverse transcriptase, which is a
    model shared with the decoy library and therefore scores as a decoy.

    Measured on the five-species pilot, the window comparison rejected 91-100%
    of the caulimovirid coat-domain calls while keeping host B-family DNA
    polymerase, which sits in retroelement-poor gene space.  The gate
    inverted: it preferentially kept host genes and discarded real viruses.

    The module contract -- see the ``--hits``/``--decoys`` note at the top of
    this file -- is the best decoy hit "on that same ORF".  ``loci.tsv`` does
    not carry the ORF id, but it does carry the hallmark hit's span, so a
    decoy hit on an ORF overlapping that span is the comparison the margin is
    meant to be.

    Without ORF coordinates nothing can be attributed to a single ORF, so the
    window is used instead; `describe_missing_orf_locations` is the warning
    the caller prints for that case.  It over-rejects, which is the failure
    mode being fixed here, but under-rejecting would quietly remove the
    specificity gate altogether, and a gate that passes everything is worse
    than one that passes nothing.
    """
    lo, hi = window.hit_start, window.hit_end
    if lo is None or hi is None:
        lo, hi = window.start, window.end
    if lo is None or hi is None:
        return None
    if hi < lo:
        lo, hi = hi, lo

    best: DomainHit | None = None
    for orf_id, hit in decoy_hits.items():
        location = locations.get(orf_id)
        if location is None:
            # No coordinates: the parent sequence name is the most that can be
            # said, which on a whole chromosome is far too much.  Hence the
            # warning.
            if _parent_seq_id(orf_id) != window.seq_id:
                continue
        elif (
            location.seq_id != window.seq_id
            or location.end < lo
            or location.start > hi
        ):
            continue
        if best is None or hit.full_bitscore > best.full_bitscore:
            best = hit
    return best


def describe_missing_orf_locations() -> str:
    """Warning for a decoy comparison run without ORF coordinates."""
    return (
        "--decoys was given without --orf-faa or --orf-map, so no decoy hit "
        "can be tied to the ORF that carries the hallmark.\n"
        "The margin then falls back to the best decoy anywhere on the whole "
        "parent sequence, and on a plant chromosome that is always a strong\n"
        "Ty3/gypsy reverse transcriptase: every candidate is rejected.  "
        "Measured on the pilot, this leaves 0 candidates in all five species.\n"
        "Pass --orf-faa with the prodigal protein FASTA."
    )


def read_library_spec_rows(path_or_handle: object) -> list[dict[str, str]]:
    """Rows of a library spec TSV, keyed as written (``marker_id``, ...)."""
    return list(read_tsv(path_or_handle))


def library_overlap(
    profile_specs: Iterable[object], decoy_specs: Iterable[object]
) -> dict[str, tuple[list[str], list[str]]]:
    """Find profile models that also appear in the decoy library.

    This matters more than it looks.  The margin is the best profile hit
    minus the best decoy hit **on the same ORF**, so a model present in
    both libraries scores identically on both sides: its margin is zero,
    and every candidate resting on it is rejected by any positive
    threshold.  Nothing errors, no row is written, and the class simply
    disappears from the results.

    A generic domain really is non-discriminating — a bare RVT_1 hit
    cannot separate a caulimovirid from an LTR retrotransposon — so
    zeroing it is a defensible choice.  It is only dangerous when it is
    made silently: if that model is also the main marker for a class, the
    benchmark will report near-zero recall for that class and look like a
    classifier failure rather than a library decision.

    Returns ``{accession: ([profile markers], [decoy markers])}``.
    """
    profile_rows: dict[str, list[str]] = {}
    decoy_rows: dict[str, list[str]] = {}

    for spec, target in ((profile_specs, profile_rows), (decoy_specs, decoy_rows)):
        for source in spec:
            for row in read_library_spec_rows(source):
                accession = (row.get("source_accession") or "").strip()
                marker = (row.get("marker_id") or row.get("profile_id") or "").strip()
                if not accession or accession.upper() == "TODO":
                    continue
                target.setdefault(accession, []).append(marker)

    return {
        accession: (profile_rows[accession], decoy_rows[accession])
        for accession in sorted(set(profile_rows) & set(decoy_rows))
    }


def describe_overlap(overlap: dict[str, tuple[list[str], list[str]]]) -> str:
    """A human-readable warning for `library_overlap`'s result."""
    if not overlap:
        return ""
    lines = [
        f"{len(overlap)} model(s) appear in BOTH the profile and decoy libraries.",
        "Their margin is always zero, so every candidate resting on one of them",
        "is rejected by any positive --min-margin, silently:",
    ]
    for accession, (profiles, decoys) in overlap.items():
        lines.append(
            f"  {accession}: profile {', '.join(profiles)} vs decoy {', '.join(decoys)}"
        )
    lines.append(
        "Either drop the model from one library, or accept that it cannot raise a "
        "candidate and make sure another marker covers that class."
    )
    return "\n".join(lines)


def load_library_spec(path_or_handle: object) -> tuple[dict[str, str], dict[str, str]]:
    """Read a library spec TSV into profile->class and profile->decoy_family maps.

    Accepts the spec tables from ``src/libraries/spec``: a ``marker_id`` or
    ``profile_id`` column, with ``baltimore_class`` and/or ``decoy_family``.
    """
    classes: dict[str, str] = {}
    families: dict[str, str] = {}
    for row in read_tsv(path_or_handle):
        name = (row.get("profile_id") or row.get("marker_id") or "").strip()
        if not name:
            continue
        baltimore = (row.get("baltimore_class") or "").strip()
        family = (row.get("decoy_family") or "").strip()
        if baltimore:
            classes[name] = baltimore
        if family:
            families[name] = family
    return classes, families


def _open(path_or_handle: object) -> tuple[object, bool]:
    if hasattr(path_or_handle, "read"):
        return path_or_handle, False
    if str(path_or_handle) == "-":
        import sys

        return sys.stdin, False
    return open(str(path_or_handle), "r", encoding="utf-8"), True
