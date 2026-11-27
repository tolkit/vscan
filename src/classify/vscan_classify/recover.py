"""Recover a complete circular viral genome from one read's tandem copies.

Rolling-circle replication produces a concatemer: one long molecule
carrying head-to-tail copies of a small circular genome.  A HiFi read
across such a molecule therefore contains the same genome several times
over, and a 2-3 kb CRESS virus fits into a 20 kb read five or six times.
Those copies are what this module turns into a single closed sequence.

Why that is worth doing, and what it is not:

* Each tandem copy was synthesised separately by the replicating
  polymerase and sequenced independently, so **sequencing error averages
  out** across copies.  A HiFi read is already about 99.9% accurate per
  base; a majority over several copies pushes it further, and the module
  reports the per-position support so the weak columns are visible.
* It does **not** give population diversity.  This is one molecule
  sequenced well, not a consensus over the viral swarm in the plant.  A
  variant genuinely present in the template appears in every copy and is
  kept, which is correct for one molecule and wrong as a statement about
  the infection.
* It only works where a genome fits inside a read.  Classes II (2-3 kb)
  and VII (7-8 kb) do; class I (100 kb and up) does not, and needs real
  assembly over the candidate reads rather than this.

The circle is demonstrated, not assumed.  Two full tandem copies mean the
head-to-tail junction between them was observed inside a single molecule,
which is the evidence that the template was circular.  A read whose
suffix matches its own prefix shows the same junction a different way.
Anything with neither is reported as unclosed rather than quietly
stitched together.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterable, Iterator, Sequence

from .schema import read_tsv, write_tsv

#: Full tandem copies needed before a consensus is attempted.  Two copies
#: mean one observed head-to-tail junction, which is the minimum that
#: demonstrates a circle rather than assuming one.
DEFAULT_MIN_COPIES = 2

#: How far either side of the hinted unit length to search when refining it.
DEFAULT_UNIT_SEARCH_WINDOW = 60

#: Positions sampled when scoring a candidate unit length.  The read is
#: periodic, so a sample settles the period as well as the whole sequence
#: would, far faster.
UNIT_SCORE_SAMPLE = 4000

#: Identity between tandem copies below which the period is rejected outright.
#: Two unrelated DNA sequences agree at about 0.25, and at 0.28-0.35 once
#: composition is skewed, which is what the pilot's 39 spurious genomes scored.
#: A real tandem array in HiFi agrees near 1.0 and a diverged endogenous array
#: still well above 0.8, so this floor sits in the empty space between the two
#: and is deliberately generous rather than tuned.
DEFAULT_MIN_COPY_IDENTITY = 0.7

#: The conserved nonanucleotide at the origin of rolling-circle
#: replication in geminiviruses and many other CRESS viruses.  Offered as
#: a rotation point, never applied by default: nanovirus and circovirus
#: origins differ, and silently rotating to a motif that is not this
#: genome's origin would be worse than a canonical rotation.
CRESS_ORIGIN_MOTIF = "TAATATTAC"

GENOME_COLUMNS: tuple[str, ...] = (
    "locus_id",
    "sample_id",
    "species",
    "arm",
    "label",
    "baltimore_class",
    "genome_length",
    "unit_length_hint",
    "n_full_copies",
    "n_partial_copies",
    "closure_evidence",
    "closed",
    "mean_support",
    "min_support",
    "n_ambiguous_positions",
    "n_gap_columns",
    "identity_between_copies",
    "rotation",
    "strand",
    "notes",
)

_COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")
_NON_ACGT = re.compile(r"[^ACGT]")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


# --------------------------------------------------------------------------
# minimal FASTA
# --------------------------------------------------------------------------


def read_fasta(path_or_handle: object) -> Iterator[tuple[str, str]]:
    """Yield ``(name, sequence)``; the name is the header up to the first space."""
    handle, needs_close = _open(path_or_handle, "r")
    try:
        name: str | None = None
        chunks: list[str] = []
        for line in handle:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            elif line:
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks)
    finally:
        if needs_close:
            handle.close()


def write_fasta(
    path_or_handle: object, records: Iterable[tuple[str, str]], width: int = 60
) -> int:
    handle, needs_close = _open(path_or_handle, "w")
    try:
        count = 0
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), width):
                handle.write(sequence[start : start + width] + "\n")
            count += 1
        return count
    finally:
        if needs_close:
            handle.close()


def _open(path_or_handle: object, mode: str) -> tuple[object, bool]:
    if hasattr(path_or_handle, "read") or hasattr(path_or_handle, "write"):
        return path_or_handle, False
    return open(str(path_or_handle), mode, encoding="utf-8"), True


_UNSAFE = re.compile(r"[^A-Za-z0-9._-]")

# A filename is not allowed to be as long as a locus_id can get, and the limit
# is per path component, not per path: 255 bytes on ext4 and on Lustre.  The cap
# leaves room for the longest suffix this module's files take.
_MAX_STEM = 200


def safe_stem(locus_id: str, taken: set[str] | None = None) -> str:
    """A filesystem-safe stem for the per-locus files of one locus_id.

    locus_id is `<sample_id>__<seq_id>__<start>_<end>`, and seq_id is whatever
    the sequence was called in the input.  For a PacBio CCS read that is
    `m64097e_210221_172213/3344643/ccs` -- WITH SLASHES -- so using a locus_id
    directly as a filename asks the filesystem for a path three directories
    deep that nobody created, and the open fails with ENOENT.  Every read set
    in the five-species pilot is named this way, so this is the normal case for
    the read arm, not an edge case.

    The locus_id itself is never rewritten: it is the join key for every table
    in the pipeline and the Python package re-derives it independently.  Only
    the filename is sanitised, and index.tsv carries both, which is what lets
    the consensus step find the file again.

    Sanitising can map two different locus_ids onto one stem (a read called
    `a/b` and a read called `a_b`), and truncation can do the same to two long
    ones, so `taken` is updated with each stem handed out and a collision gets
    a numeric suffix rather than silently overwriting another locus's copies.
    """
    stem = _UNSAFE.sub("_", locus_id).strip("._-") or "locus"
    if len(stem) > _MAX_STEM:
        stem = stem[:_MAX_STEM].rstrip("._-")
    if taken is None:
        return stem
    candidate = stem
    n = 1
    while candidate in taken:
        n += 1
        suffix = f"__{n}"
        candidate = stem[: _MAX_STEM - len(suffix)].rstrip("._-") + suffix
    taken.add(candidate)
    return candidate


# --------------------------------------------------------------------------
# finding the repeat unit
# --------------------------------------------------------------------------


def score_unit_length(sequence: str, unit_length: int, sample: int = UNIT_SCORE_SAMPLE) -> float:
    """Identity between the sequence and itself shifted by ``unit_length``.

    A true tandem repeat matches itself almost perfectly at the repeat
    period, so this peaks sharply at the right unit length.
    """
    overlap = len(sequence) - unit_length
    if unit_length <= 0 or overlap <= 0:
        return 0.0
    step = max(1, overlap // sample)
    matches = 0
    total = 0
    for i in range(0, overlap, step):
        total += 1
        if sequence[i] == sequence[i + unit_length]:
            matches += 1
    return matches / total if total else 0.0


def refine_unit_length(
    sequence: str,
    hint: int,
    window: int = DEFAULT_UNIT_SEARCH_WINDOW,
) -> tuple[int, float]:
    """Sharpen a unit-length hint from the self-alignment offset.

    The alignment offset is close but not exact — it comes from an
    alignment with its own indels — and the consensus is only as good as
    the period it splits on, so the hint is refined against the sequence
    itself.  Returns the best unit length and its identity score.
    """
    if hint <= 0 or hint >= len(sequence):
        return hint, 0.0
    lo = max(1, hint - window)
    hi = min(len(sequence) - 1, hint + window)
    best_length, best_score = hint, score_unit_length(sequence, hint)
    for candidate in range(lo, hi + 1):
        score = score_unit_length(sequence, candidate)
        if score > best_score:
            best_length, best_score = candidate, score
    return best_length, best_score


def unit_length_from_paf(
    locus_id: str, paf_path: object, min_block: int = 300
) -> int | None:
    """Read the repeat period off a read's self-alignment.

    A rolling-circle product aligns to itself at a constant offset of one
    unit length.  The longest such alignment gives the most reliable
    offset.

    Same strand only, for the reason given at ``circularity_state``: a
    reverse-strand self-alignment is an inverted repeat, and the offset
    between its two arms is not a repeat period.  Splitting a read on such an
    offset cuts it into pieces that are not copies of each other, and the
    pilot's first run turned 38 of those into "recovered circular genomes"
    whose copies agreed at 28-34% -- chance, for DNA.
    """
    from .evidence import parse_paf

    best_offset: int | None = None
    best_block = 0
    for record in parse_paf(paf_path):
        if record.query != locus_id or record.block_len < min_block:
            continue
        if record.strand != "+":
            continue
        same = record.target == locus_id or (
            (record.target.startswith(locus_id) or locus_id.startswith(record.target))
            and record.target_len == record.query_len
        )
        if not same:
            continue
        offset = abs(record.target_start - record.query_start)
        if offset < min_block:
            continue
        if record.block_len > best_block:
            best_block = record.block_len
            best_offset = offset
    return best_offset


def best_tandem_alignments(
    paf_path: object, min_block: int = 300
) -> dict[str, tuple[int, tuple[int, int]]]:
    """Per locus, the repeat period and the array span, in ONE pass.

    `unit_length_from_paf` and `tandem_array_span` each read the whole PAF to
    answer for one locus, which is quadratic over a sample: the pilot's
    Verbena read arm has ~900 loci and a self-alignment PAF of tens of
    thousands of records, and asking per locus made the recover step take
    longer than the alignment that produced the file.  Callers that need this
    for every locus should use this instead; the single-locus functions are
    kept for the cases that genuinely want one.

    Returns ``{locus_id: (offset, (array_start, array_end))}``.
    """
    from .evidence import parse_paf

    best: dict[str, tuple[int, int, tuple[int, int]]] = {}
    for record in parse_paf(paf_path):
        if record.block_len < min_block or record.strand != "+":
            continue
        query = record.query
        same = record.target == query or (
            (record.target.startswith(query) or query.startswith(record.target))
            and record.target_len == record.query_len
        )
        if not same:
            continue
        offset = abs(record.target_start - record.query_start)
        if offset < min_block:
            continue
        previous = best.get(query)
        if previous is None or record.block_len > previous[0]:
            lo = min(record.query_start, record.target_start)
            hi = min(max(record.query_end, record.target_end), record.query_len)
            best[query] = (record.block_len, offset, (lo, hi))
    return {query: (offset, span) for query, (_b, offset, span) in best.items()}


def tandem_array_span(
    locus_id: str, paf_path: object, min_block: int = 300
) -> tuple[int, int] | None:
    """Where in the candidate window the tandem array actually is.

    The read-arm candidate window is the whole read by design -- a 20 kb flank
    on a 20 kb read keeps all of it, because the classification evidence has
    to stay inside the single molecule.  So the tandem array is usually only
    part of the window, and anything measured over the window instead of over
    the array is diluted by sequence that was never part of the repeat.

    That matters most for ``identity_between_copies``: scored over a window
    half of which is not the array, a perfect repeat reads as about 0.6, which
    is indistinguishable from a bad period.  Scored over the array it reads
    near 1.0 and the two cases separate cleanly.  The copies are cut from here
    too, so none of them carries flanking host sequence.

    Returns the span of the best same-strand alignment and its shifted mate,
    or None when the PAF says nothing usable.
    """
    from .evidence import parse_paf

    best: tuple[int, int] | None = None
    best_block = 0
    for record in parse_paf(paf_path):
        if record.query != locus_id or record.block_len < min_block:
            continue
        if record.strand != "+":
            continue
        same = record.target == locus_id or (
            (record.target.startswith(locus_id) or locus_id.startswith(record.target))
            and record.target_len == record.query_len
        )
        if not same:
            continue
        if abs(record.target_start - record.query_start) < min_block:
            continue
        if record.block_len > best_block:
            best_block = record.block_len
            lo = min(record.query_start, record.target_start)
            hi = max(record.query_end, record.target_end)
            best = (lo, min(hi, record.query_len))
    return best


# --------------------------------------------------------------------------
# splitting into copies
# --------------------------------------------------------------------------


@dataclass
class TandemCopies:
    """The full copies cut out of one concatemeric read."""

    locus_id: str
    unit_length: int
    copies: list[str] = field(default_factory=list)
    n_partial: int = 0
    identity: float = 0.0
    closure_evidence: str = ""

    @property
    def n_copies(self) -> int:
        return len(self.copies)


def split_into_copies(
    sequence: str, unit_length: int, locus_id: str = ""
) -> TandemCopies:
    """Cut a concatemer into whole tandem copies.

    The read starts at an arbitrary point in the circle, so the copies
    share a phase rather than a biological start; rotation to a canonical
    start happens after the consensus, once there is one sequence to
    rotate.  The incomplete copies at each end are counted but not used:
    they would bias the consensus at the positions they do not cover.
    """
    copies = TandemCopies(locus_id=locus_id, unit_length=unit_length)
    if unit_length <= 0 or len(sequence) < unit_length:
        return copies
    n_full = len(sequence) // unit_length
    for i in range(n_full):
        copies.copies.append(sequence[i * unit_length : (i + 1) * unit_length])
    remainder = len(sequence) - n_full * unit_length
    copies.n_partial = 1 if remainder else 0
    copies.identity = score_unit_length(sequence, unit_length)
    if copies.n_copies >= 2:
        # Two whole copies mean the junction between them was inside one
        # molecule: that is the observation that proves the circle.
        copies.closure_evidence = "tandem_junction"
    return copies


def copies_from_self_overlap(
    sequence: str, overlap: int, locus_id: str = ""
) -> TandemCopies:
    """Handle a read that closes on itself without repeating a whole unit.

    Here the molecule's suffix matches its own prefix, so the junction is
    observed once and the genome is the read minus the duplicated overlap.
    One copy only, so there is nothing to average, and the result carries
    whatever error the read carries.
    """
    unit_length = len(sequence) - overlap
    copies = TandemCopies(locus_id=locus_id, unit_length=unit_length)
    if unit_length <= 0:
        return copies
    copies.copies.append(sequence[:unit_length])
    copies.closure_evidence = "self_overlap"
    copies.identity = score_unit_length(sequence, unit_length) if overlap else 0.0
    return copies


# --------------------------------------------------------------------------
# consensus
# --------------------------------------------------------------------------


@dataclass
class Consensus:
    """A consensus sequence and how well its columns agreed."""

    sequence: str
    n_copies: int
    mean_support: float = 0.0
    min_support: float = 0.0
    n_ambiguous: int = 0
    n_gap_columns: int = 0
    per_position_support: list[float] = field(default_factory=list)


def consensus_from_records(records: Sequence[str]) -> Consensus:
    """Column-wise majority over equal-length sequences.

    Equal length is required and is not a restriction in practice: a
    multiple alignment has equal-length rows by definition, and so does a
    naive split on an exact period.  Aligning the copies first (mafft) is
    what makes this robust to the indel errors that dominate HiFi, since
    a single inserted base would otherwise shift every downstream column
    of one copy.

    A column whose majority is a gap is dropped, which is how an
    alignment column present in a minority of copies is meant to be
    treated.  Ties are broken alphabetically and counted, so an ambiguous
    consensus is visible rather than silent.
    """
    if not records:
        return Consensus(sequence="", n_copies=0)
    lengths = {len(r) for r in records}
    if len(lengths) != 1:
        raise ValueError(
            "consensus needs equal-length sequences; align the copies first "
            f"(got lengths {sorted(lengths)})"
        )

    n = len(records)
    out: list[str] = []
    supports: list[float] = []
    ambiguous = 0
    gap_columns = 0

    for column in zip(*records):
        counts: dict[str, int] = {}
        for base in column:
            key = base.upper()
            counts[key] = counts.get(key, 0) + 1
        best_count = max(counts.values())
        winners = sorted(base for base, count in counts.items() if count == best_count)
        winner = winners[0]
        if len(winners) > 1:
            ambiguous += 1
        if winner == "-":
            gap_columns += 1
            continue
        out.append(winner)
        supports.append(best_count / n)

    return Consensus(
        sequence="".join(out),
        n_copies=n,
        mean_support=sum(supports) / len(supports) if supports else 0.0,
        min_support=min(supports) if supports else 0.0,
        n_ambiguous=ambiguous,
        n_gap_columns=gap_columns,
        per_position_support=supports,
    )


# --------------------------------------------------------------------------
# rotation: giving a circle a start
# --------------------------------------------------------------------------


def least_rotation(sequence: str) -> int:
    """Booth's algorithm: the offset of the lexicographically least rotation.

    Linear time, which matters because the alternative -- generating every
    rotation -- is quadratic and a 8 kb pararetrovirus genome would make
    that 64 million character comparisons for every genome recovered.
    """
    s = sequence + sequence
    n = len(s)
    failure = [-1] * n
    k = 0
    for j in range(1, n):
        sj = s[j]
        i = failure[j - k - 1]
        while i != -1 and sj != s[k + i + 1]:
            if sj < s[k + i + 1]:
                k = j - i - 1
            i = failure[i]
        if sj != s[k + i + 1]:
            if sj < s[k]:
                k = j
            failure[j - k] = -1
        else:
            failure[j - k] = i + 1
    return k


def rotate(sequence: str, offset: int) -> str:
    if not sequence:
        return sequence
    offset %= len(sequence)
    return sequence[offset:] + sequence[:offset]


def canonical_rotation(sequence: str) -> tuple[str, int, str]:
    """Put a circular sequence into a deterministic, strand-independent form.

    A circle has no start and a double-stranded one has no preferred
    strand, so the same molecule can come out of sequencing in many
    equivalent spellings.  Taking the lexicographically least rotation of
    the sequence and of its reverse complement, then the smaller of the
    two, collapses all of them to one — which is what makes two
    recoveries of the same genome comparable, and lets duplicates be
    spotted.

    Returns the rotated sequence, the offset used, and the strand.
    """
    if not sequence:
        return sequence, 0, "+"
    forward_offset = least_rotation(sequence)
    forward = rotate(sequence, forward_offset)
    reverse_sequence = reverse_complement(sequence)
    reverse_offset = least_rotation(reverse_sequence)
    reverse = rotate(reverse_sequence, reverse_offset)
    if reverse < forward:
        return reverse, reverse_offset, "-"
    return forward, forward_offset, "+"


def rotate_to_motif(sequence: str, motif: str) -> tuple[str, int, str] | None:
    """Rotate so a motif sits at position 0, searching both strands.

    Used to put a genome on its biological origin rather than an
    arbitrary one — the conserved nonanucleotide at the rolling-circle
    origin, for instance.  Returns ``None`` when the motif is absent, so
    the caller can fall back to the canonical rotation and say that it
    did, rather than reporting an origin that was never found.
    """
    if not sequence or not motif:
        return None
    target = motif.upper()
    doubled = (sequence + sequence).upper()
    index = doubled.find(target)
    if index != -1 and index < len(sequence):
        return rotate(sequence, index), index, "+"
    reverse_sequence = reverse_complement(sequence)
    doubled = (reverse_sequence + reverse_sequence).upper()
    index = doubled.find(target)
    if index != -1 and index < len(reverse_sequence):
        return rotate(reverse_sequence, index), index, "-"
    return None


# --------------------------------------------------------------------------
# putting it together
# --------------------------------------------------------------------------


@dataclass
class RecoveredGenome:
    """One recovered genome and the evidence behind it."""

    locus_id: str
    sequence: str
    consensus: Consensus
    unit_length_hint: int = 0
    n_partial_copies: int = 0
    closure_evidence: str = ""
    identity_between_copies: float = 0.0
    rotation: str = ""
    strand: str = "+"
    label: str = ""
    baltimore_class: str = ""
    sample_id: str = ""
    species: str = ""
    arm: str = ""
    notes: str = ""

    @property
    def closed(self) -> bool:
        return bool(self.closure_evidence)

    @property
    def length(self) -> int:
        return len(self.sequence)

    def fasta_header(self) -> str:
        parts = [
            self.locus_id,
            f"len={self.length}",
            f"copies={self.consensus.n_copies}",
            f"closed={'yes' if self.closed else 'no'}",
            f"evidence={self.closure_evidence or 'none'}",
            f"mean_support={self.consensus.mean_support:.4f}",
        ]
        if self.label:
            parts.append(f"call={self.label}")
        if self.baltimore_class:
            parts.append(f"class={self.baltimore_class}")
        if self.species:
            parts.append(f"host={self.species.replace(' ', '_')}")
        return " ".join(parts)

    def to_row(self) -> dict[str, str]:
        return {
            "locus_id": self.locus_id,
            "sample_id": self.sample_id,
            "species": self.species,
            "arm": self.arm,
            "label": self.label,
            "baltimore_class": self.baltimore_class,
            "genome_length": str(self.length),
            "unit_length_hint": str(self.unit_length_hint),
            "n_full_copies": str(self.consensus.n_copies),
            "n_partial_copies": str(self.n_partial_copies),
            "closure_evidence": self.closure_evidence,
            "closed": "yes" if self.closed else "no",
            "mean_support": f"{self.consensus.mean_support:.4f}",
            "min_support": f"{self.consensus.min_support:.4f}",
            "n_ambiguous_positions": str(self.consensus.n_ambiguous),
            "n_gap_columns": str(self.consensus.n_gap_columns),
            "identity_between_copies": f"{self.identity_between_copies:.4f}",
            "rotation": self.rotation,
            "strand": self.strand,
            "notes": self.notes,
        }


def recover_from_copies(
    locus_id: str,
    aligned_copies: Sequence[str],
    unit_length_hint: int = 0,
    n_partial_copies: int = 0,
    closure_evidence: str = "",
    identity_between_copies: float = 0.0,
    origin_motif: str | None = None,
) -> RecoveredGenome:
    """Consensus over aligned copies, then rotate to a defined start."""
    consensus = consensus_from_records(list(aligned_copies))
    sequence = consensus.sequence
    rotation = ""
    strand = "+"
    notes: list[str] = []

    if sequence:
        if origin_motif:
            placed = rotate_to_motif(sequence, origin_motif)
            if placed is not None:
                sequence, _offset, strand = placed
                rotation = f"motif:{origin_motif.upper()}"
            else:
                sequence, _offset, strand = canonical_rotation(sequence)
                rotation = "canonical"
                notes.append(
                    f"origin motif {origin_motif.upper()} not found; "
                    "rotated canonically instead"
                )
        else:
            sequence, _offset, strand = canonical_rotation(sequence)
            rotation = "canonical"

    ambiguous = _NON_ACGT.sub("", sequence)
    if len(ambiguous) != len(sequence):
        notes.append(f"{len(sequence) - len(ambiguous)} non-ACGT positions")
    if consensus.n_copies < 2:
        notes.append(
            "one copy only: no averaging, so this carries the read's own error rate"
        )

    return RecoveredGenome(
        locus_id=locus_id,
        sequence=sequence,
        consensus=consensus,
        unit_length_hint=unit_length_hint,
        n_partial_copies=n_partial_copies,
        closure_evidence=closure_evidence,
        identity_between_copies=identity_between_copies,
        rotation=rotation,
        strand=strand,
        notes="; ".join(notes),
    )


def eligible_loci(
    candidates_path: object, calls_path: object | None = None
) -> dict[str, dict[str, str]]:
    """Which loci carry a free circular molecule worth recovering.

    Selection is on the ``circularity`` channel in the candidates table,
    which is the measurement, rather than on the final label.  Any locus
    whose read is concatemeric or self-closing qualifies, not only the
    ones called ``episomal``: an integrated element that is releasing
    circles — the reactivatable case — is exactly where a recovered
    genome is most interesting.  The call is carried alongside so the two
    are never confused in the output.
    """
    labels: dict[str, dict[str, str]] = {}
    if calls_path is not None:
        for row in read_tsv(calls_path):
            locus_id = (row.get("locus_id") or "").strip()
            if locus_id:
                labels[locus_id] = row

    selected: dict[str, dict[str, str]] = {}
    for row in read_tsv(candidates_path):
        locus_id = (row.get("locus_id") or "").strip()
        if not locus_id:
            continue
        if (row.get("circularity") or "").strip() not in ("concatemer", "circular"):
            continue
        merged = dict(row)
        call = labels.get(locus_id)
        if call:
            merged["label"] = call.get("label", "")
        selected[locus_id] = merged
    return selected


def write_genomes(
    fasta_path: object,
    table_path: object,
    genomes: Sequence[RecoveredGenome],
) -> tuple[int, int]:
    """Write the genome FASTA and its metrics table."""
    n_fasta = write_fasta(
        fasta_path, ((g.fasta_header(), g.sequence) for g in genomes if g.sequence)
    )
    n_rows = write_tsv(table_path, GENOME_COLUMNS, (g.to_row() for g in genomes))
    return n_fasta, n_rows
