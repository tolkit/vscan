#!/usr/bin/env python3
"""Turn hallmark hits into candidate loci.

Two modes:

  loci    read an hmmsearch --domtblout table plus the prodigal protein FASTA
          it was searched against, map each hallmark domain back to
          nucleotide coordinates on the parent sequence, merge overlapping
          hits into loci, and write the locus BED, the flank BED and the locus
          table.

  rename  rename the records of a `seqkit subseq --bed` FASTA to the locus_id
          in column 4 of that BED, because seqkit names a subsequence after
          its coordinates rather than after the BED name column.

  chunk   cut sequences longer than prodigal's hard 32 Mbp limit into
          overlapping windows so prodigal will accept them.

  unchunk put prodigal's output back into the ORIGINAL sequence's coordinate
          space, so that nothing downstream ever sees a window.

Why chunk/unchunk exist: prodigal refuses any sequence over 32 Mbp ("Sequence
too long (max 32000000 permitted)") and plant chromosomes routinely exceed
that -- the five-species test hit it on 4 of 5 assemblies, with chromosomes up
to 57.8 Mbp.  Windowing is confined to the prodigal call because the locus
contract above is a contract: `drop_self_alignments` in the Python package
discards an assembly-arm candidate's hit to its own position by matching the
PAF target name against the locus seq_id, so a locus named after a window
rather than after the real chromosome would make every assembly-arm candidate
look integrated.

THE LOCUS DEFINITION LIVES HERE, and it is a contract with the Python
classifier package, which re-derives loci from the same --hits table:

    locus_id = <sample_id>__<seq_id>__<start>_<end>      1-based inclusive
    start    = max(1, hit_start - flank)
    end      = min(sequence_length, hit_end + flank)

On a 20 kb HiFi read the default 20 kb flank keeps the whole read, which is
what the read arm needs: the evidence that classifies the locus -- tandem
copies of a circular unit, or host sequence on both sides of a viral segment
-- is inside the single read.  On an assembly contig the same rule gives a
bounded window instead of a whole chromosome.

If `vscan_classify` grows a `loci` subcommand, this script should be replaced
by a call to it so that one implementation owns the definition.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict

# prodigal writes:  >seqid_3 # 1234 # 2345 # 1 # ID=1_3;partial=00;...
PRODIGAL_HEADER = re.compile(
    r"^>(?P<orf>\S+)\s+#\s+(?P<start>\d+)\s+#\s+(?P<end>\d+)\s+#\s+(?P<strand>-?1)\s+#"
)

# seqkit subseq --bed names records like  seqid_101-20100:.  or  seqid_101-20100
SUBSEQ_NAME = re.compile(r"^(?P<seq>.+)_(?P<start>\d+)-(?P<end>\d+)(?::.*)?$")

# prodigal's hard per-sequence ceiling.  Not configurable in prodigal.
PRODIGAL_MAX_SEQ_BP = 32_000_000

# Default window and overlap for `chunk`.  The window sits under prodigal's
# ceiling with headroom; the overlap must comfortably exceed both the longest
# ORF we expect (a class I polymerase or a caulimovirid polyprotein, ~10 kb)
# and params.flank_bp (20 kb by default), so that no hallmark is lost to a
# window boundary and no candidate window is clipped by one.
CHUNK_WINDOW_BP = 30_000_000
CHUNK_OVERLAP_BP = 100_000

# Separates an original sequence id from a window's 0-based offset.  It carries
# no whitespace, because prodigal truncates its FASTA headers at the first
# space, and `chunk` refuses to run if an input id already contains it.
CHUNK_SEP = "~vcoff~"


def iter_fasta(handle):
    """Yield (header_without_leading_gt, [sequence_lines]) streaming."""
    header = None
    lines = []
    for line in handle:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if header is not None:
                yield header, lines
            header = line[1:]
            lines = []
        elif line:
            lines.append(line)
    if header is not None:
        yield header, lines


def write_fasta(out, name, sequence, width=60):
    out.write(f">{name}\n")
    out.write("".join(
        sequence[i:i + width] + "\n" for i in range(0, len(sequence), width)
    ))


def split_offsets(length, window, overlap):
    """0-based window starts covering `length`, last window clipped to the end."""
    if length <= window:
        return [0]
    step = window - overlap
    offsets = []
    start = 0
    while True:
        offsets.append(start)
        if start + window >= length:
            return offsets
        start += step


def run_chunk(args):
    if args.overlap >= args.window:
        raise SystemExit(
            "candidate_loci.py chunk: --overlap must be smaller than --window"
        )
    if args.window > PRODIGAL_MAX_SEQ_BP:
        raise SystemExit(
            f"candidate_loci.py chunk: --window {args.window} exceeds prodigal's "
            f"limit of {PRODIGAL_MAX_SEQ_BP}"
        )
    n_in = n_out = n_split = 0
    with open(args.fasta) as handle, open(args.out, "w") as out:
        for header, lines in iter_fasta(handle):
            n_in += 1
            name = header.split(maxsplit=1)[0] if header.strip() else header
            if CHUNK_SEP in name:
                raise SystemExit(
                    f"candidate_loci.py chunk: sequence id {name!r} already contains "
                    f"the window separator {CHUNK_SEP!r}, so offsets could not be "
                    "recovered; rename the sequence"
                )
            sequence = "".join(lines)
            offsets = split_offsets(len(sequence), args.window, args.overlap)
            if len(offsets) > 1:
                n_split += 1
            for offset in offsets:
                piece = sequence[offset:offset + args.window]
                label = name if len(offsets) == 1 else f"{name}{CHUNK_SEP}{offset}"
                write_fasta(out, label, piece)
                n_out += 1
    print(
        f"chunk: {n_in} sequences in, {n_out} out, {n_split} split "
        f"(window {args.window} bp, overlap {args.overlap} bp)",
        file=sys.stderr,
    )


def _unchunk_name(orf):
    """(original_seq_id, offset) for a prodigal orf id, which ends in _<geneN>."""
    chunk_name = orf.rsplit("_", 1)[0]
    if CHUNK_SEP not in chunk_name:
        return chunk_name, 0
    original, _, offset = chunk_name.rpartition(CHUNK_SEP)
    try:
        return original, int(offset)
    except ValueError:
        raise SystemExit(
            f"candidate_loci.py unchunk: {chunk_name!r} ends in the window separator "
            f"but {offset!r} is not an integer offset"
        )


def run_unchunk(args):
    """Rewrite prodigal output from window space into original-sequence space.

    Genes lying in the overlap between two windows are called twice.  An exact
    duplicate (same sequence, span and strand) is dropped here.  A near
    duplicate -- the same gene truncated by one window's edge and complete in
    its neighbour, so prodigal gives the two different spans and different
    `partial=` flags -- is kept, and that is harmless: `loci` merges
    overlapping hallmark hits on a sequence into a single locus, so the two
    copies collapse before anything is reported.
    """
    order = []
    by_seq = defaultdict(list)
    seen = set()
    n_in = n_dup = 0
    with open(args.proteins) as handle:
        for header, lines in iter_fasta(handle):
            n_in += 1
            match = PRODIGAL_HEADER.match(">" + header)
            if not match:
                raise SystemExit(
                    f"candidate_loci.py unchunk: could not parse prodigal header "
                    f"{header!r}"
                )
            original, offset = _unchunk_name(match.group("orf"))
            start = int(match.group("start")) + offset
            end = int(match.group("end")) + offset
            strand = match.group("strand")
            key = (original, start, end, strand)
            if key in seen:
                n_dup += 1
                continue
            seen.add(key)
            if original not in by_seq:
                order.append(original)
            # Everything after the 4th '#' is prodigal's own attribute string.
            parts = header.split("#")
            attrs = parts[4].strip() if len(parts) > 4 else ""
            by_seq[original].append((start, end, strand, attrs, lines))

    n_out = 0
    with open(args.out_proteins, "w") as out:
        for original in order:
            for index, (start, end, strand, attrs, lines) in enumerate(
                sorted(by_seq[original]), start=1
            ):
                suffix = f" # {attrs}" if attrs else ""
                out.write(f">{original}_{index} # {start} # {end} # {strand}{suffix}\n")
                out.write("".join(line + "\n" for line in lines))
                n_out += 1

    if args.gff and args.out_gff:
        with open(args.gff) as handle, open(args.out_gff, "w") as out:
            out.write(
                "# Coordinates rewritten by candidate_loci.py unchunk: prodigal ran on\n"
                "# overlapping windows of sequences over its 32 Mbp limit, and feature\n"
                "# rows below are back in original-sequence space.  prodigal's own\n"
                "# per-sequence comment blocks still describe the windows it saw.\n"
            )
            for line in handle:
                if line.startswith("#"):
                    out.write(line)
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9 or CHUNK_SEP not in fields[0]:
                    out.write(line)
                    continue
                original, _, offset = fields[0].rpartition(CHUNK_SEP)
                fields[0] = original
                fields[3] = str(int(fields[3]) + int(offset))
                fields[4] = str(int(fields[4]) + int(offset))
                out.write("\t".join(fields) + "\n")

    print(
        f"unchunk: {n_in} proteins in, {n_out} out, {n_dup} exact duplicates from "
        f"window overlaps dropped",
        file=sys.stderr,
    )


def read_prodigal_coords(path):
    """orf_id -> (parent_seq_id, nt_start, nt_end, strand) from FASTA headers.

    prodigal puts the nucleotide span of every protein in its FASTA header,
    so the GFF is not needed to get back to genome coordinates.  The parent
    sequence id is the orf id with prodigal's trailing _N removed.
    """
    coords = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            match = PRODIGAL_HEADER.match(line.rstrip("\n"))
            if not match:
                continue
            orf = match.group("orf")
            parent = orf.rsplit("_", 1)[0]
            coords[orf] = (
                parent,
                int(match.group("start")),
                int(match.group("end")),
                int(match.group("strand")),
            )
    return coords


def read_lengths(path):
    lengths = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            try:
                lengths[fields[0]] = int(fields[-1])
            except ValueError:  # a header line, if seqkit ever writes one
                continue
    return lengths


def read_profile_classes(path):
    classes = {}
    if not path:
        return classes
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2 or fields[0] == "profile_id":
                continue
            classes[fields[0]] = fields[1]
    return classes


def protein_to_nucleotide(orf_start, orf_end, strand, env_from, env_to):
    """Map an envelope span in protein coordinates onto the parent sequence.

    env_from/env_to are 1-based inclusive residue positions within the ORF.
    """
    if strand >= 0:
        start = orf_start + (env_from - 1) * 3
        end = orf_start + env_to * 3 - 1
    else:
        end = orf_end - (env_from - 1) * 3
        start = orf_end - env_to * 3 + 1
    if start > end:
        start, end = end, start
    return max(1, start), end


def read_hits(path, coords):
    """Yield one record per hallmark domain hit, in nucleotide coordinates."""
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 22:
                continue
            orf = fields[0]
            if orf not in coords:
                # a protein that is not in the FASTA we were given: skip
                # rather than guess its coordinates
                continue
            parent, orf_start, orf_end, strand = coords[orf]
            profile = fields[3]
            domain_score = float(fields[13])
            i_evalue = float(fields[12])
            env_from = int(fields[19])
            env_to = int(fields[20])
            hit_start, hit_end = protein_to_nucleotide(
                orf_start, orf_end, strand, env_from, env_to
            )
            yield {
                "seq_id": parent,
                "orf": orf,
                "strand": "+" if strand >= 0 else "-",
                "hit_start": hit_start,
                "hit_end": hit_end,
                "profile_id": profile,
                "bitscore": domain_score,
                "evalue": i_evalue,
            }


def read_decoy_best(path):
    """Best full-sequence decoy bit score per ORF.

    Full-sequence rather than per-domain, to match what vscan_classify's
    evidence builder compares a locus against.  The two gates must not
    disagree: this one runs first and decides what gets paid for, so it has to
    be the more permissive of the pair.
    """
    best = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 22:
                continue
            try:
                score = float(fields[7])
            except ValueError:
                continue
            orf = fields[0]
            if score > best.get(orf, 0.0):
                best[orf] = score
    return best


def merge_hits(hits):
    """Merge overlapping hits on the same sequence into one locus each.

    Several profiles hitting the same ORF, or several domains of one profile,
    are one locus with one best-supporting profile -- not several loci that
    would each be counted separately in the survey.
    """
    by_seq = defaultdict(list)
    for hit in hits:
        by_seq[hit["seq_id"]].append(hit)

    loci = []
    for seq_id, seq_hits in by_seq.items():
        seq_hits.sort(key=lambda h: (h["hit_start"], h["hit_end"]))
        current = None
        for hit in seq_hits:
            if current is None or hit["hit_start"] > current["hit_end"]:
                if current is not None:
                    loci.append(current)
                current = dict(hit)
                continue
            current["hit_end"] = max(current["hit_end"], hit["hit_end"])
            if hit["bitscore"] > current["bitscore"]:
                current["profile_id"] = hit["profile_id"]
                current["bitscore"] = hit["bitscore"]
                current["evalue"] = hit["evalue"]
                current["strand"] = hit["strand"]
                # `orf` has to follow `bitscore`: the decoy margin is measured
                # on the ORF carrying the locus's best hit, and leaving this
                # pointing at the first hit of the merge group would compare
                # one ORF's hallmark against another ORF's decoys.
                current["orf"] = hit["orf"]
        if current is not None:
            loci.append(current)
    loci.sort(key=lambda locus: (locus["seq_id"], locus["hit_start"]))
    return loci


REJECTED_COLUMNS = (
    "seq_id",
    "hit_start",
    "hit_end",
    "strand",
    "orf",
    "profile_id",
    "profile_bitscore",
    "decoy_bitscore",
    "margin",
)

LOCUS_TABLE_COLUMNS = (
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
    "hit_start",
    "hit_end",
)


def run_loci(args):
    coords = read_prodigal_coords(args.proteins)
    lengths = read_lengths(args.lengths)
    classes = read_profile_classes(args.profile_classes)
    loci = merge_hits(read_hits(args.hits, coords))

    # The specificity gate, applied here and not only in the classifier.
    #
    # Every structural channel downstream runs per locus: flank mapping,
    # all-vs-all self-alignment, per-base coverage.  On the five-species pilot
    # each sample produced 1115-5702 loci of which 3-216 cleared the margin, so
    # 94-99.8% of that work was spent on loci that could not survive.  Paying
    # for minimap2 -P --dual=yes over 44-282 Mbp of such sequence is what made
    # SELF_ALIGN exceed a four-hour wall clock on three read samples.
    #
    # The classifier still recomputes the margin and stays the authority on it.
    # This filter is deliberately the more permissive of the two -- it compares
    # against the best decoy on the locus's own ORF, where the classifier
    # compares against any ORF overlapping the hallmark span -- so it cannot
    # drop a locus the classifier would have kept.
    #
    # Rejected loci are written out rather than dropped silently: an empty
    # result and a gated-away result are different findings.
    rejected = []
    if args.decoys:
        decoy_best = read_decoy_best(args.decoys)
        kept = []
        for locus in loci:
            locus["decoy_bitscore"] = decoy_best.get(locus["orf"], 0.0)
            locus["margin"] = locus["bitscore"] - locus["decoy_bitscore"]
            (kept if locus["margin"] >= args.min_margin else rejected).append(locus)
        loci = kept

    seen = set()
    rows = []
    bed = []
    flanks = []

    for locus in loci:
        seq_id = locus["seq_id"]
        seq_len = lengths.get(seq_id)
        if seq_len is None:
            print(
                f"candidate_loci.py: no length for sequence {seq_id!r}; skipping",
                file=sys.stderr,
            )
            continue
        start = max(1, locus["hit_start"] - args.flank)
        end = min(seq_len, locus["hit_end"] + args.flank)
        locus_id = f"{args.sample_id}__{seq_id}__{start}_{end}"
        if locus_id in seen:
            continue
        seen.add(locus_id)

        rows.append(
            {
                "locus_id": locus_id,
                "sample_id": args.sample_id,
                "species": args.species,
                "taxid": args.taxid,
                "assembly_accession": args.assembly_accession,
                "arm": args.arm,
                "seq_id": seq_id,
                "start": start,
                "end": end,
                "strand": locus["strand"],
                "baltimore_class": classes.get(locus["profile_id"], ""),
                "profile_id": locus["profile_id"],
                "profile_bitscore": f"{locus['bitscore']:.1f}",
                "profile_evalue": f"{locus['evalue']:.3g}",
                "hit_start": locus["hit_start"],
                "hit_end": locus["hit_end"],
            }
        )

        # BED is 0-based half-open.
        bed.append(
            (seq_id, start - 1, end, locus_id, f"{locus['bitscore']:.1f}", locus["strand"])
        )

        # The flanks: the window either side of the hallmark hit itself.  An
        # empty flank (hit running to the end of a read) is omitted rather
        # than written as a zero-length interval.
        left_start, left_end = start - 1, locus["hit_start"] - 1
        right_start, right_end = locus["hit_end"], end
        if left_end > left_start:
            flanks.append(
                (seq_id, left_start, left_end, f"{locus_id}:left", "0", locus["strand"])
            )
        if right_end > right_start:
            flanks.append(
                (seq_id, right_start, right_end, f"{locus_id}:right", "0", locus["strand"])
            )

    with open(args.out_table, "w") as handle:
        handle.write("\t".join(LOCUS_TABLE_COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[column]) for column in LOCUS_TABLE_COLUMNS) + "\n")

    with open(args.out_bed, "w") as handle:
        for record in bed:
            handle.write("\t".join(str(field) for field in record) + "\n")

    if args.out_flanks:
        with open(args.out_flanks, "w") as handle:
            for record in flanks:
                handle.write("\t".join(str(field) for field in record) + "\n")

    if args.out_rejected:
        with open(args.out_rejected, "w") as handle:
            handle.write("\t".join(REJECTED_COLUMNS) + "\n")
            for locus in rejected:
                handle.write(
                    "\t".join(
                        (
                            locus["seq_id"],
                            str(locus["hit_start"]),
                            str(locus["hit_end"]),
                            locus["strand"],
                            locus["orf"],
                            locus["profile_id"],
                            f"{locus['bitscore']:.1f}",
                            f"{locus['decoy_bitscore']:.1f}",
                            f"{locus['margin']:.1f}",
                        )
                    )
                    + "\n"
                )

    print(
        f"candidate_loci.py: {len(rows)} candidate loci from {args.hits}"
        + (
            f"; {len(rejected)} rejected below margin {args.min_margin:g}"
            if args.decoys
            else "; no decoy library given, margin gate NOT applied"
        ),
        file=sys.stderr,
    )


def run_rename(args):
    """Rename seqkit subseq output to the locus_id from the BED name column."""
    wanted = {}
    order = []
    with open(args.bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            seq_id, start, end, name = fields[0], int(fields[1]), int(fields[2]), fields[3]
            wanted[(seq_id, start + 1, end)] = name
            order.append(name)

    records = []
    with open(args.fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                records.append([line.rstrip("\n")[1:], []])
            elif records:
                records[-1][1].append(line.rstrip("\n"))

    matched = 0
    renamed = []
    for name, sequence in records:
        record_id = name.split()[0]
        match = SUBSEQ_NAME.match(record_id)
        key = None
        if match:
            key = (match.group("seq"), int(match.group("start")), int(match.group("end")))
        if key in wanted:
            renamed.append((wanted[key], sequence))
            matched += 1
        else:
            renamed.append((None, sequence))

    if matched != len(records):
        # Fall back to BED order only if the counts agree exactly: seqkit
        # emits one record per BED line, in order, so this is safe, but it is
        # a fallback and says so.
        if len(records) == len(order):
            print(
                "candidate_loci.py: could not parse coordinates from "
                f"{len(records) - matched} of {len(records)} record names; "
                "falling back to BED order",
                file=sys.stderr,
            )
            renamed = [
                (order[index], sequence) for index, (_name, sequence) in enumerate(records)
            ]
        else:
            raise SystemExit(
                f"candidate_loci.py: {len(records)} sequences but {len(order)} BED "
                "intervals, and record names could not be matched to coordinates"
            )

    with open(args.out, "w") as handle:
        for name, sequence in renamed:
            handle.write(f">{name}\n")
            for chunk in sequence:
                handle.write(chunk + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="mode", required=True)

    loci = sub.add_parser("loci", help="hallmark hits -> candidate loci")
    loci.add_argument("--hits", required=True, help="hmmsearch --domtblout table")
    loci.add_argument("--proteins", required=True, help="prodigal protein FASTA")
    loci.add_argument("--lengths", required=True, help="seq_id<TAB>length")
    loci.add_argument("--profile-classes", default=None, help="profile_id<TAB>class")
    loci.add_argument("--sample-id", required=True)
    loci.add_argument("--species", default="")
    loci.add_argument("--taxid", default="")
    loci.add_argument("--assembly-accession", default="")
    loci.add_argument("--arm", default="", choices=["", "assembly", "read"])
    loci.add_argument("--flank", type=int, default=20000)
    loci.add_argument(
        "--decoys",
        default=None,
        help="hmmsearch --domtblout against the decoy library; without it the "
        "margin gate is not applied and every hallmark hit becomes a locus",
    )
    loci.add_argument(
        "--min-margin",
        type=float,
        default=10.0,
        help="minimum bit-score margin over the best decoy on the same ORF",
    )
    loci.add_argument(
        "--out-rejected", default=None, help="TSV of loci dropped by the margin gate"
    )
    loci.add_argument("--out-bed", required=True)
    loci.add_argument("--out-flanks", default=None)
    loci.add_argument("--out-table", required=True)
    loci.set_defaults(func=run_loci)

    rename = sub.add_parser("rename", help="rename seqkit subseq output to locus ids")
    rename.add_argument("--fasta", required=True)
    rename.add_argument("--bed", required=True)
    rename.add_argument("--out", required=True)
    rename.set_defaults(func=run_rename)

    chunk = sub.add_parser(
        "chunk", help="cut over-long sequences into overlapping windows for prodigal"
    )
    chunk.add_argument("--fasta", required=True)
    chunk.add_argument("--window", type=int, default=CHUNK_WINDOW_BP)
    chunk.add_argument("--overlap", type=int, default=CHUNK_OVERLAP_BP)
    chunk.add_argument("--out", required=True)
    chunk.set_defaults(func=run_chunk)

    unchunk = sub.add_parser(
        "unchunk", help="put prodigal output back into original-sequence coordinates"
    )
    unchunk.add_argument("--proteins", required=True)
    unchunk.add_argument("--gff", default=None)
    unchunk.add_argument("--out-proteins", required=True)
    unchunk.add_argument("--out-gff", default=None)
    unchunk.set_defaults(func=run_unchunk)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
