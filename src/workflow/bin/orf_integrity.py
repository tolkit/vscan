#!/usr/bin/env python3
"""Summarise ORF integrity per candidate locus from a tblastn table.

Input is the tblastn of reference viral proteins against the candidate loci,
with this output format (set in modules/local/orf_integrity.nf):

    6 qseqid sseqid pident length qstart qend sstart send sframe evalue \\
      bitscore qlen slen sseq

Three things are read off it, per locus, using the single best-supported
reference protein (highest summed bit score):

  orf_frameshifts       distinct subject frames used by that protein's HSPs on
                        the dominant strand, minus one.  One protein aligning
                        to one locus in two frames is the signature of a
                        frameshift between them.
  orf_premature_stops   '*' characters inside the translated subject
                        alignment, which is why `sseq` is in the format.  A
                        single trailing stop is the real stop codon and is not
                        counted.
  orf_coverage          fraction of the reference protein covered by the union
                        of its HSP query intervals.

A locus with no tblastn hit gets no row: the evidence step then leaves the
channel empty ("never measured") rather than recording an intact or disrupted
ORF that was never examined.
"""

from __future__ import annotations

import argparse
from collections import defaultdict

OUT_COLUMNS = (
    "locus_id",
    "orf_frameshifts",
    "orf_premature_stops",
    "orf_coverage",
    "orf_best_reference",
    "orf_best_bitscore",
)


def read_hsps(path):
    """locus -> reference -> list of HSP dicts."""
    hsps = defaultdict(lambda: defaultdict(list))
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 14:
                continue
            hsps[fields[1]][fields[0]].append(
                {
                    "qstart": int(fields[4]),
                    "qend": int(fields[5]),
                    "sstart": int(fields[6]),
                    "send": int(fields[7]),
                    "sframe": int(fields[8]),
                    "bitscore": float(fields[10]),
                    "qlen": int(fields[11]),
                    "sseq": fields[13],
                }
            )
    return hsps


def union_length(intervals):
    """Total length covered by a set of 1-based inclusive intervals."""
    if not intervals:
        return 0
    merged = []
    for start, end in sorted((min(a, b), max(a, b)) for a, b in intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return sum(end - start + 1 for start, end in merged)


def count_internal_stops(sseq):
    """'*' inside the aligned translation, not counting a single trailing one."""
    stripped = sseq.rstrip("-")
    if stripped.endswith("*"):
        stripped = stripped[:-1]
    return stripped.count("*")


def summarise(locus_hsps):
    """Pick the best reference for one locus and summarise its alignment."""
    best_reference = None
    best_total = -1.0
    for reference, records in locus_hsps.items():
        total = sum(record["bitscore"] for record in records)
        if total > best_total:
            best_total = total
            best_reference = reference

    records = locus_hsps[best_reference]

    # Dominant strand first: a reference protein may align to both strands of
    # a locus that contains two copies, and mixing them would read as a
    # frameshift where there is none.
    by_strand = defaultdict(list)
    for record in records:
        by_strand["+" if record["sframe"] > 0 else "-"].append(record)
    dominant = max(
        by_strand.values(), key=lambda group: sum(r["bitscore"] for r in group)
    )

    frames = {record["sframe"] for record in dominant}
    frameshifts = max(0, len(frames) - 1)
    stops = sum(count_internal_stops(record["sseq"]) for record in dominant)
    qlen = dominant[0]["qlen"]
    covered = union_length([(record["qstart"], record["qend"]) for record in dominant])
    coverage = covered / qlen if qlen else 0.0

    return {
        "orf_frameshifts": frameshifts,
        "orf_premature_stops": stops,
        "orf_coverage": f"{coverage:.4f}",
        "orf_best_reference": best_reference,
        "orf_best_bitscore": f"{sum(r['bitscore'] for r in dominant):.1f}",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tblastn", required=True, help="tblastn tabular output")
    parser.add_argument(
        "--loci",
        required=False,
        default=None,
        help="locus table, used only to order the output and warn about loci "
        "with no reference alignment",
    )
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    hsps = read_hsps(args.tblastn)

    order = list(hsps)
    if args.loci:
        order = []
        with open(args.loci) as handle:
            for index, line in enumerate(handle):
                if index == 0:
                    continue
                locus_id = line.split("\t")[0].strip()
                if locus_id in hsps:
                    order.append(locus_id)

    with open(args.out, "w") as handle:
        handle.write("\t".join(OUT_COLUMNS) + "\n")
        for locus_id in order:
            summary = summarise(hsps[locus_id])
            summary["locus_id"] = locus_id
            handle.write("\t".join(str(summary[column]) for column in OUT_COLUMNS) + "\n")


if __name__ == "__main__":
    main()
