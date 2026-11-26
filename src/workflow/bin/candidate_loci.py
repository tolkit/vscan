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
        if current is not None:
            loci.append(current)
    loci.sort(key=lambda locus: (locus["seq_id"], locus["hit_start"]))
    return loci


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

    print(
        f"candidate_loci.py: {len(rows)} candidate loci from {args.hits}",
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
    loci.add_argument("--out-bed", required=True)
    loci.add_argument("--out-flanks", default=None)
    loci.add_argument("--out-table", required=True)
    loci.set_defaults(func=run_loci)

    rename = sub.add_parser("rename", help="rename seqkit subseq output to locus ids")
    rename.add_argument("--fasta", required=True)
    rename.add_argument("--bed", required=True)
    rename.add_argument("--out", required=True)
    rename.set_defaults(func=run_rename)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
