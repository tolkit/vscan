#!/usr/bin/env python3
"""Rejoin truth to the blind spike-in runs, for `vscan_classify.cli lod`.

Inputs:

  --calls      the pooled calls.tsv from every spiked read-arm run
  --manifest   the pooled manifest written by SPIKE_IN, one row per spiked
               sample: sample_id, parent_id, abundance_per_million,
               host_reads, injected_reads, virus

THE DETECTION RULE, and why it is this one: each host read set is also run at
abundance 0, with no viral reads injected.  A locus counts as detected at
abundance a if it appears in that host's spiked run and NOT in its own
abundance-0 control.  Comparing against the control, rather than against a
name pattern on the simulated reads, keeps host-derived candidates -- the very
false positives the decoy gate exists to suppress -- out of the recall
numerator, and keeps the re-run blind: nothing in the read set or the call
table says which reads were injected.

Loci are compared with the sample_id prefix stripped off the locus_id, since
locus_id is <sample_id>__<seq_id>__<start>_<end> and the sample id differs
between the control and each spiked run of the same host reads.

Output: one row per spiked sample, which is what the LOD curve is fitted to.
"""

from __future__ import annotations

import argparse
from collections import defaultdict

OUT_COLUMNS = (
    "sample_id",
    "parent_id",
    "abundance_per_million",
    "host_reads",
    "injected_reads",
    "virus",
    "detected",
    "n_novel_calls",
    "locus_id",
    "call_label",
    "structure",
    "activity",
    "confidence",
    "margin",
)


def read_tsv(path):
    with open(path) as handle:
        header = None
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            # collectFile(keepHeader) leaves one header, but be tolerant of a
            # repeated one if the pooling ever changes.
            if fields == header:
                continue
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            yield dict(zip(header, fields))


def strip_sample(locus_id, sample_id):
    prefix = f"{sample_id}__"
    return locus_id[len(prefix):] if locus_id.startswith(prefix) else locus_id


def as_float(value, default=float("-inf")):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--calls", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    manifest = list(read_tsv(args.manifest))

    calls_by_sample = defaultdict(list)
    for row in read_tsv(args.calls):
        calls_by_sample[row.get("sample_id", "")].append(row)

    # The abundance-0 control per host read set.
    controls = {}
    for row in manifest:
        if as_float(row["abundance_per_million"], 0.0) == 0.0:
            controls[row["parent_id"]] = row["sample_id"]

    control_loci = {}
    for parent_id, sample_id in controls.items():
        control_loci[parent_id] = {
            strip_sample(call.get("locus_id", ""), sample_id)
            for call in calls_by_sample.get(sample_id, [])
        }

    rows = []
    for entry in manifest:
        sample_id = entry["sample_id"]
        parent_id = entry["parent_id"]
        if parent_id not in control_loci:
            raise SystemExit(
                f"spikein_table.py: no abundance-0 control for {parent_id!r}; "
                "params.spike_abundances must include 0"
            )
        baseline = control_loci[parent_id]

        novel = [
            call
            for call in calls_by_sample.get(sample_id, [])
            if strip_sample(call.get("locus_id", ""), sample_id) not in baseline
        ]
        best = max(novel, key=lambda call: as_float(call.get("margin")), default=None)

        rows.append(
            {
                "sample_id": sample_id,
                "parent_id": parent_id,
                "abundance_per_million": entry["abundance_per_million"],
                "host_reads": entry["host_reads"],
                "injected_reads": entry["injected_reads"],
                "virus": entry["virus"],
                "detected": "1" if novel else "0",
                "n_novel_calls": str(len(novel)),
                "locus_id": best.get("locus_id", "") if best else "",
                "call_label": best.get("label", "") if best else "",
                "structure": best.get("structure", "") if best else "",
                "activity": best.get("activity", "") if best else "",
                "confidence": best.get("confidence", "") if best else "",
                "margin": best.get("margin", "") if best else "",
            }
        )

    rows.sort(key=lambda row: (row["parent_id"], as_float(row["abundance_per_million"], 0.0)))

    with open(args.out, "w") as handle:
        handle.write("\t".join(OUT_COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[column]) for column in OUT_COLUMNS) + "\n")


if __name__ == "__main__":
    main()
