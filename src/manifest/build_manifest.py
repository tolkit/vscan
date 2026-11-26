#!/usr/bin/env python3
"""Build the bounded, pre-registered sampling manifest for the vscan DNA-virus pilot.

Why this exists
---------------
The pilot must NOT say "we will compile all available DToL genome assemblies".
That reads as an unbounded commitment. This script replaces it with a named,
bounded, pre-registered subset of roughly 120 streptophyte assemblies, drawn by
a stated deterministic rule from a recorded snapshot of GoaT, with a hash over
the selected rows so the subset cannot drift silently between writing the
proposal and running the survey.

What it does
------------
1. Pulls one row per candidate assembly from the GoaT *assembly* index with
   ``goat-cli`` (or reads a saved CSV dump with ``--cached-csv``, so the
   selection re-runs offline and reproduces exactly).
2. Filters that frame down to eligible assemblies (see ``eligible_rows``).
3. Allocates the target sample size across taxonomic orders by a largest
   remainder rule on sqrt-compressed availability, with Brassicales given a
   fixed over-sampled share and sub-stratified by family.
4. Reserves a positive-control stratum from lineages where endogenous viral
   element content is known to be high.
5. Draws species within each stratum by a seeded shuffle, so the draw is random
   (not cherry-picked) yet exactly reproducible from ``--seed``.
6. Writes ``manifest.tsv`` plus ``manifest.json`` recording the exact query, the
   date, the goat-cli version, the seed, the per-stratum counts, and a sha256
   over the manifest rows.

Usage
-----
    python3 build_manifest.py --out-dir out
    python3 build_manifest.py --out-dir out --target-n 120 --seed 20261126
    python3 build_manifest.py --out-dir out --dry-run
    python3 build_manifest.py --out-dir out --cached-csv out/goat_assembly_dump.csv
    python3 build_manifest.py --verify out

Only the standard library is used. pandas is deliberately not imported: the
whole point of this script is that someone can read it and see exactly which
rows were chosen and why.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import math
import os
import random
import subprocess
import sys

# ---------------------------------------------------------------------------
# the GoaT query
# ---------------------------------------------------------------------------

# The root of the sampling frame. Streptophyta with -d (all descendants) is the
# land plants plus the charophyte green algae, which is what the pilot means by
# "plant genomes".
ROOT_TAXON = "Streptophyta"

# Columns goat-cli actually returns for
#   goat-cli assembly search -t Streptophyta -d -R species -a -c -s -b -F csv
# checked against the live API on 2026-11-26 rather than guessed.
#
# -R species is used rather than -R family because "all ranks up to the given
# rank" means it also yields the `species` and `genus` columns. Those matter:
# about 9% of plant assembly rows sit at subspecies, varietas or forma rank, and
# without a species column two subspecies of one plant would be drawn as two
# independent samples. `genus` likewise lets the positive-control lineages be
# matched on the real taxonomy instead of by splitting the name string.
GOAT_COLUMNS = [
    "taxon_id",
    "taxon_rank",
    "scientific_name",
    "assembly_id",      # the GCA accession - one row per assembly
    "species",          # the binomial, even when the row's own rank is lower
    "genus",
    "family",
    "order",
    "class",
    "phylum",
    "kingdom",
    "superkingdom",
    "assembly_level",   # -a
    "assembly_span",    # -a
    "busco_completeness",  # -b
    "busco_lineage",
    "busco_string",
    "contig_count",     # -c
    "contig_l50",
    "contig_n50",
    "scaffold_count",   # -s
    "scaffold_l50",
    "scaffold_n50",
]

# Note on server-side filtering: the ordered-keyword form
# ``-e 'assembly_level >= chromosome'`` returns HTTP 500 from the GoaT API on
# the *assembly* index (it works on the taxon index), so we do not use it. The
# list form ``-e 'assembly_level = chromosome,complete genome'`` does work, but
# we deliberately pull the frame UNFILTERED and apply every filter here in
# python instead. Two reasons: the saved CSV dump is then the complete frame, so
# ``--cached-csv`` reproduces the whole selection including the filtering step;
# and the positive-control genera can be drawn with a relaxed level filter
# without needing a second network query.


def goat_argv(size: int) -> list[str]:
    """The exact goat-cli command used to pull the frame."""
    return [
        "goat-cli",
        "assembly", "search",
        "-t", ROOT_TAXON,
        "-d",                 # all descendants of the root taxon
        "-R", "species",      # species + genus + family + order + ... columns
        "-a",                 # assembly level and span
        "-c",                 # contig count / l50 / n50
        "-s",                 # scaffold count / l50 / n50
        "-b",                 # BUSCO completeness, lineage, string
        "--size", str(size),  # the default is 50; raise it or the frame is a stub
        "-F", "csv",
    ]


# ---------------------------------------------------------------------------
# eligibility
# ---------------------------------------------------------------------------

# Assembly levels we will screen, in descending preference order. Read-level
# work (the HiFi arm of the project) is manifested separately; this manifest is
# the assembly arm, and a contig-level draft is not a usable substrate for
# asking whether a viral insertion is a fossil, an integrated element or an
# episome, because the flanking host context is what answers that.
ACCEPTED_LEVELS = ["Complete Genome", "Chromosome"]

# Levels allowed for the positive-control stratum. Controls exist to prove the
# pipeline detects what is known to be there, so a good scaffold-level assembly
# of a lineage with documented EVEs is worth more than nothing.
CONTROL_LEVELS = ["Complete Genome", "Chromosome", "Scaffold"]


# ---------------------------------------------------------------------------
# positive controls
# ---------------------------------------------------------------------------

# Lineages where endogenous viral element content is known to be high, used as
# the pipeline's positive controls: if the screen does not find EVEs here, the
# screen is broken, and that is a far cheaper thing to discover than a false
# negative spread over 120 genomes.
#
# Genus names only - taxids are resolved from the GoaT rows at run time rather
# than hard-coded, so there is no invented identifier anywhere in this file.
#
# CITATIONS ARE TODO. Each entry below names a well known endogenous element,
# but the reference for it must be added by a human before this goes into a
# grant application; see README.md.
POSITIVE_CONTROL_GENERA = {
    "Musa": "endogenous banana streak virus (eBSV); citation TODO",
    "Nicotiana": "endogenous pararetroviruses and geminivirus-related DNA; citation TODO",
    "Petunia": "endogenous petunia vein clearing virus (ePVCV); citation TODO",
    "Oryza": "endogenous rice tungro bacilliform virus (eRTBV); citation TODO",
}

# The over-sampled focal order. One of the project's three hypotheses is
# specifically about whether the apparent sparsity of the Brassicaceae DNA
# virome is a detection artefact, which cannot be tested on a proportional
# share of Brassicales assemblies.
FOCAL_ORDER = "Brassicales"


# ---------------------------------------------------------------------------
# pulling the frame
# ---------------------------------------------------------------------------

def tool_version(cmd: list[str]) -> str:
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        return (out.stdout or out.stderr).strip().splitlines()[0]
    except Exception as exc:          # noqa: BLE001 - version is informational
        return f"unknown ({exc})"


def fetch_frame(size: int) -> tuple[str, list[str]]:
    """Run goat-cli and return (csv_text, warnings)."""
    argv = goat_argv(size)
    print("# running: " + " ".join(argv), file=sys.stderr)
    proc = subprocess.run(argv, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(
            "ERROR: goat-cli failed (exit %d).\n%s\n"
            "If there is no network here, re-run with --cached-csv pointing at a "
            "saved dump." % (proc.returncode, proc.stderr.strip())
        )
    warnings = [ln for ln in proc.stderr.splitlines() if ln.strip()]
    # goat-cli prints a warning to stderr when --size truncated the result set.
    # That silently shrinking the frame is exactly the kind of drift the
    # manifest hash exists to catch, so it is a hard error, not a warning.
    for ln in warnings:
        if "was less than the number of results returned" in ln:
            raise SystemExit(
                "ERROR: --size %d truncated the GoaT result set:\n  %s\n"
                "Raise --size (max 50000) so the frame is complete." % (size, ln)
            )
    return proc.stdout, warnings


def parse_frame(csv_text: str) -> list[dict[str, str]]:
    reader = csv.DictReader(io.StringIO(csv_text))
    if reader.fieldnames is None:
        raise SystemExit("ERROR: empty CSV - no header row.")
    missing = [c for c in ("assembly_id", "scientific_name", "taxon_id", "species",
                           "genus", "family", "order", "assembly_level")
               if c not in reader.fieldnames]
    if missing:
        raise SystemExit(
            "ERROR: the CSV is missing columns %s.\nGot: %s\n"
            "The goat-cli flags in goat_argv() and GOAT_COLUMNS have probably "
            "drifted apart." % (missing, reader.fieldnames)
        )
    return [dict(row) for row in reader]


# ---------------------------------------------------------------------------
# filtering and de-duplication
# ---------------------------------------------------------------------------

def as_int(value: str | None) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def as_float(value: str | None) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def eligible_rows(rows, levels, min_span):
    """Rows that can be screened at all.

    Stated so a reviewer can check it:
      * an assembly accession is present
      * the assembly level is in ``levels``
      * the taxonomic order is known (it is the stratification variable, so a
        row without one cannot be placed in a stratum)
      * the species binomial is known (the de-duplication unit is the species,
        not the submitted taxon, so a genus-rank or unranked row is dropped)
      * the assembly span is at least ``min_span`` (drops organelle-only and
        fragment submissions that carry a plant taxid)
    """
    keep = []
    for row in rows:
        if not (row.get("assembly_id") or "").strip():
            continue
        if (row.get("assembly_level") or "").strip() not in levels:
            continue
        if not (row.get("order") or "").strip():
            continue
        if not (row.get("species") or "").strip():
            continue
        if as_int(row.get("assembly_span")) < min_span:
            continue
        keep.append(row)
    return keep


def assembly_quality_key(row):
    """Deterministic 'best assembly for this species' ordering (higher = better).

    Used ONLY to pick between several assemblies of the SAME species, never to
    pick between species - species are drawn at random within a stratum so the
    sample cannot be accused of cherry-picking the prettiest genomes.
    """
    level = (row.get("assembly_level") or "").strip()
    level_rank = len(ACCEPTED_LEVELS) - ACCEPTED_LEVELS.index(level) \
        if level in ACCEPTED_LEVELS else 0
    return (
        level_rank,
        as_int(row.get("scaffold_n50")),
        as_int(row.get("contig_n50")),
        as_float(row.get("busco_completeness")),
        row.get("assembly_id") or "",      # final tiebreak: lexicographic, stable
    )


def one_per_species(rows):
    """Collapse to one assembly per species binomial.

    Without this, a species with eight submitted assemblies would get eight
    chances of being drawn, and the sample would be a sample of submissions
    rather than of plants. Keying on the `species` column rather than on
    `taxon_id` also folds subspecies, varietas and forma rows into their
    species, so *Oryza sativa* Japonica Group and *Oryza sativa* aus subgroup
    count once between them.
    """
    best: dict[str, dict] = {}
    for row in rows:
        key = (row.get("species") or "").strip()
        if not key:
            continue
        if key not in best or assembly_quality_key(row) > assembly_quality_key(best[key]):
            best[key] = row
    return [best[k] for k in sorted(best)]


# ---------------------------------------------------------------------------
# allocation
# ---------------------------------------------------------------------------

def largest_remainder(weights: dict[str, float], total: int, caps: dict[str, int]):
    """Hand out ``total`` slots over ``weights``, respecting per-key ``caps``.

    Plain largest-remainder (Hare quota): each key gets floor(share), then the
    leftover slots go to the largest fractional remainders, ties broken by key
    name so the result does not depend on dict ordering. Keys at their cap are
    dropped and the budget is redistributed, repeatedly, until either the budget
    is spent or every key is capped.
    """
    alloc = {k: 0 for k in weights}
    live = {k: w for k, w in weights.items() if w > 0 and caps.get(k, 0) > 0}
    budget = total

    while budget > 0 and live:
        wsum = sum(live.values())
        if wsum <= 0:
            break
        exact = {k: budget * w / wsum for k, w in live.items()}
        floors = {k: int(math.floor(v)) for k, v in exact.items()}
        spent = sum(floors.values())
        leftover = budget - spent
        # largest fractional remainder first; name ascending breaks ties
        order = sorted(live, key=lambda k: (-(exact[k] - floors[k]), k))
        for k in order[:leftover]:
            floors[k] += 1

        progressed = False
        for k, n in floors.items():
            room = caps[k] - alloc[k]
            give = min(n, room)
            if give > 0:
                alloc[k] += give
                budget -= give
                progressed = True
        live = {k: w for k, w in live.items() if alloc[k] < caps[k]}
        if not progressed:
            # every live key is already at its cap: nothing more can be given
            break

    return alloc, budget


def plan_strata(pool, control_pool, target_n, focal_frac, controls_per_genus, seed):
    """Build the stratification plan.

    THE RULE, in full:

    1. Positive controls first. For each genus in POSITIVE_CONTROL_GENERA, up to
       ``controls_per_genus`` species are reserved. These come off the top of
       the budget, because a survey with no positive control is not evidence.
    2. Brassicales next. ``focal_frac`` of the remaining budget (default 0.25)
       goes to the focal order, deliberately over-sampled. Within Brassicales
       the slots are sub-stratified across FAMILIES by the same largest
       remainder rule on sqrt(n_species), so Brassicaceae cannot take the whole
       share and the Brassicaceae-vs-rest contrast the hypothesis needs is
       actually sampled.
    3. Every other order with at least one eligible species then gets slots by
       largest remainder on sqrt(n_eligible_species). The square root is the
       whole of the compression: it stops Poales and Fabales, which have an
       order of magnitude more assemblies than most orders, from swallowing the
       sample, while still giving better-sampled orders more slots than
       one-genome orders. Every allocation is capped at the number of eligible
       species in that stratum, and slots that cannot be used are redistributed
       by re-running the same rule.
    4. If there are more orders than slots, the orders that get the single slot
       are those with the most eligible species, ties broken by order name - and
       the plan records how many orders were left out, because that is a real
       limitation of a 120-genome frame and not something to hide.

    Nothing in the rule looks at assembly quality, genome size or any virus
    result. Quality is a filter applied before the draw (see ``eligible_rows``),
    not a criterion within it.
    """
    plan = {
        "target_n": target_n,
        "seed": seed,
        "focal_order": FOCAL_ORDER,
        "focal_frac": focal_frac,
        "controls_per_genus": controls_per_genus,
        "controls": {},
        "focal_families": {},
        "orders": {},
        "orders_excluded": [],
        "unallocated": 0,
    }

    # -- 1. positive controls -------------------------------------------------
    taken_species: set[str] = set()
    control_alloc: dict[str, list] = {}
    for genus in sorted(POSITIVE_CONTROL_GENERA):
        members = [r for r in control_pool if (r.get("genus") or "").strip() == genus]
        members.sort(key=lambda r: (r.get("species") or ""))
        rng = random.Random(f"{seed}:control:{genus}")
        rng.shuffle(members)
        chosen = members[:controls_per_genus]
        control_alloc[genus] = chosen
        taken_species.update((r.get("species") or "") for r in chosen)
        plan["controls"][genus] = {
            "eligible": len(members),
            "selected": len(chosen),
            "species": [r.get("species") for r in chosen],
        }

    n_controls = sum(len(v) for v in control_alloc.values())
    remaining = max(0, target_n - n_controls)

    # Controls are not drawn again as part of their order's share.
    pool = [r for r in pool if (r.get("species") or "") not in taken_species]

    # -- 2. Brassicales, over-sampled and sub-stratified by family ------------
    by_order: dict[str, list] = {}
    for row in pool:
        by_order.setdefault((row.get("order") or "").strip(), []).append(row)

    focal_rows = by_order.pop(FOCAL_ORDER, [])
    focal_budget = min(int(round(remaining * focal_frac)), len(focal_rows))

    focal_by_family: dict[str, list] = {}
    for row in focal_rows:
        fam = (row.get("family") or "unknown").strip() or "unknown"
        focal_by_family.setdefault(fam, []).append(row)

    fam_weights = {f: math.sqrt(len(v)) for f, v in focal_by_family.items()}
    fam_caps = {f: len(v) for f, v in focal_by_family.items()}
    fam_alloc, fam_left = largest_remainder(fam_weights, focal_budget, fam_caps)
    for fam, n in sorted(fam_alloc.items()):
        plan["focal_families"][fam] = {"eligible": fam_caps[fam], "allocated": n}

    # -- 3. every other order -------------------------------------------------
    other_budget = remaining - (focal_budget - fam_left)
    ord_weights = {o: math.sqrt(len(v)) for o, v in by_order.items()}
    ord_caps = {o: len(v) for o, v in by_order.items()}
    ord_alloc, unallocated = largest_remainder(ord_weights, other_budget, ord_caps)

    for order_name in sorted(by_order):
        plan["orders"][order_name] = {
            "eligible": ord_caps[order_name],
            "allocated": ord_alloc.get(order_name, 0),
        }

    # -- 4. orders that got nothing ------------------------------------------
    plan["orders_excluded"] = sorted(
        o for o, v in plan["orders"].items() if v["allocated"] == 0
    )
    plan["unallocated"] = unallocated
    plan["n_controls"] = n_controls
    plan["focal_allocated"] = sum(v["allocated"] for v in plan["focal_families"].values())
    plan["others_allocated"] = sum(v["allocated"] for v in plan["orders"].values())
    plan["total_allocated"] = (
        plan["n_controls"] + plan["focal_allocated"] + plan["others_allocated"]
    )

    return plan, control_alloc, focal_by_family, fam_alloc, by_order, ord_alloc


def draw(rows, n, seed, stratum_key):
    """Seeded random draw of ``n`` rows from ``rows``.

    Sorted by species name first so the input order of the CSV cannot influence
    the result, then shuffled with a seed derived from the seed AND the stratum
    name, so changing one stratum's size does not reshuffle the others.
    """
    pool = sorted(rows, key=lambda r: (r.get("species") or "", r.get("assembly_id") or ""))
    rng = random.Random(f"{seed}:{stratum_key}")
    rng.shuffle(pool)
    return pool[:n]


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

MANIFEST_COLUMNS = [
    "assembly_accession",
    "species",
    "taxon_name",      # the assembly's own taxon, which may be a subspecies
    "taxid",
    "order",
    "family",
    "genus",
    "assembly_level",
    "assembly_span",
    "scaffold_n50",
    "contig_n50",
    "busco_completeness",
    "stratum",
    "selection_reason",
    # Compute cost is joined in here AFTER the pilot runs, keyed on
    # assembly_accession. The project needs "the full survey is n core-hours"
    # evidenced rather than asserted, so the columns exist in the
    # pre-registered manifest from the start and are filled by the pipeline's
    # own LSF accounting (bjstat / bacct MAXMEM and CPU time per job), not
    # estimated by hand. NA until then.
    "runtime_core_hours",
    "peak_rss_gb",
    "runtime_source",
]


def manifest_row(row, stratum, reason):
    return {
        "assembly_accession": row.get("assembly_id") or "",
        "species": (row.get("species") or "").strip(),
        "taxon_name": row.get("scientific_name") or "",
        "taxid": row.get("taxon_id") or "",
        "order": (row.get("order") or "").strip(),
        "family": (row.get("family") or "").strip(),
        "genus": (row.get("genus") or "").strip(),
        "assembly_level": (row.get("assembly_level") or "").strip(),
        "assembly_span": row.get("assembly_span") or "",
        "scaffold_n50": row.get("scaffold_n50") or "",
        "contig_n50": row.get("contig_n50") or "",
        "busco_completeness": row.get("busco_completeness") or "",
        "stratum": stratum,
        "selection_reason": reason,
        "runtime_core_hours": "NA",
        "peak_rss_gb": "NA",
        "runtime_source": "NA",
    }


def rows_sha256(rows) -> str:
    """sha256 over the manifest DATA rows, header excluded.

    Defined exactly so it can be recomputed independently: each row is the
    MANIFEST_COLUMNS values joined by a single tab, rows joined by a single
    newline in the order they appear in manifest.tsv, encoded UTF-8, with no
    trailing newline. The runtime_* columns are included, so filling in compute
    cost later changes the hash on purpose - the pre-registered subset is the
    version whose hash is in manifest.json.
    """
    payload = "\n".join(
        "\t".join(str(r[c]) for c in MANIFEST_COLUMNS) for r in rows
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def write_tsv(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS,
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verify(out_dir) -> int:
    """Recompute the hash of manifest.tsv and compare it with manifest.json."""
    tsv_path = os.path.join(out_dir, "manifest.tsv")
    json_path = os.path.join(out_dir, "manifest.json")
    with open(json_path) as handle:
        meta = json.load(handle)
    with open(tsv_path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if [c for c in MANIFEST_COLUMNS if c not in (rows[0].keys() if rows else [])]:
        print("FAIL: manifest.tsv columns do not match MANIFEST_COLUMNS", file=sys.stderr)
        return 1
    got = rows_sha256(rows)
    want = meta.get("manifest_rows_sha256")
    print(f"recorded : {want}")
    print(f"recomputed: {got}")
    if got == want:
        print(f"OK: {len(rows)} rows, hash matches.")
        return 0
    print("FAIL: manifest.tsv has changed since it was registered.", file=sys.stderr)
    return 1


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Build the pre-registered vscan sampling manifest.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--out-dir", default="manifest_out",
                        help="where manifest.tsv and manifest.json are written")
    parser.add_argument("--target-n", type=int, default=120,
                        help="total assemblies to select (default 120)")
    parser.add_argument("--seed", type=int, default=20261126,
                        help="random seed for the within-stratum draw")
    parser.add_argument("--focal-frac", type=float, default=0.25,
                        help="share of the non-control budget given to %s "
                             "(default 0.25)" % FOCAL_ORDER)
    parser.add_argument("--controls-per-genus", type=int, default=2,
                        help="positive-control species per control genus (default 2)")
    parser.add_argument("--min-span", type=int, default=20_000_000,
                        help="minimum assembly span in bp (default 2e7); drops "
                             "organelle-only and fragment submissions")
    parser.add_argument("--size", type=int, default=20000,
                        help="goat-cli --size for the frame query (max 50000)")
    parser.add_argument("--cached-csv",
                        help="read the frame from this saved goat-cli CSV dump "
                             "instead of querying the network")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the stratification plan and write nothing")
    parser.add_argument("--verify", metavar="OUT_DIR",
                        help="recompute the hash of an existing manifest and exit")
    args = parser.parse_args(argv)

    if args.verify:
        return verify(args.verify)

    # ---- the frame ------------------------------------------------------
    if args.cached_csv:
        with open(args.cached_csv) as handle:
            csv_text = handle.read()
        query_note = "cached CSV: " + os.path.abspath(args.cached_csv)
        goat_version = "n/a (cached)"
        print(f"# frame from {query_note}", file=sys.stderr)
    else:
        csv_text, _warnings = fetch_frame(args.size)
        query_note = " ".join(goat_argv(args.size))
        goat_version = tool_version(["goat-cli", "--version"])

    frame = parse_frame(csv_text)
    print(f"# frame: {len(frame)} assembly rows", file=sys.stderr)

    # ---- filter ---------------------------------------------------------
    pool = one_per_species(eligible_rows(frame, ACCEPTED_LEVELS, args.min_span))
    control_pool = one_per_species(eligible_rows(frame, CONTROL_LEVELS, args.min_span))
    print(f"# eligible species (levels {ACCEPTED_LEVELS}): {len(pool)}", file=sys.stderr)
    print(f"# control-eligible species (levels {CONTROL_LEVELS}): {len(control_pool)}",
          file=sys.stderr)

    if not pool:
        raise SystemExit("ERROR: nothing eligible - check --min-span and the frame.")

    # ---- plan -----------------------------------------------------------
    (plan, control_alloc, focal_by_family, fam_alloc,
     by_order, ord_alloc) = plan_strata(
        pool, control_pool, args.target_n, args.focal_frac,
        args.controls_per_genus, args.seed,
    )

    print_plan(plan)

    if args.dry_run:
        print("\n# --dry-run: nothing written.", file=sys.stderr)
        return 0

    # ---- draw -----------------------------------------------------------
    selected = []

    for genus in sorted(control_alloc):
        for row in sorted(control_alloc[genus], key=lambda r: r.get("taxon_id") or ""):
            selected.append(manifest_row(
                row, "positive_control",
                "positive control, genus %s: %s" % (genus, POSITIVE_CONTROL_GENERA[genus]),
            ))

    for fam in sorted(fam_alloc):
        n = fam_alloc[fam]
        if n <= 0:
            continue
        for row in draw(focal_by_family[fam], n, args.seed, f"focal:{fam}"):
            selected.append(manifest_row(
                row, f"focal:{FOCAL_ORDER}:{fam}",
                "over-sampled focal order %s, family stratum %s "
                "(%d of %d eligible species drawn with seed %d)"
                % (FOCAL_ORDER, fam, n, len(focal_by_family[fam]), args.seed),
            ))

    for order_name in sorted(ord_alloc):
        n = ord_alloc[order_name]
        if n <= 0:
            continue
        for row in draw(by_order[order_name], n, args.seed, f"order:{order_name}"):
            selected.append(manifest_row(
                row, f"order:{order_name}",
                "order stratum %s (%d of %d eligible species drawn with seed %d)"
                % (order_name, n, len(by_order[order_name]), args.seed),
            ))

    # Stable, documented row order: stratum, then species. The hash is over the
    # rows in file order, so the order has to be deterministic.
    selected.sort(key=lambda r: (r["stratum"], r["species"], r["assembly_accession"]))

    # ---- write ----------------------------------------------------------
    os.makedirs(args.out_dir, exist_ok=True)
    tsv_path = os.path.join(args.out_dir, "manifest.tsv")
    json_path = os.path.join(args.out_dir, "manifest.json")
    dump_path = os.path.join(args.out_dir, "goat_assembly_dump.csv")

    # Always keep the frame next to the manifest: this is the snapshot the
    # selection was made from, and it is what --cached-csv replays.
    if not args.cached_csv:
        with open(dump_path, "w") as handle:
            handle.write(csv_text)

    write_tsv(tsv_path, selected)

    strata_counts: dict[str, int] = {}
    for row in selected:
        strata_counts[row["stratum"]] = strata_counts.get(row["stratum"], 0) + 1

    meta = {
        "description": "Pre-registered sampling frame for the vscan DNA-virus "
                       "discovery pilot. The subset is fixed by the sha256 below.",
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "generator": "src/manifest/build_manifest.py",
        "goat_query": query_note,
        "goat_cli_version": goat_version,
        "goat_columns_expected": GOAT_COLUMNS,
        "root_taxon": ROOT_TAXON,
        "seed": args.seed,
        "target_n": args.target_n,
        "selected_n": len(selected),
        "focal_order": FOCAL_ORDER,
        "focal_frac": args.focal_frac,
        "controls_per_genus": args.controls_per_genus,
        "positive_control_genera": POSITIVE_CONTROL_GENERA,
        "accepted_assembly_levels": ACCEPTED_LEVELS,
        "control_assembly_levels": CONTROL_LEVELS,
        "min_assembly_span": args.min_span,
        "frame_rows": len(frame),
        "eligible_species": len(pool),
        "strata_counts": strata_counts,
        "plan": plan,
        "manifest_columns": MANIFEST_COLUMNS,
        "manifest_rows_sha256": rows_sha256(selected),
        "manifest_rows_sha256_definition":
            "sha256 of the manifest.tsv data rows (header excluded), each row "
            "being the manifest_columns values joined by a single tab, rows "
            "joined by a single newline in file order, UTF-8, no trailing "
            "newline. Recompute with: python3 build_manifest.py --verify OUT_DIR",
        "runtime_join":
            "runtime_core_hours, peak_rss_gb and runtime_source are NA in the "
            "registered manifest and are joined in on assembly_accession after "
            "the pilot runs, from the pipeline's own LSF accounting. Filling "
            "them changes the hash by design; the registered version is this one.",
        "frame_dump": os.path.abspath(dump_path) if not args.cached_csv
                      else os.path.abspath(args.cached_csv),
    }
    with open(json_path, "w") as handle:
        json.dump(meta, handle, indent=2, sort_keys=False)
        handle.write("\n")

    print(f"\nwrote {tsv_path} ({len(selected)} rows)")
    print(f"wrote {json_path}")
    if not args.cached_csv:
        print(f"wrote {dump_path} (the frame snapshot; replay it with --cached-csv)")
    print(f"manifest_rows_sha256 = {meta['manifest_rows_sha256']}")
    return 0


def print_plan(plan):
    print("\n# stratification plan")
    print(f"#   target n                 : {plan['target_n']}")
    print(f"#   seed                     : {plan['seed']}")
    print(f"#   positive controls        : {plan['n_controls']}")
    for genus, info in sorted(plan["controls"].items()):
        print("#     %-12s %d/%d eligible  %s"
              % (genus, info["selected"], info["eligible"],
                 ", ".join(info["species"]) or "(none found)"))
    print(f"#   {plan['focal_order']} (focal, frac {plan['focal_frac']}) : "
          f"{plan['focal_allocated']}")
    for fam, info in sorted(plan["focal_families"].items(),
                            key=lambda kv: (-kv[1]["allocated"], kv[0])):
        if info["allocated"]:
            print("#     %-24s %d/%d" % (fam, info["allocated"], info["eligible"]))
    print(f"#   other orders             : {plan['others_allocated']}")
    for order_name, info in sorted(plan["orders"].items(),
                                   key=lambda kv: (-kv[1]["allocated"], kv[0])):
        if info["allocated"]:
            print("#     %-24s %d/%d" % (order_name, info["allocated"], info["eligible"]))
    if plan["orders_excluded"]:
        print("#   orders with no slot      : %d (%s)"
              % (len(plan["orders_excluded"]), ", ".join(plan["orders_excluded"][:12])
                 + (", ..." if len(plan["orders_excluded"]) > 12 else "")))
    print(f"#   unallocated slots        : {plan['unallocated']}")
    print(f"#   total                    : {plan['total_allocated']}")


if __name__ == "__main__":
    sys.exit(main())
