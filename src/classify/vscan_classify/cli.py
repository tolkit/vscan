"""Command line for the vscan pilot.

Every stage is a subcommand so the Nextflow workflow can call them
individually without the package being installed::

    PYTHONPATH=src/classify python3 -m vscan_classify.cli classify \\
        --candidates candidates.tsv --out calls.tsv

Subcommands: ``evidence``, ``classify``, ``benchmark``, ``lod``,
``truthset`` and ``plot``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Sequence

from . import __version__
from .classify import DEFAULT_MIN_MARGIN, ClassifierConfig, classify_loci
from .recover import (
    CRESS_ORIGIN_MOTIF,
    DEFAULT_MIN_COPIES,
    DEFAULT_MIN_COPY_IDENTITY,
)
from .evidence import (
    DEFAULT_THRESHOLDS,
    EvidenceInputs,
    Thresholds,
    build_candidates,
    build_candidates_from_loci,
    describe_missing_orf_locations,
    describe_overlap,
    library_overlap,
    load_library_spec,
)
from .schema import (
    CALL_COLUMNS,
    read_tsv,
    LABEL_UNRESOLVED,
    LOCUS_COLUMNS,
    SCORED_LABELS,
    call_to_row,
    locus_to_row,
    read_calls,
    read_loci,
    read_truth,
    write_tsv,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="vscan-classify",
        description=(
            "Classify candidate DNA-virus loci as integrated-and-silenced, "
            "integrated-and-reactivatable or episomal, and benchmark the result."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- evidence ---------------------------------------------------------
    evidence = subparsers.add_parser(
        "evidence",
        help="join per-channel tool output into a candidates table",
        description=(
            "Build candidates.tsv from hmmsearch output and whatever evidence "
            "channels are available. Only --hits and --out are required; a "
            "channel with no input is left empty, which the classifier reads as "
            "'not measured' rather than as a negative."
        ),
    )
    evidence.add_argument("--hits", required=True, help="hmmsearch --domtblout vs the profile library")
    evidence.add_argument(
        "--loci",
        help=(
            "the workflow's loci.tsv. When given, it is the spine: one output "
            "row per candidate window, every channel joined on its locus_id, "
            "and a window's alignment to its own source position discounted"
        ),
    )
    evidence.add_argument("--decoys", help="hmmsearch --domtblout vs the decoy library")
    evidence.add_argument("--orf-faa", help="prodigal protein FASTA, for ORF positions")
    evidence.add_argument("--orf-map", help="TSV: orf_id, seq_id, start, end[, strand, partial]")
    evidence.add_argument("--flanks", help="PAF: reads/contigs mapped to the host assembly")
    evidence.add_argument("--self-align", help="PAF: reads aligned against themselves")
    evidence.add_argument("--depth", help="samtools depth output over the candidate loci")
    evidence.add_argument("--host-median", type=float, help="host genome median depth")
    evidence.add_argument("--orfs", help="TSV: orf_id, frameshifts, premature_stops, orf_coverage")
    evidence.add_argument("--repeats", help="TSV: locus_id, inverted_repeat_bp")
    evidence.add_argument("--methyl", help="pb-CpG-tools BED of per-site 5mC scores")
    evidence.add_argument("--genotype", help="TSV: locus_id, individuals_present, individuals_tested")
    evidence.add_argument("--srna", help="TSV: locus_id, reads_21_22nt, reads_24nt")
    evidence.add_argument("--profile-spec", action="append", default=[], help="library spec TSV (repeatable)")
    evidence.add_argument("--decoy-spec", action="append", default=[], help="decoy spec TSV (repeatable)")
    evidence.add_argument(
        "--fail-on-shared-models",
        action="store_true",
        help=(
            "exit non-zero if a model appears in both libraries; such a model "
            "always scores margin zero, so candidates resting on it are rejected "
            "silently (warned about either way)"
        ),
    )
    evidence.add_argument("--sample-id", default="")
    evidence.add_argument("--species", default="")
    evidence.add_argument("--taxid", default="")
    evidence.add_argument("--assembly-accession", default="")
    evidence.add_argument("--arm", default="", choices=["", "assembly", "read"])
    evidence.add_argument("--out", required=True, help="candidates TSV to write ('-' for stdout)")
    _add_threshold_args(evidence)

    # --- classify ---------------------------------------------------------
    classify_parser = subparsers.add_parser(
        "classify",
        help="classify a candidates table",
        description=(
            "Filter candidates on the decoy bit-score margin, then classify what "
            "survives. A locus with no structural evidence -- no host flanks on "
            "both sides within one read, no circular or concatemeric read -- is "
            "returned unresolved however suggestive its coverage, methylation and "
            "ORF data look."
        ),
    )
    classify_parser.add_argument("--candidates", required=True)
    classify_parser.add_argument("--out", required=True, help="calls TSV ('-' for stdout)")
    classify_parser.add_argument("--rejected", help="write margin-filtered candidates here")
    classify_parser.add_argument(
        "--min-margin",
        type=float,
        default=DEFAULT_MIN_MARGIN,
        help=f"bit-score margin over the best decoy hit (default {DEFAULT_MIN_MARGIN:g})",
    )
    classify_parser.add_argument(
        "--no-require-orf",
        action="store_true",
        help=(
            "allow an activity call without measured ORF integrity; off by "
            "default, since intact ORFs are necessary for reactivation"
        ),
    )
    classify_parser.add_argument("--summary", help="write a JSON summary of the run here")

    # --- benchmark --------------------------------------------------------
    benchmark_parser = subparsers.add_parser(
        "benchmark",
        help="score calls against the truth set",
        description=(
            "Write metrics.tsv, confusion.tsv, summary.json and, with "
            "--candidates, the margin sweep behind pr_curve.tsv. An unresolved or "
            "absent call is an abstention: it costs recall and is invisible to "
            "precision, so abstaining is never free."
        ),
    )
    benchmark_parser.add_argument("--calls", required=True)
    benchmark_parser.add_argument("--truth", required=True)
    benchmark_parser.add_argument("--out-dir", required=True)
    benchmark_parser.add_argument(
        "--candidates", help="candidates table, required for the margin sweep"
    )
    benchmark_parser.add_argument(
        "--sweep-margin",
        default="0:40:1",
        help="margin sweep as start:stop[:step] or a comma-separated list",
    )
    benchmark_parser.add_argument(
        "--baseline",
        action="append",
        default=[],
        metavar="NAME=PATH",
        help="a baseline tool's detections (repeatable), e.g. genomad=hits.tsv",
    )
    benchmark_parser.add_argument(
        "--markdown", help="also write the precision-recall table as markdown here"
    )

    # --- lod --------------------------------------------------------------
    lod_parser = subparsers.add_parser(
        "lod",
        help="limit of detection from the spike-in series",
        description=(
            "Fit recall against spiked abundance and read off the limit of "
            "detection, then derive the depth per sample it implies."
        ),
    )
    lod_parser.add_argument("--spike-ins", required=True)
    lod_parser.add_argument("--out-dir", required=True)
    lod_parser.add_argument("--target-recall", type=float, default=0.95)
    lod_parser.add_argument(
        "--pilot-depth-gb",
        type=float,
        help="depth the spike-in series was run at, needed for the depth plan",
    )
    lod_parser.add_argument(
        "--expected-abundance",
        type=float,
        action="append",
        default=[],
        help="plausible true abundance in molecules/Gb (repeatable)",
    )
    lod_parser.add_argument("--cost-per-gb", type=float)
    lod_parser.add_argument("--budget", type=float)

    # --- recover ----------------------------------------------------------
    recover_parser = subparsers.add_parser(
        "recover",
        help="recover complete circular genomes from concatemeric reads",
        description=(
            "Rolling-circle replication puts several head-to-tail copies of a "
            "small circular genome into one read. This turns those copies into "
            "a single closed sequence. Classes II (2-3 kb) and VII (7-8 kb) fit "
            "inside a HiFi read; class I does not and needs real assembly."
        ),
    )
    recover_sub = recover_parser.add_subparsers(dest="recover_command", required=True)

    copies_parser = recover_sub.add_parser(
        "copies",
        help="cut each concatemer into its tandem copies, ready to align",
        description=(
            "Writes one FASTA of tandem copies per eligible locus, plus an "
            "index. Align each with mafft, then run 'recover consensus'."
        ),
    )
    copies_parser.add_argument("--candidates", required=True, help="candidates.tsv")
    copies_parser.add_argument(
        "--candidate-fasta", required=True, help="the candidate window sequences"
    )
    copies_parser.add_argument("--calls", help="calls.tsv, to carry the label through")
    copies_parser.add_argument("--self-align", help="PAF, for the repeat period")
    copies_parser.add_argument("--out-dir", required=True)
    copies_parser.add_argument(
        "--min-copies",
        type=int,
        default=DEFAULT_MIN_COPIES,
        help=(
            f"full tandem copies required (default {DEFAULT_MIN_COPIES}); two "
            "copies mean one observed head-to-tail junction, which is what "
            "demonstrates the circle"
        ),
    )
    copies_parser.add_argument("--min-unit-bp", type=int, default=300)
    copies_parser.add_argument("--max-unit-bp", type=int, default=50000)
    copies_parser.add_argument(
        "--min-copy-identity",
        type=float,
        default=DEFAULT_MIN_COPY_IDENTITY,
        help=(
            "identity between tandem copies below which the period is "
            f"rejected (default {DEFAULT_MIN_COPY_IDENTITY}); unrelated DNA "
            "agrees at about 0.25, so a value below that disables the check"
        ),
    )

    consensus_parser = recover_sub.add_parser(
        "consensus",
        help="consensus over aligned copies, then rotate to a defined start",
    )
    consensus_parser.add_argument(
        "--alignments", required=True, help="directory of aligned copy FASTAs"
    )
    consensus_parser.add_argument(
        "--index", required=True, help="index.tsv written by 'recover copies'"
    )
    consensus_parser.add_argument("--out-fasta", required=True)
    consensus_parser.add_argument("--out-table", required=True)
    consensus_parser.add_argument(
        "--origin-motif",
        help=(
            "rotate each genome so this motif starts it, falling back to a "
            f"canonical rotation and saying so when absent. {CRESS_ORIGIN_MOTIF} "
            "is the conserved nonanucleotide at the rolling-circle origin of "
            "geminiviruses and many CRESS viruses, but nanovirus and circovirus "
            "origins differ, so nothing is applied unless you ask"
        ),
    )

    run_parser = recover_sub.add_parser(
        "run",
        help="split and build consensus in one go, without an aligner",
        description=(
            "Convenience path that skips the alignment step and takes a "
            "positional majority over exact-period splits. Fine for a quick "
            "look and for testing; prefer the copies/mafft/consensus route for "
            "anything reported, because a single indel shifts every downstream "
            "column of one copy and only an alignment absorbs that."
        ),
    )
    run_parser.add_argument("--candidates", required=True)
    run_parser.add_argument("--candidate-fasta", required=True)
    run_parser.add_argument("--calls")
    run_parser.add_argument("--self-align")
    run_parser.add_argument("--out-fasta", required=True)
    run_parser.add_argument("--out-table", required=True)
    run_parser.add_argument("--min-copies", type=int, default=DEFAULT_MIN_COPIES)
    run_parser.add_argument("--min-unit-bp", type=int, default=300)
    run_parser.add_argument("--max-unit-bp", type=int, default=50000)
    run_parser.add_argument(
        "--min-copy-identity",
        type=float,
        default=DEFAULT_MIN_COPY_IDENTITY,
        help=(
            "identity between tandem copies below which the period is "
            f"rejected (default {DEFAULT_MIN_COPY_IDENTITY}); unrelated DNA "
            "agrees at about 0.25, so a value below that disables the check"
        ),
    )
    run_parser.add_argument("--origin-motif")

    # --- truthset ---------------------------------------------------------
    truth_parser = subparsers.add_parser(
        "truthset", help="write or validate the benchmark truth set"
    )
    truth_sub = truth_parser.add_subparsers(dest="truth_command", required=True)
    template_parser = truth_sub.add_parser("template", help="write the fillable template")
    template_parser.add_argument("--out", required=True)
    validate_parser = truth_sub.add_parser(
        "validate",
        help="check a truth set is complete enough to benchmark against",
        description=(
            "Fails while any required field is still TODO: a half-filled truth "
            "set still produces a precision figure, and that figure would be wrong."
        ),
    )
    validate_parser.add_argument("truth")
    validate_parser.add_argument(
        "--warnings-as-errors", action="store_true", help="exit non-zero on warnings too"
    )

    # --- plot -------------------------------------------------------------
    plot_parser = subparsers.add_parser("plot", help="draw the pilot figures")
    plot_sub = plot_parser.add_subparsers(dest="plot_command", required=True)
    pr_plot = plot_sub.add_parser("pr", help="the precision-recall panel")
    pr_plot.add_argument("--metrics", required=True, help="pr_curve.tsv from benchmark")
    pr_plot.add_argument("--out", required=True)
    pr_plot.add_argument("--operating-margin", type=float, default=DEFAULT_MIN_MARGIN)
    pr_plot.add_argument("--dark", action="store_true", help="use the dark-mode theme")
    pr_plot.add_argument("--dpi", type=int, default=300)
    lod_plot = plot_sub.add_parser("lod", help="the limit-of-detection curve")
    lod_plot.add_argument("--curve", required=True, help="lod_curve.tsv from lod")
    lod_plot.add_argument("--out", required=True)
    lod_plot.add_argument("--target-recall", type=float, default=0.95)
    lod_plot.add_argument("--dark", action="store_true")
    lod_plot.add_argument("--dpi", type=int, default=300)

    return parser


def _add_threshold_args(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group(
        "channel thresholds",
        "Cutoffs that turn a measurement into a channel state. Whatever values "
        "a run used belong in the methods text.",
    )
    group.add_argument("--min-flank-bp", type=int, default=DEFAULT_THRESHOLDS.min_flank_bp)
    group.add_argument("--min-tandem-copies", type=float, default=DEFAULT_THRESHOLDS.min_tandem_copies)
    group.add_argument(
        "--min-tandem-span-fraction",
        type=float,
        default=DEFAULT_THRESHOLDS.min_tandem_span_fraction,
        help=(
            "fraction of the read the tandem array must cover before the read "
            "counts as concatemeric; a rolling-circle concatemer is the whole "
            "molecule, and without this a local repeat reports tandem copies"
        ),
    )
    group.add_argument("--coverage-tolerance", type=float, default=DEFAULT_THRESHOLDS.coverage_tolerance)
    group.add_argument("--min-orf-coverage", type=float, default=DEFAULT_THRESHOLDS.min_orf_coverage)
    group.add_argument("--heavy-5mc", type=float, default=DEFAULT_THRESHOLDS.heavy_5mc)
    group.add_argument("--low-5mc", type=float, default=DEFAULT_THRESHOLDS.low_5mc)


def _thresholds_from(args: argparse.Namespace) -> Thresholds:
    return Thresholds(
        min_flank_bp=args.min_flank_bp,
        min_tandem_copies=args.min_tandem_copies,
        min_tandem_span_fraction=args.min_tandem_span_fraction,
        coverage_tolerance=args.coverage_tolerance,
        min_orf_coverage=args.min_orf_coverage,
        heavy_5mc=args.heavy_5mc,
        low_5mc=args.low_5mc,
    )


# --------------------------------------------------------------------------
# commands
# --------------------------------------------------------------------------


def cmd_evidence(args: argparse.Namespace) -> int:
    profile_classes: dict[str, str] = {}
    decoy_families: dict[str, str] = {}
    for path in args.profile_spec:
        classes, families = load_library_spec(path)
        profile_classes.update(classes)
        decoy_families.update(families)
    for path in args.decoy_spec:
        _classes, families = load_library_spec(path)
        decoy_families.update(families)
        # A decoy spec may name a class; it is not a viral class, so ignore it.

    if args.profile_spec and args.decoy_spec:
        overlap = library_overlap(args.profile_spec, args.decoy_spec)
        if overlap:
            message = describe_overlap(overlap)
            print(f"\nWARNING: {message}\n", file=sys.stderr)
            if args.fail_on_shared_models:
                return 2

    # A decoy library with no ORF coordinates cannot be compared per ORF, and
    # the fallback rejects every candidate.  That is silent without this.
    if args.decoys and not (args.orf_faa or args.orf_map):
        print(
            f"\nWARNING: {describe_missing_orf_locations()}\n", file=sys.stderr
        )

    inputs = EvidenceInputs(
        hits=args.hits,
        loci=args.loci,
        decoys=args.decoys,
        orf_faa=args.orf_faa,
        orf_map=args.orf_map,
        flanks=args.flanks,
        self_align=args.self_align,
        depth=args.depth,
        host_median=args.host_median,
        orfs=args.orfs,
        repeats=args.repeats,
        methyl=args.methyl,
        genotype=args.genotype,
        srna=args.srna,
    )
    builder = build_candidates_from_loci if args.loci else build_candidates
    loci = builder(
        inputs,
        sample_id=args.sample_id,
        species=args.species,
        taxid=args.taxid,
        assembly_accession=args.assembly_accession,
        arm=args.arm,
        profile_classes=profile_classes,
        decoy_families=decoy_families,
        thresholds=_thresholds_from(args),
    )
    write_tsv(args.out, LOCUS_COLUMNS, (locus_to_row(locus) for locus in loci))
    print(f"{len(loci)} candidate loci -> {args.out}", file=sys.stderr)
    return 0


def cmd_classify(args: argparse.Namespace) -> int:
    loci = read_loci(args.candidates)
    config = ClassifierConfig(
        min_margin=args.min_margin,
        require_orf_for_activity=not args.no_require_orf,
    )
    classifications, rejected = classify_loci(loci, config)
    calls = [c.to_call() for c in classifications]
    write_tsv(args.out, CALL_COLUMNS, (call_to_row(call) for call in calls))

    if args.rejected:
        write_tsv(
            args.rejected, LOCUS_COLUMNS, (locus_to_row(locus) for locus in rejected)
        )

    counts: dict[str, int] = {}
    for call in calls:
        counts[call.label] = counts.get(call.label, 0) + 1
    summary = {
        "n_candidates": len(loci),
        "n_rejected_by_margin": len(rejected),
        "n_classified": len(calls),
        "min_margin": config.min_margin,
        "counts": counts,
        "n_with_conflicts": sum(1 for call in calls if call.conflicts),
    }
    if args.summary:
        with open(args.summary, "w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2, sort_keys=True)
            handle.write("\n")

    resolved = sum(counts.get(label, 0) for label in SCORED_LABELS)
    print(
        f"{len(loci)} candidates, {len(rejected)} below the margin, "
        f"{resolved} resolved, {counts.get(LABEL_UNRESOLVED, 0)} unresolved "
        f"-> {args.out}",
        file=sys.stderr,
    )
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    from .benchmark import (
        parse_margin_sweep,
        read_detections,
        render_markdown,
        score,
        score_baselines,
        sweep_margin,
        write_results,
    )

    calls = read_calls(args.calls)
    truth = read_truth(args.truth)
    result = score(calls, truth)

    pr_curve = None
    if args.candidates:
        loci = read_loci(args.candidates)
        margins = parse_margin_sweep(args.sweep_margin)
        pr_curve = sweep_margin(loci, truth, margins)

    baselines = None
    if args.baseline:
        detections: dict[str, set[str]] = {}
        for item in args.baseline:
            if "=" not in item:
                raise SystemExit(f"--baseline expects NAME=PATH, got {item!r}")
            name, path = item.split("=", 1)
            detections[name] = read_detections(path)
        baselines = score_baselines(
            truth, detections, vscan_detections={call.locus_id for call in calls}
        )

    written = write_results(args.out_dir, result, pr_curve, baselines)
    if args.markdown:
        with open(args.markdown, "w", encoding="utf-8") as handle:
            handle.write(render_markdown(result) + "\n")
        written["markdown"] = args.markdown

    print(render_markdown(result))
    print("", file=sys.stderr)
    for name, path in sorted(written.items()):
        print(f"{name}: {path}", file=sys.stderr)
    return 0


def cmd_lod(args: argparse.Namespace) -> int:
    from .lod import limit_of_detection, plan_depth, read_spike_ins, write_results

    points = read_spike_ins(args.spike_ins)
    result = limit_of_detection(
        points,
        target_recall=args.target_recall,
        pilot_depth_gb=args.pilot_depth_gb,
    )

    plans = None
    lod = result.lod_fitted or result.lod_empirical
    if args.expected_abundance and lod and args.pilot_depth_gb:
        plans = plan_depth(
            lod,
            args.pilot_depth_gb,
            args.expected_abundance,
            cost_per_gb=args.cost_per_gb,
            budget=args.budget,
        )
    elif args.expected_abundance:
        print(
            "a depth plan needs --pilot-depth-gb and a limit of detection; "
            "skipping it",
            file=sys.stderr,
        )

    written = write_results(args.out_dir, result, plans)

    if lod:
        note = " (extrapolated, not measured)" if result.extrapolated else ""
        print(
            f"limit of detection at {args.target_recall:.0%} recall: "
            f"{lod:.3g} molecules/Gb{note}"
        )
    else:
        print("no limit of detection could be derived from these points")
    if result.lod50:
        print(f"LOD50: {result.lod50:.3g} molecules/Gb")
    for plan in plans or ():
        line = (
            f"at {plan.expected_abundance:.3g} molecules/Gb expected, "
            f"{plan.required_depth_gb:.3g} Gb per sample is required"
        )
        if plan.n_samples is not None:
            line += f"; the budget buys {plan.n_samples} samples"
        print(line)
    for name, path in sorted(written.items()):
        print(f"{name}: {path}", file=sys.stderr)
    return 0


def _prepare_copies(args: argparse.Namespace) -> list[tuple[dict[str, str], object]]:
    """Shared by ``recover copies`` and ``recover run``: find the tandem copies.

    Returns ``(metadata, TandemCopies)`` for every locus that yielded
    enough whole copies.
    """
    from .recover import (
        copies_from_self_overlap,
        eligible_loci,
        read_fasta,
        best_tandem_alignments,
        refine_unit_length,
        split_into_copies,
    )

    selected = eligible_loci(args.candidates, args.calls)
    sequences = {name: seq for name, seq in read_fasta(args.candidate_fasta)}
    # One pass over the PAF for the whole sample, not one per locus.  Not
    # named `tandem`: the fallback below binds that to a string inside the
    # loop, which shadowed this dict from the second locus onwards.
    arrays = best_tandem_alignments(args.self_align) if args.self_align else {}

    prepared: list[tuple[dict[str, str], object]] = []
    skipped: list[str] = []
    for locus_id, row in sorted(selected.items()):
        sequence = sequences.get(locus_id)
        if not sequence:
            skipped.append(f"{locus_id}: no sequence in the candidate FASTA")
            continue

        hint = None
        span = None
        found = arrays.get(locus_id)
        if found is not None:
            hint, span = found
        if hint is None:
            # Fall back to the tandem copy count already measured.
            tandem = (row.get("tandem_copies") or "").strip()
            if tandem:
                try:
                    copies_seen = float(tandem)
                    if copies_seen > 0:
                        hint = int(round(len(sequence) / copies_seen))
                except ValueError:
                    hint = None
        if not hint:
            skipped.append(f"{locus_id}: no repeat period available")
            continue

        # Everything from here on is measured on the array, not on the window
        # that contains it; see tandem_array_span().  Without a PAF there is
        # no span to narrow to and the whole window is used, as before.
        array = sequence
        if span is not None:
            lo, hi = span
            if hi - lo >= hint:
                array = sequence[lo:hi]

        unit_length, identity = refine_unit_length(array, hint)
        if not (args.min_unit_bp <= unit_length <= args.max_unit_bp):
            skipped.append(
                f"{locus_id}: unit length {unit_length} outside "
                f"{args.min_unit_bp}-{args.max_unit_bp} bp"
            )
            continue

        # refine_unit_length already measured whether the sequence matches
        # itself at this period, and that measurement is the one thing that
        # can contradict the rest: copies agreeing at chance level (0.25-0.35
        # for DNA) mean the period is not a period, whatever the alignment
        # said.  Splitting on it produces "copies" that are unrelated
        # sequence, a consensus that is a majority over noise, and a genome
        # reported as closed on a tandem junction that was never observed.
        # The pilot's first run emitted 39 of those.  A real tandem array in
        # HiFi agrees far above this floor, so it costs nothing to refuse.
        min_identity = getattr(args, "min_copy_identity", DEFAULT_MIN_COPY_IDENTITY)
        if identity < min_identity:
            skipped.append(
                f"{locus_id}: copies agree at {identity:.2f} at a period of "
                f"{unit_length} bp, below {min_identity:.2f} — not a repeat period"
            )
            continue

        if (row.get("circularity") or "").strip() == "concatemer":
            copies = split_into_copies(array, unit_length, locus_id)
        else:
            copies = copies_from_self_overlap(
                array, max(0, len(array) - unit_length), locus_id
            )

        if copies.n_copies < args.min_copies:
            skipped.append(
                f"{locus_id}: {copies.n_copies} whole copies, need {args.min_copies}"
            )
            continue

        copies.identity = identity
        metadata = {
            "locus_id": locus_id,
            "unit_length": str(unit_length),
            "n_full_copies": str(copies.n_copies),
            "n_partial_copies": str(copies.n_partial),
            "closure_evidence": copies.closure_evidence,
            "identity_between_copies": f"{identity:.4f}",
            "label": row.get("label", ""),
            "baltimore_class": row.get("baltimore_class", ""),
            "sample_id": row.get("sample_id", ""),
            "species": row.get("species", ""),
            "arm": row.get("arm", ""),
        }
        prepared.append((metadata, copies))

    for message in skipped:
        print(f"skipped {message}", file=sys.stderr)
    return prepared


INDEX_COLUMNS = (
    "locus_id",
    "unit_length",
    "n_full_copies",
    "n_partial_copies",
    "closure_evidence",
    "identity_between_copies",
    "label",
    "baltimore_class",
    "sample_id",
    "species",
    "arm",
    "copies_fasta",
)


def cmd_recover(args: argparse.Namespace) -> int:
    from .recover import (
        recover_from_copies,
        read_fasta,
        safe_stem,
        write_fasta,
        write_genomes,
    )

    if args.recover_command == "copies":
        prepared = _prepare_copies(args)
        os.makedirs(args.out_dir, exist_ok=True)
        rows = []
        # The filename is a sanitised stem, not the locus_id: a PacBio CCS read
        # name contains slashes, so the locus_id is not a legal filename.  See
        # safe_stem() in recover.py.  `taken` keeps the stems distinct.
        taken: set[str] = set()
        for metadata, copies in prepared:
            stem = safe_stem(metadata["locus_id"], taken)
            path = os.path.join(args.out_dir, f"{stem}.copies.fa")
            write_fasta(
                path,
                (
                    (f"{metadata['locus_id']}__copy{i + 1}", copy)
                    for i, copy in enumerate(copies.copies)
                ),
            )
            metadata["copies_fasta"] = os.path.basename(path)
            rows.append(metadata)
        index_path = os.path.join(args.out_dir, "index.tsv")
        write_tsv(index_path, INDEX_COLUMNS, rows)
        print(
            f"{len(rows)} loci with recoverable genomes -> {args.out_dir}",
            file=sys.stderr,
        )
        return 0

    if args.recover_command == "consensus":
        genomes = []
        for row in read_tsv(args.index):
            locus_id = (row.get("locus_id") or "").strip()
            if not locus_id:
                continue
            # index.tsv names the file; the fallback reconstructs the same
            # sanitised stem rather than the locus_id, which is not a legal
            # filename for a PacBio read (see safe_stem in recover.py).
            name = (row.get("copies_fasta") or "").strip()
            if not name:
                name = f"{safe_stem(locus_id)}.copies.fa"
            stem = name[: -len(".copies.fa")] if name.endswith(".copies.fa") else name
            path = os.path.join(args.alignments, name)
            if not os.path.exists(path):
                # Aligners conventionally add their own suffix.
                for suffix in (".aln", ".aln.fa", ".mafft.fa"):
                    candidate = os.path.join(args.alignments, f"{stem}{suffix}")
                    if os.path.exists(candidate):
                        path = candidate
                        break
            if not os.path.exists(path):
                print(f"skipped {locus_id}: no alignment at {path}", file=sys.stderr)
                continue
            aligned = [sequence for _name, sequence in read_fasta(path)]
            genome = recover_from_copies(
                locus_id,
                aligned,
                unit_length_hint=int(float(row.get("unit_length") or 0)),
                n_partial_copies=int(float(row.get("n_partial_copies") or 0)),
                closure_evidence=row.get("closure_evidence", ""),
                identity_between_copies=float(row.get("identity_between_copies") or 0.0),
                origin_motif=args.origin_motif,
            )
            genome.label = row.get("label", "")
            genome.baltimore_class = row.get("baltimore_class", "")
            genome.sample_id = row.get("sample_id", "")
            genome.species = row.get("species", "")
            genome.arm = row.get("arm", "")
            genomes.append(genome)
        n_fasta, n_rows = write_genomes(args.out_fasta, args.out_table, genomes)
        _report_genomes(genomes, n_fasta, args.out_fasta, args.out_table)
        return 0

    # recover run: split and consensus without an aligner
    prepared = _prepare_copies(args)
    genomes = []
    for metadata, copies in prepared:
        genome = recover_from_copies(
            metadata["locus_id"],
            copies.copies,
            unit_length_hint=int(metadata["unit_length"]),
            n_partial_copies=int(metadata["n_partial_copies"]),
            closure_evidence=metadata["closure_evidence"],
            identity_between_copies=float(metadata["identity_between_copies"]),
            origin_motif=args.origin_motif,
        )
        genome.label = metadata["label"]
        genome.baltimore_class = metadata["baltimore_class"]
        genome.sample_id = metadata["sample_id"]
        genome.species = metadata["species"]
        genome.arm = metadata["arm"]
        genomes.append(genome)
    n_fasta, _n_rows = write_genomes(args.out_fasta, args.out_table, genomes)
    _report_genomes(genomes, n_fasta, args.out_fasta, args.out_table)
    return 0


def _report_genomes(genomes, n_fasta: int, fasta_path: str, table_path: str) -> None:
    closed = sum(1 for g in genomes if g.closed)
    print(f"{n_fasta} genomes recovered, {closed} closed -> {fasta_path}")
    for genome in genomes:
        print(
            f"  {genome.locus_id}  {genome.length} bp  "
            f"{genome.consensus.n_copies} copies  "
            f"support {genome.consensus.mean_support:.3f}"
            + (f"  [{genome.label}]" if genome.label else "")
        )
    print(f"metrics: {table_path}", file=sys.stderr)


def cmd_truthset(args: argparse.Namespace) -> int:
    from .truthset import validate, write_template

    if args.truth_command == "template":
        n = write_template(args.out)
        print(f"{n} example rows -> {args.out}", file=sys.stderr)
        print("Fill every TODO, then run: truthset validate", file=sys.stderr)
        return 0

    report = validate(read_truth(args.truth))
    print(report.render())
    if report.errors:
        return 1
    if args.warnings_as_errors and report.warnings:
        return 1
    return 0


def cmd_plot(args: argparse.Namespace) -> int:
    from .plots import DARK, LIGHT, plot_lod_curve_file, plot_pr_curve_file

    theme = DARK if args.dark else LIGHT
    if args.plot_command == "pr":
        path = plot_pr_curve_file(
            args.metrics,
            args.out,
            operating_margin=args.operating_margin,
            theme=theme,
            dpi=args.dpi,
        )
    else:
        path = plot_lod_curve_file(
            args.curve,
            args.out,
            target_recall=args.target_recall,
            theme=theme,
            dpi=args.dpi,
        )
    print(path)
    return 0


_COMMANDS = {
    "evidence": cmd_evidence,
    "classify": cmd_classify,
    "benchmark": cmd_benchmark,
    "lod": cmd_lod,
    "recover": cmd_recover,
    "truthset": cmd_truthset,
    "plot": cmd_plot,
}


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    for path in (getattr(args, "out", None), getattr(args, "out_dir", None)):
        if path and path != "-":
            directory = os.path.dirname(os.path.abspath(path))
            if directory:
                os.makedirs(directory, exist_ok=True)
    return _COMMANDS[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
