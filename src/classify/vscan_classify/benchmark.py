"""Score calls against the truth set.

The pilot's deliverable is not a list of new viruses, it is a
precision-recall table, a limit-of-detection curve and one annotated
read.  This module produces the first of those, plus the confusion
matrix, the margin sweep behind the precision-recall curve, and the
baseline comparison.

How abstention is counted, because it decides whether the numbers mean
anything:

* A locus the classifier returns as ``unresolved``, or does not report at
  all, is an **abstention**.  It counts against recall and is invisible
  to precision.  Abstaining can therefore never improve the headline
  precision figure for free — it is paid for in recall and in the
  resolution rate, which is reported next to it.
* A truth row labelled ``decoy`` must receive no call.  Any scored label
  on a decoy is a false positive for that class, so decoy specificity
  flows straight into precision rather than sitting in a separate table
  nobody reads.
* Calls for loci absent from the truth set cannot be scored either way.
  They are counted and reported, never silently dropped.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Iterable, Mapping, Sequence

from .classify import ClassifierConfig, classify_loci
from .schema import (
    BALTIMORE_CLASSES,
    LABEL_DECOY,
    LABEL_UNRESOLVED,
    SCORED_LABELS,
    Call,
    Locus,
    TruthLocus,
    read_tsv,
    write_tsv,
)

#: Written into the confusion matrix for a truth locus with no call row at all,
#: which is different from a reported-but-unresolved locus.
NOT_CALLED = "not_called"

METRICS_COLUMNS: tuple[str, ...] = (
    "stratum",
    "n_truth",
    "n_called",
    "tp",
    "fp",
    "fn",
    "precision",
    "recall",
    "f1",
)

CONFUSION_COLUMNS: tuple[str, ...] = ("truth",) + SCORED_LABELS + (
    LABEL_UNRESOLVED,
    NOT_CALLED,
    "n_truth",
)

PR_CURVE_COLUMNS: tuple[str, ...] = (
    "min_margin",
    "n_candidates",
    "n_called",
    "n_resolved",
    "micro_precision",
    "micro_recall",
    "micro_f1",
    "macro_precision",
    "macro_recall",
    "macro_f1",
    "resolution_rate",
    "decoy_fp",
    "decoy_fpr",
)

BASELINE_COLUMNS: tuple[str, ...] = (
    "tool",
    "stratum_kind",
    "stratum",
    "n_truth",
    "n_detected",
    "recall",
)


@dataclass
class ClassMetrics:
    """Precision, recall and F1 for one class."""

    stratum: str
    n_truth: int = 0
    n_called: int = 0
    tp: int = 0
    fp: int = 0
    fn: int = 0

    @property
    def precision(self) -> float | None:
        denominator = self.tp + self.fp
        return self.tp / denominator if denominator else None

    @property
    def recall(self) -> float | None:
        denominator = self.tp + self.fn
        return self.tp / denominator if denominator else None

    @property
    def f1(self) -> float | None:
        precision, recall = self.precision, self.recall
        if precision is None or recall is None or (precision + recall) == 0:
            return None
        return 2 * precision * recall / (precision + recall)

    def to_row(self) -> dict[str, str]:
        return {
            "stratum": self.stratum,
            "n_truth": str(self.n_truth),
            "n_called": str(self.n_called),
            "tp": str(self.tp),
            "fp": str(self.fp),
            "fn": str(self.fn),
            "precision": _fmt(self.precision),
            "recall": _fmt(self.recall),
            "f1": _fmt(self.f1),
        }


@dataclass
class BenchmarkResult:
    """Everything one scoring run produces."""

    per_class: list[ClassMetrics] = field(default_factory=list)
    macro: ClassMetrics = field(default_factory=lambda: ClassMetrics("macro"))
    micro: ClassMetrics = field(default_factory=lambda: ClassMetrics("micro"))
    confusion: dict[str, dict[str, int]] = field(default_factory=dict)
    n_truth: int = 0
    n_truth_scored: int = 0
    n_decoy: int = 0
    n_calls: int = 0
    n_resolved: int = 0
    n_calls_not_in_truth: int = 0
    decoy_false_positives: int = 0
    min_margin: float | None = None
    #: Macro precision/recall are averaged over classes that have truth loci,
    #: so a truth set missing a class does not drag the average to zero.
    macro_precision: float | None = None
    macro_recall: float | None = None
    macro_f1: float | None = None

    @property
    def resolution_rate(self) -> float | None:
        if not self.n_truth_scored:
            return None
        return self.n_resolved / self.n_truth_scored

    @property
    def decoy_fpr(self) -> float | None:
        if not self.n_decoy:
            return None
        return self.decoy_false_positives / self.n_decoy

    def metrics_rows(self) -> list[dict[str, str]]:
        rows = [metrics.to_row() for metrics in self.per_class]
        macro = self.macro.to_row()
        macro.update(
            precision=_fmt(self.macro_precision),
            recall=_fmt(self.macro_recall),
            f1=_fmt(self.macro_f1),
        )
        rows.append(macro)
        rows.append(self.micro.to_row())
        return rows

    def confusion_rows(self) -> list[dict[str, str]]:
        rows = []
        for truth_label in list(SCORED_LABELS) + [LABEL_DECOY]:
            counts = self.confusion.get(truth_label, {})
            row: dict[str, str] = {"truth": truth_label}
            total = 0
            for column in SCORED_LABELS + (LABEL_UNRESOLVED, NOT_CALLED):
                value = counts.get(column, 0)
                row[column] = str(value)
                total += value
            row["n_truth"] = str(total)
            rows.append(row)
        return rows

    def summary(self) -> dict[str, object]:
        return {
            "n_truth": self.n_truth,
            "n_truth_scored": self.n_truth_scored,
            "n_decoy": self.n_decoy,
            "n_calls": self.n_calls,
            "n_resolved": self.n_resolved,
            "n_calls_not_in_truth": self.n_calls_not_in_truth,
            "resolution_rate": self.resolution_rate,
            "decoy_false_positives": self.decoy_false_positives,
            "decoy_fpr": self.decoy_fpr,
            "micro_precision": self.micro.precision,
            "micro_recall": self.micro.recall,
            "micro_f1": self.micro.f1,
            "macro_precision": self.macro_precision,
            "macro_recall": self.macro_recall,
            "macro_f1": self.macro_f1,
            "min_margin": self.min_margin,
            "per_class": {
                metrics.stratum: {
                    "n_truth": metrics.n_truth,
                    "n_called": metrics.n_called,
                    "tp": metrics.tp,
                    "fp": metrics.fp,
                    "fn": metrics.fn,
                    "precision": metrics.precision,
                    "recall": metrics.recall,
                    "f1": metrics.f1,
                }
                for metrics in self.per_class
            },
        }


def score(
    calls: Iterable[Call],
    truth: Iterable[TruthLocus],
    min_margin: float | None = None,
) -> BenchmarkResult:
    """Score calls against truth.  See the module docstring for the semantics."""
    truth_by_id = {row.locus_id: row for row in truth}
    calls_by_id: dict[str, Call] = {}
    for call in calls:
        calls_by_id[call.locus_id] = call

    result = BenchmarkResult(min_margin=min_margin)
    result.n_truth = len(truth_by_id)
    result.n_calls = len(calls_by_id)
    result.n_decoy = sum(1 for row in truth_by_id.values() if row.label == LABEL_DECOY)
    result.n_truth_scored = result.n_truth - result.n_decoy
    result.n_calls_not_in_truth = sum(
        1 for locus_id in calls_by_id if locus_id not in truth_by_id
    )

    metrics = {label: ClassMetrics(label) for label in SCORED_LABELS}
    confusion: dict[str, dict[str, int]] = {
        label: {} for label in list(SCORED_LABELS) + [LABEL_DECOY]
    }

    for locus_id, truth_row in truth_by_id.items():
        call = calls_by_id.get(locus_id)
        if call is None:
            observed = NOT_CALLED
        elif call.label == LABEL_UNRESOLVED:
            observed = LABEL_UNRESOLVED
        else:
            observed = call.label

        bucket = confusion.setdefault(truth_row.label, {})
        bucket[observed] = bucket.get(observed, 0) + 1

        resolved = observed in SCORED_LABELS
        if truth_row.label == LABEL_DECOY:
            if resolved:
                result.decoy_false_positives += 1
                metrics[observed].fp += 1
                metrics[observed].n_called += 1
            continue

        if resolved:
            result.n_resolved += 1

        if truth_row.label in metrics:
            metrics[truth_row.label].n_truth += 1
        if observed == truth_row.label:
            metrics[observed].tp += 1
            metrics[observed].n_called += 1
        else:
            if truth_row.label in metrics:
                metrics[truth_row.label].fn += 1
            if resolved:
                metrics[observed].fp += 1
                metrics[observed].n_called += 1

    result.per_class = [metrics[label] for label in SCORED_LABELS]
    result.confusion = confusion

    result.micro = ClassMetrics(
        "micro",
        n_truth=sum(m.n_truth for m in result.per_class),
        n_called=sum(m.n_called for m in result.per_class),
        tp=sum(m.tp for m in result.per_class),
        fp=sum(m.fp for m in result.per_class),
        fn=sum(m.fn for m in result.per_class),
    )
    result.macro = ClassMetrics(
        "macro",
        n_truth=result.micro.n_truth,
        n_called=result.micro.n_called,
        tp=result.micro.tp,
        fp=result.micro.fp,
        fn=result.micro.fn,
    )

    # Average only over classes the truth set actually represents: a class
    # with no labelled loci is a gap in the truth set, not a failure of the
    # classifier, and averaging a zero in would hide that distinction.
    represented = [m for m in result.per_class if m.n_truth > 0]
    result.macro_precision = _mean(
        [m.precision for m in represented if m.precision is not None]
    )
    result.macro_recall = _mean([m.recall for m in represented if m.recall is not None])
    result.macro_f1 = _mean([m.f1 for m in represented if m.f1 is not None])
    return result


def sweep_margin(
    loci: Sequence[Locus],
    truth: Sequence[TruthLocus],
    margins: Sequence[float],
    config: ClassifierConfig = ClassifierConfig(),
) -> list[dict[str, str]]:
    """Re-filter and re-classify at each margin, giving the precision-recall curve.

    The sweep is over the **decoy bit-score margin**, which is the knob the
    published recommendation sets at 10.  Sweeping it rather than trusting
    it is the point: the curve shows what that choice costs and buys on
    this truth set.
    """
    rows: list[dict[str, str]] = []
    for margin in margins:
        run_config = ClassifierConfig(
            min_margin=margin,
            coverage_tolerance=config.coverage_tolerance,
            require_orf_for_activity=config.require_orf_for_activity,
        )
        classifications, _rejected = classify_loci(loci, run_config)
        calls = [c.to_call() for c in classifications]
        result = score(calls, truth, min_margin=margin)
        rows.append(
            {
                "min_margin": _fmt(margin),
                "n_candidates": str(len(loci)),
                "n_called": str(result.n_calls),
                "n_resolved": str(result.n_resolved),
                "micro_precision": _fmt(result.micro.precision),
                "micro_recall": _fmt(result.micro.recall),
                "micro_f1": _fmt(result.micro.f1),
                "macro_precision": _fmt(result.macro_precision),
                "macro_recall": _fmt(result.macro_recall),
                "macro_f1": _fmt(result.macro_f1),
                "resolution_rate": _fmt(result.resolution_rate),
                "decoy_fp": str(result.decoy_false_positives),
                "decoy_fpr": _fmt(result.decoy_fpr),
            }
        )
    return rows


def parse_margin_sweep(spec: str) -> list[float]:
    """Parse ``start:stop:step`` (inclusive of stop) or a comma-separated list."""
    text = spec.strip()
    if ":" in text:
        parts = text.split(":")
        if len(parts) not in (2, 3):
            raise ValueError(f"margin sweep {spec!r} should be start:stop[:step]")
        start = float(parts[0])
        stop = float(parts[1])
        step = float(parts[2]) if len(parts) == 3 else 1.0
        if step <= 0:
            raise ValueError("margin sweep step must be positive")
        values: list[float] = []
        current = start
        # Count steps rather than accumulating, so float drift cannot drop
        # the final point.
        n = int(round((stop - start) / step))
        for i in range(n + 1):
            current = start + i * step
            values.append(round(current, 6))
        return values
    return [float(part) for part in text.split(",") if part.strip()]


# --------------------------------------------------------------------------
# baselines
# --------------------------------------------------------------------------


def read_detections(path_or_handle: object) -> set[str]:
    """Read a baseline tool's detections: a ``locus_id`` column, optionally
    with a ``detected`` column of ``1``/``0``/``true``/``false``."""
    detected: set[str] = set()
    for row in read_tsv(path_or_handle):
        locus_id = (row.get("locus_id") or "").strip()
        if not locus_id:
            continue
        flag = (row.get("detected") or "").strip().lower()
        if flag in {"0", "false", "no", "f"}:
            continue
        detected.add(locus_id)
    return detected


def score_baselines(
    truth: Sequence[TruthLocus],
    detections: Mapping[str, set[str]],
    vscan_detections: set[str] | None = None,
) -> list[dict[str, str]]:
    """Detection-level recall per tool, by Baltimore class and by truth label.

    This is deliberately a *detection* comparison, not a classification
    one: Caulifinder and geNomad detect viral sequence, they do not sort
    integrated from episomal.  The claim it supports is the narrow,
    checkable one — not that this pipeline is better, but that it recovers
    class II and episomal material the others are not built to see.  A
    locus this pipeline reports counts as detected even when its own
    three-way call is ``unresolved``, because detection is all the
    baselines attempt.
    """
    tools: dict[str, set[str]] = dict(detections)
    if vscan_detections is not None:
        tools["vscan"] = vscan_detections

    rows: list[dict[str, str]] = []
    for tool, detected in tools.items():
        strata: list[tuple[str, str, list[TruthLocus]]] = [
            ("overall", "all_non_decoy", [t for t in truth if t.label != LABEL_DECOY]),
            ("overall", LABEL_DECOY, [t for t in truth if t.label == LABEL_DECOY]),
        ]
        for label in SCORED_LABELS:
            strata.append(("label", label, [t for t in truth if t.label == label]))
        for baltimore in BALTIMORE_CLASSES:
            strata.append(
                (
                    "baltimore_class",
                    baltimore,
                    [
                        t
                        for t in truth
                        if t.baltimore_class == baltimore and t.label != LABEL_DECOY
                    ],
                )
            )
        for kind, stratum, members in strata:
            if not members:
                continue
            n_detected = sum(1 for t in members if t.locus_id in detected)
            rows.append(
                {
                    "tool": tool,
                    "stratum_kind": kind,
                    "stratum": stratum,
                    "n_truth": str(len(members)),
                    "n_detected": str(n_detected),
                    "recall": _fmt(n_detected / len(members)),
                }
            )
    return rows


# --------------------------------------------------------------------------
# output
# --------------------------------------------------------------------------


def write_results(
    out_dir: str,
    result: BenchmarkResult,
    pr_curve: Sequence[dict[str, str]] | None = None,
    baselines: Sequence[dict[str, str]] | None = None,
) -> dict[str, str]:
    """Write every benchmark table into ``out_dir``.  Returns path by name."""
    import os

    os.makedirs(out_dir, exist_ok=True)
    written: dict[str, str] = {}

    metrics_path = os.path.join(out_dir, "metrics.tsv")
    write_tsv(metrics_path, METRICS_COLUMNS, result.metrics_rows())
    written["metrics"] = metrics_path

    confusion_path = os.path.join(out_dir, "confusion.tsv")
    write_tsv(confusion_path, CONFUSION_COLUMNS, result.confusion_rows())
    written["confusion"] = confusion_path

    summary_path = os.path.join(out_dir, "summary.json")
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(result.summary(), handle, indent=2, sort_keys=True)
        handle.write("\n")
    written["summary"] = summary_path

    if pr_curve:
        pr_path = os.path.join(out_dir, "pr_curve.tsv")
        write_tsv(pr_path, PR_CURVE_COLUMNS, pr_curve)
        written["pr_curve"] = pr_path

    if baselines:
        baseline_path = os.path.join(out_dir, "baselines.tsv")
        write_tsv(baseline_path, BASELINE_COLUMNS, baselines)
        written["baselines"] = baseline_path

    return written


def render_markdown(result: BenchmarkResult) -> str:
    """The precision-recall table as markdown, for pasting into a draft."""
    lines = [
        "| Class | Truth | Called | TP | FP | FN | Precision | Recall | F1 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in result.metrics_rows():
        lines.append(
            "| {stratum} | {n_truth} | {n_called} | {tp} | {fp} | {fn} | "
            "{precision} | {recall} | {f1} |".format(**row)
        )
    lines.append("")
    lines.append(
        f"Resolution rate {_fmt(result.resolution_rate)} "
        f"over {result.n_truth_scored} labelled loci; "
        f"decoy false positives {result.decoy_false_positives}/{result.n_decoy} "
        f"({_fmt(result.decoy_fpr)})."
    )
    if result.n_calls_not_in_truth:
        lines.append(
            f"{result.n_calls_not_in_truth} calls had no truth row and were not scored."
        )
    return "\n".join(lines)


def _fmt(value: float | None, places: int = 4) -> str:
    if value is None:
        return ""
    if isinstance(value, int) or float(value).is_integer():
        return f"{value:g}"
    return f"{value:.{places}f}"


def _mean(values: Sequence[float]) -> float | None:
    return sum(values) / len(values) if values else None
