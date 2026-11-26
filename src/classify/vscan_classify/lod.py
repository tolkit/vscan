"""Limit of detection from the spike-in series, and the depth it implies.

Take a host HiFi read set, inject simulated reads from a known viral
genome across a series of abundances, re-run the whole pipeline blind,
and plot recall against abundance.  That single curve converts the
sequencing budget from an assertion into an arithmetic result: at a
measured limit of detection the depth needed per sample follows, and the
number of samples the money buys follows from that.

The model behind `plan_depth` is stated rather than assumed, because it
is the step a reviewer can argue with.  Recall is taken to depend on the
expected number of informative viral reads at the locus, which is the
product of abundance and sequencing depth, not on either alone.  So if
recall reaches the target at abundance ``a_lod`` and pilot depth
``G_pilot``, then a sample whose true abundance is ``a_expected`` needs

    G_required = G_pilot * a_lod / a_expected

to put the same number of viral reads on the locus.  Everything else —
samples per budget — is division.

The caveat that belongs in the application next to the number: a
spike-in is cleaner than a real infection, so a limit of detection
derived from simulation is optimistic.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from typing import Iterable, Sequence

from .schema import read_tsv, write_tsv

LOD_CURVE_COLUMNS: tuple[str, ...] = (
    "abundance_molecules_per_gb",
    "n_spiked",
    "n_recovered",
    "recall",
    "ci_low",
    "ci_high",
    "fitted_recall",
    "n_replicates",
)

DEPTH_PLAN_COLUMNS: tuple[str, ...] = (
    "expected_abundance_molecules_per_gb",
    "required_depth_gb",
    "cost_per_gb",
    "cost_per_sample",
    "budget",
    "n_samples",
)

#: z for a 95% Wilson interval.
_Z95 = 1.959963984540054


@dataclass
class SpikeInPoint:
    """Recall at one spiked abundance, pooled over replicates."""

    abundance: float
    n_spiked: int
    n_recovered: int
    n_replicates: int = 1

    @property
    def recall(self) -> float | None:
        return self.n_recovered / self.n_spiked if self.n_spiked else None

    def wilson_interval(self, z: float = _Z95) -> tuple[float | None, float | None]:
        """Wilson score interval: behaves sensibly at recall 0 and 1, which a
        spike-in series hits at both ends by construction."""
        n = self.n_spiked
        if not n:
            return None, None
        p = self.n_recovered / n
        denominator = 1 + z * z / n
        centre = (p + z * z / (2 * n)) / denominator
        spread = (z / denominator) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
        return max(0.0, centre - spread), min(1.0, centre + spread)


@dataclass
class HillFit:
    """A fitted recall curve ``recall(a) = a^h / (k^h + a^h)``."""

    k: float
    h: float
    sse: float
    n_points: int

    def recall(self, abundance: float) -> float:
        if abundance <= 0:
            return 0.0
        numerator = abundance**self.h
        return numerator / (self.k**self.h + numerator)

    def abundance_for(self, recall: float) -> float | None:
        """Invert the curve: the abundance at which recall reaches ``recall``."""
        if not 0.0 < recall < 1.0:
            return None
        return self.k * (recall / (1.0 - recall)) ** (1.0 / self.h)


@dataclass
class LodResult:
    """The limit of detection, the fit behind it, and the caveats."""

    points: list[SpikeInPoint] = field(default_factory=list)
    fit: HillFit | None = None
    target_recall: float = 0.95
    lod_fitted: float | None = None
    lod_empirical: float | None = None
    lod50: float | None = None
    extrapolated: bool = False
    pilot_depth_gb: float | None = None

    def curve_rows(self) -> list[dict[str, str]]:
        rows = []
        for point in sorted(self.points, key=lambda p: p.abundance):
            low, high = point.wilson_interval()
            rows.append(
                {
                    "abundance_molecules_per_gb": _fmt(point.abundance),
                    "n_spiked": str(point.n_spiked),
                    "n_recovered": str(point.n_recovered),
                    "recall": _fmt(point.recall),
                    "ci_low": _fmt(low),
                    "ci_high": _fmt(high),
                    "fitted_recall": _fmt(
                        self.fit.recall(point.abundance) if self.fit else None
                    ),
                    "n_replicates": str(point.n_replicates),
                }
            )
        return rows

    def summary(self) -> dict[str, object]:
        return {
            "target_recall": self.target_recall,
            "lod_fitted_molecules_per_gb": self.lod_fitted,
            "lod_empirical_molecules_per_gb": self.lod_empirical,
            "lod50_molecules_per_gb": self.lod50,
            "extrapolated_beyond_tested_range": self.extrapolated,
            "pilot_depth_gb": self.pilot_depth_gb,
            "n_abundance_points": len(self.points),
            "n_spiked_total": sum(p.n_spiked for p in self.points),
            "n_recovered_total": sum(p.n_recovered for p in self.points),
            "fit": (
                {"k": self.fit.k, "h": self.fit.h, "sse": self.fit.sse}
                if self.fit
                else None
            ),
            "caveat": (
                "A spike-in is cleaner than a real infection, so this limit of "
                "detection is optimistic."
            ),
        }


def read_spike_ins(path_or_handle: object) -> list[SpikeInPoint]:
    """Read spike-in results and pool replicates by abundance.

    Columns: ``abundance_molecules_per_gb``, ``n_spiked``, ``n_recovered``,
    and optionally ``replicate``.  Rows sharing an abundance are pooled,
    which is the right aggregation for a binomial recall.
    """
    pooled: dict[float, SpikeInPoint] = {}
    for row in read_tsv(path_or_handle):
        raw = (row.get("abundance_molecules_per_gb") or row.get("abundance") or "").strip()
        if not raw:
            continue
        abundance = float(raw)
        n_spiked = int(float(row.get("n_spiked") or 0))
        n_recovered = int(float(row.get("n_recovered") or 0))
        if n_recovered > n_spiked:
            raise ValueError(
                f"abundance {abundance:g}: {n_recovered} recovered of {n_spiked} spiked"
            )
        point = pooled.get(abundance)
        if point is None:
            pooled[abundance] = SpikeInPoint(abundance, n_spiked, n_recovered, 1)
        else:
            point.n_spiked += n_spiked
            point.n_recovered += n_recovered
            point.n_replicates += 1
    return [pooled[a] for a in sorted(pooled)]


def fit_hill(points: Sequence[SpikeInPoint]) -> HillFit | None:
    """Fit the recall curve by weighted least squares on a refining grid.

    No SciPy: a coarse grid over ``log10(k)`` and ``h`` followed by three
    local refinements is deterministic, needs nothing beyond the standard
    library, and is accurate enough for a figure whose x axis is
    logarithmic.  Points are weighted by the number of molecules spiked,
    so a well-replicated abundance counts for more than a thin one.
    """
    usable = [p for p in points if p.n_spiked > 0 and p.abundance > 0]
    if len(usable) < 3:
        return None

    abundances = [p.abundance for p in usable]
    log_lo = math.log10(min(abundances)) - 1.0
    log_hi = math.log10(max(abundances)) + 1.0

    def sse(k: float, h: float) -> float:
        total = 0.0
        for point in usable:
            predicted = point.abundance**h / (k**h + point.abundance**h)
            observed = point.n_recovered / point.n_spiked
            total += point.n_spiked * (observed - predicted) ** 2
        return total

    best = (float("inf"), 10 ** ((log_lo + log_hi) / 2), 1.0)
    log_k_window = (log_hi - log_lo) / 2
    h_window = 5.0
    centre_log_k = (log_lo + log_hi) / 2
    centre_h = 2.0

    for iteration in range(4):
        steps = 48 if iteration == 0 else 24
        for i in range(steps + 1):
            log_k = centre_log_k - log_k_window + 2 * log_k_window * i / steps
            k = 10**log_k
            for j in range(steps + 1):
                h = max(0.1, centre_h - h_window + 2 * h_window * j / steps)
                error = sse(k, h)
                if error < best[0]:
                    best = (error, k, h)
        centre_log_k = math.log10(best[1])
        centre_h = best[2]
        log_k_window /= 4
        h_window /= 4

    return HillFit(k=best[1], h=best[2], sse=best[0], n_points=len(usable))


def limit_of_detection(
    points: Sequence[SpikeInPoint],
    target_recall: float = 0.95,
    pilot_depth_gb: float | None = None,
) -> LodResult:
    """Fit the spike-in series and read the limit of detection off it.

    Two figures come back: the fitted limit, interpolated from the curve,
    and the empirical one, which is the lowest *tested* abundance whose
    pooled recall met the target.  Report both.  When the fitted limit
    falls outside the tested range it is flagged as extrapolated, and an
    extrapolated limit of detection is not a measurement.
    """
    result = LodResult(
        points=list(points), target_recall=target_recall, pilot_depth_gb=pilot_depth_gb
    )
    if not points:
        return result

    ordered = sorted(points, key=lambda p: p.abundance)
    for point in ordered:
        recall = point.recall
        if recall is not None and recall >= target_recall:
            result.lod_empirical = point.abundance
            break

    result.fit = fit_hill(ordered)
    if result.fit is not None:
        result.lod_fitted = result.fit.abundance_for(target_recall)
        result.lod50 = result.fit.abundance_for(0.5)
        if result.lod_fitted is not None:
            tested_lo = ordered[0].abundance
            tested_hi = ordered[-1].abundance
            result.extrapolated = not (tested_lo <= result.lod_fitted <= tested_hi)
    return result


@dataclass
class DepthPlan:
    """What a measured limit of detection implies for depth, cost and n."""

    expected_abundance: float
    required_depth_gb: float
    cost_per_gb: float | None = None
    budget: float | None = None

    @property
    def cost_per_sample(self) -> float | None:
        if self.cost_per_gb is None:
            return None
        return self.cost_per_gb * self.required_depth_gb

    @property
    def n_samples(self) -> int | None:
        cost = self.cost_per_sample
        if cost is None or self.budget is None or cost <= 0:
            return None
        return int(self.budget // cost)

    def to_row(self) -> dict[str, str]:
        return {
            "expected_abundance_molecules_per_gb": _fmt(self.expected_abundance),
            "required_depth_gb": _fmt(self.required_depth_gb),
            "cost_per_gb": _fmt(self.cost_per_gb),
            "cost_per_sample": _fmt(self.cost_per_sample),
            "budget": _fmt(self.budget),
            "n_samples": "" if self.n_samples is None else str(self.n_samples),
        }


def plan_depth(
    lod_molecules_per_gb: float,
    pilot_depth_gb: float,
    expected_abundances: Iterable[float],
    cost_per_gb: float | None = None,
    budget: float | None = None,
) -> list[DepthPlan]:
    """Depth required per sample at each plausible true abundance.

    This is the arithmetic that replaces a host-coverage target.  Note
    what it displaces: sequencing whole plant genomes at 15-20x to find
    episomal viruses spends almost the entire budget on host DNA, and
    host coverage is the wrong target for a low-abundance viral molecule.
    Yield and enrichment per sample is the right one, and this function
    derives it from a measurement.
    """
    if lod_molecules_per_gb <= 0 or pilot_depth_gb <= 0:
        raise ValueError("limit of detection and pilot depth must both be positive")
    plans: list[DepthPlan] = []
    for expected in expected_abundances:
        if expected <= 0:
            raise ValueError("expected abundance must be positive")
        required = pilot_depth_gb * lod_molecules_per_gb / expected
        plans.append(
            DepthPlan(
                expected_abundance=expected,
                required_depth_gb=required,
                cost_per_gb=cost_per_gb,
                budget=budget,
            )
        )
    return plans


def write_results(
    out_dir: str, result: LodResult, plans: Sequence[DepthPlan] | None = None
) -> dict[str, str]:
    """Write the limit-of-detection curve, its summary and any depth plan."""
    import os

    os.makedirs(out_dir, exist_ok=True)
    written: dict[str, str] = {}

    curve_path = os.path.join(out_dir, "lod_curve.tsv")
    write_tsv(curve_path, LOD_CURVE_COLUMNS, result.curve_rows())
    written["lod_curve"] = curve_path

    summary_path = os.path.join(out_dir, "lod_summary.json")
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(result.summary(), handle, indent=2, sort_keys=True)
        handle.write("\n")
    written["lod_summary"] = summary_path

    if plans:
        plan_path = os.path.join(out_dir, "depth_plan.tsv")
        write_tsv(plan_path, DEPTH_PLAN_COLUMNS, [p.to_row() for p in plans])
        written["depth_plan"] = plan_path

    return written


def _fmt(value: float | None, places: int = 4) -> str:
    if value is None:
        return ""
    if isinstance(value, int):
        return str(value)
    if float(value).is_integer() and abs(value) < 1e15:
        return f"{value:g}"
    return f"{value:.{places}g}"
