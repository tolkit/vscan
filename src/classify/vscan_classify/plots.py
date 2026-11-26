"""The two pilot figures: the precision-recall panel and the limit-of-detection curve.

These are the figures the application appends, so they are built to be
read once, at print size, by someone deciding whether the method works.

Design parameters come from the project's data-visualisation reference
palette and were validated rather than chosen by eye: the three-slot
categorical set (blue, orange, aqua) clears the colour-vision-deficiency
and normal-vision separation gates in both light and dark modes.  Two of
the three light-mode hues sit below 3:1 contrast against a white
surface, which obliges relief — so every series carries a visible direct
label as well as a legend entry, and the underlying tables
(``pr_curve.tsv``, ``lod_curve.tsv``) are the table view.

matplotlib is imported lazily: the rest of the package needs nothing
beyond the standard library, and the workflow should not require a
plotting stack on a compute node that is only classifying.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from .lod import LodResult
from .schema import read_tsv


@dataclass(frozen=True)
class Theme:
    """Surface, inks and series hues for one mode."""

    surface: str
    text_primary: str
    text_secondary: str
    grid: str
    series: tuple[str, str, str]
    #: A darker step of the first series hue, for a model drawn over its own data.
    series_1_dark_step: str


#: Light mode. Series slots 1-3 of the validated categorical order.
LIGHT = Theme(
    surface="#ffffff",
    text_primary="#191919",
    text_secondary="#666666",
    grid="#efefef",
    series=("#257de0", "#f47230", "#00b894"),
    series_1_dark_step="#1757ac",
)

#: Dark mode: the same three hues re-stepped for a dark surface, not a flip.
DARK = Theme(
    surface="#191919",
    text_primary="#efefef",
    text_secondary="#9c9c9c",
    grid="#383838",
    series=("#338ced", "#e76624", "#00a888"),
    series_1_dark_step="#84b9f3",
)

#: Line weight and marker size, following the mark spec: 2px lines with round
#: caps, markers at least 8px across carrying a 2px ring in the surface colour.
LINE_WIDTH = 2.0
MARKER_SIZE = 7.0
MARKER_RING = 2.0
HAIRLINE = 0.8


def _style(theme: Theme):
    """Shared axis chrome: recessive grid and axes, text in text inks."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.facecolor": theme.surface,
            "axes.facecolor": theme.surface,
            "savefig.facecolor": theme.surface,
            "axes.edgecolor": theme.grid,
            "axes.labelcolor": theme.text_primary,
            "axes.titlecolor": theme.text_primary,
            "text.color": theme.text_primary,
            "xtick.color": theme.text_secondary,
            "ytick.color": theme.text_secondary,
            "xtick.labelcolor": theme.text_secondary,
            "ytick.labelcolor": theme.text_secondary,
            "grid.color": theme.grid,
            "grid.linewidth": HAIRLINE,
            "grid.linestyle": "-",
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 9,
            "legend.frameon": False,
            "lines.solid_capstyle": "round",
            "lines.solid_joinstyle": "round",
        }
    )
    return plt


def _float(row: dict[str, str], name: str) -> float | None:
    raw = (row.get(name) or "").strip()
    if not raw:
        return None
    try:
        return float(raw)
    except ValueError:
        return None


# --------------------------------------------------------------------------
# precision-recall
# --------------------------------------------------------------------------


def plot_pr_curve(
    pr_rows: Sequence[dict[str, str]],
    out_path: str,
    operating_margin: float | None = 10.0,
    theme: Theme = LIGHT,
    dpi: int = 300,
    metric_prefix: str = "micro",
) -> str:
    """Draw the precision-recall panel from a margin sweep.

    Two panels on one shared 0-1 scale — never two y-axes.  The left
    panel is the conventional precision-recall trade-off; the right shows
    precision, recall and F1 against the decoy bit-score margin, which is
    the panel that justifies where the margin is set.  The published
    recommendation of 10 is drawn as a reference line rather than assumed.
    """
    plt = _style(theme)

    rows = [row for row in pr_rows if _float(row, "min_margin") is not None]
    rows.sort(key=lambda r: _float(r, "min_margin") or 0.0)
    margins = [_float(r, "min_margin") or 0.0 for r in rows]
    precision = [_float(r, f"{metric_prefix}_precision") for r in rows]
    recall = [_float(r, f"{metric_prefix}_recall") for r in rows]
    f1 = [_float(r, f"{metric_prefix}_f1") for r in rows]

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(7.4, 3.3), sharey=True, constrained_layout=True
    )

    # --- left: precision against recall -----------------------------------
    pairs = [(r, p) for r, p in zip(recall, precision) if r is not None and p is not None]
    if pairs:
        left.plot(
            [r for r, _ in pairs],
            [p for _, p in pairs],
            color=theme.series[0],
            linewidth=LINE_WIDTH,
            zorder=3,
        )
        # A single series: the title names it, so no legend box here.
        if operating_margin is not None:
            index = min(
                range(len(margins)), key=lambda i: abs(margins[i] - operating_margin)
            )
            if recall[index] is not None and precision[index] is not None:
                left.plot(
                    [recall[index]],
                    [precision[index]],
                    marker="o",
                    markersize=MARKER_SIZE,
                    color=theme.series[0],
                    markeredgecolor=theme.surface,
                    markeredgewidth=MARKER_RING,
                    zorder=4,
                )
                # Label into whichever side of the point has room.
                to_the_left = recall[index] > 0.55
                left.annotate(
                    f"margin {margins[index]:g}\n"
                    f"P {precision[index]:.2f}  R {recall[index]:.2f}",
                    xy=(recall[index], precision[index]),
                    xytext=(-10 if to_the_left else 10, -16),
                    textcoords="offset points",
                    ha="right" if to_the_left else "left",
                    color=theme.text_primary,
                    fontsize=8,
                )
    left.set_xlabel("Recall")
    left.set_ylabel(f"Precision ({metric_prefix})")
    left.set_title("Precision against recall", loc="left", fontsize=10)
    left.set_xlim(-0.02, 1.02)

    # --- right: the three metrics against the margin ----------------------
    series = (
        ("Precision", precision, theme.series[0]),
        ("Recall", recall, theme.series[1]),
        ("F1", f1, theme.series[2]),
    )
    for name, values, colour in series:
        points = [(m, v) for m, v in zip(margins, values) if v is not None]
        if not points:
            continue
        right.plot(
            [m for m, _ in points],
            [v for _, v in points],
            color=colour,
            linewidth=LINE_WIDTH,
            label=name,
            zorder=3,
        )
        # Direct label at the line end: identity is never colour alone, and
        # the light-mode contrast warning obliges visible labels.
        last_margin, last_value = points[-1]
        right.annotate(
            name,
            xy=(last_margin, last_value),
            xytext=(6, 0),
            textcoords="offset points",
            color=theme.text_primary,
            fontsize=8,
            va="center",
        )

    if operating_margin is not None and margins:
        right.axvline(
            operating_margin,
            color=theme.text_secondary,
            linewidth=HAIRLINE,
            zorder=2,
        )
        # In the headroom above the data, so it crosses no series and needs
        # no rotation to fit.
        right.annotate(
            f"published margin {operating_margin:g}",
            xy=(operating_margin, 1.07),
            xytext=(4, 0),
            textcoords="offset points",
            color=theme.text_secondary,
            fontsize=8,
            ha="left",
            va="center",
        )

    right.set_xlabel("Decoy bit-score margin")
    right.set_title("Metrics against the margin", loc="left", fontsize=10)
    right.legend(loc="lower left", fontsize=8)
    if margins:
        right.set_xlim(min(margins), max(margins) * 1.12)
    # Shared y: headroom at the top carries the margin callout clear of the
    # series, and every metric is on one 0-1 scale, never a second axis.
    left.set_ylim(-0.03, 1.16)

    figure.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    return out_path


def plot_pr_curve_file(
    pr_curve_path: str,
    out_path: str,
    operating_margin: float | None = 10.0,
    theme: Theme = LIGHT,
    dpi: int = 300,
) -> str:
    return plot_pr_curve(
        list(read_tsv(pr_curve_path)), out_path, operating_margin, theme, dpi
    )


# --------------------------------------------------------------------------
# limit of detection
# --------------------------------------------------------------------------


def plot_lod_curve(
    result: LodResult,
    out_path: str,
    theme: Theme = LIGHT,
    dpi: int = 300,
) -> str:
    """Draw recall against spiked abundance, with the fit and the limit marked.

    One point per abundance with a Wilson whisker for its interval — a
    range gets a point and a whisker, never a floating bar — the fitted
    curve over the top in a darker step of the same hue, since the model
    belongs to the same data, and the limit of detection called out
    directly, because it is the number the figure exists to deliver.
    """
    plt = _style(theme)

    points = sorted(result.points, key=lambda p: p.abundance)
    if not points:
        raise ValueError("no spike-in points to plot")

    figure, axes = plt.subplots(figsize=(4.6, 3.4), constrained_layout=True)

    abundances = [p.abundance for p in points]
    recalls = [p.recall or 0.0 for p in points]
    lows: list[float] = []
    highs: list[float] = []
    for point in points:
        low, high = point.wilson_interval()
        recall = point.recall or 0.0
        lows.append(recall - (low if low is not None else recall))
        highs.append((high if high is not None else recall) - recall)

    axes.errorbar(
        abundances,
        recalls,
        yerr=[lows, highs],
        fmt="o",
        markersize=MARKER_SIZE,
        color=theme.series[0],
        markeredgecolor=theme.surface,
        markeredgewidth=MARKER_RING,
        ecolor=theme.series[0],
        elinewidth=LINE_WIDTH * 0.6,
        capsize=0,
        label="Observed recall (95% Wilson)",
        zorder=4,
    )

    if result.fit is not None:
        import math

        lo = math.log10(min(abundances)) - 0.3
        hi = math.log10(max(abundances)) + 0.3
        grid = [10 ** (lo + (hi - lo) * i / 200) for i in range(201)]
        axes.plot(
            grid,
            [result.fit.recall(a) for a in grid],
            color=theme.series_1_dark_step,
            linewidth=LINE_WIDTH,
            label=f"Fitted (h={result.fit.h:.2g})",
            zorder=3,
        )

    target = result.target_recall
    axes.axhline(target, color=theme.text_secondary, linewidth=HAIRLINE, zorder=2)
    # Pinned to the left edge just under its own line, so it never drifts into
    # the fitted curve or the limit callout whatever the data does.
    axes.annotate(
        f"target recall {target:.0%}",
        xy=(0.012, target),
        xycoords=("axes fraction", "data"),
        xytext=(0, -4),
        textcoords="offset points",
        color=theme.text_secondary,
        fontsize=8,
        ha="left",
        va="top",
    )

    lod = result.lod_fitted or result.lod_empirical
    if lod:
        axes.axvline(lod, color=theme.text_secondary, linewidth=HAIRLINE, zorder=2)
        caveat = " (extrapolated)" if result.extrapolated else ""
        axes.annotate(
            f"LOD {lod:.3g} molecules/Gb{caveat}",
            xy=(lod, 0.04),
            xytext=(6, 0),
            textcoords="offset points",
            color=theme.text_primary,
            fontsize=8,
            rotation=90,
            va="bottom",
        )

    axes.set_xscale("log")
    axes.set_xlabel("Spiked abundance (viral molecules per Gb)")
    axes.set_ylabel("Recall")
    axes.set_ylim(-0.03, 1.05)
    axes.set_title("Limit of detection from the spike-in series", loc="left", fontsize=10)
    # Upper left: a dose-response curve leaves that corner empty by shape.
    # Dropped below the target line so the two never overlap.
    axes.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8)

    if result.extrapolated:
        axes.annotate(
            "Limit falls outside the tested range: extrapolated, not measured.",
            xy=(0.0, -0.22),
            xycoords="axes fraction",
            color=theme.text_secondary,
            fontsize=7.5,
        )

    figure.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    return out_path


def plot_lod_curve_file(
    lod_curve_path: str,
    out_path: str,
    target_recall: float = 0.95,
    theme: Theme = LIGHT,
    dpi: int = 300,
) -> str:
    """Re-plot from a written ``lod_curve.tsv``, refitting as needed."""
    from .lod import SpikeInPoint, limit_of_detection

    points = []
    for row in read_tsv(lod_curve_path):
        abundance = _float(row, "abundance_molecules_per_gb")
        if abundance is None:
            continue
        points.append(
            SpikeInPoint(
                abundance=abundance,
                n_spiked=int(_float(row, "n_spiked") or 0),
                n_recovered=int(_float(row, "n_recovered") or 0),
                n_replicates=int(_float(row, "n_replicates") or 1),
            )
        )
    result = limit_of_detection(points, target_recall=target_recall)
    return plot_lod_curve(result, out_path, theme=theme, dpi=dpi)
