from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from vinspect._util import normalize_by
from vinspect.viz._style import PALETTE, apply_base_style, join_labels
from vinspect.viz.registry import register_plot


def _wald_interval(rate, n):
    if n <= 0:
        return float("nan"), float("nan")
    se = np.sqrt((rate * (1 - rate)) / n)
    delta = 1.96 * se
    return max(0.0, rate - delta), min(1.0, rate + delta)


@register_plot("forest")
def forest(block, mask: str, by, aaf_bin: float | None = None):
    apply_base_style()
    by_cols = normalize_by(by)
    if not by_cols:
        raise ValueError("forest requires at least one grouping column via by=")

    frame = block.genotype_counts(mask=mask, by=by_cols, aaf_bin=aaf_bin).copy()
    if frame.empty:
        fig, ax = plt.subplots(figsize=(8, 3.5))
        ax.text(0.5, 0.5, "No groups available", ha="center", va="center")
        ax.set_axis_off()
        return fig

    frame["label"] = join_labels(frame, by_cols)
    intervals = frame.apply(
        lambda row: _wald_interval(float(row["carrier_rate"]), int(row["n_called"])),
        axis=1,
        result_type="expand",
    )
    frame["ci_low"] = intervals[0]
    frame["ci_high"] = intervals[1]
    frame = frame.sort_values("carrier_rate", ascending=True).reset_index(drop=True)

    fig_height = max(3.6, 0.55 * len(frame) + 1.4)
    fig, ax = plt.subplots(figsize=(8.6, fig_height))
    y = np.arange(len(frame))

    for idx, row in frame.iterrows():
        color = PALETTE[idx % len(PALETTE)]
        ax.plot([row["ci_low"], row["ci_high"]], [y[idx], y[idx]], color=color, linewidth=2.6)
        ax.scatter(
            row["carrier_rate"],
            y[idx],
            s=62,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )

    ax.set_yticks(y, frame["label"])
    ax.set_xlabel("Carrier rate")
    ax.set_ylabel(" / ".join(by_cols))
    ax.set_xlim(0, min(1.0, max(0.1, float(frame["ci_high"].max()) * 1.08)))
    ax.set_title(f"Carrier burden forest plot | mask={mask}")
    ax.axvline(float(frame["carrier_rate"].mean()), color="#9ca3af", linestyle="--", linewidth=1.3)

    for idx, row in frame.iterrows():
        ax.text(
            min(0.995, float(row["ci_high"]) + 0.01),
            y[idx],
            f"{int(row['n_carrier'])}/{int(row['n_called'])}",
            va="center",
            fontsize=9.5,
            color="#475569",
        )

    fig.tight_layout()
    return fig
