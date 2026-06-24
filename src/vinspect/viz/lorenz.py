from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from vinspect._util import normalize_by
from vinspect.viz._style import apply_base_style
from vinspect.viz.registry import register_plot


@register_plot("lorenz")
def lorenz(block, mask: str, by, aaf_bin: float | None = None):
    apply_base_style()
    by_cols = normalize_by(by)
    frame = block.concentration(mask=mask, by=by_cols, aaf_bin=aaf_bin).copy()

    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    if frame.empty:
        ax.text(0.5, 0.5, "No burden to display", ha="center", va="center")
        ax.set_axis_off()
        return fig

    x = np.concatenate([[0.0], frame["cum_groups"].to_numpy(dtype=float)])
    y = np.concatenate([[0.0], frame["cum_burden_share"].to_numpy(dtype=float)])
    gini = float(frame.attrs.get("gini", float("nan")))

    ax.fill_between(x, y, color="#0f766e", alpha=0.2)
    ax.plot(x, y, color="#0f766e", linewidth=2.8, marker="o", markersize=4.5)
    ax.plot([0, 1], [0, 1], linestyle="--", color="#94a3b8", linewidth=1.4)

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Cumulative share of groups")
    ax.set_ylabel("Cumulative share of burden")
    ax.set_title(f"Lorenz curve | mask={mask} | Gini={gini:.3f}")
    ax.text(
        0.03,
        0.9,
        f"Grouped by {' / '.join(by_cols)}\nTotal burden = {int(frame.attrs['total_burden'])}",
        transform=ax.transAxes,
        fontsize=10,
        color="#475569",
    )
    fig.tight_layout()
    return fig
