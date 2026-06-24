from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

from vinspect._util import normalize_by
from vinspect.viz._style import apply_base_style, join_labels
from vinspect.viz.registry import register_plot


@register_plot("carrier_matrix")
def carrier_matrix(block, mask: str, group_by=None, aaf_bin: float | None = None):
    apply_base_style()
    group_cols = normalize_by(group_by)
    long_df = block.to_long(mask=mask, aaf_bin=aaf_bin).copy()

    fig, ax = plt.subplots(figsize=(11.5, 5.8))
    if long_df.empty:
        ax.text(0.5, 0.5, "No variants in mask", ha="center", va="center")
        ax.set_axis_off()
        return fig

    burden_frame = block.collapse_mask(mask=mask, aaf_bin=aaf_bin, build="sum").copy()
    order_columns = [*group_cols, "burden", "sample_id"]
    ascending = [True] * len(group_cols) + [False, True]
    burden_frame = burden_frame.sort_values(
        order_columns,
        ascending=ascending,
    ).reset_index(drop=True)
    long_df["sample_id"] = pd.Categorical(
        long_df["sample_id"],
        categories=burden_frame["sample_id"],
        ordered=True,
    )
    long_df = long_df.sort_values(["sample_id", "variant_id"]).copy()

    variant_order = (
        block.variants.loc[block.variant_subset(mask=mask, aaf_bin=aaf_bin)]
        .sort_values("pos")["variant_id"]
        .tolist()
    )
    pivot = (
        long_df.pivot(index="sample_id", columns="variant_id", values="genotype")
        .reindex(index=burden_frame["sample_id"], columns=variant_order)
        .fillna(-1)
    )

    cmap = ListedColormap(["#f5f5f4", "#e7e5e4", "#f59e0b", "#b45309"])
    norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap.N)
    image = ax.imshow(pivot.to_numpy(), aspect="auto", interpolation="none", cmap=cmap, norm=norm)

    positions = [int(block.variants.loc[variant_id, "pos"]) for variant_id in variant_order]
    sample_labels = (
        join_labels(burden_frame, group_cols)
        if group_cols
        else burden_frame["sample_id"].tolist()
    )

    ax.set_xticks(np.arange(len(variant_order)))
    ax.set_xticklabels([str(value) for value in positions], rotation=45, ha="right", fontsize=9)
    ax.set_yticks(np.arange(len(sample_labels)))
    ax.set_yticklabels(sample_labels, fontsize=9)
    ax.set_xlabel("Position")
    ax.set_ylabel("Samples" if not group_cols else "Grouped samples")
    ax.set_title(f"Carrier matrix | mask={mask}")

    if group_cols:
        boundary_positions = []
        previous = None
        for idx, label in enumerate(sample_labels):
            if previous is not None and label != previous:
                boundary_positions.append(idx - 0.5)
            previous = label
        for boundary in boundary_positions:
            ax.axhline(boundary, color="white", linewidth=1.6)

    cbar = fig.colorbar(image, ax=ax, fraction=0.026, pad=0.02)
    cbar.set_ticks([-1, 0, 1, 2])
    cbar.set_ticklabels(["Missing", "Ref", "Het", "Hom alt"])

    fig.tight_layout()
    return fig
