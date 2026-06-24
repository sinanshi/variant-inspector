from __future__ import annotations

import matplotlib.pyplot as plt

from vinspect.viz._style import apply_base_style, color_for_categories
from vinspect.viz.registry import register_plot


@register_plot("locus")
def locus(
    block,
    mask: str | None = None,
    color_by: str = "annotation",
    aaf_bin: float | None = None,
):
    apply_base_style()
    selected = block.variant_subset(mask=mask, aaf_bin=aaf_bin)
    frame = block.variants.loc[selected].sort_values("pos").copy()

    fig, ax = plt.subplots(figsize=(11, 4.8))
    if frame.empty:
        ax.text(0.5, 0.5, "No variants in selection", ha="center", va="center")
        ax.set_axis_off()
        return fig

    categories = frame[color_by].fillna("NA").astype(str).tolist()
    color_map = color_for_categories(categories)

    for category, subset in frame.groupby(color_by, dropna=False, sort=False):
        label = str(category)
        ax.vlines(subset["pos"], 0, subset["aaf"], color=color_map[label], alpha=0.3, linewidth=1.2)
        ax.scatter(
            subset["pos"],
            subset["aaf"],
            s=54,
            color=color_map[label],
            edgecolor="white",
            linewidth=0.8,
            label=label,
            zorder=3,
        )

    genes = [value for value in frame["gene_symbol"].dropna().astype(str).unique()]
    title_gene = ", ".join(genes) if genes else "Region"
    title_mask = f" | mask={mask}" if mask else ""
    ax.set_title(f"Locus view: {title_gene}{title_mask}")
    ax.set_xlabel("Position")
    ax.set_ylabel("Alternate allele frequency")
    ax.set_ylim(0, max(0.05, float(frame["aaf"].max()) * 1.15))
    ax.legend(frameon=False, title=color_by.replace("_", " "), ncols=min(4, len(color_map)))

    n_variants = len(frame)
    span = f"{int(frame['pos'].min())}-{int(frame['pos'].max())}"
    ax.text(
        0.01,
        1.02,
        f"{n_variants} variants across {span}",
        transform=ax.transAxes,
        fontsize=10,
        color="#475569",
    )
    fig.tight_layout()
    return fig
