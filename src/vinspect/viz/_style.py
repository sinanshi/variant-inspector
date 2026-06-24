from __future__ import annotations

from collections.abc import Sequence

import matplotlib.pyplot as plt

PALETTE = [
    "#0f766e",
    "#d97706",
    "#7c3aed",
    "#2563eb",
    "#dc2626",
    "#4d7c0f",
    "#0891b2",
    "#9f1239",
]

ANNOTATION_COLORS = {
    "pLoF": "#b91c1c",
    "missense(>=1/5)": "#2563eb",
    "synonymous": "#64748b",
    "NULL": "#a8a29e",
}


def apply_base_style() -> None:
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.facecolor": "#fcfcfb",
            "axes.grid": True,
            "grid.color": "#d6d3d1",
            "grid.alpha": 0.45,
            "grid.linestyle": "-",
            "font.size": 11,
            "axes.titleweight": "semibold",
            "axes.labelcolor": "#1f2937",
            "xtick.color": "#374151",
            "ytick.color": "#374151",
            "figure.facecolor": "white",
        }
    )


def color_for_categories(categories: Sequence[str]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    fallback_index = 0
    for category in categories:
        if category in mapping:
            continue
        if category in ANNOTATION_COLORS:
            mapping[category] = ANNOTATION_COLORS[category]
        else:
            mapping[category] = PALETTE[fallback_index % len(PALETTE)]
            fallback_index += 1
    return mapping


def join_labels(frame, columns: list[str]) -> list[str]:
    if not columns:
        return ["All samples"] * len(frame)
    if len(columns) == 1:
        return frame[columns[0]].astype(str).tolist()
    return frame[columns].astype(str).agg(" / ".join, axis=1).tolist()
