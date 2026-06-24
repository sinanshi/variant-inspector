from __future__ import annotations

import numpy as np
import pandas as pd

from vinspect._util import attach_attrs, normalize_by
from vinspect.stats.registry import register_stat


def _gini(values: np.ndarray) -> float:
    if values.size == 0:
        return float("nan")
    if np.all(values == 0):
        return 0.0
    sorted_values = np.sort(values.astype(float))
    n = sorted_values.size
    cum = np.cumsum(sorted_values)
    return float((n + 1 - 2 * (cum.sum() / cum[-1])) / n)


@register_stat("carriers")
def carriers(block, mask: str, by=None, aaf_bin: float | None = None) -> pd.DataFrame:
    frame = block.collapse_mask(mask=mask, aaf_bin=aaf_bin).copy()
    by_cols = normalize_by(by)
    columns = ["sample_id", *by_cols, "carrier", "burden", "n_selected_variants"]
    frame = frame.loc[:, list(dict.fromkeys(columns))]
    return attach_attrs(frame, **block.provenance(mask=mask, by=by_cols, aaf_bin=aaf_bin))


@register_stat("concentration")
def concentration(block, mask: str, by, aaf_bin: float | None = None) -> pd.DataFrame:
    by_cols = normalize_by(by)
    if not by_cols:
        raise ValueError("concentration requires at least one grouping column via by=")
    frame = block.collapse_mask(mask=mask, aaf_bin=aaf_bin, build="sum")
    summary = (
        frame.groupby(by_cols, dropna=False, sort=True)
        .agg(
            group_size=("sample_id", "size"),
            carrier_count=("carrier", "sum"),
            burden=("burden", "sum"),
        )
        .reset_index()
    )
    summary = summary.sort_values("burden", kind="stable").reset_index(drop=True)
    total_burden = float(summary["burden"].sum())
    summary["cum_groups"] = (np.arange(len(summary)) + 1) / len(summary) if len(summary) else []
    if total_burden > 0:
        summary["cum_burden_share"] = summary["burden"].cumsum() / total_burden
    else:
        summary["cum_burden_share"] = 0.0
    summary.attrs.update(block.provenance(mask=mask, by=by_cols, aaf_bin=aaf_bin))
    summary.attrs["gini"] = _gini(summary["burden"].to_numpy(dtype=float))
    summary.attrs["total_burden"] = total_burden
    return summary


@register_stat("leave_one_out")
def leave_one_out(
    block,
    mask: str,
    by,
    stat: str = "carrier_freq",
    aaf_bin: float | None = None,
) -> pd.DataFrame:
    by_cols = normalize_by(by)
    if not by_cols:
        raise ValueError("leave_one_out requires at least one grouping column via by=")

    frame = block.collapse_mask(mask=mask, aaf_bin=aaf_bin)

    def compute_stat(subset: pd.DataFrame) -> float:
        if subset.empty:
            return float("nan")
        if stat == "carrier_freq":
            return float(subset["carrier"].mean())
        if stat == "burden_mean":
            return float(subset["burden"].mean())
        raise ValueError(f"Unknown leave-one-out stat: {stat}")

    overall = compute_stat(frame)
    rows: list[dict[str, object]] = []
    for key, group in frame.groupby(by_cols, dropna=False, sort=True):
        if not isinstance(key, tuple):
            key = (key,)
        kept = frame.drop(index=group.index)
        value = compute_stat(kept)
        rows.append(
            {
                **dict(zip(by_cols, key, strict=True)),
                "stat": stat,
                "overall": overall,
                "leave_one_out": value,
                "delta": value - overall,
                "dropped_n_samples": int(len(group)),
            }
        )
    result = pd.DataFrame(rows)
    return attach_attrs(result, **block.provenance(mask=mask, by=by_cols, aaf_bin=aaf_bin))
