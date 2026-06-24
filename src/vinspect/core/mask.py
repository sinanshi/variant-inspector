from __future__ import annotations

import numpy as np
import pandas as pd


def resolve_mask_members(
    variants: pd.DataFrame,
    categories: list[str],
    aaf_bin: float | None,
) -> pd.Index:
    keep = variants["annotation"].isin(categories)
    if aaf_bin is not None:
        keep = keep & (variants["aaf"] <= float(aaf_bin))
    return variants.index[keep]


def collapse_burden(dosage: np.ndarray, build: str) -> tuple[np.ndarray, np.ndarray]:
    if dosage.size == 0:
        n_samples = dosage.shape[1] if dosage.ndim == 2 else 0
        return np.zeros(n_samples, dtype=np.int16), np.zeros(n_samples, dtype=bool)

    called = dosage >= 0
    safe = np.where(called, dosage, 0)
    if build == "max":
        burden = safe.max(axis=0)
    elif build == "sum":
        burden = safe.sum(axis=0)
    elif build == "comphet":
        burden = np.minimum((safe > 0).sum(axis=0), 2)
    else:
        raise ValueError(f"Unknown build rule: {build}")
    carrier = burden > 0
    return burden.astype(np.int16, copy=False), carrier
