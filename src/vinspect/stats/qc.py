from __future__ import annotations

from math import isfinite

import numpy as np
import pandas as pd

from vinspect._util import attach_attrs, normalize_by
from vinspect.stats.registry import register_stat


def _iter_groups(samples: pd.DataFrame, by: list[str]):
    if not by:
        yield {}, samples.index.to_numpy()
        return
    for key, group in samples.groupby(by, dropna=False, sort=True):
        if not isinstance(key, tuple):
            key = (key,)
        yield dict(zip(by, key, strict=True)), group.index.to_numpy()


def _hwe_exact(n_hom_ref: int, n_het: int, n_hom_alt: int) -> float:
    if n_het < 0 or n_hom_ref < 0 or n_hom_alt < 0:
        return float("nan")
    n = n_hom_ref + n_het + n_hom_alt
    if n == 0:
        return float("nan")

    obs_homr = min(n_hom_ref, n_hom_alt)
    rare_copies = 2 * obs_homr + n_het
    genotypes = n

    probs = np.zeros(rare_copies + 1, dtype=float)
    mid = int(np.floor(rare_copies * (2 * genotypes - rare_copies) / (2 * genotypes)))
    if (rare_copies & 1) ^ (mid & 1):
        mid += 1

    probs[mid] = 1.0
    total = probs[mid]
    curr_hets = mid
    curr_homr = (rare_copies - mid) // 2
    curr_homc = genotypes - curr_hets - curr_homr

    while curr_hets > 1:
        probs[curr_hets - 2] = (
            probs[curr_hets]
            * curr_hets
            * (curr_hets - 1.0)
            / (4.0 * (curr_homr + 1.0) * (curr_homc + 1.0))
        )
        total += probs[curr_hets - 2]
        curr_hets -= 2
        curr_homr += 1
        curr_homc += 1

    curr_hets = mid
    curr_homr = (rare_copies - mid) // 2
    curr_homc = genotypes - curr_hets - curr_homr
    while curr_hets <= rare_copies - 2:
        probs[curr_hets + 2] = (
            probs[curr_hets] * 4.0 * curr_homr * curr_homc / ((curr_hets + 2.0) * (curr_hets + 1.0))
        )
        total += probs[curr_hets + 2]
        curr_hets += 2
        curr_homr -= 1
        curr_homc -= 1

    probs /= total
    observed_prob = probs[n_het]
    return float(probs[probs <= observed_prob + 1e-12].sum())


@register_stat("genotype_counts")
def genotype_counts(
    block,
    mask: str | None = None,
    by=None,
    aaf_bin: float | None = None,
) -> pd.DataFrame:
    by_cols = normalize_by(by)
    rows: list[dict[str, object]] = []

    if mask is not None:
        collapsed = block.collapse_mask(mask=mask, aaf_bin=aaf_bin)
        for key_map, indices in _iter_groups(collapsed, by_cols):
            subset = collapsed.loc[indices]
            n_called = len(subset)
            n_carrier = int(subset["carrier"].sum())
            rows.append(
                {
                    **key_map,
                    "mask": mask,
                    "n_called": n_called,
                    "n_carrier": n_carrier,
                    "n_noncarrier": n_called - n_carrier,
                    "carrier_rate": n_carrier / n_called if n_called else float("nan"),
                    "total_burden": int(subset["burden"].sum()),
                    "n_selected_variants": (
                        int(subset["n_selected_variants"].max()) if n_called else 0
                    ),
                }
            )
        frame = pd.DataFrame(rows)
        return attach_attrs(frame, **block.provenance(mask=mask, by=by_cols, aaf_bin=aaf_bin))

    dosage = block.genotype.dosage
    for variant_index, variant in block.variants.iterrows():
        row_index = block.variants.index.get_loc(variant_index)
        for key_map, indices in _iter_groups(block.samples, by_cols):
            g = dosage[row_index, indices]
            called = g[g >= 0]
            n_called = int(called.size)
            n_miss = int((g < 0).sum())
            n_ref = int((called == 0).sum())
            n_het = int((called == 1).sum())
            n_hom_alt = int((called >= 2).sum())
            alt_alleles = int(called.sum())
            af = alt_alleles / (2 * n_called) if n_called else float("nan")
            rows.append(
                {
                    **key_map,
                    "variant_id": variant["variant_id"],
                    "annotation": variant["annotation"],
                    "n_called": n_called,
                    "n_miss": n_miss,
                    "n_ref": n_ref,
                    "n_het": n_het,
                    "n_hom_alt": n_hom_alt,
                    "alt_alleles": alt_alleles,
                    "af": af,
                }
            )
    frame = pd.DataFrame(rows)
    return attach_attrs(frame, **block.provenance(mask=None, by=by_cols, aaf_bin=aaf_bin))


@register_stat("missingness")
def missingness(block, by=None, aaf_bin: float | None = None) -> pd.DataFrame:
    counts = genotype_counts(block, by=by, aaf_bin=aaf_bin)
    frame = counts[[*normalize_by(by), "variant_id", "n_called", "n_miss"]].copy()
    denom = frame["n_called"] + frame["n_miss"]
    frame["missing_rate"] = np.where(denom > 0, frame["n_miss"] / denom, np.nan)
    return attach_attrs(frame, **counts.attrs)


@register_stat("allele_freq")
def allele_freq(block, by=None, aaf_bin: float | None = None) -> pd.DataFrame:
    counts = genotype_counts(block, by=by, aaf_bin=aaf_bin)
    frame = counts[[*normalize_by(by), "variant_id", "annotation", "af", "n_called"]].copy()
    frame = frame.rename(columns={"af": "alt_af"})
    return attach_attrs(frame, **counts.attrs)


@register_stat("hwe")
def hwe(block, by=None, aaf_bin: float | None = None) -> pd.DataFrame:
    counts = genotype_counts(block, by=by, aaf_bin=aaf_bin)
    rows: list[dict[str, object]] = []
    by_cols = normalize_by(by)
    for _, row in counts.iterrows():
        n_ref = int(row["n_ref"])
        n_het = int(row["n_het"])
        n_hom_alt = int(row["n_hom_alt"])
        n_called = int(row["n_called"])
        p = (2 * n_ref + n_het) / (2 * n_called) if n_called else float("nan")
        q = 1 - p if isfinite(p) else float("nan")
        het_exp = 2 * p * q * n_called if isfinite(p) else float("nan")
        het_obs = n_het
        rows.append(
            {
                **{column: row[column] for column in by_cols},
                "variant_id": row["variant_id"],
                "p_hwe": _hwe_exact(n_ref, n_het, n_hom_alt),
                "het_obs": het_obs,
                "het_exp": het_exp,
                "f_stat": float("nan") if not het_exp else 1 - (het_obs / het_exp),
            }
        )
    frame = pd.DataFrame(rows)
    return attach_attrs(frame, **counts.attrs)
