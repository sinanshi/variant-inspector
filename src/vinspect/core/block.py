from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from functools import partial
from typing import Any

import numpy as np
import pandas as pd

from vinspect._util import attach_attrs
from vinspect.annotation.base import AnnotationSource
from vinspect.core.mask import collapse_burden, resolve_mask_members
from vinspect.io.base import GenotypeQueryResult
from vinspect.stats.registry import get_stat
from vinspect.viz.registry import get_plot


class PlotAccessor:
    def __init__(self, block: Block) -> None:
        self._block = block

    def __getattr__(self, name: str) -> Callable[..., Any]:
        plotter = get_plot(name)
        return partial(plotter, self._block)


@dataclass
class Block:
    query: str
    genotype: GenotypeQueryResult
    samples: pd.DataFrame
    annotation_source: AnnotationSource
    build: str
    default_aaf_bin: float | None = None
    metadata: dict[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.variants = self._build_variant_frame()
        self.sample_ids = list(self.samples["sample_id"])
        self.plot = PlotAccessor(self)

    def __getattr__(self, name: str) -> Callable[..., Any]:
        stat = get_stat(name)
        return partial(stat, self)

    def _build_variant_frame(self) -> pd.DataFrame:
        variants = self.genotype.variants.reset_index(drop=True).copy()
        annotations = self.annotation_source.annotate_variants(variants["variant_id"].tolist())
        variants = variants.merge(annotations, on="variant_id", how="left")
        variants["annotation"] = variants["annotation"].fillna("NULL")
        variants["gene_id"] = variants["gene_id"].fillna(pd.NA)
        variants["gene_symbol"] = variants["gene_symbol"].fillna(pd.NA)
        variants["aaf"] = self._compute_aaf()
        variants = variants.set_index("variant_id", drop=False)
        return variants

    def _compute_aaf(self) -> np.ndarray:
        dosage = self.genotype.dosage
        if dosage.shape[0] == 0:
            return np.array([], dtype=float)
        called = dosage >= 0
        alt = np.where(called, dosage, 0).sum(axis=1)
        denom = called.sum(axis=1) * 2
        denom = np.where(denom == 0, np.nan, denom)
        return alt / denom

    def variant_subset(self, mask: str | None = None, aaf_bin: float | None = None) -> pd.Index:
        if mask is None:
            return self.variants.index
        categories = self.annotation_source.mask_categories(mask)
        active_aaf = self.default_aaf_bin if aaf_bin is None else aaf_bin
        return resolve_mask_members(self.variants, categories=categories, aaf_bin=active_aaf)

    def collapse_mask(
        self,
        mask: str,
        aaf_bin: float | None = None,
        build: str | None = None,
    ) -> pd.DataFrame:
        selected = self.variant_subset(mask=mask, aaf_bin=aaf_bin)
        sub = self.variants.loc[selected]
        if sub.empty:
            frame = self.samples.copy()
            frame["burden"] = np.zeros(len(self.sample_ids), dtype=int)
            frame["carrier"] = np.zeros(len(self.sample_ids), dtype=bool)
            frame["n_selected_variants"] = 0
            return frame

        indices = [self.variants.index.get_loc(variant_id) for variant_id in selected]
        burden, carrier = collapse_burden(
            self.genotype.dosage[indices, :],
            build=build or self.build,
        )
        frame = self.samples.copy()
        frame["burden"] = burden
        frame["carrier"] = carrier
        frame["n_selected_variants"] = len(selected)
        return frame

    def to_long(self, mask: str | None = None, aaf_bin: float | None = None) -> pd.DataFrame:
        selected = self.variant_subset(mask=mask, aaf_bin=aaf_bin)
        rows: list[dict[str, object]] = []
        for variant_id in selected:
            variant_index = self.variants.index.get_loc(variant_id)
            variant = self.variants.loc[variant_id]
            for sample_index, sample_row in self.samples.iterrows():
                genotype = int(self.genotype.dosage[variant_index, sample_index])
                row = {
                    "sample_id": sample_row["sample_id"],
                    "variant_id": variant_id,
                    "gene_id": variant["gene_id"],
                    "gene_symbol": variant["gene_symbol"],
                    "annotation": variant["annotation"],
                    "genotype": genotype,
                    "dosage": None if genotype < 0 else float(genotype),
                }
                for column, value in sample_row.items():
                    if column != "sample_id":
                        row[column] = value
                rows.append(row)
        frame = pd.DataFrame(rows)
        return attach_attrs(
            frame,
            query=self.query,
            mask=mask,
            aaf_bin=aaf_bin or self.default_aaf_bin,
            build=self.build,
        )

    def provenance(
        self,
        *,
        mask: str | None,
        by: list[str],
        aaf_bin: float | None,
    ) -> dict[str, object]:
        return {
            "query": self.query,
            "mask": mask,
            "aaf_bin": self.default_aaf_bin if aaf_bin is None else aaf_bin,
            "build": self.build,
            "n_samples": len(self.sample_ids),
            "filters": {"by": list(by)},
            **self.metadata,
        }
