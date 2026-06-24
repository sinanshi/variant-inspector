from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

from vinspect._util import open_text
from vinspect.annotation.base import AnnotationSource
from vinspect.errors import GeneLookupError, MaskLookupError


@dataclass
class RegenieAnnotation(AnnotationSource):
    anno_path: str
    sets_path: str
    masks_path: str
    annotations: pd.DataFrame = field(init=False)
    sets: pd.DataFrame = field(init=False)
    masks: dict[str, list[str]] = field(init=False)

    def __post_init__(self) -> None:
        self.annotations = self._load_annotations()
        self.sets = self._load_sets()
        self.masks = self._load_masks()

    def _load_annotations(self) -> pd.DataFrame:
        rows: list[dict[str, str]] = []
        with open_text(self.anno_path) as handle:
            for line in handle:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split(maxsplit=3)
                if len(parts) < 3:
                    raise ValueError(f"Malformed annotation row: {line.rstrip()}")
                variant_id, gene_id, annotation = parts[:3]
                rows.append(
                    {
                        "variant_id": variant_id,
                        "gene_id": gene_id,
                        "gene_symbol": gene_id.split("(", maxsplit=1)[0],
                        "annotation": annotation,
                    }
                )
        frame = pd.DataFrame(rows)
        if frame.empty:
            return pd.DataFrame(columns=["variant_id", "gene_id", "gene_symbol", "annotation"])
        return frame

    def _load_sets(self) -> pd.DataFrame:
        rows: list[dict[str, object]] = []
        with open_text(self.sets_path) as handle:
            for line in handle:
                if not line.strip():
                    continue
                gene_id, chrom, pos_text, members_text = line.rstrip("\n").split(maxsplit=3)
                rows.append(
                    {
                        "gene_id": gene_id,
                        "gene_symbol": gene_id.split("(", maxsplit=1)[0],
                        "chrom": chrom,
                        "anchor_pos": int(pos_text),
                        "variant_ids": [value for value in members_text.split(",") if value],
                    }
                )
        return pd.DataFrame(rows)

    def _load_masks(self) -> dict[str, list[str]]:
        masks: dict[str, list[str]] = {}
        with open_text(self.masks_path) as handle:
            for line in handle:
                if not line.strip():
                    continue
                mask_name, categories_text = line.rstrip("\n").split(maxsplit=1)
                masks[mask_name] = [value for value in categories_text.split(",") if value]
        return masks

    def resolve_gene(self, gene: str) -> dict[str, object]:
        matches = self.sets[
            (self.sets["gene_id"] == gene)
            | (self.sets["gene_symbol"] == gene)
            | (self.sets["gene_id"].str.startswith(f"{gene}("))
        ]
        if matches.empty:
            raise GeneLookupError(f"Could not resolve gene: {gene}")
        row = matches.iloc[0]
        return {
            "gene_id": row["gene_id"],
            "gene_symbol": row["gene_symbol"],
            "chrom": row["chrom"],
            "variant_ids": list(row["variant_ids"]),
        }

    def annotate_variants(self, variant_ids: list[str]) -> pd.DataFrame:
        subset = self.annotations[self.annotations["variant_id"].isin(variant_ids)].copy()
        if subset.empty:
            return pd.DataFrame(columns=["variant_id", "gene_id", "gene_symbol", "annotation"])
        subset = subset.drop_duplicates(subset=["variant_id"], keep="first")
        return subset

    def mask_categories(self, mask: str) -> list[str]:
        try:
            return self.masks[mask]
        except KeyError as exc:
            raise MaskLookupError(f"Unknown mask: {mask}") from exc
