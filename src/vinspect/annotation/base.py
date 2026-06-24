from __future__ import annotations

from abc import ABC, abstractmethod

import pandas as pd


class AnnotationSource(ABC):
    @abstractmethod
    def resolve_gene(self, gene: str) -> dict[str, object]:
        raise NotImplementedError

    @abstractmethod
    def annotate_variants(self, variant_ids: list[str]) -> pd.DataFrame:
        raise NotImplementedError

    @abstractmethod
    def mask_categories(self, mask: str) -> list[str]:
        raise NotImplementedError
