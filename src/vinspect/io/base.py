from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass

import numpy as np
import pandas as pd

from vinspect._util import Region


@dataclass
class GenotypeQueryResult:
    dosage: np.ndarray
    variants: pd.DataFrame
    sample_ids: list[str]


class GenotypeStore(ABC):
    @abstractmethod
    def query_region(self, region: Region) -> GenotypeQueryResult:
        raise NotImplementedError

    @abstractmethod
    def query_variants(self, chrom: str, variant_ids: list[str]) -> GenotypeQueryResult:
        raise NotImplementedError
