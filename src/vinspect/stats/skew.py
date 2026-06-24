from __future__ import annotations

import pandas as pd

from vinspect.stats.registry import register_stat


def _not_yet(name: str):
    raise NotImplementedError(
        f"{name} is planned for the phase-4 regression layer "
        "and is not implemented in the initial scaffold."
    )


@register_stat("skew")
def skew(block, mask: str, factor: str, **kwargs) -> pd.DataFrame:
    _not_yet("skew")


@register_stat("heterogeneity")
def heterogeneity(block, mask: str, phenotype: str, factor: str, **kwargs) -> pd.DataFrame:
    _not_yet("heterogeneity")
