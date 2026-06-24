from pathlib import Path

import pytest

import vinspect

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="session")
def fixtures_path():
    return FIX


@pytest.fixture(scope="session")
def vi():
    return vinspect.load(
        vcf=str(FIX / "chr{chrom}.vcf"),
        samples=str(FIX / "samples.psam"),
        regenie=(str(FIX / "annot.txt"), str(FIX / "sets.txt"), str(FIX / "masks.txt")),
        aaf_bins=[0.5, 0.25],
        build="max",
    )
