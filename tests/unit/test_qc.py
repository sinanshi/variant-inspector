import pytest


def test_genotype_counts_by_cohort(vi):
    df = vi.gene("GENEA").genotype_counts(by="cohort")
    got = df.set_index(["variant_id", "cohort"])
    assert got.loc[("1:100:A:G", "A"), "n_het"] == 2
    assert got.loc[("1:100:A:G", "B"), "n_hom_alt"] == 0
    assert got.loc[("1:150:C:T", "B"), "af"] == pytest.approx(1 / 6)


def test_mask_level_counts_by_cohort(vi):
    df = vi.gene("GENEA").genotype_counts(mask="M1", by="cohort")
    got = df.set_index("cohort")
    assert got.loc["A", "n_carrier"] == 3
    assert got.loc["B", "n_carrier"] == 2
    assert got.loc["A", "n_selected_variants"] == 3


def test_missingness_and_hwe_are_available(vi):
    missing = vi.gene("GENEA").missingness(by="cohort")
    hwe = vi.gene("GENEA").hwe(by="cohort")
    got = missing.set_index(["variant_id", "cohort"])
    assert got.loc[("1:100:A:G", "B"), "missing_rate"] == pytest.approx(1 / 3)
    assert "p_hwe" in hwe.columns
