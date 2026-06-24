import pytest


def test_carriers_and_concentration(vi):
    carriers = vi.gene("GENEA").carriers(mask="M1")
    assert carriers["carrier"].sum() == 5

    concentration = vi.gene("GENEA").concentration(mask="M1", by="family_id")
    burden_by_family = concentration.set_index("family_id")["burden"].to_dict()
    assert burden_by_family["fam1"] == 5
    assert concentration.attrs["gini"] > 0.4


def test_leave_one_out_family_impact(vi):
    result = vi.gene("GENEA").leave_one_out(mask="M1", by="family_id")
    got = result.set_index("family_id")
    assert got.loc["fam1", "leave_one_out"] == pytest.approx(0.75)
    assert got.loc["fam3", "delta"] == pytest.approx(1 / 6)
