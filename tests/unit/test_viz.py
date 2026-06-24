import matplotlib

matplotlib.use("Agg")

from matplotlib.figure import Figure


def test_locus_plot_returns_figure(vi):
    fig = vi.gene("GENEA").plot.locus(mask="M1")
    assert isinstance(fig, Figure)
    assert "Locus view" in fig.axes[0].get_title()


def test_forest_plot_returns_figure(vi):
    fig = vi.gene("GENEA").plot.forest(mask="M1", by="cohort")
    assert isinstance(fig, Figure)
    assert "forest plot" in fig.axes[0].get_title().lower()


def test_lorenz_plot_returns_figure(vi):
    fig = vi.gene("GENEA").plot.lorenz(mask="M1", by="family_id")
    assert isinstance(fig, Figure)
    assert "Gini=" in fig.axes[0].get_title()


def test_carrier_matrix_returns_figure(vi):
    fig = vi.gene("GENEA").plot.carrier_matrix(mask="M1", group_by=["cohort", "family_id"])
    assert isinstance(fig, Figure)
    assert fig.axes[0].get_xlabel() == "Position"
