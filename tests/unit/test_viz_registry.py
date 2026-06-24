from vinspect.viz.registry import _REGISTRY, get_plot


def test_get_plot_lazy_import_recovers_registry():
    saved = dict(_REGISTRY)
    try:
        _REGISTRY.clear()
        plotter = get_plot("locus")
        assert callable(plotter)
        assert "locus" in _REGISTRY
    finally:
        _REGISTRY.clear()
        _REGISTRY.update(saved)
