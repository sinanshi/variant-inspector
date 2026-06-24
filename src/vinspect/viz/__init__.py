from importlib import import_module

from vinspect.viz.registry import register_plot

for module_name in ("carrier_matrix", "forest", "locus", "lorenz"):
    import_module(f"vinspect.viz.{module_name}")

__all__ = ["register_plot"]
