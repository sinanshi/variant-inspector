from collections.abc import Callable
from importlib import import_module, reload

_REGISTRY: dict[str, Callable] = {}


def register_plot(name: str):
    def decorator(func: Callable):
        _REGISTRY[name] = func
        return func

    return decorator


def get_plot(name: str) -> Callable:
    try:
        return _REGISTRY[name]
    except KeyError as exc:
        module = import_module(f"vinspect.viz.{name}")
        if name not in _REGISTRY:
            reload(module)
        try:
            return _REGISTRY[name]
        except KeyError:
            raise AttributeError(f"Unknown plot: {name}") from exc
