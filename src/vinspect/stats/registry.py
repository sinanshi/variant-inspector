from collections.abc import Callable

_REGISTRY: dict[str, Callable] = {}


def register_stat(name: str):
    def decorator(func: Callable):
        _REGISTRY[name] = func
        return func

    return decorator


def get_stat(name: str) -> Callable:
    try:
        return _REGISTRY[name]
    except KeyError as exc:
        raise AttributeError(f"Unknown statistic: {name}") from exc


def list_stats() -> list[str]:
    return sorted(_REGISTRY)
