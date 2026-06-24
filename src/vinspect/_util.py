from __future__ import annotations

import gzip
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Region:
    chrom: str
    start: int
    end: int

    @classmethod
    def parse(cls, value: str) -> Region:
        chrom_part, coords = value.split(":", maxsplit=1)
        start_text, end_text = coords.split("-", maxsplit=1)
        return cls(chrom=chrom_part, start=int(start_text), end=int(end_text))


def open_text(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def canonical_variant_id(chrom: str, pos: int | str, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}:{alt}"


def split_variant_id(variant_id: str) -> tuple[str, int, str, str]:
    chrom, pos, ref, alt = variant_id.split(":", maxsplit=3)
    return chrom, int(pos), ref, alt


def normalize_by(by: None | str | Iterable[str]) -> list[str]:
    if by is None:
        return []
    if isinstance(by, str):
        return [by]
    return list(by)


def attach_attrs(frame: pd.DataFrame, **attrs) -> pd.DataFrame:
    frame.attrs.update(attrs)
    return frame
