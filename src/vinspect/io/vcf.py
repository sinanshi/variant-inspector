from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from vinspect._util import Region, canonical_variant_id, open_text
from vinspect.errors import UnsupportedVCFError, VariantLookupError
from vinspect.io.base import GenotypeQueryResult, GenotypeStore


def _parse_gt(token: str) -> int:
    gt = token.split(":", maxsplit=1)[0]
    if gt in {".", "./.", ".|."}:
        return -1

    sep = "/" if "/" in gt else "|" if "|" in gt else None
    if sep is None:
        if gt == ".":
            return -1
        return int(gt)

    alleles = gt.split(sep)
    if any(allele == "." for allele in alleles):
        return -1
    return sum(int(allele) for allele in alleles)


@dataclass
class ChromVCFStore(GenotypeStore):
    path_template: str

    def _resolve_path(self, chrom: str) -> Path:
        template_path = Path(self.path_template)
        formatted = Path(self.path_template.format(chrom=chrom))
        if formatted.exists():
            return formatted
        if template_path.exists():
            return template_path
        raise FileNotFoundError(
            f"Could not resolve VCF path for chromosome {chrom}: {self.path_template}"
        )

    def _iter_records(self, chrom: str):
        path = self._resolve_path(chrom)
        sample_ids: list[str] | None = None
        with open_text(path) as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    fields = line.split("\t")
                    sample_ids = fields[9:]
                    continue

                if sample_ids is None:
                    raise UnsupportedVCFError(f"Missing VCF header in {path}")

                fields = line.split("\t")
                record_chrom, pos_text, record_id, ref, alt = fields[:5]
                if "," in alt:
                    raise UnsupportedVCFError(
                        "Multiallelic records are not yet supported: "
                        f"{record_chrom}:{pos_text}:{ref}:{alt}"
                    )
                variant_id = canonical_variant_id(record_chrom, pos_text, ref, alt)
                dosage = np.array([_parse_gt(token) for token in fields[9:]], dtype=np.int8)
                yield sample_ids, {
                    "chrom": record_chrom,
                    "pos": int(pos_text),
                    "ref": ref,
                    "alt": alt,
                    "variant_id": variant_id,
                    "raw_id": record_id,
                    "dosage": dosage,
                }

    def query_region(self, region: Region) -> GenotypeQueryResult:
        rows: list[dict[str, object]] = []
        dosage_rows: list[np.ndarray] = []
        sample_ids: list[str] | None = None
        for file_sample_ids, record in self._iter_records(region.chrom):
            sample_ids = file_sample_ids
            if region.start <= int(record["pos"]) <= region.end:
                rows.append({k: v for k, v in record.items() if k != "dosage"})
                dosage_rows.append(record["dosage"])

        if sample_ids is None:
            raise VariantLookupError(f"No VCF samples found for chromosome {region.chrom}")
        return self._build_result(rows, dosage_rows, sample_ids)

    def query_variants(self, chrom: str, variant_ids: list[str]) -> GenotypeQueryResult:
        wanted = set(variant_ids)
        rows: list[dict[str, object]] = []
        dosage_rows: list[np.ndarray] = []
        sample_ids: list[str] | None = None
        for file_sample_ids, record in self._iter_records(chrom):
            sample_ids = file_sample_ids
            if record["variant_id"] in wanted:
                rows.append({k: v for k, v in record.items() if k != "dosage"})
                dosage_rows.append(record["dosage"])

        if sample_ids is None:
            raise VariantLookupError(f"No VCF samples found for chromosome {chrom}")

        found = {row["variant_id"] for row in rows}
        missing = [variant_id for variant_id in variant_ids if variant_id not in found]
        if missing:
            raise VariantLookupError(
                f"Variants not found in VCF for chromosome {chrom}: {', '.join(missing)}"
            )

        order = {variant_id: index for index, variant_id in enumerate(variant_ids)}
        paired = sorted(
            zip(rows, dosage_rows, strict=True),
            key=lambda item: order[str(item[0]["variant_id"])],
        )
        ordered_rows = [row for row, _ in paired]
        ordered_dosage = [dosage for _, dosage in paired]
        return self._build_result(ordered_rows, ordered_dosage, sample_ids)

    def _build_result(
        self,
        rows: list[dict[str, object]],
        dosage_rows: list[np.ndarray],
        sample_ids: list[str],
    ) -> GenotypeQueryResult:
        if rows:
            variants = pd.DataFrame(rows).set_index("variant_id", drop=False)
            dosage = np.vstack(dosage_rows).astype(np.int8, copy=False)
        else:
            variants = pd.DataFrame(
                columns=["variant_id", "chrom", "pos", "ref", "alt", "raw_id"]
            )
            variants.index = pd.Index([], name="variant_id")
            dosage = np.zeros((0, len(sample_ids)), dtype=np.int8)
        return GenotypeQueryResult(dosage=dosage, variants=variants, sample_ids=sample_ids)
