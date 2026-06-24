from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import cast

import numpy as np
import pandas as pd

from vinspect._util import Region, split_variant_id
from vinspect.annotation.regenie import RegenieAnnotation
from vinspect.core.block import Block
from vinspect.io.base import GenotypeQueryResult
from vinspect.io.vcf import ChromVCFStore
from vinspect.samples import SampleTable


@dataclass
class VariantInspector:
    store: ChromVCFStore
    annotation: RegenieAnnotation
    samples: SampleTable
    aaf_bins: list[float] = field(default_factory=list)
    build: str = "max"

    @property
    def default_aaf_bin(self) -> float | None:
        if not self.aaf_bins:
            return None
        return max(self.aaf_bins)

    def gene(self, gene: str) -> Block:
        resolved = self.annotation.resolve_gene(gene)
        chrom = cast(str, resolved["chrom"])
        variant_ids = cast(list[str], resolved["variant_ids"])
        result = self.store.query_variants(chrom, variant_ids)
        return self._make_block(
            query=f"gene:{resolved['gene_symbol']}",
            genotype=result,
            metadata={"gene_id": resolved["gene_id"], "gene_symbol": resolved["gene_symbol"]},
        )

    def region(self, region: str | Region) -> Block:
        parsed = Region.parse(region) if isinstance(region, str) else region
        result = self.store.query_region(parsed)
        return self._make_block(
            query=f"region:{parsed.chrom}:{parsed.start}-{parsed.end}",
            genotype=result,
            metadata={"region": f"{parsed.chrom}:{parsed.start}-{parsed.end}"},
        )

    def variants(self, variant_ids: list[str]) -> Block:
        by_chrom: dict[str, list[str]] = defaultdict(list)
        for variant_id in variant_ids:
            chrom, _, _, _ = split_variant_id(variant_id)
            by_chrom[chrom].append(variant_id)

        chunks: list[GenotypeQueryResult] = []
        for chrom, subset in by_chrom.items():
            chunks.append(self.store.query_variants(chrom, subset))

        sample_ids = chunks[0].sample_ids if chunks else []
        variants = pd.concat([chunk.variants for chunk in chunks], axis=0)
        dosage = (
            np.vstack([chunk.dosage for chunk in chunks])
            if chunks
            else np.zeros((0, 0), dtype=int)
        )
        result = GenotypeQueryResult(dosage=dosage, variants=variants, sample_ids=sample_ids)
        return self._make_block(
            query="variants",
            genotype=result,
            metadata={"variant_ids": list(variant_ids)},
        )

    def _make_block(
        self,
        query: str,
        genotype: GenotypeQueryResult,
        metadata: dict[str, object],
    ) -> Block:
        aligned = self.samples.align_to(genotype.sample_ids)
        return Block(
            query=query,
            genotype=genotype,
            samples=aligned,
            annotation_source=self.annotation,
            build=self.build,
            default_aaf_bin=self.default_aaf_bin,
            metadata=metadata,
        )


def load(
    *,
    vcf: str,
    samples: str,
    regenie: tuple[str, str, str],
    aaf_bins: list[float] | None = None,
    build: str = "max",
) -> VariantInspector:
    return VariantInspector(
        store=ChromVCFStore(vcf),
        annotation=RegenieAnnotation(*regenie),
        samples=SampleTable.from_path(samples),
        aaf_bins=aaf_bins or [],
        build=build,
    )
