from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from vinspect._util import split_variant_id


@dataclass(frozen=True)
class DemoDataset:
    output_dir: Path
    vcf_path: Path
    samples_path: Path
    annot_path: Path
    sets_path: Path
    masks_path: Path
    genes: tuple[str, ...]
    gene_regions: dict[str, str]

    def load_kwargs(self) -> dict[str, object]:
        return {
            "vcf": str(self.vcf_path),
            "samples": str(self.samples_path),
            "regenie": (
                str(self.annot_path),
                str(self.sets_path),
                str(self.masks_path),
            ),
            "aaf_bins": [0.05, 0.01],
            "build": "max",
        }


def simulate_demo_dataset(
    output_dir: str | Path,
    *,
    n_individuals: int = 8,
    sequence_length: int = 2_000,
    recombination_rate: float = 1e-8,
    mutation_rate: float = 0.003,
    min_sites: int = 12,
    random_seed: int = 17,
) -> DemoDataset:
    try:
        import msprime
    except ImportError as exc:
        raise ImportError(
            "simulate_demo_dataset requires the optional examples dependencies. "
            "Install with `pip install -e \".[examples]\"`."
        ) from exc

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ancestry = msprime.sim_ancestry(
        samples=n_individuals,
        sequence_length=sequence_length,
        recombination_rate=recombination_rate,
        random_seed=random_seed,
    )

    mutated = None
    active_rate = mutation_rate
    for attempt in range(6):
        mutated = msprime.sim_mutations(
            ancestry,
            rate=active_rate,
            model=msprime.BinaryMutationModel(),
            random_seed=random_seed + attempt + 1,
        )
        if mutated.num_sites >= min_sites:
            break
        active_rate *= 1.5
    if mutated is None or mutated.num_sites < min_sites:
        raise RuntimeError(
            f"Could not simulate at least {min_sites} sites; "
            f"final site count was {0 if mutated is None else mutated.num_sites}."
        )

    individual_names = [f"s{i + 1}" for i in range(mutated.num_individuals)]
    vcf_path = output_dir / "msprime_demo.vcf"
    with vcf_path.open("w", encoding="utf-8") as handle:
        mutated.write_vcf(handle, contig_id="1", individual_names=individual_names)

    variant_ids = _read_variant_ids(vcf_path)
    if len(variant_ids) < min_sites:
        raise RuntimeError(
            f"Expected at least {min_sites} VCF variants but found {len(variant_ids)}."
        )

    genes = ("GENEA", "GENEB")
    gene_ids = {
        "GENEA": "GENEA(DEMO0001)",
        "GENEB": "GENEB(DEMO0002)",
    }
    split_at = len(variant_ids) // 2
    members = {
        "GENEA": variant_ids[:split_at],
        "GENEB": variant_ids[split_at:],
    }
    categories = ["pLoF", "missense(>=1/5)", "synonymous", "pLoF"]

    annot_path = output_dir / "annot.txt"
    with annot_path.open("w", encoding="utf-8") as handle:
        for gene in genes:
            for index, variant_id in enumerate(members[gene]):
                category = categories[index % len(categories)]
                handle.write(f"{variant_id} {gene_ids[gene]} {category}\n")

    sets_path = output_dir / "sets.txt"
    gene_regions: dict[str, str] = {}
    with sets_path.open("w", encoding="utf-8") as handle:
        for gene in genes:
            chrom, first_pos, _, _ = split_variant_id(members[gene][0])
            positions = [split_variant_id(variant_id)[1] for variant_id in members[gene]]
            gene_regions[gene] = f"{chrom}:{min(positions)}-{max(positions)}"
            joined = ",".join(members[gene])
            handle.write(f"{gene_ids[gene]} {chrom} {first_pos} {joined}\n")

    masks_path = output_dir / "masks.txt"
    masks_path.write_text(
        "M1 pLoF,missense(>=1/5)\nM2 pLoF\n",
        encoding="utf-8",
    )

    samples_path = output_dir / "samples.psam"
    samples = pd.DataFrame(
        {
            "#FID": [f"fam{(index // 2) + 1}" for index in range(n_individuals)],
            "IID": individual_names,
            "cohort": ["A", "A", "A", "A", "B", "B", "B", "B"][:n_individuals],
            "sex": ["F", "M", "F", "M", "F", "M", "F", "M"][:n_individuals],
            "case_control": [
                "case",
                "control",
                "control",
                "case",
                "control",
                "case",
                "control",
                "case",
            ][:n_individuals],
            "family_id": [f"fam{(index // 2) + 1}" for index in range(n_individuals)],
            "smoke": [0, 1, 0, 1, 1, 0, 0, 1][:n_individuals],
            "age": [42, 38, 55, 51, 36, 48, 60, 44][:n_individuals],
        }
    )
    samples.to_csv(samples_path, sep=" ", index=False)

    return DemoDataset(
        output_dir=output_dir,
        vcf_path=vcf_path,
        samples_path=samples_path,
        annot_path=annot_path,
        sets_path=sets_path,
        masks_path=masks_path,
        genes=genes,
        gene_regions=gene_regions,
    )


def _read_variant_ids(vcf_path: Path) -> list[str]:
    variant_ids: list[str] = []
    with vcf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _id, ref, alt, *_rest = line.rstrip("\n").split("\t")
            variant_ids.append(f"{chrom}:{pos}:{ref}:{alt}")
    return variant_ids
