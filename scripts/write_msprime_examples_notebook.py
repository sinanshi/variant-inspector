from __future__ import annotations

from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks" / "vinspect_msprime_examples.ipynb"


def build_notebook() -> nbf.NotebookNode:
    cells = [
        nbf.v4.new_markdown_cell(
            "# `vinspect` examples with an `msprime`-simulated VCF\n\n"
            "This notebook generates a small reproducible demo dataset with "
            "[msprime](https://tskit.dev/msprime/docs/stable/), writes it out as a VCF "
            "plus the sample and REGENIE sidecar files that `vinspect` expects, and then "
            "walks through the current API."
        ),
        nbf.v4.new_markdown_cell(
            "## Setup\n\n"
            "Install the notebook/example dependencies first if needed:\n\n"
            "```bash\n"
            "pip install -e \".[examples,dev]\"\n"
            "```"
        ),
        nbf.v4.new_code_cell(
            "import importlib\n"
            "from pathlib import Path\n"
            "import subprocess\n"
            "import sys\n\n"
            "import matplotlib.pyplot as plt\n\n"
            "import vinspect\n"
            "from vinspect.demo import simulate_demo_dataset\n\n"
            "importlib.import_module('vinspect.viz')"
        ),
        nbf.v4.new_code_cell(
            "root = Path(vinspect.__file__).resolve().parents[2]\n"
            "data_dir = root / 'notebooks' / 'generated' / 'msprime-demo'\n"
            "dataset = simulate_demo_dataset(data_dir)\n"
            "dataset"
        ),
        nbf.v4.new_markdown_cell(
            "## Inspect the generated inputs\n\n"
            "The demo helper writes a VCF plus the matching `samples.psam`, "
            "`annot.txt`, `sets.txt`, and `masks.txt` files."
        ),
        nbf.v4.new_code_cell(
            "for label, path in [\n"
            "    ('vcf', dataset.vcf_path),\n"
            "    ('samples', dataset.samples_path),\n"
            "    ('annot', dataset.annot_path),\n"
            "    ('sets', dataset.sets_path),\n"
            "    ('masks', dataset.masks_path),\n"
            "]:\n"
            "    print(f'\\n--- {label}: {path} ---')\n"
            "    with path.open() as handle:\n"
            "        for i, line in zip(range(6), handle, strict=False):\n"
            "            print(line.rstrip())"
        ),
        nbf.v4.new_markdown_cell("## Load `vinspect`"),
        nbf.v4.new_code_cell(
            "vi = vinspect.load(**dataset.load_kwargs())\n"
            "vi"
        ),
        nbf.v4.new_markdown_cell(
            "## Selecting data\n\n"
            "The three entry points are `gene(...)`, `region(...)`, and `variants(...)`."
        ),
        nbf.v4.new_code_cell(
            "gene_a = vi.gene('GENEA')\n"
            "region_a = vi.region(dataset.gene_regions['GENEA'])\n"
            "some_variants = gene_a.variants['variant_id'].head(3).tolist()\n"
            "subset = vi.variants(some_variants)\n\n"
            "print('GENEA region:', dataset.gene_regions['GENEA'])\n"
            "print('Subset variants:', some_variants)\n"
            "gene_a.variants[['variant_id', 'pos', 'annotation', 'aaf']].head()"
        ),
        nbf.v4.new_markdown_cell(
            "## Escape hatch: `to_long()`\n\n"
            "This returns one row per sample-by-variant observation and is the most flexible "
            "starting point for custom analyses."
        ),
        nbf.v4.new_code_cell(
            "long_df = gene_a.to_long(mask='M1')\n"
            "long_df.head(10)"
        ),
        nbf.v4.new_markdown_cell("## QC examples"),
        nbf.v4.new_code_cell(
            "gene_a.genotype_counts(by=['cohort', 'sex']).head()"
        ),
        nbf.v4.new_code_cell(
            "gene_a.missingness(by='cohort').head()"
        ),
        nbf.v4.new_code_cell(
            "af = gene_a.allele_freq(by='cohort')\n"
            "af.head()"
        ),
        nbf.v4.new_code_cell(
            "gene_a.hwe(by='cohort').head()"
        ),
        nbf.v4.new_markdown_cell(
            "## Burden/origin examples\n\n"
            "Passing `mask=` switches the API from per-variant summaries "
            "to burden/carrier summaries."
        ),
        nbf.v4.new_code_cell(
            "gene_a.genotype_counts(mask='M1', by=['cohort', 'case_control'])"
        ),
        nbf.v4.new_code_cell(
            "carriers = gene_a.carriers(mask='M1')\n"
            "carriers.head()"
        ),
        nbf.v4.new_code_cell(
            "concentration = gene_a.concentration(mask='M1', by='family_id')\n"
            "print('Gini:', concentration.attrs['gini'])\n"
            "concentration"
        ),
        nbf.v4.new_code_cell(
            "gene_a.leave_one_out(mask='M1', by='family_id')"
        ),
        nbf.v4.new_markdown_cell(
            "## Package plots\n\n"
            "These figures come from the package itself through `block.plot.*`."
        ),
        nbf.v4.new_code_cell(
            "gene_a.plot.locus(mask='M1', color_by='annotation');"
        ),
        nbf.v4.new_code_cell(
            "gene_a.plot.forest(mask='M1', by='cohort');"
        ),
        nbf.v4.new_code_cell(
            "gene_a.plot.lorenz(mask='M1', by='family_id');"
        ),
        nbf.v4.new_code_cell(
            "gene_a.plot.carrier_matrix(mask='M1', group_by=['cohort', 'family_id']);"
        ),
        nbf.v4.new_markdown_cell("## CLI example"),
        nbf.v4.new_code_cell(
            "cmd = [\n"
            "    sys.executable,\n"
            "    '-m',\n"
            "    'vinspect.cli',\n"
            "    '--vcf', str(dataset.vcf_path),\n"
            "    '--samples', str(dataset.samples_path),\n"
            "    '--regenie-annot', str(dataset.annot_path),\n"
            "    '--regenie-sets', str(dataset.sets_path),\n"
            "    '--regenie-masks', str(dataset.masks_path),\n"
            "    '--aaf', '0.05',\n"
            "    'gene', 'GENEA',\n"
            "    '--stat', 'genotype_counts',\n"
            "    '--mask', 'M1',\n"
            "    '--by', 'cohort,case_control',\n"
            "]\n"
            "result = subprocess.run(cmd, check=True, capture_output=True, text=True)\n"
            "print(result.stdout)"
        ),
        nbf.v4.new_markdown_cell(
            "## Notes\n\n"
            "- The demo helper is deterministic because it fixes the `msprime` random seeds.\n"
            "- The current scaffold covers loading, selection, `to_long`, QC, "
            "and origin summaries.\n"
            "- The planned regression-heavy methods (`skew`, `heterogeneity`) "
            "and built-in plot accessors are not implemented yet."
        ),
    ]
    return nbf.v4.new_notebook(cells=cells, metadata={"language_info": {"name": "python"}})


def main() -> None:
    NOTEBOOK.parent.mkdir(parents=True, exist_ok=True)
    notebook = build_notebook()
    nbf.write(notebook, NOTEBOOK)
    print(f"Wrote {NOTEBOOK}")


if __name__ == "__main__":
    main()
