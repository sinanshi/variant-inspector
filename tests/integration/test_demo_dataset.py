import vinspect
from vinspect.demo import simulate_demo_dataset


def test_simulated_demo_dataset_loads(tmp_path):
    dataset = simulate_demo_dataset(tmp_path / "demo")
    vi = vinspect.load(**dataset.load_kwargs())

    frame = vi.gene("GENEA").genotype_counts(mask="M1", by="cohort")

    assert dataset.vcf_path.exists()
    assert dataset.samples_path.exists()
    assert dataset.annot_path.exists()
    assert set(frame["cohort"]) == {"A", "B"}
    assert frame.attrs["mask"] == "M1"
