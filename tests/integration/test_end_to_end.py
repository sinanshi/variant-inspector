def test_end_to_end_gene_query(vi):
    block = vi.gene("GENEA")
    frame = block.genotype_counts(mask="M2", by=["cohort", "case_control"])
    assert set(frame["cohort"]) == {"A", "B"}
    assert frame.attrs["gene_symbol"] == "GENEA"
    assert frame.attrs["mask"] == "M2"
