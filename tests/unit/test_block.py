def test_gene_block_to_long_respects_mask(vi):
    block = vi.gene("GENEA")
    frame = block.to_long(mask="M2")
    assert frame.shape[0] == 12
    assert set(frame["variant_id"]) == {"1:100:A:G", "1:200:G:A"}
    assert frame.attrs["mask"] == "M2"


def test_region_block_surfaces_unannotated_context(vi):
    block = vi.region("1:90-240")
    annotations = dict(
        zip(block.variants["variant_id"], block.variants["annotation"], strict=True)
    )
    assert annotations["1:230:A:C"] == "NULL"
