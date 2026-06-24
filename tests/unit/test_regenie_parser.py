from vinspect.annotation.regenie import RegenieAnnotation


def test_regenie_annotation_resolves_gene(fixtures_path):
    annotation = RegenieAnnotation(
        str(fixtures_path / "annot.txt"),
        str(fixtures_path / "sets.txt"),
        str(fixtures_path / "masks.txt"),
    )
    resolved = annotation.resolve_gene("GENEA")
    assert resolved["chrom"] == "1"
    assert resolved["variant_ids"] == ["1:100:A:G", "1:150:C:T", "1:200:G:A"]
    assert annotation.mask_categories("M1") == ["pLoF", "missense(>=1/5)"]
