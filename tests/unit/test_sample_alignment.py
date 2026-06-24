import pytest

from vinspect.errors import SampleAlignmentError
from vinspect.samples import SampleTable


def test_sample_alignment_fails_for_missing_vcf_samples(tmp_path, fixtures_path):
    broken = tmp_path / "broken.psam"
    broken.write_text(
        (fixtures_path / "samples.psam").read_text().replace("s6", "sx"),
        encoding="utf-8",
    )
    samples = SampleTable.from_path(str(broken))
    with pytest.raises(SampleAlignmentError):
        samples.align_to(["s1", "s2", "s3", "s4", "s5", "s6"])
