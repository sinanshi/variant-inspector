from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from vinspect.errors import SampleAlignmentError


@dataclass
class SampleTable:
    frame: pd.DataFrame

    @classmethod
    def from_path(cls, path: str) -> SampleTable:
        frame = pd.read_csv(path, sep=r"\s+", engine="python")
        if "#IID" in frame.columns:
            sample_id_col = "#IID"
        elif "IID" in frame.columns:
            sample_id_col = "IID"
        elif "sample_id" in frame.columns:
            sample_id_col = "sample_id"
        else:
            raise SampleAlignmentError("Could not find a sample ID column in the sample table")

        frame = frame.rename(columns={sample_id_col: "sample_id"}).copy()
        if frame["sample_id"].duplicated().any():
            raise SampleAlignmentError("Sample table contains duplicated sample IDs")
        frame = frame.set_index("sample_id", drop=False)
        return cls(frame=frame)

    def align_to(self, sample_ids: list[str]) -> pd.DataFrame:
        missing = [sample_id for sample_id in sample_ids if sample_id not in self.frame.index]
        if missing:
            raise SampleAlignmentError(
                "VCF samples missing from sample table: " + ", ".join(missing)
            )
        return self.frame.loc[sample_ids].reset_index(drop=True).copy()
