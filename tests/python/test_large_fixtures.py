from __future__ import annotations

from pathlib import Path

import gbars
import pytest

LARGE_DIR = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "large"


@pytest.mark.parametrize(
    "filename",
    [
        "GCF_000146045.2_genomic.gbff",
        "GCF_014389245.2_genomic.gbff",
        "GCA_014389245.2_genomic.gbff",
        "GCF_000001405.40_genomic.gbff.gz",
    ],
)
def test_large_assembly_streaming_verify_and_slice(tmp_path: Path, filename: str) -> None:
    src = LARGE_DIR / filename
    if not src.exists():
        pytest.skip(f"{filename} not present (run scripts/fetch_fixtures.sh)")
    gbp = tmp_path / f"{filename}.gbp"
    gbars.compress(src, gbp, level=3)
    with gbars.open(gbp) as arch:
        arch.verify()
        assert len(arch) >= 1
        rec0 = next(arch.records())
        if rec0.accession:
            end = min(rec0.length, 500)
            if end >= 1:
                sliced = arch.fetch(rec0.accession, 1, end)
                assert sliced.length == end
