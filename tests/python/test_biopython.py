from __future__ import annotations

from pathlib import Path

import gbars

FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures"


def test_zero_ascii_biopython_and_sequence_bytes(tmp_path: Path) -> None:
    gbp = tmp_path / "yeast.gbp"
    gbars.compress(FIXTURES / "NC_001133.9.gb", gbp, level=3)

    with gbars.open(gbp) as arch:
        rec = arch.fetch("NC_001133")
        raw_bytes = rec.sequence_bytes
        assert isinstance(raw_bytes, bytes)
        assert len(raw_bytes) == rec.length
        mv = memoryview(raw_bytes)
        assert len(mv) == rec.length

        ann = rec.header_annotations()
        assert ann["topology"] == "linear"
        assert "Saccharomyces cerevisiae" in ann["organism"]

        feats = rec.features
        assert any(f.location_operator == "join" for f in feats)
        assert all(isinstance(f.parts, list) for f in feats)

        bio = rec.to_biopython()
        assert str(bio.seq) == rec.sequence.upper()
        assert len(bio.features) == len(rec.features)
        assert bio.annotations["topology"] == "linear"
