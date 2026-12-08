from __future__ import annotations

import io
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from gbars import Record


def to_seqrecord(record: Record) -> Any:
    """Convert a gbars Record into a Biopython SeqRecord."""
    try:
        from Bio import SeqIO
    except ImportError as exc:
        raise ImportError(
            "Biopython is required for to_biopython(). "
            "Install it with: pip install 'gbars[biopython]'"
        ) from exc

    gb_text = record.to_genbank()
    return SeqIO.read(io.StringIO(gb_text), "genbank")  # type: ignore[no-untyped-call]
