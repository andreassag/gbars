from __future__ import annotations

import io
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from gbars import Feature, Record


def _build_simple_location(
    start: int,
    end: int,
    strand: int,
    start_fuzzy: bool,
    end_fuzzy: bool,
    SeqFeatureMod: Any,
) -> Any:
    s_pos = (
        SeqFeatureMod.BeforePosition(start - 1)
        if start_fuzzy
        else SeqFeatureMod.ExactPosition(start - 1)
    )
    e_pos = SeqFeatureMod.AfterPosition(end) if end_fuzzy else SeqFeatureMod.ExactPosition(end)
    return SeqFeatureMod.SimpleLocation(s_pos, e_pos, strand=strand)


def _feature_to_biopython(feat: Feature, SeqFeatureMod: Any) -> Any | None:
    parts = feat.parts
    if not parts:
        return None
    locs = [
        _build_simple_location(s, e, strand, sf, ef, SeqFeatureMod)
        for (s, e, strand, sf, ef) in parts
    ]
    if len(locs) == 1:
        loc = locs[0]
    else:
        op = "order" if feat.location_operator == "order" else "join"
        loc = SeqFeatureMod.CompoundLocation(locs, operator=op)

    quals: dict[str, list[str]] = {}
    for k, vals in feat.qualifiers.items():
        quals[k] = ["" if v is None else v for v in vals]
    return SeqFeatureMod.SeqFeature(loc, type=feat.key, qualifiers=quals)


def to_seqrecord(record: Record) -> Any:
    """Convert a gbars Record into a Biopython SeqRecord directly without ASCII round-trip."""
    try:
        from Bio import SeqFeature as SeqFeatureMod
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
    except ImportError as exc:
        raise ImportError(
            "Biopython is required for to_biopython(). "
            "Install it with: pip install 'gbars[biopython]'"
        ) from exc

    bio_features: list[Any] = []
    for feat in record.features:
        bf = _feature_to_biopython(feat, SeqFeatureMod)
        if bf is None:
            # Edge-case location (e.g. remote/between/one-of): fall back to GenBank parser
            gb_text = record.to_genbank()
            return SeqIO.read(io.StringIO(gb_text), "genbank")  # type: ignore[no-untyped-call]
        bio_features.append(bf)

    rec_id = record.version or record.accession or record.name or ""
    rec_name = record.name or ""
    rec_desc = record.definition or ""
    annotations = record.header_annotations()

    return SeqRecord(
        Seq(record.sequence.upper()),
        id=rec_id,
        name=rec_name,
        description=rec_desc,
        features=bio_features,
        annotations=annotations,
    )
