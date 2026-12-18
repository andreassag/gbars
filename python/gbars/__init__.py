from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from typing import Any

from gbars._gbars import (
    Diagnostic,
    Feature,
    Record,
    __version__,
    _Archive,
    compress_archive,
    decompress_archive,
    validate_file,
)


class Archive:
    """Random-access reader for a `.gbp` GenBank/EMBL archive."""

    def __init__(self, path: str | os.PathLike[str]) -> None:
        self._inner = _Archive(os.fspath(path))

    def __enter__(self) -> Archive:
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> bool:
        self.close()
        return False

    def close(self) -> None:
        self._inner.close()

    def __len__(self) -> int:
        return len(self._inner)

    def records(self) -> Iterator[Record]:
        return self._inner.records()

    def fetch(
        self,
        accession: str,
        start: int | None = None,
        end: int | None = None,
    ) -> Record:
        return self._inner.fetch(accession, start, end)

    def query(
        self,
        *,
        accession: str | None = None,
        feature: str | None = None,
        gene: str | None = None,
        locus_tag: str | None = None,
        product: str | None = None,
        **qualifiers: str,
    ) -> list[Feature]:
        extra = list(qualifiers.items()) if qualifiers else None
        return self._inner.query_features(
            accession=accession,
            feature=feature,
            gene=gene,
            locus_tag=locus_tag,
            product=product,
            qualifiers=extra,
        )

    def info(self) -> dict[str, Any]:
        return self._inner.info()

    def verify(self, *, threads: int = 0) -> None:
        self._inner.verify(threads=threads)


def compress(
    src: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    dst: str | os.PathLike[str],
    *,
    level: int = 19,
    threads: int = 0,
    index_mode: str = "compact",
    index_qualifiers: Sequence[str] | None = None,
) -> None:
    """Compress one or more GenBank/EMBL files into a `.gbp` archive."""
    if isinstance(src, (str, os.PathLike)):
        inputs = [os.fspath(src)]
    else:
        inputs = [os.fspath(p) for p in src]
    idx_q = list(index_qualifiers) if index_qualifiers is not None else None
    compress_archive(
        inputs,
        os.fspath(dst),
        level=level,
        threads=threads,
        index_mode=index_mode,
        index_qualifiers=idx_q,
    )


def decompress(
    src: str | os.PathLike[str],
    dst: str | os.PathLike[str],
    *,
    threads: int = 0,
) -> None:
    """Decompress a `.gbp` archive to a file or directory."""
    decompress_archive(os.fspath(src), os.fspath(dst), threads=threads)


def open(path: str | os.PathLike[str]) -> Archive:
    """Open a `.gbp` archive for random-access reading."""
    return Archive(path)


def validate(path: str | os.PathLike[str]) -> list[Diagnostic]:
    """Validate a GenBank or EMBL flat file against INSDC specifications."""
    return validate_file(os.fspath(path))


__all__ = [
    "Archive",
    "Diagnostic",
    "Feature",
    "Record",
    "__version__",
    "compress",
    "decompress",
    "open",
    "validate",
]
