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
    append_archive_py,
    compress_archive,
    decompress_archive,
    merge_archive_py,
    repack_archive_py,
    validate_file,
)
from gbars._plugins import list_plugins, open_uri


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
        region: tuple[int, int] | None = None,
        organism: str | None = None,
        taxonomy: str | None = None,
        qualifier_prefixes: dict[str, str] | None = None,
        qualifier_regexes: dict[str, str] | None = None,
        **qualifiers: str,
    ) -> list[Feature]:
        extra = list(qualifiers.items()) if qualifiers else None
        prefs = list(qualifier_prefixes.items()) if qualifier_prefixes else None
        rexs = list(qualifier_regexes.items()) if qualifier_regexes else None
        return self._inner.query_features(
            accession=accession,
            feature=feature,
            gene=gene,
            locus_tag=locus_tag,
            product=product,
            qualifiers=extra,
            region=region,
            organism=organism,
            taxonomy=taxonomy,
            qualifier_prefixes=prefs,
            qualifier_regexes=rexs,
        )

    def info(self) -> dict[str, Any]:
        return self._inner.info()

    def verify(self, *, threads: int = 0) -> None:
        self._inner.verify(threads=threads)

    def extension_sections(self) -> list[dict[str, int]]:
        return self._inner.extension_sections()

    def read_extension_section(self, section_id: int) -> bytes | None:
        return self._inner.read_extension_section(section_id)


def compress(
    src: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    dst: str | os.PathLike[str],
    *,
    level: int = 19,
    threads: int = 0,
    index_mode: str = "compact",
    index_qualifiers: Sequence[str] | None = None,
    train_dict: bool = False,
    dna_codec: str = "auto",
    repeat_dict: bool | None = None,
) -> None:
    """Compress one or more GenBank/EMBL/UniProt files into a `.gbp` archive.

    Args:
        src: Input file path or sequence of file paths.
        dst: Destination `.gbp` archive path.
        level: Zstd compression level (`1`–`22`, default `19`).
        threads: Worker threads (`0` = auto-detect CPU cores).
        index_mode: Search index mode (`"compact"` or `"none"`).
        index_qualifiers: Optional extra qualifier names to index.
        train_dict: Train a zstd dictionary across streams (useful for many small records).
        dna_codec: DNA codec (`"auto"`, `"2bit"`, or `"lz"`). `"auto"` enables `"lz"` at
            `level >= 10`.
        repeat_dict: Control the 2 Mbp DNA repeat dictionary (`None` follows `dna_codec`).
    """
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
        train_dict=train_dict,
        dna_codec=dna_codec,
        repeat_dict=repeat_dict,
    )


def merge(
    srcs: Sequence[str | os.PathLike[str]],
    dst: str | os.PathLike[str],
    *,
    level: int = 19,
    threads: int = 0,
    index_mode: str = "compact",
) -> None:
    """Merge multiple `.gbp` archives into `dst` without recompressing compatible blocks."""
    merge_archive_py(
        [os.fspath(p) for p in srcs],
        os.fspath(dst),
        level=level,
        threads=threads,
        index_mode=index_mode,
    )


def append(
    archive: str | os.PathLike[str],
    new_inputs: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    dst: str | os.PathLike[str] | None = None,
    *,
    level: int = 19,
    threads: int = 0,
) -> None:
    """Append new flat files to an existing `.gbp` archive."""
    if isinstance(new_inputs, (str, os.PathLike)):
        inputs = [os.fspath(new_inputs)]
    else:
        inputs = [os.fspath(p) for p in new_inputs]
    append_archive_py(
        os.fspath(archive),
        inputs,
        os.fspath(dst) if dst is not None else None,
        level=level,
        threads=threads,
    )


def repack(
    src: str | os.PathLike[str],
    dst: str | os.PathLike[str] | None = None,
    *,
    level: int = 19,
    threads: int = 0,
    index_mode: str = "compact",
    train_dict: bool = False,
    dna_codec: str = "auto",
    repeat_dict: bool | None = None,
) -> None:
    """Repack an existing `.gbp` archive with new compression/index options.

    Args:
        src: Source `.gbp` archive path.
        dst: Destination path (`None` updates `src` atomically in place).
        level: Zstd compression level (`1`–`22`, default `19`).
        threads: Worker threads (`0` = auto-detect CPU cores).
        index_mode: Search index mode (`"compact"` or `"none"`).
        train_dict: Train a zstd dictionary across streams.
        dna_codec: DNA codec (`"auto"`, `"2bit"`, or `"lz"`).
        repeat_dict: Control the 2 Mbp DNA repeat dictionary (`None` follows `dna_codec`).
    """
    repack_archive_py(
        os.fspath(src),
        os.fspath(dst) if dst is not None else None,
        level=level,
        threads=threads,
        index_mode=index_mode,
        train_dict=train_dict,
        dna_codec=dna_codec,
        repeat_dict=repeat_dict,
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
    """Open a `.gbp` archive for random-access reading (or dispatch `scheme://` URIs to plugins)."""
    if isinstance(path, str) and "://" in path:
        return open_uri(path)  # type: ignore[no-any-return]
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
    "append",
    "compress",
    "decompress",
    "list_plugins",
    "merge",
    "open",
    "repack",
    "validate",
]
