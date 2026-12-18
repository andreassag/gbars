#!/usr/bin/env python3
"""Benchmark gbars against gzip (-6), xz (-9), and zstd (-19) on size, speed, and random access."""

from __future__ import annotations

import gzip
import io
import lzma
import tempfile
import time
from pathlib import Path

import gbars
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = [
    ("NC_000913.3.gb", ROOT / "tests/fixtures/large/NC_000913.3.gb"),
    ("U00096.3.embl", ROOT / "tests/fixtures/large/U00096.3.embl"),
    ("GCF_062107150.1.gbff", ROOT / "tests/fixtures/large/GCF_062107150.1_genomic.gbff"),
    ("NC_045512.2.gb", ROOT / "tests/fixtures/NC_045512.2.gb"),
]


def bench_one(name: str, path: Path, tmp_dir: Path) -> None:
    raw = path.read_bytes()
    raw_mb = len(raw) / (1024 * 1024)

    # gzip -6
    t0 = time.perf_counter()
    gz = gzip.compress(raw, compresslevel=6)
    gz_ct = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = gzip.decompress(gz)
    gz_dt = time.perf_counter() - t0

    # xz -9
    t0 = time.perf_counter()
    xz = lzma.compress(raw, preset=9)
    xz_ct = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = lzma.decompress(xz)
    xz_dt = time.perf_counter() - t0

    # zstd -19
    t0 = time.perf_counter()
    zs = gbars._gbars._zstd_compress(raw, 19)
    zs_ct = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = gbars._gbars._zstd_decompress(zs, len(raw))
    zs_dt = time.perf_counter() - t0

    # gbars (level 19 default, and level 3)
    for lvl in (19, 3):
        gbp = tmp_dir / f"{name}.l{lvl}.gbp"
        out = tmp_dir / f"{name}.l{lvl}.out"
        t0 = time.perf_counter()
        gbars.compress(path, gbp, level=lvl)
        ct = time.perf_counter() - t0
        t0 = time.perf_counter()
        gbars.decompress(gbp, out)
        dt = time.perf_counter() - t0
        sz = gbp.stat().st_size
        print(
            f"| {name} | gbars (L{lvl}) | {len(raw):,} | {sz:,} | "
            f"{len(raw) / sz:.2f}x | {len(gz) / sz:.2f}x | "
            f"{raw_mb / ct:.1f} MB/s | {raw_mb / dt:.1f} MB/s |"
        )

    print(
        f"| {name} | gzip -6 | {len(raw):,} | {len(gz):,} | "
        f"{len(raw) / len(gz):.2f}x | 1.00x | "
        f"{raw_mb / gz_ct:.1f} MB/s | {raw_mb / gz_dt:.1f} MB/s |"
    )
    print(
        f"| {name} | zstd -19 | {len(raw):,} | {len(zs):,} | "
        f"{len(raw) / len(zs):.2f}x | {len(gz) / len(zs):.2f}x | "
        f"{raw_mb / zs_ct:.1f} MB/s | {raw_mb / zs_dt:.1f} MB/s |"
    )
    print(
        f"| {name} | xz -9 | {len(raw):,} | {len(xz):,} | "
        f"{len(raw) / len(xz):.2f}x | {len(gz) / len(xz):.2f}x | "
        f"{raw_mb / xz_ct:.1f} MB/s | {raw_mb / xz_dt:.1f} MB/s |"
    )


def main() -> None:
    print(
        "| Dataset | Tool | Raw (B) | Compressed (B) "
        "| Ratio vs Raw | vs gzip -6 | Comp Speed | Decomp Speed |"
    )
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        for name, p in FIXTURES:
            if p.exists():
                bench_one(name, p, tmp_dir)

        # Random-access latency on E. coli NC_000913.3.gb
        ecoli = ROOT / "tests/fixtures/large/NC_000913.3.gb"
        if ecoli.exists():
            gbp = tmp_dir / "NC_000913.3.gb.l19.gbp"
            gz_bytes = gzip.compress(ecoli.read_bytes(), compresslevel=6)

            t0 = time.perf_counter()
            with gbars.open(gbp) as arch:
                _ = arch.fetch("NC_000913", 1000, 5000)
            gbars_fetch_ms = (time.perf_counter() - t0) * 1000

            t0 = time.perf_counter()
            with gbars.open(gbp) as arch:
                _ = arch.query(feature="CDS", gene="rpoB")
            gbars_query_ms = (time.perf_counter() - t0) * 1000

            t0 = time.perf_counter()
            txt = gzip.decompress(gz_bytes).decode("latin1")
            rec = SeqIO.read(io.StringIO(txt), "genbank")
            _ = [
                f for f in rec.features if f.type == "CDS" and f.qualifiers.get("gene") == ["rpoB"]
            ]
            bio_gz_ms = (time.perf_counter() - t0) * 1000

            print("\nRandom-Access Latency (NC_000913.3.gb):")
            print(f"- gbars.open + fetch(1000..5000): {gbars_fetch_ms:.2f} ms")
            print(f"- gbars.open + query(gene='rpoB'): {gbars_query_ms:.2f} ms")
            print(f"- gzip.decompress + Biopython SeqIO.read + scan: {bio_gz_ms:.2f} ms")


if __name__ == "__main__":
    main()
