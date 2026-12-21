#!/usr/bin/env python3
"""Benchmark gbars against gzip (-6), xz (-9), and optional zstd (-19) uniformly via streaming."""

from __future__ import annotations

import gzip
import io
import shutil
import subprocess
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
    ("GCF_000146045.2.gbff", ROOT / "tests/fixtures/large/GCF_000146045.2_genomic.gbff"),
    ("GCF_014389245.2.gbff", ROOT / "tests/fixtures/large/GCF_014389245.2_genomic.gbff"),
    ("GCA_014389245.2.gbff", ROOT / "tests/fixtures/large/GCA_014389245.2_genomic.gbff"),
    ("GCF_000001405.40.gbff.gz", ROOT / "tests/fixtures/large/GCF_000001405.40_genomic.gbff.gz"),
    ("NC_045512.2.gb", ROOT / "tests/fixtures/NC_045512.2.gb"),
]


def find_gbars_cli() -> str:
    bundled = ROOT / "target" / "release" / "gbars"
    if bundled.is_file():
        return str(bundled)
    found = shutil.which("gbars")
    if found:
        return found
    raise RuntimeError("gbars CLI binary not found; run 'make build' first.")


def stream_compress(src: Path, cmd: list[str], dst: Path) -> float:
    """Stream uncompressed bytes from `src` (gunzipping `.gz` on the fly) through `cmd` to `dst`."""
    t0 = time.perf_counter()
    with dst.open("wb") as out_f:
        if src.suffix == ".gz":
            gunzip = subprocess.Popen(["gzip", "-dc", str(src)], stdout=subprocess.PIPE)
            assert gunzip.stdout is not None
            comp = subprocess.Popen(cmd, stdin=gunzip.stdout, stdout=out_f)
            gunzip.stdout.close()
            comp_rc = comp.wait()
            gunzip_rc = gunzip.wait()
            if gunzip_rc != 0:
                raise subprocess.CalledProcessError(gunzip_rc, gunzip.args)
            if comp_rc != 0:
                raise subprocess.CalledProcessError(comp_rc, comp.args)
        else:
            with src.open("rb") as in_f:
                subprocess.run(cmd, stdin=in_f, stdout=out_f, check=True)
    return time.perf_counter() - t0


def stream_decompress(cmd: list[str]) -> float:
    """Run a streaming decompression command, discarding output to avoid large temp files."""
    t0 = time.perf_counter()
    subprocess.run(cmd, stdout=subprocess.DEVNULL, check=True)
    return time.perf_counter() - t0


def print_row(
    name: str,
    tool: str,
    raw_sz: int,
    comp_sz: int,
    gz_sz: int,
    comp_s: float,
    decomp_s: float,
) -> None:
    raw_mb = raw_sz / (1024 * 1024)
    print(
        f"| {name} | {tool} | {raw_sz:,} | {comp_sz:,} | "
        f"{raw_sz / comp_sz:.2f}x | {gz_sz / comp_sz:.2f}x | "
        f"{raw_mb / comp_s:.1f} MB/s | {raw_mb / decomp_s:.1f} MB/s |"
    )


def bench_one(
    name: str,
    path: Path,
    tmp_dir: Path,
    gbars_bin: str,
    has_zstd: bool,
    keep_ecoli: bool,
) -> None:
    # Measure gbars (L19 default and L3 fast) via CLI streaming
    gbars_results: list[tuple[str, int, float, float]] = []
    raw_sz: int | None = None
    for lvl in (19, 3):
        gbp = tmp_dir / f"{name}.l{lvl}.gbp"
        t0 = time.perf_counter()
        subprocess.run(
            [gbars_bin, "compress", "-k", "-f", "-l", str(lvl), str(path), "-o", str(gbp)],
            check=True,
        )
        ct = time.perf_counter() - t0
        if raw_sz is None:
            with gbars.open(gbp) as arch:
                raw_sz = int(arch.info()["raw_size"])
        dt = stream_decompress([gbars_bin, "decompress", "-c", str(gbp)])
        sz = gbp.stat().st_size
        gbars_results.append((f"gbars (L{lvl})", sz, ct, dt))
        if not (keep_ecoli and lvl == 19):
            gbp.unlink()

    assert raw_sz is not None

    # Measure gzip -6 via streaming
    gz_out = tmp_dir / f"{name}.gz"
    gz_ct = stream_compress(path, ["gzip", "-6", "-c"], gz_out)
    gz_dt = stream_decompress(["gzip", "-dc", str(gz_out)])
    gz_sz = gz_out.stat().st_size
    if not keep_ecoli:
        gz_out.unlink()

    for label, sz, ct, dt in gbars_results:
        print_row(name, label, raw_sz, sz, gz_sz, ct, dt)
    print_row(name, "gzip -6", raw_sz, gz_sz, gz_sz, gz_ct, gz_dt)

    # Measure optional zstd -19 (-T0) via streaming
    if has_zstd:
        zst_out = tmp_dir / f"{name}.zst"
        zst_ct = stream_compress(path, ["zstd", "-T0", "-19", "-q", "-c"], zst_out)
        zst_dt = stream_decompress(["zstd", "-dc", "-q", str(zst_out)])
        zst_sz = zst_out.stat().st_size
        zst_out.unlink()
        print_row(name, "zstd -19 (-T0)", raw_sz, zst_sz, gz_sz, zst_ct, zst_dt)

    # Measure xz -9 (-T0) via streaming
    xz_out = tmp_dir / f"{name}.xz"
    xz_ct = stream_compress(path, ["xz", "-T0", "-9", "-c"], xz_out)
    xz_dt = stream_decompress(["xz", "-dc", "-T0", str(xz_out)])
    xz_sz = xz_out.stat().st_size
    xz_out.unlink()
    print_row(name, "xz -9 (-T0)", raw_sz, xz_sz, gz_sz, xz_ct, xz_dt)


def main() -> None:
    gbars_bin = find_gbars_cli()
    has_zstd = shutil.which("zstd") is not None

    print(
        "| Dataset | Tool | Raw (B) | Compressed (B) "
        "| Ratio vs Raw | vs gzip -6 | Comp Speed | Decomp Speed |"
    )
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        for name, p in FIXTURES:
            if p.exists():
                bench_one(
                    name,
                    p,
                    tmp_dir,
                    gbars_bin,
                    has_zstd,
                    keep_ecoli=(name == "NC_000913.3.gb"),
                )

        # Random-access latency on E. coli NC_000913.3.gb
        gbp = tmp_dir / "NC_000913.3.gb.l19.gbp"
        gz_path = tmp_dir / "NC_000913.3.gb.gz"
        if gbp.exists() and gz_path.exists():
            gz_bytes = gz_path.read_bytes()

            t0 = time.perf_counter()
            with gbars.open(gbp) as arch:
                _ = arch.fetch("NC_000913", 1000, 5000)
            gbars_fetch_ms = (time.perf_counter() - t0) * 1000

            t0 = time.perf_counter()
            with gbars.open(gbp) as arch:
                _ = arch.query(feature="CDS", gene="rpoB")
            gbars_query_ms = (time.perf_counter() - t0) * 1000

            t0 = time.perf_counter()
            raw_txt = gzip.decompress(gz_bytes).decode("latin1")
            rec = SeqIO.read(io.StringIO(raw_txt), "genbank")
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
