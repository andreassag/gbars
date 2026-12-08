# Quickstart

## Installation

=== "Python (`uv` / `pip`)"

    ```bash
    # Install with uv
    uv add gbars

    # With optional Biopython adapter
    uv add "gbars[biopython]"

    # Or with pip
    pip install "gbars[biopython]"
    ```

=== "Prebuilt CLI Binary"

    Download the latest archive for Linux (`x86_64` GNU/musl, `aarch64`), macOS (`x86_64`, `aarch64`), or Windows (`x86_64`, `aarch64`) from [GitHub Releases](https://github.com/andreassag/gbars/releases) and place `gbars` on your `PATH`.

=== "Build from Source (Cargo)"

    ```bash
    git clone https://github.com/andreassag/gbars.git
    cd gbars
    cargo install --path crates/gbars-cli
    ```

## 60-Second CLI Tour

```bash
# 1. Compress a GenBank or EMBL file (also accepts .gb.gz / .embl.gz or '-' stdin; pass -k to keep the original)
gbars compress -k NC_000913.3.gb -o ecoli.gbp

# 2. Inspect archive ratio, checksums, and fallback counts
gbars info ecoli.gbp --verbose

# 3. Slice a 1-based inclusive genomic region without full decompression
gbars view ecoli.gbp --region NC_000913:1000-5000

# 4. Query a gene and extract its translated protein in FASTA format
gbars view ecoli.gbp --feature CDS --gene rpoB --fasta --translate

# 5. Decompress back to the exact original file byte-for-byte (pass -k to keep the archive)
gbars decompress -k ecoli.gbp -o NC_000913.3.out.gb
diff -s NC_000913.3.gb NC_000913.3.out.gb
```

## 60-Second Python Tour

```python
import gbars

# Compress and decompress (default zstd level=19)
gbars.compress("NC_000913.3.gb", "ecoli.gbp")
gbars.decompress("ecoli.gbp", "NC_000913.3.out.gb")

# Random-access slicing & qualifier queries
with gbars.open("ecoli.gbp") as arch:
    sub = arch.fetch("NC_000913", 1000, 5000)
    print(sub.accession, sub.length, len(sub.features))

    rpob = arch.query(feature="CDS", gene="rpoB")[0]
    print(rpob.location, rpob.translate()[:30])

    # Optional Biopython conversion (requires gbars[biopython])
    seq_record = sub.to_biopython()
```
