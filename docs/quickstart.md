# Quickstart

Get `gbars` installed and compress, inspect, query, and restore your first sequence archive in a couple of minutes.

## 1. Install `gbars`

Choose whichever installation method fits your setup:

=== "Python (`uv`)"

    Requires Python 3.10 or newer.

    ```bash
    uv add gbars

    # Include optional Biopython support
    uv add "gbars[biopython]"
    ```

=== "Python (`pip`)"

    Requires Python 3.10 or newer.

    ```bash
    pip install gbars

    # Include optional Biopython support
    pip install "gbars[biopython]"
    ```

=== "Prebuilt CLI binary"

    No Python or Rust setup required.

    Download the archive for your platform from [GitHub Releases](https://github.com/andreassag/gbars/releases):

    - **Linux:** `x86_64` (GNU or musl), `aarch64`
    - **macOS:** Apple Silicon (`aarch64`), Intel (`x86_64`)
    - **Windows:** `x86_64`, `aarch64`

    Extract the `gbars` (or `gbars.exe`) executable and put it somewhere on your `PATH`. Prebuilt bundles also include shell completion files.

=== "Build from source (Cargo)"

    Requires a recent [Rust toolchain](https://rustup.rs/).

    ```bash
    git clone https://github.com/andreassag/gbars.git
    cd gbars
    cargo install --path crates/gbars-cli
    ```

Verify the CLI works with:

```bash
gbars --version
```

## 2. Compress, Inspect, Query, and Restore

!!! warning "CLI removes input files by default"
    Just like `gzip` and `xz`, `gbars compress` and `gbars decompress` delete the input file after finishing successfully. Pass **`-k`** (`--keep`) to keep your original files.

    The Python functions (`gbars.compress` and `gbars.decompress`) **always keep** your input files.

=== "CLI"

    ```bash
    # 1. Compress a GenBank, EMBL, or UniProt file (also accepts .gz files or '-' for stdin)
    gbars compress -k NC_000913.3.gb -o ecoli.gbp

    # 2. Check archive size, compression ratio, record count, and checksums
    gbars info ecoli.gbp

    # 3. Verify archive integrity without writing any files
    gbars test ecoli.gbp

    # 4. Slice a 1-based inclusive genomic region without unpacking the whole file
    gbars view ecoli.gbp --region NC_000913:1000-5000

    # 5. Look up a gene and print its translated protein sequence as FASTA
    gbars view ecoli.gbp --feature CDS --gene rpoB --fasta --translate

    # 6. Restore the exact original file byte for byte
    gbars decompress -k ecoli.gbp -o NC_000913.3.out.gb
    diff -s NC_000913.3.gb NC_000913.3.out.gb
    ```

=== "Python"

    ```python
    import gbars

    # 1. Compress and decompress (input files are kept automatically)
    gbars.compress("NC_000913.3.gb", "ecoli.gbp")
    gbars.decompress("ecoli.gbp", "NC_000913.3.out.gb")

    # 2. Open the archive for fast slicing and feature lookups
    with gbars.open("ecoli.gbp") as arch:
        # Check archive summary and verify integrity
        print(arch.info())
        arch.verify()

        # Slice a 1-based inclusive region
        region = arch.fetch("NC_000913", 1000, 5000)
        print(region.accession, region.length, len(region.features))

        # Look up a gene and translate it
        rpob = arch.query(feature="CDS", gene="rpoB")[0]
        print(rpob.location, rpob.translate()[:30])

        # Convert to a Biopython SeqRecord (requires gbars[biopython])
        seq_record = region.to_biopython()
    ```

## 3. Common Next Steps

A few handy commands once you have `gbars` running:

- **Compress using default names:** `gbars compress -k NC_000913.3.gb` writes `NC_000913.3.gbp`. Later, `gbars decompress -k NC_000913.3.gbp` restores `NC_000913.3.gb` — even if you rename the archive in between.
- **Bundle multiple files into one archive:** `gbars compress -k sample1.gb sample2.embl -o cohort.gbp`.
- **Export annotations:** `gbars view ecoli.gbp --format gff3 > ecoli.gff3` (also supports `gtf`, `bed`, `fasta`, `embl`, `genbank`, `uniprot`, `json`, and `jsonl`).
- **Validate a flat file:** `gbars validate NC_000913.3.gb`.
- **Speed up large runs with multiple threads:** Pass `-T 4` (or `-T 0` to auto-detect cores), or set the `GBARS_THREADS` environment variable.

## Where to Go Next

- [CLI Reference](cli.md) — All commands, flags, defaults, and examples.
- [Python API](python-api.md) — Full Python reference and usage recipes.
- [Workflows & Integrations](integrations.md) — Using `gbars` with Nextflow, Snakemake, shell pipes, and plugins.
- [INSDC Compatibility](insdc-compatibility.md) — Format conversion notes and validation rules.
