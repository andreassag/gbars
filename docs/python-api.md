# Python API

The `gbars` Python package (Python 3.10+) gives you direct access to `.gbp` archives, records, features, exporters, and validation from Python, backed by the same fast Rust engine as the CLI.

!!! note "Input files are always kept"
    Unlike the command-line tool, `gbars.compress()` and `gbars.decompress()` **never delete** your input files.

## Installation

```bash
uv add gbars               # or: pip install gbars
uv add "gbars[biopython]"  # optional: enables Record.to_biopython()
```

---

## Common Recipes

=== "Compress & decompress"

    ```python
    import gbars

    # Compress a single file (default level=19)
    gbars.compress("NC_000913.3.gb", "ecoli.gbp")

    # Compress multiple files into one archive with custom settings
    gbars.compress(
        ["NC_045512.2.gb", "MN908947.3.embl"],
        "bundle.gbp",
        level=19,
        threads=0,                       # 0 = auto-detect cores
        index_mode="compact",            # or "none"
        index_qualifiers=["EC_number"],  # index extra qualifier names
        train_dict=False,                # set True for many small records
        dna_codec="auto",                # "auto" ("lz" at level >= 10, "2bit" at <= 9), "2bit", or "lz"
        repeat_dict=None,                # None = follow dna_codec; True/False forces repeat dict on/off
    )

    # Restore a single-file archive to a specific file path
    gbars.decompress("ecoli.gbp", "NC_000913.3.out.gb")

    # Restore a multi-file archive into a directory (created if missing)
    gbars.decompress("bundle.gbp", "restored_dir/")
    ```

=== "Open, slice & query"

    ```python
    import gbars

    with gbars.open("ecoli.gbp") as arch:
        # Summary info and integrity check
        print(arch.info())
        arch.verify()

        # Total number of records in the archive
        print(f"{len(arch)} record(s)")

        # Iterate over all records
        for rec in arch.records():
            print(rec.accession, rec.length, rec.organism)

        # Slice a 1-based inclusive coordinate range
        region = arch.fetch("NC_000913", 1000, 5000)
        print(region.accession, region.length, len(region.features))

        # Query features by key, gene, product, organism, taxonomy, or qualifiers
        rpob = arch.query(feature="CDS", gene="rpoB")[0]
        print(rpob.location)
        print(len(rpob.extract()))       # spliced nucleotide sequence
        print(rpob.translate()[:30])     # translated amino-acid sequence

        # Prefix, regex, and exact qualifier matching
        hits = arch.query(
            feature="CDS",
            region=(1, 500_000),
            qualifier_prefixes={"locus_tag": "b00"},
            qualifier_regexes={"product": "synthase|kinase"},
            codon_start="1",             # exact match via **qualifiers
        )
    ```

=== "Export & Biopython"

    ```python
    import gbars

    with gbars.open("ecoli.gbp") as arch:
        rec = arch.fetch("NC_000913", 1000, 5000)

        # Built-in export methods
        embl_text = rec.to_embl()
        genbank_text = rec.to_genbank()
        gff3_text = rec.to_gff3()
        gtf_text = rec.to_gtf()
        bed_text = rec.to_bed()
        fasta_text = rec.to_fasta()
        json_text = rec.to_json(pretty=True)
        record_dict = rec.to_dict()

        # Generic exporter (also checks installed export plugins)
        uniprot_text = rec.export("uniprot")

        # Convert directly to a Biopython SeqRecord (requires gbars[biopython])
        bio_rec = rec.to_biopython()

        # Raw sequence access
        seq_str = rec.sequence
        seq_raw = rec.sequence_bytes

        # Slice an already-loaded Record in memory
        sub = rec.slice(100, 500)
    ```

=== "Merge, append & repack"

    ```python
    import gbars

    # Merge multiple archives into one (reuses compatible blocks)
    gbars.merge(["part1.gbp", "part2.gbp"], "merged.gbp", level=19)

    # Append new flat files to an existing archive (updates in place if dst=None)
    gbars.append("merged.gbp", "extra.gb", dst="merged_v2.gbp")

    # Repack with a new compression level, index mode, or trained dictionary
    gbars.repack("merged_v2.gbp", "compact.gbp", level=19, train_dict=True)
    ```

=== "Validate"

    ```python
    import gbars

    diagnostics = gbars.validate("NC_000913.3.gb")
    for d in diagnostics:
        print(f"{d.file}:{d.line} [{d.severity}] {d.rule_id}: {d.message} ({d.spec_ref})")
    ```

=== "Plugins & URIs"

    ```python
    import gbars

    # List installed gbars plugin entry points
    for plugin in gbars.list_plugins():
        print(plugin["name"], plugin["value"])

    # If a URI plugin is installed (for example, an S3 reader), gbars.open dispatches to it
    # with gbars.open("s3://my-bucket/genome.gbp") as arch:
    #     ...
    ```

---

## Quick Reference

### Top-level functions

| Function | Purpose |
|---|---|
| `gbars.compress(src, dst, *, level=19, threads=0, index_mode="compact", index_qualifiers=None, train_dict=False, dna_codec="auto", repeat_dict=None)` | Compress one file path or a sequence of file paths into `dst`. |
| `gbars.decompress(src, dst, *, threads=0)` | Extract `src` to `dst` (file path for single-file archive when `dst` is not an existing directory; directory otherwise). |
| `gbars.open(path)` | Open a local `.gbp` archive (or dispatch a `scheme://` URI to an installed plugin). Use with a `with` block or call `.close()`. |
| `gbars.merge(srcs, dst, *, level=19, threads=0, index_mode="compact")` | Merge multiple `.gbp` archives into `dst`. |
| `gbars.append(archive, new_inputs, dst=None, *, level=19, threads=0)` | Append one or more flat files to `archive` (in place if `dst` is `None`). |
| `gbars.repack(src, dst=None, *, level=19, threads=0, index_mode="compact", train_dict=False, dna_codec="auto", repeat_dict=None)` | Rebuild an archive with updated settings (in place if `dst` is `None`). |
| `gbars.validate(path)` | Validate a GenBank, GenPept, EMBL, or UniProt file and return a list of `Diagnostic` objects. |
| `gbars.list_plugins()` | List installed `gbars.plugins` Python entry points. |

**Sequence codec options (`compress` & `repack`):**

- `dna_codec`: `"auto"` (default; uses `"2bit"` for `level <= 9` and `"lz"` for `level >= 10`), `"2bit"` (fast 2-bit ACGT packing), or `"lz"` (self-contained intra-chunk `DNA-LZ`).
- `repeat_dict`: `None` (default; builds a 2 Mbp repeat dictionary automatically when `DNA-LZ` is enabled on multi-chunk inputs), `True`, or `False` to force enable or disable it.

### `Archive` query filters

`arch.query(...)` accepts all keyword filters below and returns a `list[Feature]`. Features returned by `arch.query()` remain linked to the archive, so `feat.extract()` and `feat.translate()` work without loading the whole record.

| Parameter | Match behavior |
|---|---|
| `accession` | Exact accession, `accession.version`, or locus name |
| `feature` | Feature key (e.g., `"CDS"`, `"gene"`, `"tRNA"`) |
| `gene` | Exact match on `/gene` |
| `locus_tag` | Exact match on `/locus_tag` |
| `product` | Case-insensitive substring match on `/product` |
| `region` | `(start, end)` 1-based inclusive coordinate tuple |
| `organism` | Case-insensitive substring match on organism |
| `taxonomy` | Case-insensitive substring match on taxonomy lineage |
| `qualifier_prefixes` | Dict of `{name: prefix}` prefix matches |
| `qualifier_regexes` | Dict of `{name: pattern}` regex matches |
| `**qualifiers` | Exact qualifier matches (e.g., `codon_start="1"`) |

### `export()` vs `export_format()`

- `record.export_format(fmt)` uses only the built-in exporters (`genbank`, `embl`, `uniprot`, `gff3`, `gtf`, `bed`, `fasta`, `json`, `jsonl`).
- `record.export(fmt)` tries the built-in exporters first, and if `fmt` is not built in, looks for a registered `export.<fmt>` plugin.

---

## Full API Signatures

::: gbars
    options:
      members:
        - compress
        - decompress
        - merge
        - append
        - repack
        - open
        - validate
        - list_plugins
        - Archive
        - Record
        - Feature
        - Diagnostic
