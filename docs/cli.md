# CLI Reference

The `gbars` command-line tool includes **10 built-in commands** plus support for external plugin commands (`gbars-<name>` on your `PATH`).

## Command Overview

| Group | Command | What it does |
|---|---|---|
| **Compress & restore** | [`compress`](#gbars-compress) | Compress GenBank, EMBL, or UniProt files into `.gbp` archive(s) |
| | [`decompress`](#gbars-decompress) | Restore exact original uncompressed files from `.gbp` archive(s) |
| **Inspect & query** | [`view`](#gbars-view) | Slice regions, query features, or export records in another format |
| | [`info`](#gbars-info) | Show archive size, ratio, file list, checksums, and fallback counts |
| | [`test`](#gbars-test) | Verify archive integrity without writing output files |
| **Manage archives** | [`merge`](#gbars-merge) | Combine multiple `.gbp` archives into one |
| | [`append`](#gbars-append) | Add new flat files to an existing `.gbp` archive |
| | [`repack`](#gbars-repack) | Rebuild an archive with new compression or index settings |
| **Validate & setup** | [`validate`](#gbars-validate) | Check flat files against INSDC, GenBank, EMBL, GenPept, and UniProt rules |
| | [`completions`](#gbars-completions) | Generate shell completion scripts |

---

## Before You Start

### Supported input files

`gbars` accepts:

- **GenBank:** `.gb`, `.gbk`, `.gbff`, `.gbf`, `.genbank`
- **GenPept:** `.gp`, `.gpff`
- **EMBL:** `.embl`, `.emb`, `.seq`
- **UniProt:** `.dat`
- **Gzip-compressed versions** of any of the above (`.gz`)
- **Standard input/output:** Use `-` as an input or output path to pipe data in or out.

### Keeping files & safe writes

- **Input deletion:** Just like `gzip` and `xz`, `compress` and `decompress` remove each input file after it succeeds. Pass `-k` (`--keep`) or `-c` (`--stdout`) to leave input files untouched.
- **Overwrite protection:** Existing output files are never overwritten unless you pass `-f` (`--force`). `compress` also refuses to print binary archive data directly to an interactive terminal unless `-f` is given.
- **Atomic writes:** Output files are written to a temporary sibling file and renamed into place only after finishing cleanly, so a failed or interrupted run will not leave a half-written file behind or delete your input.

### Default output filenames

When you omit `-o`/`--output`, `gbars` chooses a sensible filename and remembers the original file extension inside the archive:

| Input file | Compressed output | Restored output (no `-o`) | Notes |
|---|---|---|---|
| `ecoli.gbk` | `ecoli.gbp` | `ecoli.gbk` | Standard extension is replaced and remembered |
| `ecoli.gb.gz` | `ecoli.gbp` | `ecoli.gb` | Gzip wrapper is stripped; restored file is uncompressed |
| `NC_045512.2` | `NC_045512.2.gbp` | `NC_045512.2` | Version numbers and unknown extensions are preserved |
| `notes` (no ext.) | `notes.gbp` | `notes` | Appends `.gbp` and restores without adding an extension |
| `ecoli.gbk` → renamed `backup.gbp` | `backup.gbp` | `backup.gbk` | Uses the archive's current name with the original extension |
| `-` (stdin) | stdout | `.gbk` / `.embl` / `.dat` | Picks a default extension based on the detected format |

### Controlling threads

Commands that support `-T`/`--threads <N>` default to `0` (auto-detect available CPU cores). You can also set the default across commands with the `GBARS_THREADS` environment variable:

```bash
export GBARS_THREADS=4
```

Passing `-T` overrides `GBARS_THREADS`.

---

## `gbars compress`

Compress one or more GenBank, GenPept, EMBL, or UniProt files (or `.gz` / `-`) into `.gbp` archive(s).

```bash
gbars compress [OPTIONS] <INPUTS>...
```

### Examples

=== "Single file"

    ```bash
    # Writes NC_000913.3.gbp and keeps the original file
    gbars compress -k NC_000913.3.gb

    # Choose an explicit output path
    gbars compress -k NC_000913.3.gb -o ecoli.gbp
    ```

=== "Multiple separate archives"

    ```bash
    # Without -o, each input gets its own .gbp archive
    gbars compress -k sample1.gb sample2.embl sample3.gbff.gz
    ```

=== "Bundle into one archive"

    ```bash
    # With -o, all inputs are stored together in one archive
    gbars compress -k sample1.gb sample2.embl -o cohort.gbp
    ```

=== "Stdin / stdout"

    ```bash
    # Compress from a pipe to a file
    cat NC_000913.3.gb | gbars compress - -o ecoli.gbp

    # Compress to stdout (implies -k)
    gbars compress -c NC_000913.3.gb > ecoli.gbp
    ```

### Options

| Option | Default | Description |
|---|---|---|
| `-o, --output <PATH>` | auto | Output `.gbp` file (bundles multiple inputs into one archive) or `-` for stdout. Cannot be combined with `-c`. |
| `-c, --stdout` | off | Write archive bytes to stdout. Automatically keeps input files. |
| `-k, --keep` | off | Keep input file(s) after compression. Ignored for stdin/stdout. |
| `-f, --force` | off | Overwrite existing output files, or allow binary output to a terminal. |
| `-l, --level <1-22>` | `19` | Compression level. Higher levels give smaller files; lower levels (e.g. `3`) are faster. |
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |
| `--index-mode <compact\|none>` | `compact` | Whether to include a search index in the archive. Cannot be combined with `--no-index`. |
| `--no-index` | off | Shorthand for `--index-mode none`. Slightly smaller archives, slower searches. |
| `--index-qualifier <NAME>` | none | Add an extra qualifier name to the search index. Repeat the flag for multiple qualifiers. |
| `--train-dict` | off | Train a compression dictionary on the input. Most helpful for archives with many small records. |
| `--dna-codec <auto\|2bit\|lz>` | `auto` | DNA sequence codec (`auto` uses `2bit` for `--level <= 9` and `lz` for `--level >= 10`). |
| `--no-repeat-dict` | off | Disable the automatic 2 Mbp DNA repeat dictionary when using `lz`. |

!!! tip "Choosing a compression level & DNA codec"
    The default level **`19`** automatically enables self-contained `DNA-LZ` + repeat dictionary compression for the smallest archives (and produces identical `.gbp` output whether writing to a file path or streaming via `-c`/`-o -`). For fast temporary compression or quick pipeline steps, **`-l 3`** uses fast 2-bit packing and is roughly 2–4x faster while still staying much smaller than `gzip -6`.

---

## `gbars decompress`

Restore `.gbp` archive(s) back to their exact original uncompressed bytes while checking integrity checksums.

```bash
gbars decompress [OPTIONS] <INPUTS>...
```

### Examples

=== "Single file"

    ```bash
    # Restores NC_000913.3.gb using the saved extension and keeps the archive
    gbars decompress -k NC_000913.3.gbp

    # Write to a specific filename
    gbars decompress -k ecoli.gbp -o NC_000913.3.restored.gb
    ```

=== "Multiple archives"

    ```bash
    # Restores each archive alongside itself using its saved extension
    gbars decompress -k sample1.gbp sample2.gbp

    # Extract multiple archives into an existing directory
    gbars decompress -k sample1.gbp sample2.gbp -o ./restored/
    ```

=== "Multi-file bundle"

    ```bash
    # Bundled archives require an output directory (-o)
    gbars decompress -k cohort.gbp -o ./restored/
    ```

=== "Stdout"

    ```bash
    # Stream decompressed text to stdout (implies -k)
    gbars decompress -c ecoli.gbp | head -n 40
    ```

### Options

| Option | Default | Description |
|---|---|---|
| `-o, --output <PATH>` | auto | Output file (for a single-file archive), directory (required for multi-file bundles and multiple `.gbp` inputs), or `-` for stdout. Cannot be combined with `-c`. |
| `-c, --stdout` | off | Write decompressed output to stdout. Automatically keeps input archive(s). |
| `-k, --keep` | off | Keep input `.gbp` archive(s) after decompression. Ignored for stdin/stdout. |
| `-f, --force` | off | Overwrite existing output file(s). |
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |

---

## `gbars test`

Check archive integrity (every block checksum and full-file checksum) without writing any files to disk. Exits with status `0` if everything passes and `1` if any archive fails.

```bash
gbars test [OPTIONS] <INPUTS>...
```

| Option | Default | Description |
|---|---|---|
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |
| `--json` | off | Print machine-readable JSON results (`[{"archive": ..., "ok": true}]`). |

Also accepts `-` to read an archive from stdin.

```bash
gbars test ecoli.gbp cohort.gbp
gbars test --json ecoli.gbp
```

---

## `gbars view`

Inspect records, slice genomic regions, search annotations, or export to another format across one or more archives (or `-` for stdin) without unpacking the whole file.

```bash
gbars view [OPTIONS] <INPUTS>...
```

### Examples

=== "Slice a region"

    ```bash
    # 1-based inclusive coordinates
    gbars view ecoli.gbp --region NC_000913:1000-5000

    # Circular wrap-around (when START > END on a circular record)
    gbars view plasmid.gbp --region PLASMID1:4500-200
    ```

=== "Find a gene or feature"

    ```bash
    # Print the full sub-record span for rpoB
    gbars view ecoli.gbp --feature CDS --gene rpoB

    # Print only the matching feature-table entries
    gbars view ecoli.gbp --feature CDS --gene rpoB --features-only
    ```

=== "FASTA & protein"

    ```bash
    # Spliced nucleotide sequence for a gene
    gbars view ecoli.gbp --feature CDS --gene rpoB --fasta

    # Translated amino-acid sequence
    gbars view ecoli.gbp --feature CDS --gene rpoB --fasta --translate
    ```

=== "Filter by qualifier or organism"

    ```bash
    # Exact match (=), prefix (^), or regex (~)
    gbars view cohort.gbp --qualifier "EC_number=2.7.7.6"
    gbars view cohort.gbp --qualifier "locus_tag^b39"
    gbars view cohort.gbp --qualifier "product~polymerase"

    # Case-insensitive organism or taxonomy substring filter
    gbars view cohort.gbp --organism "Escherichia" --feature tRNA
    ```

=== "Convert / export"

    ```bash
    # Export a slice as EMBL or GFF3
    gbars view ecoli.gbp --region NC_000913:1000-5000 --format embl
    gbars view ecoli.gbp --region NC_000913:1000-5000 --format gff3

    # Export matching features as JSON Lines (one JSON object per line)
    gbars view ecoli.gbp --feature CDS --product kinase --format jsonl
    ```

### Selection & filtering options

| Option | Description |
|---|---|
| `--accession <ACC>` | Select a single record by accession, `accession.version`, or locus name. Cannot be combined with `--region`. |
| `--region <ACC:START-END>` | Slice a 1-based inclusive coordinate range. Supports circular wrap-around when `START > END` on circular records. Can be combined with feature, qualifier, `--features-only`, `--fasta`, `--translate`, and `--format` options. |
| `--feature <KEY>` | Match features by key (e.g., `CDS`, `gene`, `tRNA`, `rRNA`). |
| `--gene <NAME>` | Exact match on `/gene`. |
| `--locus-tag <TAG>` | Exact match on `/locus_tag`. |
| `--product <TEXT>` | Case-insensitive substring match on `/product`. |
| `--organism <TEXT>` | Case-insensitive substring match on organism name. |
| `--taxonomy <TEXT>` | Case-insensitive substring match on taxonomy lineage. |
| `--qualifier <EXPR>` | Custom qualifier filter (repeatable): `NAME=VALUE` (exact), `NAME^PREFIX` (starts with), or `NAME~REGEX` (regular expression). |

### Output options

| Option | Description |
|---|---|
| `--features-only` | Print only matching feature-table entries. Cannot be combined with `--fasta`. |
| `--fasta` | Print spliced nucleotide sequences for matching features in FASTA format. |
| `--translate` | When used with `--fasta`, print translated protein sequences instead of DNA. |
| `--format <FMT>` | Export output as `genbank`, `embl`, `uniprot`, `gff3`, `gtf`, `bed`, `fasta`, `json`, or `jsonl`. |

!!! note "Warnings during format conversion"
    When converting between flat-file formats (for example GenBank to EMBL), `gbars` prints any warnings about fields with no direct equivalent to `stderr`, keeping `stdout` clean for piping. See [INSDC Compatibility](insdc-compatibility.md#genbank-embl-conversion) for the field mapping.

!!! note "Combining `--format` with feature filters"
    When filtering features with `--format json` or `--format jsonl`, `gbars` outputs the matching features directly as JSON objects. For other `--format` values, `--features-only` takes priority over `--fasta`, and without either flag `gbars` fetches and exports the record span covering each matching feature.

---

## `gbars info`

Show archive size, compression ratio, file/record/block counts, checksums, and fallback counts. Accepts a file path or `-` for stdin.

```bash
gbars info [OPTIONS] <INPUT>
```

| Option | Default | Description |
|---|---|---|
| `-v, --verbose` | off | Also print index mode, indexed qualifiers, format flags, extension sections, DNA repeat dictionary stats (if present), and per-stream byte totals. |
| `--json` | off | Print machine-readable JSON output. |

```bash
gbars info ecoli.gbp
gbars info --verbose ecoli.gbp
gbars info --json ecoli.gbp
```

**What do "fallbacks" mean?** If a section of an input file has unusual formatting that cannot be stored in the compact structured representation identically, `gbars` stores that section verbatim to guarantee an exact byte-for-byte restore. A count of `0` means every record used the compact encoding.

---

## `gbars validate`

Check GenBank, GenPept, EMBL, or UniProt flat files (or `-` for stdin) against INSDC Feature Table v11.4, GenBank Release 274.0, EMBL Release 143, and NCBI/UniProt rules.

Exits with status `1` if any **error**-level issue is found. Warnings alone exit with status `0`.

```bash
gbars validate [OPTIONS] <INPUTS>...
```

| Option | Default | Description |
|---|---|---|
| `--json` | off | Print diagnostics as a JSON array (`file`, `line`, `severity`, `rule_id`, `message`, `spec_ref`). |

```bash
gbars validate NC_000913.3.gb
gbars validate --json sample.embl > diagnostics.json
```

See the full list of rules in [INSDC Compatibility](insdc-compatibility.md#validation-rules).

---

## `gbars merge`

Combine multiple `.gbp` archives into a single archive without recompressing compatible blocks.

```bash
gbars merge [OPTIONS] -o <OUTPUT.gbp> <INPUTS>...
```

| Option | Default | Description |
|---|---|---|
| `-o, --output <PATH>` | *(required)* | Output merged `.gbp` archive path. |
| `-f, --force` | off | Overwrite `<OUTPUT.gbp>` if it already exists. |
| `-l, --level <1-22>` | `19` | Compression level for any blocks/metadata that need encoding. |
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |
| `--index-mode <compact\|none>` | `compact` | Search index mode for the merged archive. |
| `--dna-codec <auto\|2bit\|lz>` | `auto` | DNA sequence codec if any incompatible blocks need re-encoding (`auto` uses `2bit` for `--level <= 9` and `lz` for `--level >= 10`). |
| `--no-repeat-dict` | off | Disable the automatic 2 Mbp DNA repeat dictionary when re-encoding with `lz`. |

```bash
gbars merge batch1.gbp batch2.gbp batch3.gbp -o all_samples.gbp
```

---

## `gbars append`

Add new flat files to an existing `.gbp` archive without recompressing existing blocks.

```bash
gbars append [OPTIONS] <ARCHIVE.gbp> <INPUTS>...
```

| Option | Default | Description |
|---|---|---|
| `-o, --output <PATH>` | in place | Write to a new archive path. If omitted, updates `<ARCHIVE.gbp>` atomically in place. |
| `-f, --force` | off | Overwrite `-o` path if it already exists. |
| `-l, --level <1-22>` | `19` | Compression level for the newly appended files. |
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |

```bash
# Update archive in place
gbars append cohort.gbp new_sample.gb

# Write to a new file instead
gbars append cohort.gbp new_sample.gb -o cohort_v2.gbp
```

---

## `gbars repack`

Rewrite an existing `.gbp` archive with new compression, dictionary, or index settings (for example, to re-compress a fast `-l 3` archive at `-l 19`, or to strip/rebuild the search index).

```bash
gbars repack [OPTIONS] <INPUT.gbp>
```

| Option | Default | Description |
|---|---|---|
| `-o, --output <PATH>` | in place | Write to a new archive path. If omitted, updates `<INPUT.gbp>` atomically in place. |
| `-f, --force` | off | Overwrite `-o` path if it already exists. |
| `-l, --level <1-22>` | `19` | New compression level. |
| `-T, --threads <N>` | auto (`0`) | Number of worker threads. Overrides `GBARS_THREADS`. |
| `--train-dict` | off | Train a compression dictionary on the archive's streams. |
| `--index-mode <compact\|none>` | `compact` | Search index mode for the repacked archive. |
| `--dna-codec <auto\|2bit\|lz>` | `auto` | DNA sequence codec (`auto` uses `2bit` for `--level <= 9` and `lz` for `--level >= 10`). |
| `--no-repeat-dict` | off | Disable the automatic 2 Mbp DNA repeat dictionary when using `lz`. |

```bash
gbars repack fast.gbp -o small.gbp --level 19 --train-dict
gbars repack archive.gbp --index-mode none
```

---

## `gbars completions`

Generate tab-completion scripts for your shell:

=== "Bash"

    ```bash
    gbars completions bash > ~/.local/share/bash-completion/completions/gbars
    ```

=== "Zsh"

    ```zsh
    gbars completions zsh > ~/.zfunc/_gbars
    ```

=== "Fish"

    ```fish
    gbars completions fish > ~/.config/fish/completions/gbars.fish
    ```

=== "Elvish"

    ```elvish
    gbars completions elvish > ~/.config/elvish/lib/gbars.elv
    ```

=== "PowerShell"

    ```powershell
    gbars completions powershell >> $PROFILE
    ```

---

## External Plugins

Any unknown subcommand `gbars <name> [args...]` automatically runs an executable named `gbars-<name>` if one is installed on your `PATH`, forwarding all remaining arguments.
