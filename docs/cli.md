# CLI Reference

`gbars` provides six subcommands: `compress`, `decompress`, `view`, `info`, `validate`, and `completions`.

## `gbars compress`

Compress one or more GenBank or EMBL files into a `.gbp` archive.

```bash
gbars compress [OPTIONS] <INPUTS>...
```

- `<INPUTS>...`: One or more `.gb`, `.gbk`, `.gbff`, `.embl`, `.gz` files, or `-` for `stdin`.
- `-o, --output <OUTPUT>`: Output `.gbp` path or `-` for `stdout` (optional for single-file input; defaults to input filename with `.gbp` extension, or `stdout` for `-`). Required when compressing multiple input files.
- `-k, --keep`: Keep input file(s) instead of removing them after compression (ignored for `stdin`/`stdout`).
- `-l, --level <LEVEL>`: `zstd` compression level `1–22` (default: `19`).
- `--index-qualifier <NAME>`: Additional qualifier name to index in the footer (repeatable).

## `gbars decompress`

Decompress a `.gbp` archive back to exact original uncompressed bytes, verifying `XXH3-128` checksums.

```bash
gbars decompress [OPTIONS] <INPUT>
```

- `<INPUT>`: Input `.gbp` archive or `-` for `stdin`.
- `-o, --output <OUTPUT>`: Output file path (single-file archive), output directory (multi-file archive), or `-` for `stdout` (optional for single-file archives; defaults to input filename with `.gbk` extension, or `stdout` for `-`). Required for multi-file archives.
- `-k, --keep`: Keep the input `.gbp` archive instead of removing it after decompression (ignored for `stdin`/`stdout`).

## `gbars view`

Inspect records, extract 1-based inclusive region slices, or query features without full decompression.

```bash
gbars view [OPTIONS] <INPUT>
```

- `--accession <ACC>`: Select record by accession, `accession.version`, or locus name.
- `--region <ACC:START-END>`: Extract a valid INSDC sub-record slice (supports circular wrap-around when `START > END` on circular records).
- `--feature <KEY>`: Filter by feature key (e.g., `CDS`, `gene`, `tRNA`).
- `--gene <NAME>`: Exact match on `/gene`.
- `--locus-tag <TAG>`: Exact match on `/locus_tag`.
- `--product <TEXT>`: Case-insensitive substring match on `/product`.
- `--qualifier <NAME=VALUE>`: Exact match on any qualifier (repeatable; uses footer index if indexed, else block scan).
- `--features-only`: Print only matching feature-table entries.
- `--fasta`: Print spliced nucleotide sequences in FASTA format.
- `--translate`: With `--fasta`, print translated protein sequences.
- `--format <genbank|embl>`: Convert output format (`GenBank ↔ EMBL`).

## `gbars info`

Display archive size, compression ratio, file/record/block counts, `XXH3-128` checksums, and per-section fallback counts.

```bash
gbars info [--verbose] <INPUT>
```

With `--verbose`, also prints indexed qualifiers and the per-stream compressed byte breakdown.

## `gbars validate`

Validate GenBank or EMBL flat files against INSDC Feature Table v11.4, `gbrel.txt` Release 274.0, and `usrman.txt` Release 143. Exits with code `1` if any `error`-severity diagnostic is reported.

```bash
gbars validate <INPUTS>...
```

## `gbars completions`

Generate native shell completion scripts:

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

=== "PowerShell"

    ```powershell
    gbars completions powershell >> $PROFILE
    ```
