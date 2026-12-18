# CLI Reference

`gbars` provides seven subcommands: `compress`, `decompress`, `test`, `view`, `info`, `validate`, and `completions`.

## `gbars compress`

Compress one or more GenBank or EMBL files into `.gbp` archive(s).

```bash
gbars compress [OPTIONS] <INPUTS>...
```

- `<INPUTS>...`: One or more `.gb`, `.gbk`, `.gbff`, `.embl`, `.gz` files, or `-` for `stdin`.
- `-o, --output <OUTPUT>`: Output `.gbp` path (bundles multiple inputs into one archive) or `-` for `stdout`. When omitted (and not `-c`), each input is compressed independently: known INSDC extensions (`.gb`, `.gbk`, `.gbff`, `.gbf`, `.genbank`, `.gp`, `.gpff`, `.embl`, `.emb`, `.dat`, `.seq`, after stripping optional `.gz`) are replaced with `.gbp` and stored in `FileEntry::suffix`; unknown, numeric (e.g. `NC_045512.2`), or missing extensions append `.gbp`.
- `-c, --stdout`: Write archive bytes to `stdout` and imply `--keep`.
- `-k, --keep`: Keep input file(s) instead of removing them after compression (ignored for `stdin`/`stdout`).
- `-f, --force`: Allow overwriting existing output files or writing binary `.gbp` data to an interactive terminal.
- `-l, --level <LEVEL>`: `zstd` compression level `1–22` (default: `19`).
- `-T, --threads <N>`: Worker thread count (`0` = auto; falls back to `GBARS_THREADS` environment variable).
- `--index-mode <compact|none>`: Lazy query index mode stored in the footer (default: `compact`).
- `--no-index`: Shorthand for `--index-mode none`.
- `--index-qualifier <NAME>`: Additional qualifier name to index in the footer (repeatable).

## `gbars decompress`

Decompress one or more `.gbp` archives back to exact original uncompressed bytes using atomic temp-file writes and verifying block + `XXH3-128` file checksums.

```bash
gbars decompress [OPTIONS] <INPUTS>...
```

- `<INPUTS>...`: One or more `.gbp` archives or `-` for `stdin`.
- `-o, --output <OUTPUT>`: Output file path (single-file archive), output directory (multi-file archive or multiple `.gbp` inputs), or `-` for `stdout`. When omitted (and not `-c`), each single-file archive restores its original stored `suffix` onto the *current* archive stem (e.g., `file1.gbk` → `file1.gbp` → renamed `file2.gbp` → `file2.gbk`; `stdin`-sourced archives impute `.gbk`/`.embl`). Bundled multi-file archives require `-o <DIR>`.
- `-c, --stdout`: Write decompressed bytes to `stdout` and imply `--keep`.
- `-k, --keep`: Keep the input `.gbp` archive(s) instead of removing them after decompression (ignored for `stdin`/`stdout`).
- `-f, --force`: Allow overwriting existing output file(s).
- `-T, --threads <N>`: Worker thread count (`0` = auto; falls back to `GBARS_THREADS`).

## `gbars test`

Verify every block checksum (`XXH3-64`) and full-file checksum (`XXH3-128`) in streaming memory without writing output files. Exits with code `1` if any archive fails verification.

```bash
gbars test [-T <N>] <INPUTS>...
```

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
- `--qualifier <NAME=VALUE>`: Exact match on any qualifier (repeatable; uses lazy footer hash index if indexed, else metadata-only block scan).
- `--features-only`: Print only matching feature-table entries.
- `--fasta`: Print spliced nucleotide sequences in FASTA format.
- `--translate`: With `--fasta`, print translated protein sequences.
- `--format <genbank|embl>`: Convert output format (`GenBank ↔ EMBL`).

## `gbars info`

Display archive size, compression ratio, file/record/block counts, `XXH3-128` checksums, and per-section fallback counts.

```bash
gbars info [--verbose] <INPUT>
```

With `--verbose`, also prints `index_mode`, indexed qualifiers, and the per-stream compressed byte breakdown.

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
