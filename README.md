# gbars

[![CI](https://github.com/andreassag/gbars/actions/workflows/ci.yml/badge.svg)](https://github.com/andreassag/gbars/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-teal)](https://andreassag.github.io/gbars/)
[![Release](https://img.shields.io/github/v/release/andreassag/gbars?include_prereleases)](https://github.com/andreassag/gbars/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE-MIT)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE-APACHE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://pypi.org/project/gbars/)

**Compress GenBank, EMBL, and UniProt sequence files without losing a single byte — and search or slice them without unpacking the whole file.**

`gbars` stores annotated sequence flat files in a compact `.gbp` archive format. Compared to general-purpose compressors like `gzip`, it produces archives that are **2.2x–2.6x smaller on full genomes** (and over **57x smaller** on sets of closely related viral genomes), while letting you restore the exact original file byte for byte or pull out a specific gene or region in under 50 milliseconds.

It is available as a standalone command-line tool (`gbars`) and a Python package (Python 3.10+).

---

## Key Features

- **Exact, lossless storage:** Restores your original `.gb`, `.gbk`, `.gbff`, `.embl`, or `.dat` file byte for byte — preserving line endings, spacing, unusual formatting, non-UTF-8 characters, and original file extensions even if you rename the archive. Gzip-compressed inputs (`.gz`) are accepted automatically.
- **Much smaller archives:** Takes advantage of the structure of sequence records (DNA bases, repeated annotations, standard protein translations, and shared metadata) so files shrink far more than with `gzip` or `xz`.
- **Fast lookups without full unpacking:** Slice a coordinate range (`ACC:START-END`) or look up features by `/gene`, `/locus_tag`, `/protein_id`, `/product`, `/db_xref`, organism, or custom qualifiers directly from the archive.
- **Format conversion & validation:** Convert records to GenBank, EMBL, GFF3, GTF, BED, FASTA, or JSON, and check files against current INSDC, GenBank, EMBL, GenPept, and UniProt rules with `gbars validate`.
- **Archive management & integrity checks:** Verify archive checksums with `gbars test`, and merge, append to, or repack archives without redoing unnecessary work.

| Dataset | `gbars` (default) | `gzip -6` | `xz -9` | Size vs Raw | vs `gzip -6` |
|---|---:|---:|---:|---:|---:|
| `NC_000913.3.gb` (*E. coli* K-12, 11.45 MB) | **1.28 MB** | 3.25 MB | 2.55 MB | **8.96x smaller** | **2.54x smaller** |
| `U00096.3.embl` (*E. coli* EMBL, 10.98 MB) | **1.26 MB** | 3.21 MB | 2.56 MB | **8.71x smaller** | **2.55x smaller** |
| `GCF_062107150.1.gbff` (38-contig WGS, 7.02 MB) | **0.80 MB** | 2.06 MB | 1.54 MB | **8.73x smaller** | **2.56x smaller** |
| `sarscov2_200.gb` (200x SARS-CoV-2, 10.74 MB) | **0.06 MB** | 3.65 MB | 0.13 MB | **168.07x smaller** | **57.11x smaller** |
| `S_cerevisiae_R64.gbff` (17-chr yeast, 33.03 MB) | **4.23 MB** | 9.35 MB | 6.76 MB | **7.81x smaller** | **2.21x smaller** |

*Extracting the translated `rpoB` gene from E. coli takes **25.1 ms**, and slicing a 5 kb region from the 33 MB yeast genome takes **16.8 ms**.* See [Full Benchmarks](https://andreassag.github.io/gbars/benchmarks/).

---

## Install

- **Prebuilt CLI binaries (Linux, macOS, Windows):** Download from [GitHub Releases](https://github.com/andreassag/gbars/releases) and add `gbars` to your `PATH`.
- **Python (`uv` or `pip`):**
  ```bash
  uv add gbars               # or: pip install gbars
  uv add "gbars[biopython]"  # optional Biopython support
  ```
- **From source (requires Rust/Cargo):**
  ```bash
  cargo install --path crates/gbars-cli
  ```

---

## Quickstart

### Command Line

> **Note:** Like `gzip` and `xz`, `gbars compress` and `gbars decompress` remove the input file once finished. Pass `-k` (`--keep`) to keep it.

```bash
# Compress and decompress (accepts .gz files and '-' for stdin/stdout)
gbars compress -k NC_000913.3.gb -o ecoli.gbp
gbars decompress -k ecoli.gbp -o NC_000913.3.out.gb

# Slice a 1-based inclusive region and print it as EMBL
gbars view ecoli.gbp --region NC_000913:1000-5000 --format embl

# Look up a gene and print its translated protein sequence in FASTA format
gbars view ecoli.gbp --feature CDS --gene rpoB --fasta --translate

# Validate a flat file against INSDC, GenBank, EMBL, GenPept, or UniProt rules
gbars validate NC_000913.3.gb

# Verify archive integrity without writing output files
gbars test ecoli.gbp

# Generate shell completions (bash, zsh, fish, elvish, powershell)
gbars completions bash > ~/.local/share/bash-completion/completions/gbars
```

### Python

Unlike the CLI, the Python functions always keep your original input files.

```python
import gbars

gbars.compress("NC_000913.3.gb", "ecoli.gbp")

with gbars.open("ecoli.gbp") as arch:
    region = arch.fetch("NC_000913", 1000, 5000)
    rpob = arch.query(feature="CDS", gene="rpoB")[0]
    print(rpob.location, rpob.translate()[:30])

    # Optional: convert directly to a Biopython SeqRecord
    seq_record = region.to_biopython()
```

---

## Standards & Compatibility

`gbars` follows the current public INSDC, NCBI, and EMBL-EBI specifications:

| Specification | Version / Release | Link |
|---|---|---|
| **INSDC Feature Table Definition** | **v11.4** (April 2026) | <https://www.insdc.org/submitting-standards/feature-table/> |
| **NCBI-GenBank Flat File Release Notes** | **Release 274.0** (October 15, 2026) | <https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt> |
| **EMBL-EBI ENA User Manual** | **Release 143** (March 2020 — latest published) | <https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt> |
| **NCBI Genetic Codes (`gc.prt`)** | **Version 4.6** (tables 1–33) | <https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt> |

- **Same-format decompression** always returns the exact original uncompressed bytes, verified by checksums.
- **Format conversion** (`--format genbank|embl|uniprot|gff3|gtf|bed|fasta|json|jsonl`) preserves sequences and annotations, printing warnings to `stderr` if any header field has no direct equivalent.
- See the [INSDC Compatibility Guide](https://andreassag.github.io/gbars/insdc-compatibility/) for full details and validation rules.

---

## Documentation, Development & Citation

- **Full documentation:** <https://andreassag.github.io/gbars/> (quickstart, CLI reference, Python API, Nextflow/Snakemake templates, compatibility guide, benchmarks, `.gbp` format overview, and Rust API).
- **Development:** Run `make setup` to install dependencies and git hooks, `make check` to run linters, tests, and audits, or `uv run --group docs mkdocs serve` to preview the docs locally. See [CONTRIBUTING.md](CONTRIBUTING.md).
- **Citation:** See [CITATION.cff](CITATION.cff) or use GitHub's *"Cite this repository"* button.
- **License:** Dual licensed under [MIT](LICENSE-MIT) and [Apache-2.0](LICENSE-APACHE). Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in the work by you, as defined in the Apache-2.0 license, shall be dual licensed as above, without any additional terms or conditions.
