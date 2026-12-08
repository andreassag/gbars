# gbars

[![CI](https://github.com/andreassag/gbars/actions/workflows/ci.yml/badge.svg)](https://github.com/andreassag/gbars/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-teal)](https://andreassag.github.io/gbars/)
[![Release](https://img.shields.io/github/v/release/andreassag/gbars?include_prereleases)](https://github.com/andreassag/gbars/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE-MIT)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE-APACHE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://pypi.org/project/gbars/)

**Lossless GenBank & EMBL archive compressor with random-access slicing, INSDC validation, and Python bindings.**

`gbars` (`.gbp` format) is a Rust engine and Python package (`PyO3` / `abi3-py310`) that exploits biological and syntactic redundancy in INSDC flat files—achieving **7.6x–8.5x compression** (**2.15x–2.47x smaller than `gzip -6`**) while guaranteeing **100% bit-for-bit lossless round-trip** (`XXH3-128` verified) and **sub-100ms random-access queries** without full decompression.

---

## Why `gbars`?

- **Bit-for-Bit Lossless:** Exact byte-for-byte reconstruction of `.gb`/`.gbk`/`.gbff` and `.embl` files (preserving CRLF endings, missing final newlines, `.gz` uncompressed payloads, preambles, and formatting quirks).
- **Domain-Specific Codecs:** 2-bit DNA + sparse IUPAC/case runs, CDS `/translation` elision via NCBI `gc.prt` (100% of *E. coli*'s 4,300 CDSs elide to 18 bytes), prefix+counter ID deltas, and typed `zstd` streams (default level **19**). See the [`.gbp` Format Spec](https://andreassag.github.io/gbars/format/).
- **Instant Random Access:** Slice genomic regions (`--region ACC:START-END` / `arch.fetch(...)`) or query `/gene`, `/locus_tag`, `/protein_id`, `/db_xref`, and `/product` without decompressing the entire archive.
- **INSDC Native:** Built against current INSDC specifications with `gbars validate` and `GenBank ↔ EMBL` conversion.

| Dataset | `gbars` (L19) | `gzip -6` | `xz -9` | Ratio vs Raw | vs `gzip -6` |
|---|---:|---:|---:|---:|---:|
| `NC_000913.3.gb` (*E. coli* K-12, 11.45 MB) | **1.51 MB** | 3.24 MB | 2.55 MB | **7.59x** | **2.15x smaller** |
| `U00096.3.embl` (*E. coli* EMBL, 10.98 MB) | **1.43 MB** | 3.20 MB | 2.56 MB | **7.70x** | **2.25x smaller** |
| `GCF_062107150.1.gbff` (38-contig WGS, 7.02 MB) | **0.83 MB** | 2.05 MB | 1.54 MB | **8.48x** | **2.47x smaller** |

*Random-access `arch.query(feature="CDS", gene="rpoB")` on E. coli takes **62.6 ms** vs **677.2 ms** for `gzip.decompress` + Biopython scan.* See [Full Benchmarks](https://andreassag.github.io/gbars/benchmarks/).

---

## Install

- **Prebuilt CLI binaries (Linux, macOS, Windows):** Download from [GitHub Releases](https://github.com/andreassag/gbars/releases).
- **Python (`uv` or `pip`):**
  ```bash
  uv add "gbars[biopython]"   # or: pip install "gbars[biopython]"
  ```
- **From source (Cargo):**
  ```bash
  cargo install --path crates/gbars-cli
  ```

---

## Quickstart

### CLI

```bash
# Compress & decompress losslessly (also accepts .gz and '-' stdio; pass -k to keep inputs)
gbars compress -k NC_000913.3.gb -o ecoli.gbp
gbars decompress -k ecoli.gbp -o NC_000913.3.out.gb

# Slice a 1-based inclusive region or query a gene without full decompression
gbars view ecoli.gbp --region NC_000913:1000-5000 --format embl
gbars view ecoli.gbp --feature CDS --gene rpoB --fasta --translate

# Validate against INSDC v11.4 / GenBank 274.0 / EMBL 143
gbars validate NC_000913.3.gb

# Generate shell completions (bash, zsh, fish, elvish, powershell)
gbars completions bash > ~/.local/share/bash-completion/completions/gbars
```

### Python

```python
import gbars

gbars.compress("NC_000913.3.gb", "ecoli.gbp")

with gbars.open("ecoli.gbp") as arch:
    region = arch.fetch("NC_000913", 1000, 5000)
    rpob = arch.query(feature="CDS", gene="rpoB")[0]
    print(rpob.location, rpob.translate()[:30])
    seq_record = region.to_biopython()  # optional Biopython adapter
```

---

## INSDC Compatibility

`gbars` is implemented against the current public INSDC specifications:

| Specification | Version / Release | Link |
|---|---|---|
| **INSDC Feature Table Definition** | **v11.4** (April 2026; backward-compatible with v11.3) | <https://www.insdc.org/submitting-standards/feature-table/> |
| **NCBI-GenBank Flat File Release Notes** | **Release 274.0** (October 15, 2026) | <https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt> |
| **EMBL-EBI ENA User Manual** | **Release 143** (March 2020 — latest published release) | <https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt> |
| **NCBI Genetic Codes (`gc.prt`)** | **Version 4.6** (tables 1–33) | <https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt> |

- **Same-format round-trip (`decompress`):** 100% bit-for-bit identical via structured AST + per-section encode-verify-fallback safety net (`gbars info` reports any fallback counts).
- **Cross-format conversion (`view --format genbank|embl`):** Exact semantic mapping of the shared INSDC Feature Table, locations, qualifiers, and sequences, plus documented GenBank ↔ EMBL header correspondence (with `stderr` warnings for unmapped fields).
- See the full **[INSDC Compatibility & Validation Guide](https://andreassag.github.io/gbars/insdc-compatibility/)** for complete keyword/line-code conformance tables and `gbars validate` rules.

---

## Documentation, Development & Citation

- **Full Documentation:** <https://andreassag.github.io/gbars/> (CLI reference, Python API, `.gbp` spec, INSDC conformance, and Rust `rustdoc`)
- **Development (`Makefile`):** Run `make setup` to install Python deps + pre-commit hooks, `make check` for all linters/tests, `make coverage` for Rust + Python coverage, and `make docs-serve` to preview the documentation locally.
- **Citation:** See [CITATION.cff](CITATION.cff) or use GitHub's *"Cite this repository"* button.
- **License:** Dual licensed under [MIT](LICENSE-MIT) and [Apache-2.0](LICENSE-APACHE).
