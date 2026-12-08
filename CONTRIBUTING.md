# Contributing to `gbars`

Thank you for your interest in contributing to `gbars`!

## Development Setup

1. Clone the repository and install Python dependencies (`dev` + `docs` groups) and git hooks:

   ```bash
   git clone https://github.com/andreassag/gbars.git
   cd gbars
   make setup
   ```

2. Optionally download the public INSDC spec documents and large real-world test fixtures (*E. coli* K-12, 38-contig RefSeq WGS):

   ```bash
   make specs
   make fixtures
   ```

## Common Workflows (`Makefile`)

| Command | Description |
|---|---|
| `make build` | Build release Rust workspace & install editable Python extension |
| `make test` | Run Rust unit/property/CLI tests and Python `pytest` suite |
| `make lint` | Run `cargo fmt --check`, `cargo clippy -- -D warnings`, `ruff`, and `mypy` |
| `make audit` | Run `cargo deny check --offline` (licenses & RustSec advisories) |
| `make coverage` | Generate Rust (`cargo-llvm-cov`) and Python (`pytest-cov`) coverage reports |
| `make docs` | Build MkDocs Material site + `cargo doc` into `site/` |
| `make docs-serve` | Preview docs locally at `http://127.0.0.1:8000` |

## INSDC Policy

`gbars` is a implementation derived exclusively from public INSDC, NCBI GenBank (`gbrel.txt`), EMBL-EBI (`usrman.txt`), and NCBI `gc.prt` specifications. Do not copy code from GPL-licensed parsers or proprietary implementations.

All contributions must preserve the **bit-for-bit lossless round-trip invariant** on same-format compression and decompression.
