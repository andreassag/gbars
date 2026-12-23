# Contributing to `gbars`

Thank you for your interest in contributing to `gbars`!

## Prerequisites

- A recent [Rust toolchain](https://rustup.rs/)
- [`uv`](https://docs.astral.sh/uv/) (manages Python environments, dev tools, and doc dependencies)
- Optional: `cargo-deny` (for `make check`) and `cargo-llvm-cov` (for Rust coverage reports)

## Development Setup

1. Clone the repository and install Python dependencies and git hooks:

   ```bash
   git clone https://github.com/andreassag/gbars.git
   cd gbars
   make setup
   ```

2. Optionally download the public INSDC specification files and large real-world test fixtures (*E. coli* K-12, 38-contig RefSeq WGS, and more):

   ```bash
   ./scripts/fetch_specs.sh
   ./scripts/fetch_fixtures.sh
   ```

## Common Commands (`Makefile`)

| Command | Description |
|---|---|
| `make setup` | Install Python dev/docs dependencies and git pre-commit/pre-push hooks |
| `make build` | Build release Rust binaries (`gbars-core`, `gbars-cli`) and install the editable Python extension |
| `make fmt` | Format Rust and Python source files |
| `make lint` | Check formatting, `clippy` (warnings as errors), `ruff`, and `mypy` |
| `make test` | Run Rust unit/property/CLI tests and the Python `pytest` suite |
| `make check` | Run `lint`, `test`, and `cargo deny --offline check` |
| `make docs` | Build the MkDocs site and Rust API docs into `site/` |
| `make clean` | Remove build, coverage, and docs artifacts |

## Additional Useful Commands

- **Preview docs locally:** `uv run --group docs mkdocs serve` (opens at `http://127.0.0.1:8000`)
- **Coverage reports (also checked in CI):**
  ```bash
  cargo llvm-cov --workspace --exclude gbars-py --fail-under-lines 80 --lcov --output-path coverage/rust.lcov
  uv run pytest --cov=gbars --cov-fail-under=80 --cov-report=term-missing
  ```
- **Benchmarks:** `uv run python scripts/benchmark.py`

## Standards & Lossless Guarantee

`gbars` is an implementation derived solely from public INSDC, NCBI GenBank (`gbrel.txt`), EMBL-EBI (`usrman.txt`), NCBI `gc.prt`, and UniProt flat-file specifications. Do not copy code from GPL-licensed parsers or proprietary implementations.

All contributions must preserve exact byte-for-byte round-trip reconstruction when compressing and decompressing in the same format.

## License

This project carry a dual licensed under [MIT](LICENSE-MIT) and [Apache-2.0](LICENSE-APACHE). Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in the work by you, as defined in the Apache-2.0 license, shall be dual licensed as above, without any additional terms or conditions.
