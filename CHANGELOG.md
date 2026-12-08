# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-08

### Added

- INSDC GenBank (Release 274.0) and EMBL (Release 143) lossless parsers and serializers with Feature Table v11.4 AST.
- Stream-segregated `.gbp` v1 container with 2-bit DNA + sparse IUPAC/case runs, CDS `/translation` elision via NCBI `gc.prt` (tables 1–33), prefix+counter ID deltas, typed `zstd` streams (default level 19), `rayon` parallel block compression, and `XXH3-128` verification.
- Per-section encode-verify-fallback safety net guaranteeing 100% lossless round-trip on arbitrary inputs, CRLF files, missing final newlines, `.gz` inputs, and multi-file archives.
- Footer index & 1 Mbp `SeqChunk` splitting for random-access `fetch`, `fetch_record`, `view --region` (including circular origin wrap-around), and qualifier queries (`/gene`, `/locus_tag`, `/protein_id`, `/old_locus_tag`, `/gene_synonym`, `/db_xref`, `/product`, plus `--index-qualifier`).
- `GenBank ↔ EMBL` cross-format conversion and `gbars validate` conformance checker.
- CLI (`compress`, `decompress`, `view`, `info`, `validate`, `completions`) with optional `-o`/`--output` (defaulting to `.gbp` on compress and `.gbk` on decompress), `-k`/`--keep` input preservation (removing source files by default after success), `--level` (`1–22`) range validation, `view` flag conflict validation, and native-format `--features-only` output.
- Python bindings (`PyO3` `abi3-py310`, `.pyi` stubs, `py.typed`, lazy `to_biopython()` adapter).
- Comprehensive Rust (`gbars-core`, `proptest`, and 13 `gbars-cli` integration tests) and Python (`pytest`) test suites, `cargo-fuzz` targets, MkDocs Material + `rustdoc` documentation site, `Makefile`, `.editorconfig`, `cargo-deny` audit, and `pre-commit` hooks.
- GitHub Actions CI (`main` and `develop`), multi-OS tag release pipelines, multi-branch Dependabot config (`main` and `develop`) with automated PR auto-merge, CodeQL security analysis (`rust`, `python`, `actions`), and scheduled workflow keepalive automation (`scripts/keepalive.sh`).
- Dual licensing under `MIT` (`LICENSE-MIT`) and `Apache-2.0` (`LICENSE-APACHE`).
