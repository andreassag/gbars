# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0] - 2026-12-18

### Added

- Rename-safe extension preservation via `FileEntry::suffix` (`file1.gbk` → `file1.gbp` → renamed `file2.gbp` → `file2.gbk`, `.gb.gz` → `.gbp` → `.gb`, numeric/missing extensions append `.gbp` and restore verbatim, `stdin` imputes `.gbk`/`.embl`).
- Independent multi-file `gbars compress a.gb b.embl` and `gbars decompress a.gbp b.gbp` workflows alongside `-o bundle.gbp` bundling.
- Core `gzip`/`xz`-aligned CLI safety and concurrency flags: `-c`/`--stdout` (implies `--keep`), `-f`/`--force` (overwrite and terminal binary output guards), `gbars test` streaming checksum verifier, `-T`/`--threads <N>` (`GBARS_THREADS`), and `--index-mode <compact|none>` / `--no-index`.
- Atomic sibling temp-file write and rename before removing inputs on both compression and decompression.
- Python API additions: `threads` and `index_mode` on `gbars.compress`, `threads` on `gbars.decompress`, and `Archive.verify(threads=0)`.

### Changed

- **Unstable `.gbp` v1 format optimization** (no backward compatibility with `v0.1.0-rc` archives):
  - Split structural index from lazy `OnceLock<QueryIndex>` (68-byte fixed footer); removed dead `feature_intervals` table and `BlockLocation::kind`; compact mode omits query postings on single-record, single-block archives and stores delta-coded 64-bit `XXH3` hash postings + 512 B/block trigram Bloom filters on multi-record/multi-block archives.
  - Upgraded `StreamId::Locations` to columnar `[tags | delta_starts | lengths | literals]` with `SameRange`/`SameLiteral` tags.
  - Consolidated string qualifiers into per-`qual_key_id` NUL-delimited (`0x1F`-escaped) streams with a 16-entry MRU ring (`StreamId::QualValues`), plus `<DB>:` prefix-partitioned trailing-integer delta + ring-16 encoding for `/db_xref` (`StreamId::QualDbXref`).
  - Added adaptive multi-record sequence encoding probe (automatically choosing byte-aligned residues for homologous cohorts to avoid 2-bit phase shifts across indels).
  - Accelerated decompression with a 256-entry 2-bit DNA LUT, stack base-10 integer formatting and 10-byte chunk copies in sequence writers, zero-copy `Cow` exon slicing, scoped `rayon` parallel block/chunk decoding, and streaming `Xxh3` verification (`zstd::stream::decode_all` replaces hardcoded 64/128 MB bulk over-allocations).
  - Consolidated GenBank/EMBL parsers, writers, `SQ` header formatting, topology checks, and archive extraction helpers; removed dead code and internal `_zstd_*` exports from `gbars.__all__`.

### Fixed

- Preserved deferred substitution diffs (`tag == 1`) during `Archive::query()` so CDS `/translation` values with non-standard substitutions are reconstructed accurately instead of returning un-substituted genetic-code peptides.
- Fixed windowed `fetch` on external `> 1 Mbp` `SeqChunk` records to share a single chunk cache, avoid full-chromosome `vec![b'n'; total_len]` allocation, and preserve declared `LOCUS`/`ID` length for `source` clamping and circular wrap-around.
- Sorted `INSDC_FEATURE_KEYS` and `INSDC_QUALIFIERS` in strict ASCII byte order so binary search lookup works without falling through to linear scan.
- Fixed `BatchBuilder::approx_bytes` to account for actual encoded feature/qualifier bytes.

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
