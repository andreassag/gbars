# Changelog

All notable changes to `gbars` are recorded in [CHANGELOG.md](https://github.com/andreassag/gbars/blob/main/CHANGELOG.md).

## 0.1.0 (2026-12-08)

- Initial release of `gbars` Rust core, CLI, and Python (`abi3-py310`) bindings, dual-licensed under `MIT` and `Apache-2.0`.
- Bit-for-bit lossless `.gbp` archive format with 6x–8.5x compression and sub-100ms random-access slicing/queries.
- Full INSDC Feature Table v11.4, GenBank Release 274.0, and EMBL Release 143 compatibility + `gbars validate` and `GenBank ↔ EMBL` conversion.
- CLI (`compress`, `decompress`, `view`, `info`, `validate`, `completions`) with optional `-o`/`--output` (`.gbp`/`.gbk` defaults), `-k`/`--keep` flag, and comprehensive automated integration tests.
- Multi-OS release pipelines, CI (`main` and `develop`), Dependabot auto-merge, CodeQL (`rust`, `python`, `actions`), and workflow keepalive automation.
