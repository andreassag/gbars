# gbars

**Lossless GenBank and EMBL archive compressor with random-access slicing and Python bindings.**

`gbars` (`.gbp` format) is a 100% Rust engine and Python package (`PyO3` / `abi3-py310`) built directly from public INSDC specifications. It exploits biological and syntactic redundancy in GenBank (`.gb`/`.gbk`/`.gbff`) and EMBL (`.embl`) flat files to achieve **6x–8.5x compression** (over **2x smaller than `gzip -6`** and **~1.7x smaller than `xz -9`**) while guaranteeing **100% bit-for-bit lossless round-trip reconstruction** verified by `XXH3-128` checksums.

## Highlights

- **Bit-for-Bit Lossless:** Reproduces exact original bytes—including CRLF line endings, missing trailing newlines, release-file preambles, non-UTF-8 bytes, and formatting quirks.
- **Stream-Segregated Domain Codecs:** 2-bit ACGT packing + sparse IUPAC/case runs, CDS `/translation` elision via NCBI `gc.prt` tables 1–33 (100% of *E. coli* K-12's 4,300 CDSs elide to 18 bytes), prefix+counter ID deltas, and typed `zstd` streams (default level **19**).
- **Sub-100ms Random Access:** Footer index maps accessions, versions, locus names, genomic intervals, and qualifiers (`/gene`, `/locus_tag`, `/protein_id`, `/old_locus_tag`, `/gene_synonym`, `/db_xref`, `/product`, plus custom `--index-qualifier`s). Sequences `> 1 Mbp` are chunked into 1 Mbp blocks so region slices decode only overlapping chunks.
- **INSDC Native:** Built against **INSDC Feature Table Definition v11.4**, **NCBI-GenBank Release 274.0**, and **EMBL-EBI User Manual Release 143**, with built-in `gbars validate` and `GenBank ↔ EMBL` conversion.

## Next Steps

- [Quickstart](quickstart.md) — Install `gbars` and run your first compression & random-access query.
- [CLI Reference](cli.md) — Full command and flag documentation.
- [Python API](python-api.md) — Zero-overhead Rust-backed Python objects and Biopython adapter.
- [INSDC Compatibility](insdc-compatibility.md) — Full conformance tables and validation rules.
