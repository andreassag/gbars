# `.gbp` Binary Archive Format Specification (v1 — Unstable Pre-1.0)

> **Stability note:** The `.gbp` `v1` binary layout is currently **unstable** while codecs and indexing continue to be optimized ahead of `1.0.0`. No backward compatibility is guaranteed between `0.x` releases.

`gbars` stores one or more GenBank (`.gb`/`.gbk`/`.gbff`) or EMBL (`.embl`) flat files in a random-access, block-compressed `.gbp` container.

## 1. File Layout

```mermaid
flowchart LR
    H["Header (8B): GBP1 v1"] --> B0["GBLK 0 (RecordBatch)"]
    B0 --> B1["GBLK 1..N (RecordBatch / SeqChunk)"]
    B1 --> D["Global Dictionary (zstd)"]
    D --> M["Manifest + suffix + XXH3-128 (zstd)"]
    M --> I["Structural Index (zstd)"]
    I --> Q["Optional Lazy Query Index (zstd)"]
    Q --> F["Fixed Footer (68B): offsets + GBPF"]
```

All multi-byte fixed integers are **little-endian**. Variable-length integers use unsigned LEB128 (`uvarint`) or ZigZag + LEB128 (`svarint`).

## 2. Data Blocks (`GBLK`)

Records with sequence length `<= 1,000,000` residues are packed into `RecordBatch` blocks targeting ~2 MB encoded bytes. Records with `> 1,000,000` residues emit a `RecordBatch` block for metadata/features followed by `SeqChunk` blocks of `1,000,000` residues each.

For multi-record batches (`>= 2` nucleotide inline sequences totaling `>= 8,192` bases), the encoder runs a fast `zstd` level-1 sample probe comparing 2-bit packed DNA against byte-aligned residues (`is_raw = true`), automatically selecting byte-aligned encoding when homologous cohorts compress at least 10% smaller (preserving LZ77 alignment across `len % 4 != 0` indels).

Each block begins with:

- `magic`: `b"GBLK"` (4 bytes)
- `kind`: `u8` (`0` = `RecordBatch`, `1` = `SeqChunk`)
- `raw_xxh3_64`: `u64` (XXH3-64 checksum over `(stream_id || raw_stream_bytes)` for all non-empty streams)
- `stream_count`: `uvarint`
- `stream_directory`: `stream_count` entries of `(stream_id: u8, codec: u8 [0=Raw, 1=Zstd], raw_len: uvarint, comp_len: uvarint)`
- `payloads`: concatenated compressed stream payloads in directory order.

### Stream IDs

| ID | Name | Contents |
|---:|---|---|
| 1 | `headers` | Record count, format, header paragraph refs/inline data, `FEATURES`/`FH` header lines, mid-lines, terminator, section flags |
| 2 | `feat_keys` | Feature count, dictionary-encoded feature key IDs (ASCII-sorted INSDC v11.4 seeds), qualifier counts |
| 3 | `locations` | Columnar `[tags \| delta_starts \| lengths \| literals]` with `SameRange` (tag `5`) and `SameLiteral` (tag `6`) for consecutive identical coordinates |
| 4 | `qual_keys` | Dictionary-encoded qualifier name IDs (ASCII-sorted INSDC v11.4 seeds) and value/quoting flags |
| 5 | `translations` | `/translation` elision tags: `0` = Exact match, `1` = `<= 8` substitutions, `2` = Literal |
| 6 | `ids` | Prefix + zero-padded counter delta encoding for `/locus_tag`, `/old_locus_tag`, `/protein_id` |
| 7 | `q_db_xref` | `/db_xref` values partitioned by `<DB>:` prefix with trailing-integer `svarint` delta coding and 16-entry MRU ring |
| 8 | `q_values` | All other string qualifier values grouped per `qual_key_id`, `0x00`-delimited (`0x1F` escape for bytes `<= 0x1F`), with 16-entry MRU ring (`0x01..=0x10`) |
| 9 | `layouts` | Wrapping layout mode (`0`=canonical 58, `1`=canonical 59, `2`=explicit lengths, `3`=raw segments) |
| 10 | `seq_packed` | 2-bit packed ACGT (`A=0, C=1, G=2, T=3`, 4 bases/byte LSB-first) or raw byte-aligned / protein residues |
| 11 | `seq_side` | Sequence header tag, length, default case, sparse non-ACGT IUPAC runs, sparse case-flip runs |
| 12 | `fallback` | Verbatim raw bytes for any section that did not round-trip identically |

## 3. Footer Sections & Fixed Footer (68 bytes at EOF)

- **Manifest:** stores per-file metadata including `suffix: Option<String>` (original extension without leading dot, `Some("")` for no/numeric extension, or `None` for `stdin`), enabling rename-safe extension restoration (`file1.gbk` → `file1.gbp` → renamed `file2.gbp` → `file2.gbk`).
- **Structural Index (eagerly loaded on open):** stores `index_mode`, block `(offset, len)` directory, record metadata, external `SeqChunk` descriptors, and `indexed_qualifiers`.
- **Query Index (lazily loaded on `Archive::query()`):** omitted (`qindex_len = 0`) when `index_mode = none` or for single-record, single-block archives; otherwise stores sorted delta-coded 64-bit `XXH3(qual_name\0value)` hash postings → delta-coded `record_id`s, plus a 512-byte (4096-bit) lowercase trigram Bloom filter per `RecordBatch` block for `/product` substring pruning.

Fixed footer layout (68 bytes at EOF):

- `dict_offset`: `u64`
- `dict_len`: `u64`
- `manifest_offset`: `u64`
- `manifest_len`: `u64`
- `index_offset`: `u64`
- `index_len`: `u64`
- `qindex_offset`: `u64`
- `qindex_len`: `u64`
- `magic`: `b"GBPF"` (4 bytes)
