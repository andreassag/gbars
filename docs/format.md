# `.gbp` Binary Archive Format Specification (v1)

`gbars` stores one or more GenBank (`.gb`/`.gbk`/`.gbff`) or EMBL (`.embl`) flat files in a random-access, block-compressed `.gbp` container.

## 1. File Layout

```mermaid
flowchart LR
    H["Header (8B): GBP1 v1"] --> B0["GBLK 0 (RecordBatch)"]
    B0 --> B1["GBLK 1..N (RecordBatch / SeqChunk)"]
    B1 --> D["Global Dictionary (zstd)"]
    D --> M["Manifest + XXH3-128 (zstd)"]
    M --> I["Footer Index (zstd)"]
    I --> F["Fixed Footer (52B): offsets + GBPF"]
```

All multi-byte fixed integers are **little-endian**. Variable-length integers use unsigned LEB128 (`uvarint`) or ZigZag + LEB128 (`svarint`).

## 2. Data Blocks (`GBLK`)

Records with sequence length `<= 1,000,000` residues are packed into `RecordBatch` blocks targeting ~1 MB uncompressed. Records with `> 1,000,000` residues emit a `RecordBatch` block for metadata/features followed by `SeqChunk` blocks of `1,000,000` residues each.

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
| 2 | `feat_keys` | Feature count, dictionary-encoded feature key IDs, qualifier counts |
| 3 | `locations` | Delta-encoded simple coordinates (`Range`, `Complement(Range)`, `Single`) and general location strings |
| 4 | `qual_keys` | Dictionary-encoded qualifier name IDs and value/quoting flags |
| 5 | `translations` | `/translation` elision tags: `0` = Exact match, `1` = `<= 8` substitutions, `2` = Literal |
| 6 | `ids` | Prefix + zero-padded counter delta encoding for `/locus_tag`, `/old_locus_tag`, `/protein_id` |
| 7 | `q_product` | `/product` qualifier values |
| 8 | `q_note` | `/note` qualifier values |
| 9 | `q_db_xref` | `/db_xref` qualifier values |
| 10 | `q_inference` | `/inference` qualifier values |
| 11 | `q_gene` | `/gene` and `/gene_synonym` values |
| 12 | `q_other` | All other qualifier values |
| 13 | `layouts` | Wrapping layout mode (`0`=canonical 58, `1`=canonical 59, `2`=explicit lengths, `3`=raw segments) |
| 14 | `seq_packed` | 2-bit packed ACGT (`A=0, C=1, G=2, T=3`, 4 bases/byte LSB-first) or raw residues for non-nucleotide (e.g. `aa`) |
| 15 | `seq_side` | Sequence header tag, length, default case, sparse non-ACGT IUPAC runs, sparse case-flip runs |
| 16 | `fallback` | Verbatim raw bytes for any section that did not round-trip identically |

## 3. Fixed Footer (52 bytes at EOF)

- `dict_offset`: `u64`
- `dict_len`: `u64`
- `manifest_offset`: `u64`
- `manifest_len`: `u64`
- `index_offset`: `u64`
- `index_len`: `u64`
- `magic`: `b"GBPF"` (4 bytes)
