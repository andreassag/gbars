# File Format (`.gbp`)

You do not need to know the `.gbp` format internals to use `gbars`. This page starts with a plain-language overview, followed by the technical specification for developers who need to inspect or implement `.gbp` files.

!!! warning "Pre-1.0 format stability"
    The `.gbp` `v1` format is currently **unstable** while compression and indexing continue to improve ahead of `1.0.0`. Compatibility between `0.x` releases is not guaranteed.

---

## How It Works (Overview)

General-purpose compressors like `gzip` treat a GenBank or EMBL file as one long stream of plain text. `gbars` instead splits each record into logical parts and compresses each part in the way that suits it best:

- **DNA and protein sequences** are packed tightly (using 2-bit ACGT packing with sparse lowercase and `N`/IUPAC run tracking, self-contained `DNA-LZ` matching with an optional 2 Mbp repeat dictionary on large genomes, byte-aligned storage when closely related batches compress better that way, or 5-bit packing for proteins).
- **Standard protein translations** (`/translation=...`) are omitted whenever they match the NCBI genetic code table — storing only the few differences, if any.
- **Repeated metadata** (like organism lineage, references, feature keys, and qualifier names) is stored once and referenced by short IDs.
- **Locations and identifiers** (like `/locus_tag` and `/protein_id`) are stored as compact differences from the previous entry.
- **Unusual sections** that don't fit cleanly are saved verbatim as a fallback, so restoring the original file is always exact.
- **A footer index** stores where each record, 1 Mbp sequence chunk, and searchable qualifier lives — letting `gbars view` and `arch.fetch()` jump straight to the bytes they need without decompressing the entire archive.
- **Checksums** protect every block, stream, footer directory, and restored file against corruption.

---

## File Layout

```mermaid
flowchart LR
    H["Header (16B): GBP1 v1 + flags"] --> B0["Data Block 0 (GBLK)"]
    B0 --> B1["Data Blocks 1..N (RecordBatch / SeqChunk)"]
    B1 --> Q["Optional Indexes & Extensions (0x0004–0x0007, 0x8000+)"]
    Q --> D["Global Dictionary (0x0001)"]
    D --> M["Manifest & Checksums (0x0002)"]
    M --> I["Structural Index (0x0003)"]
    I --> SD["Section Directory (checksummed)"]
    SD --> F["Fixed Trailer (32B): GBPF"]
```

All fixed multi-byte integers are **little-endian**. Variable-length integers use unsigned LEB128 (`uvarint`) or ZigZag + LEB128 (`svarint`).

---

## Technical Specification

=== "Header & trailer"

    **File header (16 bytes at offset 0):**

    | Field | Type | Description |
    |---|---|---|
    | `magic` | `[u8; 4]` | `b"GBP1"` |
    | `version` | `u16` | Format version (`1`) |
    | `reserved` | `u16` | Reserved (`0`) |
    | `compat_flags` | `u32` | Optional features readers may safely ignore |
    | `incompat_flags` | `u32` | Required features; readers must reject unknown bits |

    **Fixed trailer (32 bytes at EOF):**

    | Field | Type | Description |
    |---|---|---|
    | `dir_offset` | `u64` | Byte offset of the TLV section directory |
    | `dir_len` | `u64` | Length in bytes of the TLV section directory |
    | `dir_xxh3_64` | `u64` | `XXH3-64` checksum of the section directory |
    | `trailer_flags` | `u32` | Reserved trailer flags |
    | `magic` | `[u8; 4]` | `b"GBPF"` |

=== "Data blocks (`GBLK`)"

    Records with sequence length `<= 1,000,000` residues are grouped into `RecordBatch` blocks targeting ~2 MB of encoded data. Records longer than `1,000,000` residues store metadata and features in a `RecordBatch` block, followed by separate `SeqChunk` blocks of `1,000,000` residues each so region queries only decode overlapping chunks.

    For multi-record batches (`>= 2` inline nucleotide sequences totaling `>= 8,192` bases), the encoder compares 2-bit packed DNA against byte-aligned bases using a fast `zstd` level-1 probe, choosing byte-aligned mode when it is at least 10% smaller (helpful for homologous cohorts with indels).

    For `SeqChunk` nucleotide chunks (`>= 16,384` bases) when `--dna-codec lz` is active (or `--dna-codec auto` with `--level >= 10`), the encoder also evaluates self-contained **`DNA-LZ`** compression over the ACGT base stream — combining intra-chunk LZ77 forward/reverse-complement matching (tolerating single-base SNPs) with an optional 2 Mbp `DNA Repeat Dictionary` (`0x0007`, built when `>= 16` sequence chunks are buffered). When `DNA-LZ` beats a fast `zstd` probe of the 2-bit packed stream, `SeqPacked` stores the `DNA-LZ` payload with `StreamCodec::Raw` (since `DNA-LZ` already `zstd`-compresses its own 2-bit literals and columnar substreams), sets `flags` bit 3 (`0x08`) in `SeqSide`, and sets `DNA_LZ_CODEC` (`1 << 3`) in `incompat_flags`. Cross-block/multi-genome reference delta coding is reserved for external `gbars-cohort` (`REF_DELTA_CODEC`, bit `17`).

    Each block starts with:

    - `magic`: `b"GBLK"` (4 bytes)
    - `kind`: `u8` (`0` = `RecordBatch`, `1` = `SeqChunk`)
    - `raw_xxh3_64`: `u64` (`XXH3-64` over `(stream_id || raw_stream_bytes)` for all non-empty streams)
    - `stream_count`: `uvarint`
    - `stream_directory`: `stream_count` entries of `(stream_id: u8, codec: u8 [0=Raw, 1=Zstd, 2=ZstdDict], raw_len: uvarint, comp_len: uvarint, raw_xxh3_32: u32)`
    - `payloads`: concatenated compressed stream payloads in directory order

=== "Streams (1–12)"

    | ID | Name | Contents |
    |---:|---|---|
    | 1 | `headers` | Record count, format, header field refs/inline data, `FEATURES`/`FH` headers, mid-lines, terminator, section flags |
    | 2 | `feat_keys` | Feature count, dictionary-encoded feature key IDs (ASCII-sorted INSDC v11.4 seeds), qualifier counts |
    | 3 | `locations` | Columnar `[tags \| delta_starts \| lengths \| literals]` with `SameRange` (tag `5`) and `SameLiteral` (tag `6`) |
    | 4 | `qual_keys` | Dictionary-encoded qualifier name IDs (ASCII-sorted INSDC v11.4 seeds) and value/quoting flags |
    | 5 | `translations` | `/translation` elision tags: `0` = exact match, `1` = `<= 8` substitutions, `2` = literal |
    | 6 | `ids` | Prefix + zero-padded counter deltas for `/locus_tag`, `/old_locus_tag`, and `/protein_id` |
    | 7 | `q_db_xref` | `/db_xref` values grouped by `<DB>:` prefix with trailing-integer `svarint` deltas and a 16-entry MRU ring |
    | 8 | `q_values` | Remaining string qualifier values grouped per `qual_key_id`, `0x00`-delimited (`0x1F` escape for bytes `<= 0x1F`), with a 16-entry MRU ring (`0x01..=0x10`) |
    | 9 | `layouts` | Line-wrapping layout mode (`0` = canonical 58, `1` = canonical 59, `2` = explicit lengths, `3` = raw segments) |
    | 10 | `seq_packed` | 2-bit packed ACGT (`A=0, C=1, G=2, T=3`, 4 bases/byte LSB-first), self-contained `DNA-LZ` payload (`DNA_LZ_CODEC`), byte-aligned DNA, or protein residues (including optional 5-bit packing) |
    | 11 | `seq_side` | Sequence header tag, length, default case, `DNA-LZ` flag (`0x08`), sparse non-ACGT IUPAC runs, sparse case-flip runs |
    | 12 | `fallback` | Verbatim raw bytes for any section that did not round-trip identically |

=== "Footer sections & flags"

    Optional sections are written before the three eager sections so metadata needed at open time stays contiguous near EOF:

    | Section ID | Name | Loading | Purpose |
    |---:|---|---|---|
    | `0x0001` | Global Dictionary | Eager | Shared header strings, references, taxonomy, and dictionary seeds |
    | `0x0002` | Manifest | Eager | File entries, original extensions (`suffix`), `XXH3-128` checksums, fallback totals |
    | `0x0003` | Structural Index | Eager | Block offsets, record entries, accession lookup map, sequence chunk locations |
    | `0x0004` | Query Index | Lazy | Compact hash postings and trigram Bloom filters (omitted for single-record, single-block archives or `--no-index`) |
    | `0x0005` | Spatial Index | Lazy | 64-feature `(min_start, max_end)` buckets per record for region queries |
    | `0x0006` | Zstd Dictionary | Lazy | Optional trained `zstd` dictionary (`--train-dict`) |
    | `0x0007` | DNA Repeat Dictionary | Lazy | Optional 2 Mbp 2-bit repeat dictionary for `DNA-LZ` |
    | `0x8000+` | Extension Sections | Lazy | Reserved ID range for plugins and extensions |

    **Core compatibility flags:**

    - `compat_flags`: `HAS_QUERY_INDEX` (`1 << 0`), `HAS_SPATIAL_INDEX` (`1 << 1`), `HAS_EXTENSIONS` (`1 << 2`)
    - `incompat_flags` (Core OSS): `ZSTD_DICT_STREAMS` (`1 << 0`), `PROTEIN_5BIT_PACKING` (`1 << 1`), `UNIPROT_FORMAT` (`1 << 2`), `DNA_LZ_CODEC` (`1 << 3`)
    - `incompat_flags` (Reserved addons `16..=23`): `BLOCK_ENCRYPTION_AEAD` (`1 << 16`, `gbars-compliance`), `REF_DELTA_CODEC` (`1 << 17`, `gbars-cohort` with extension section `0x8004` `CohortReferenceTable`)

    The TLV section directory lists `compat_flags`, `incompat_flags`, and `(id: u16, codec: u8, flags: u8, offset, comp_len, raw_len, raw_xxh3_64)` entries.
