# INSDC Compatibility

`gbars` is a implementation built directly against the current public INSDC, NCBI GenBank, and EMBL-EBI ENA specifications:

| Specification | Version / Release | Source |
|---|---|---|
| **INSDC Feature Table Definition** | **Version 11.4** (April 2026; backward-compatible with v11.3) | <https://www.insdc.org/submitting-standards/feature-table/> |
| **NCBI-GenBank Flat File Release Notes** | **Release 274.0** (October 15, 2026) | <https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt> |
| **EMBL-EBI ENA User Manual** | **Release 143** (March 2020 — latest published release) | <https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt> |
| **NCBI Genetic Codes (`gc.prt`)** | **Version 4.6** (tables 1–33) | <https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt> |

---

## 1. GenBank Keyword Conformance (`gbrel.txt` §3.4)

| Keyword | Parsed / Typed | Lossless | Notes |
|---|---|---|---|
| `LOCUS` | Yes (`LocusInfo`) | Yes | Token-parsed to support modern long locus names (`gbrel §3.4.4`); canonical output aligns to cols 1–79 |
| `DEFINITION` | Yes | Yes | Multi-line continuation preserved |
| `ACCESSION` | Yes | Yes | Primary + secondary accessions indexed |
| `VERSION` | Yes | Yes | `ACC.V` indexed |
| `DBLINK` | Yes | Yes | `BioProject`, `BioSample`, `SRA`, `Assembly` |
| `KEYWORDS` | Yes | Yes | Includes `.` placeholder |
| `SEGMENT` | Yes | Yes | Preserved losslessly; dropped with warning on GenBank → EMBL conversion |
| `SOURCE` / `  ORGANISM` | Yes | Yes | Species, common name, and semicolon-delimited lineage; deduplicated in `GlobalDict` |
| `REFERENCE` (`AUTHORS`, `CONSRTM`, `TITLE`, `JOURNAL`, `PUBMED`, `REMARK`) | Yes | Yes | Deduplicated across multi-record files in `GlobalDict` |
| `COMMENT` | Yes | Yes | Multi-line comments preserved; slice provenance appended in `view --region` |
| `PRIMARY` | Yes | Yes | Preserved losslessly; mapped to `AH`/`AS` in EMBL |
| `FEATURES` | Yes | Yes | 52 INSDC v11.4 §7.2 keys + 102 §7.3 qualifiers seeded; custom keys supported |
| `BASE COUNT` | Yes | Yes | Preserved losslessly; recomputed on slice; dropped with warning on GenBank → EMBL |
| `CONTIG` | Yes | Yes | CON records without `ORIGIN` supported; `gap(N)` / `gap(unkN)` parsed |
| `ORIGIN` | Yes | Yes | 2-bit ACGT + sparse IUPAC/case codecs; non-standard formatting falls back verbatim |
| `//` | Yes | Yes | Missing final newline preserved via per-file manifest flag |

---

## 2. EMBL Line Code Conformance (`usrman.txt` §3.4)

| Line Code | Parsed / Typed | Lossless | Notes |
|---|---|---|---|
| `ID` | Yes (`EmblIdInfo`) | Yes | Semicolon-delimited (`accession; SV; topology; moltype; class; division; length BP.`) |
| `AC` | Yes | Yes | Primary + secondary accessions indexed |
| `PR`, `DR` | Yes | Yes | Mapped to/from GenBank `DBLINK` where equivalent |
| `DT` | Yes | Yes | Created / Last updated dates preserved |
| `DE`, `KW` | Yes | Yes | Multi-line continuation preserved |
| `OS`, `OC`, `OG` | Yes | Yes | Deduplicated in `GlobalDict`; `OG` dropped with warning on EMBL → GenBank |
| `RN`, `RC`, `RP`, `RX`, `RG`, `RA`, `RT`, `RL` | Yes | Yes | Deduplicated across multi-record files |
| `CC`, `AH`, `AS` | Yes | Yes | Preserved losslessly |
| `FH`, `FT` | Yes | Yes | Shared INSDC Feature Table v11.4 AST |
| `CO` | Yes | Yes | Contig/CON assembly instructions |
| `SQ` | Yes | Yes | Base counts (`A; C; G; T; other;`) verified/recomputed on slice/convert |
| `XX`, `//` | Yes | Yes | Exact spacer and terminator lines preserved |

---

## 3. Feature Table v11.4 Location Operators & Qualifiers

- **Location Operators (§3.4):** `pos`, `start..end`, `<start..>end` (5′/3′ partial bounds), `left^right` (between-base site), `start.end` (one-of range), `ACC.V:loc` (remote accession), `complement(...)`, `join(...)`, `order(...)`, and `gap(N)` / `gap(unkN)` for `CONTIG`/`CO`.
- **Qualifier Value Forms (§3.3):** Quoted text (`"..."` with `""` escaped quotes and quote-aware line continuation), unquoted tokens (`/transl_table=11`, `/codon_start=1`, `/transl_except=(...)`), and free-standing flags (`/pseudo`, `/ribosomal_slippage`, `/trans_splicing`).

---

## 4. Lossless Guarantees vs. Cross-Format Conversion

- **Same-format decompression (`decompress` / `view` without `--format` change):** Guaranteed **100% bit-for-bit identical** to the original uncompressed input, verified by `XXH3-128`. Gzip-compressed inputs (`.gb.gz`, `.embl.gz`) are accepted transparently and restored as uncompressed flat files. CRLF line endings and missing trailing newlines are preserved via per-file flags. Any section that deviates from canonical INSDC structure falls back to verbatim storage and is reported by `gbars info`.
- **Cross-format conversion (`view --format genbank|embl` / `Record.to_genbank()` / `Record.to_embl()`):** Feature tables, locations, qualifiers, and sequences convert semantically. Header fields follow the INSDC GenBank ↔ EMBL correspondence:

| GenBank | EMBL | Notes |
|---|---|---|
| `LOCUS` | `ID` | Length, topology, moltype, division/data class mapped |
| `ACCESSION` | `AC` | Semicolon-delimited in EMBL |
| `VERSION` | `SV` in `ID` | Sequence version preserved |
| `DEFINITION` | `DE` | Wrapped to 75/67 chars |
| `KEYWORDS` | `KW` | `.` preserved |
| `SOURCE` / `ORGANISM` | `OS` / `OC` | Common name & lineage |
| `REFERENCE`..`REMARK` | `RN`..`RC` | Authors, consortium, title, journal, PubMed |
| `COMMENT` | `CC` | Wrapped |
| `DBLINK` | `PR` / `DR` | `BioProject`, `BioSample`, `SRA`, `Assembly` |
| `CONTIG` | `CO` | Assembly gap/join instructions |
| `SEGMENT`, `BASE COUNT` | *(dropped)* | Emits warning on `stderr` |
| *(synthesized)* | `DT` | Synthesized from `LOCUS` date with warning |
| *(source `/organelle`)* | `OG` | `OG` dropped on EMBL → GenBank with warning |

---

## 5. `gbars validate` Rules

| Rule ID | Severity | Description | Spec Reference |
|---|---|---|---|
| `REC000` | Error | No GenBank (`LOCUS`) or EMBL (`ID`) records found | `gbrel §3.4 / usrman §3.1` |
| `REC001` | Error | Missing `//` record terminator | `gbrel §3.4 / usrman §3.4.14` |
| `GB001` / `EMBL001` | Warning | Line exceeds 79 (GenBank) or 80 (EMBL) characters | `gbrel §3.4.1 / usrman §3.2` |
| `GB002` / `EMBL002` | Error | Malformed `LOCUS`/`ID` line or invalid topology | `gbrel §3.4.4 / usrman §3.4.1` |
| `GB003` | Warning | Non-standard `LOCUS` date (`DD-MMM-YYYY`) | `gbrel §3.4.4` |
| `FT001` / `FT002` | Warning | Unknown feature key or non-standard qualifier | `FT v11.4 §7.2 / §7.3` |
| `FT003` | Warning | Invalid qualifier value form (quoted vs unquoted vs no-value) | `FT v11.4 §3.3 / §7.3` |
| `FT004` | Warning | Missing `source` feature or missing `/organism` / `/mol_type` | `FT v11.4 §7.2` |
| `FT005` | Error | Feature location coordinates out of bounds (`1..length`) | `FT v11.4 §3.4` |
| `SEQ001` | Error | Sequence length differs from `LOCUS`/`ID` declared length | `gbrel §3.4.4 / usrman §3.4.13` |
| `SEQ002` | Warning | EMBL `SQ` base counts differ from actual sequence | `usrman §3.4.13` |
