# INSDC Compatibility

`gbars` is an implementation built directly against the current public INSDC, NCBI GenBank, and EMBL-EBI ENA specifications.

| Specification | Version / Release | Source |
|---|---|---|
| **INSDC Feature Table Definition** | **Version 11.4** (April 2026; backward-compatible with v11.3) | <https://www.insdc.org/submitting-standards/feature-table/> |
| **NCBI-GenBank Flat File Release Notes** | **Release 274.0** (October 15, 2026) | <https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt> |
| **EMBL-EBI ENA User Manual** | **Release 143** (March 2020 — latest published release) | <https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt> |
| **NCBI Genetic Codes (`gc.prt`)** | **Version 4.6** (tables 1–33) | <https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt> |

`gbars` also supports **NCBI GenPept** protein records (`.gp`, `.gpff`) and **UniProt** flat files (`.dat`).

---

## Exact Restore vs. Format Conversion

- **Same-format decompression (`gbars decompress`, or `gbars view` without changing `--format`):** Always returns the **exact original uncompressed bytes**, verified by checksums. Gzipped inputs (`.gb.gz`, `.embl.gz`) are unpacked automatically and restored as uncompressed flat files. CRLF line endings and missing trailing newlines are preserved. If any section uses unusual formatting, `gbars` stores that section verbatim and counts it under `Fallbacks` in `gbars info`.
- **Cross-format conversion (`gbars view --format ...` / `Record.to_embl()` / `Record.to_genbank()`):** Sequences, feature tables, locations, and qualifiers carry over cleanly. Header fields follow the mapping below; any field without a direct equivalent triggers a warning on `stderr` so `stdout` stays clean.

---

## Supported Keywords, Line Codes & Syntax

=== "GenBank keywords"

    Reference: `gbrel.txt` §3.4.

    | Keyword | Supported | Lossless | Notes |
    |---|---|---|---|
    | `LOCUS` | Yes | Yes | Handles modern long locus names; standard output aligns to columns 1–79 |
    | `DEFINITION` | Yes | Yes | Preserves multi-line continuation |
    | `ACCESSION` | Yes | Yes | Primary and secondary accessions are searchable |
    | `VERSION` | Yes | Yes | `ACC.V` format is searchable |
    | `DBLINK` | Yes | Yes | `BioProject`, `BioSample`, `SRA`, `Assembly` |
    | `KEYWORDS` | Yes | Yes | Includes `.` placeholder |
    | `SEGMENT` | Yes | Yes | Dropped with a warning when converting GenBank → EMBL |
    | `SOURCE` / `  ORGANISM` | Yes | Yes | Species, common name, and lineage; shared across records to save space |
    | `REFERENCE` (`AUTHORS`, `CONSRTM`, `TITLE`, `JOURNAL`, `PUBMED`, `REMARK`) | Yes | Yes | Shared across multi-record files to save space |
    | `COMMENT` | Yes | Yes | Multi-line comments preserved; slicing adds a provenance note |
    | `PRIMARY` | Yes | Yes | Mapped to `AH`/`AS` in EMBL |
    | `FEATURES` | Yes | Yes | Built-in list of 52 INSDC v11.4 keys and 102 qualifiers; custom keys also work |
    | `BASE COUNT` | Yes | Yes | Recomputed when slicing; dropped with a warning when converting GenBank → EMBL |
    | `CONTIG` | Yes | Yes | Supports assembly records without `ORIGIN` and `gap(N)` / `gap(unkN)` |
    | `ORIGIN` | Yes | Yes | Unusual spacing or characters fall back to verbatim storage |
    | `//` | Yes | Yes | Missing final newline is preserved |

=== "EMBL line codes"

    Reference: `usrman.txt` §3.4.

    | Line code | Supported | Lossless | Notes |
    |---|---|---|---|
    | `ID` | Yes | Yes | Semicolon-delimited (`accession; SV; topology; moltype; class; division; length BP.`) |
    | `AC` | Yes | Yes | Primary and secondary accessions are searchable |
    | `PR`, `DR` | Yes | Yes | Mapped to/from GenBank `DBLINK` where equivalent |
    | `DT` | Yes | Yes | Created and last-updated dates preserved |
    | `DE`, `KW` | Yes | Yes | Multi-line continuation preserved |
    | `OS`, `OC`, `OG` | Yes | Yes | Shared across records; `OG` is dropped with a warning when converting EMBL → GenBank |
    | `RN`, `RC`, `RP`, `RX`, `RG`, `RA`, `RT`, `RL` | Yes | Yes | Shared across multi-record files |
    | `CC`, `AH`, `AS` | Yes | Yes | Preserved verbatim |
    | `FH`, `FT` | Yes | Yes | Uses the shared INSDC Feature Table v11.4 representation |
    | `CO` | Yes | Yes | Contig/CON assembly instructions |
    | `SQ` | Yes | Yes | Base counts (`A; C; G; T; other;`) checked by `validate` and recomputed on slice/convert |
    | `XX`, `//` | Yes | Yes | Exact spacer and terminator lines preserved |

=== "GenPept & UniProt"

    - **GenPept (`.gp`, `.gpff`):** Parsed and stored losslessly as GenBank-style protein records (`aa` unit), with GenPept feature-key checks in `gbars validate`.
    - **UniProt (`.dat`):** Parsed and stored losslessly with `FT` features and `SQ` protein sequence sections, plus `ID`-line checking in `gbars validate`.

=== "Locations & qualifiers"

    - **Location operators (INSDC v11.4 §3.4):** single positions (`pos`), ranges (`start..end`), partial bounds (`<start..>end`), between-base sites (`left^right`), one-of ranges (`start.end`), remote references (`ACC.V:loc`), `complement(...)`, `join(...)`, `order(...)`, and `gap(N)` / `gap(unkN)`.
    - **Qualifier value styles (INSDC v11.4 §3.3):** quoted text (`"..."` with `""` escaped quotes and multi-line wrapping), unquoted values (such as `/transl_table=11`, `/codon_start=1`, `/transl_except=(...)`), and value-less flags (such as `/pseudo`, `/ribosomal_slippage`, `/trans_splicing`).

---

## GenBank ↔ EMBL Conversion

| GenBank | EMBL | Notes |
|---|---|---|
| `LOCUS` | `ID` | Length, topology, molecule type, division, and data class are mapped |
| `ACCESSION` | `AC` | Semicolon-delimited in EMBL |
| `VERSION` | `SV` in `ID` | Sequence version preserved |
| `DEFINITION` | `DE` | Re-wrapped to standard line width |
| `KEYWORDS` | `KW` | `.` placeholder preserved |
| `SOURCE` / `ORGANISM` | `OS` / `OC` | Common name and lineage |
| `REFERENCE`..`REMARK` | `RN`..`RC` | Authors, consortium, title, journal, PubMed |
| `COMMENT` | `CC` | Re-wrapped |
| `DBLINK` | `PR` / `DR` | `BioProject`, `BioSample`, `SRA`, `Assembly` |
| `CONTIG` | `CO` | Assembly gap/join instructions |
| `SEGMENT`, `BASE COUNT` | *(dropped)* | Prints a warning on `stderr` |
| *(synthesized)* | `DT` | Created from the `LOCUS` date with a warning |
| *(source `/organelle`)* | `OG` | `OG` is dropped when converting EMBL → GenBank with a warning |

---

## Validation Rules

Run `gbars validate <FILE>...` (or `gbars validate --json <FILE>...` for structured output).

- **Errors** cause `gbars validate` to exit with status **`1`**.
- **Warnings** are reported for awareness and still exit with status **`0`**.

| Rule ID | Severity | What it checks | Reference |
|---|---|---|---|
| `REC000` | Error | No GenBank (`LOCUS`), EMBL (`ID`), or UniProt (`ID`) records found | `gbrel §3.4 / usrman §3.1` |
| `REC001` | Error | Missing `//` record terminator | `gbrel §3.4 / usrman §3.4.14` |
| `GB001` / `EMBL001` | Warning | Line exceeds 79 (GenBank) or 80 (EMBL / UniProt) characters | `gbrel §3.4.1 / usrman §3.2` |
| `GB002` / `EMBL002` | Error | Malformed `LOCUS`/`ID` line or invalid topology (`linear`/`circular`) | `gbrel §3.4.4 / usrman §3.4.1` |
| `GB003` | Warning | Non-standard `LOCUS` date format (expected `DD-MMM-YYYY`) | `gbrel §3.4.4` |
| `FT001` / `FT002` | Warning | Unknown feature key or non-standard qualifier | `FT v11.4 §7.2 / §7.3` |
| `FT003` | Warning | Qualifier uses wrong style (quoted vs. unquoted vs. flag without value) | `FT v11.4 §3.3 / §7.3` |
| `FT004` | Warning | Missing `source` feature, or `source` missing `/organism` or `/mol_type` | `FT v11.4 §7.2` |
| `FT005` | Error | Feature coordinates fall outside the sequence bounds (`1..length`) | `FT v11.4 §3.4` |
| `SEQ001` | Error | Actual sequence length does not match the declared `LOCUS`/`ID` length | `gbrel §3.4.4 / usrman §3.4.13` |
| `SEQ002` | Warning | EMBL `SQ` base counts do not match the actual sequence | `usrman §3.4.13` |
| `GP001` / `GP002` | Warning | Unknown GenPept feature key, or `Protein` feature missing `/product` | `NCBI GenPept` |
| `UP001` | Error | Malformed or missing UniProt `.dat` `ID` line | `UniProtKB flat file manual` |
