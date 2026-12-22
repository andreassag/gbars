# gbars

**Store GenBank, EMBL, and UniProt sequence files in much smaller archives — and slice or search them without unpacking the whole file.**

`gbars` is a command-line tool and Python library (Python 3.10+) for working with annotated sequence flat files. It saves them in the `.gbp` archive format, producing files that are typically **7.8x–9.0x smaller than raw text** (**2.2x–2.6x smaller than `gzip -6`**) and up to **168x smaller** on sets of closely related viral genomes.

When you decompress an archive, you get back the exact original file, byte for byte. When you only need one region, gene, or export format, you can read it straight from the archive in tens of milliseconds.

## What You Can Do

- **Compress and restore losslessly:** Keeps every original byte intact — including CRLF line endings, missing trailing newlines, extra text before records, non-UTF-8 characters, and original file extensions (even if you rename the `.gbp` file).
- **Query and slice without full decompression:** Pull out a genomic coordinate range (`ACC:START-END`) or search by `/gene`, `/locus_tag`, `/protein_id`, `/old_locus_tag`, `/gene_synonym`, `/db_xref`, `/product`, organism, taxonomy, or custom qualifiers.
- **Convert to common formats:** Export records or slices as GenBank, EMBL, UniProt, GFF3, GTF, BED, FASTA, JSON, or JSONL.
- **Check files and archives:** Validate flat files against INSDC, GenBank, EMBL, GenPept, and UniProt rules with `gbars validate`, and verify archive integrity with `gbars test`.
- **Manage multi-file archives:** Bundle multiple files together, merge archives, append new files, or repack with different settings.

## Supported Formats

| Role | Formats |
|---|---|
| **Input (compression & validation)** | GenBank (`.gb`, `.gbk`, `.gbff`, `.gbf`, `.genbank`), GenPept (`.gp`, `.gpff`), EMBL (`.embl`, `.emb`, `.seq`), UniProt (`.dat`), plus gzip-compressed `.gz` versions of any of the above |
| **Output (decompression)** | Exact original uncompressed bytes |
| **Export (`view --format` / Python)** | `genbank`, `embl`, `uniprot`, `gff3`, `gtf`, `bed`, `fasta`, `json`, `jsonl` (plus optional Biopython `SeqRecord` conversion in Python) |

## Ways to Use `gbars`

| Interface | Best for | Where to look |
|---|---|---|
| **Command line (`gbars`)** | Compressing files, quick queries, shell scripts, Nextflow/Snakemake pipelines | [CLI Reference](cli.md) |
| **Python (`import gbars`)** | Data analysis, notebooks, automation, Biopython workflows | [Python API](python-api.md) |
| **C & WebAssembly** | Embedding read/decompress support in C applications or the browser | [Workflows & Integrations](integrations.md#c-and-webassembly) |
| **Rust (`gbars-core`)** | Building native Rust tools or custom readers/exporters | [Rust API](https://andreassag.github.io/gbars/rust/gbars_core/index.html) |

## At a Glance: Performance

On tested genomes (11 MB *E. coli*, 7 MB WGS assembly, 33 MB yeast), `gbars` archives are **2.2x–2.6x smaller than `gzip -6`** and **1.6x–2.0x smaller than `xz -9`**. Random-access lookups take **16.8–47.6 ms** on those same files. See [Benchmarks](benchmarks.md) for the full comparison.

## Where to Go Next

- [Quickstart](quickstart.md) — Install `gbars` and run through your first archive in a couple of minutes.
- [CLI Reference](cli.md) — Every command, flag, default, and example.
- [Python API](python-api.md) — Working with archives, records, features, and Biopython in Python.
- [Workflows & Integrations](integrations.md) — Ready-to-use templates for Nextflow, Snakemake, shell pipes, plugins, C, and WebAssembly.
- [INSDC Compatibility](insdc-compatibility.md) — Standards supported, format conversion mapping, and validation rules.
- [File Format (`.gbp`)](format.md) — Plain-language overview plus the technical specification of `.gbp` archives.
