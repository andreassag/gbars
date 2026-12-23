use clap::{CommandFactory, Parser, Subcommand, ValueEnum};
use gbars_core::codec::dna_lz::DnaCodecMode;
use gbars_core::container::index::IndexMode;
use gbars_core::container::ops::{append_to_archive, merge_archives, repack_archive};
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{ArchiveWriter, CompressOptions, temp_sibling_path};
use gbars_core::container::{DEFAULT_ZSTD_LEVEL, StreamId};
use gbars_core::format::convert::ExporterRegistry;
use gbars_core::format::export::export_feature_json;
use gbars_core::format::genbank::write_feature_lines_raw;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::io::{
    FlatFileFormat, derive_compress_output_and_suffix, derive_decompress_output_path,
    extract_insdc_suffix,
};
use gbars_core::query::{QualifierMatch, QueryFilter};
use std::collections::HashSet;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{self, BufWriter, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::process;

#[derive(Parser)]
#[command(
    name = "gbars",
    version,
    about = "Lossless GenBank & EMBL archive compressor with random-access slicing"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Clone, Copy, ValueEnum, PartialEq, Eq)]
enum FormatArg {
    Genbank,
    Embl,
    Uniprot,
    Gff3,
    Gtf,
    Bed,
    Fasta,
    Json,
    Jsonl,
}

impl FormatArg {
    fn as_str(self) -> &'static str {
        match self {
            FormatArg::Genbank => "genbank",
            FormatArg::Embl => "embl",
            FormatArg::Uniprot => "uniprot",
            FormatArg::Gff3 => "gff3",
            FormatArg::Gtf => "gtf",
            FormatArg::Bed => "bed",
            FormatArg::Fasta => "fasta",
            FormatArg::Json => "json",
            FormatArg::Jsonl => "jsonl",
        }
    }
}

#[derive(Clone, Copy, ValueEnum, Default)]
enum IndexModeArg {
    #[default]
    Compact,
    None,
}

impl From<IndexModeArg> for IndexMode {
    fn from(m: IndexModeArg) -> Self {
        match m {
            IndexModeArg::Compact => IndexMode::Compact,
            IndexModeArg::None => IndexMode::None,
        }
    }
}

#[derive(Clone, Copy, ValueEnum, Default)]
enum DnaCodecArg {
    #[default]
    Auto,
    #[value(name = "2bit")]
    TwoBit,
    Lz,
}

impl From<DnaCodecArg> for DnaCodecMode {
    fn from(m: DnaCodecArg) -> Self {
        match m {
            DnaCodecArg::Auto => DnaCodecMode::Auto,
            DnaCodecArg::TwoBit => DnaCodecMode::TwoBit,
            DnaCodecArg::Lz => DnaCodecMode::DnaLz,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Compress one or more GenBank/EMBL files (or .gz / stdin '-') into .gbp archive(s)
    Compress {
        /// Input file paths (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output .gbp archive path (bundles multiple inputs; '-' for stdout)
        #[arg(short = 'o', long = "output", conflicts_with = "stdout")]
        output: Option<String>,
        /// Write archive to stdout and keep input file(s)
        #[arg(short = 'c', long = "stdout")]
        stdout: bool,
        /// Keep input file(s) instead of removing them after compression
        #[arg(short = 'k', long = "keep")]
        keep: bool,
        /// Force overwrite of existing files or binary output to a terminal
        #[arg(short = 'f', long = "force")]
        force: bool,
        /// Zstd compression level (1-22)
        #[arg(short, long, default_value_t = DEFAULT_ZSTD_LEVEL, value_parser = clap::value_parser!(i32).range(1..=22))]
        level: i32,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
        /// Query index mode stored in the archive footer
        #[arg(long = "index-mode", value_enum, default_value_t = IndexModeArg::Compact)]
        index_mode: IndexModeArg,
        /// Omit the lazy query index (shorthand for --index-mode none)
        #[arg(long = "no-index", conflicts_with = "index_mode")]
        no_index: bool,
        /// Additional qualifier name to index in the footer (repeatable)
        #[arg(long = "index-qualifier")]
        index_qualifiers: Vec<String>,
        /// Train a zstd dictionary on stream samples for small-record archives
        #[arg(long = "train-dict")]
        train_dict: bool,
        /// DNA sequence codec (auto: 2bit for level <= 9, lz for level >= 10)
        #[arg(long = "dna-codec", value_enum, default_value_t = DnaCodecArg::Auto)]
        dna_codec: DnaCodecArg,
        /// Disable the automatic 2 Mbp DNA repeat dictionary
        #[arg(long = "no-repeat-dict")]
        no_repeat_dict: bool,
    },
    /// Decompress one or more .gbp archives back to exact original byte-for-byte files
    Decompress {
        /// Input .gbp archive path(s) (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output file, directory (for multi-file archives), or '-' for stdout
        #[arg(short = 'o', long = "output", conflicts_with = "stdout")]
        output: Option<String>,
        /// Write decompressed bytes to stdout and keep input archive(s)
        #[arg(short = 'c', long = "stdout")]
        stdout: bool,
        /// Keep input .gbp archive(s) instead of removing them after decompression
        #[arg(short = 'k', long = "keep")]
        keep: bool,
        /// Force overwrite of existing output file(s)
        #[arg(short = 'f', long = "force")]
        force: bool,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
    },
    /// Verify block and full-file XXH3 checksums of .gbp archive(s) without writing files
    Test {
        /// Input .gbp archive path(s) (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
        /// Output machine-readable JSON
        #[arg(long)]
        json: bool,
    },
    /// View records, region slices, or feature/qualifier queries without full decompression
    View {
        /// Input .gbp archive(s) (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Filter by accession, accession.version, or locus name
        #[arg(long)]
        accession: Option<String>,
        /// Genomic region ACC:START-END (1-based inclusive)
        #[arg(long, conflicts_with = "accession")]
        region: Option<String>,
        /// Filter by feature key (e.g. CDS, gene, tRNA)
        #[arg(long)]
        feature: Option<String>,
        /// Filter by exact /gene qualifier
        #[arg(long)]
        gene: Option<String>,
        /// Filter by exact /locus_tag qualifier
        #[arg(long = "locus-tag")]
        locus_tag: Option<String>,
        /// Filter by case-insensitive substring on /product
        #[arg(long)]
        product: Option<String>,
        /// Filter by organism (case-insensitive substring)
        #[arg(long)]
        organism: Option<String>,
        /// Filter by taxonomy lineage (case-insensitive substring)
        #[arg(long)]
        taxonomy: Option<String>,
        /// Filter by qualifier: NAME=VALUE (exact), NAME^PREFIX (prefix), or NAME~REGEX (regex)
        #[arg(long = "qualifier")]
        qualifiers: Vec<String>,
        /// Output only matching feature-table entries
        #[arg(long = "features-only", conflicts_with = "fasta")]
        features_only: bool,
        /// Output spliced nucleotide sequences in FASTA format
        #[arg(long)]
        fasta: bool,
        /// With --fasta, output translated protein sequences
        #[arg(long, requires = "fasta")]
        translate: bool,
        /// Convert output to target format (genbank, embl, uniprot, gff3, gtf, bed, fasta, json, jsonl)
        #[arg(long, value_enum)]
        format: Option<FormatArg>,
    },
    /// Display archive metadata, compression ratio, checksums, and fallback counts
    Info {
        /// Input .gbp archive
        input: String,
        /// Show per-stream compressed size breakdown and indexed qualifiers
        #[arg(short, long)]
        verbose: bool,
        /// Output machine-readable JSON
        #[arg(long)]
        json: bool,
    },
    /// Validate GenBank/EMBL/UniProt files against INSDC specifications
    Validate {
        /// Input flat files (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output machine-readable JSON
        #[arg(long)]
        json: bool,
    },
    /// Merge multiple .gbp archives into a single archive without recompressing compatible blocks
    Merge {
        /// Input .gbp archives to merge
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output merged .gbp archive path
        #[arg(short = 'o', long = "output")]
        output: String,
        /// Force overwrite of existing output file
        #[arg(short = 'f', long = "force")]
        force: bool,
        /// Zstd compression level (1-22)
        #[arg(short, long, default_value_t = DEFAULT_ZSTD_LEVEL, value_parser = clap::value_parser!(i32).range(1..=22))]
        level: i32,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
        /// Query index mode stored in the archive footer
        #[arg(long = "index-mode", value_enum, default_value_t = IndexModeArg::Compact)]
        index_mode: IndexModeArg,
        /// DNA sequence codec (auto: 2bit for level <= 9, lz for level >= 10)
        #[arg(long = "dna-codec", value_enum, default_value_t = DnaCodecArg::Auto)]
        dna_codec: DnaCodecArg,
        /// Disable the automatic 2 Mbp DNA repeat dictionary
        #[arg(long = "no-repeat-dict")]
        no_repeat_dict: bool,
    },
    /// Append new flat files to an existing .gbp archive without recompressing existing blocks
    Append {
        /// Existing .gbp archive
        archive: String,
        /// New flat files to append
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output .gbp archive path (defaults to updating <ARCHIVE> atomically in place)
        #[arg(short = 'o', long = "output")]
        output: Option<String>,
        /// Force overwrite if --output already exists
        #[arg(short = 'f', long = "force")]
        force: bool,
        /// Zstd compression level (1-22)
        #[arg(short, long, default_value_t = DEFAULT_ZSTD_LEVEL, value_parser = clap::value_parser!(i32).range(1..=22))]
        level: i32,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
    },
    /// Repack an existing .gbp archive with new compression/index options
    Repack {
        /// Input .gbp archive
        input: String,
        /// Output .gbp archive path (defaults to updating <INPUT> atomically in place)
        #[arg(short = 'o', long = "output")]
        output: Option<String>,
        /// Force overwrite if --output already exists
        #[arg(short = 'f', long = "force")]
        force: bool,
        /// Zstd compression level (1-22)
        #[arg(short, long, default_value_t = DEFAULT_ZSTD_LEVEL, value_parser = clap::value_parser!(i32).range(1..=22))]
        level: i32,
        /// Worker thread count (0 = auto; overrides GBARS_THREADS)
        #[arg(short = 'T', long = "threads")]
        threads: Option<usize>,
        /// Train a zstd dictionary on stream samples
        #[arg(long = "train-dict")]
        train_dict: bool,
        /// Query index mode stored in the archive footer
        #[arg(long = "index-mode", value_enum, default_value_t = IndexModeArg::Compact)]
        index_mode: IndexModeArg,
        /// DNA sequence codec (auto: 2bit for level <= 9, lz for level >= 10)
        #[arg(long = "dna-codec", value_enum, default_value_t = DnaCodecArg::Auto)]
        dna_codec: DnaCodecArg,
        /// Disable the automatic 2 Mbp DNA repeat dictionary
        #[arg(long = "no-repeat-dict")]
        no_repeat_dict: bool,
    },
    /// Generate shell completion scripts for bash, zsh, fish, elvish, or powershell
    Completions {
        /// Target shell
        #[arg(value_enum)]
        shell: clap_complete::Shell,
    },
    /// External plugin subcommand (`gbars-<name>` on PATH)
    #[command(external_subcommand)]
    External(Vec<OsString>),
}

fn main() {
    let cli = Cli::parse();
    if let Err(e) = run(cli) {
        eprintln!("error: {e}");
        process::exit(1);
    }
}

fn read_all_input(path: &str) -> io::Result<Vec<u8>> {
    if path == "-" {
        let mut buf = Vec::new();
        io::stdin().read_to_end(&mut buf)?;
        Ok(buf)
    } else {
        fs::read(path)
    }
}

fn open_archive(path: &str) -> gbars_core::error::Result<Archive> {
    if path == "-" {
        let mut buf = Vec::new();
        io::stdin().read_to_end(&mut buf)?;
        Archive::from_bytes(buf)
    } else {
        Archive::open(path)
    }
}

fn run(cli: Cli) -> Result<(), Box<dyn std::error::Error>> {
    match cli.command {
        Commands::Compress {
            inputs,
            output,
            stdout,
            keep,
            force,
            level,
            threads,
            index_mode,
            no_index,
            index_qualifiers,
            train_dict,
            dna_codec,
            no_repeat_dict,
        } => {
            let threads = resolve_threads(threads)?;
            let eff_index_mode = if no_index {
                IndexMode::None
            } else {
                index_mode.into()
            };
            let mut opts = CompressOptions::new()
                .with_level(level)
                .with_threads(threads)
                .with_index_mode(eff_index_mode)
                .with_index_qualifiers(index_qualifiers)
                .with_train_dict(train_dict)
                .with_dna_codec(dna_codec.into());
            if no_repeat_dict {
                opts = opts.with_repeat_dict(false);
            }
            let to_stdout = stdout || output.as_deref() == Some("-");
            let eff_keep = keep || to_stdout;

            if to_stdout {
                if io::stdout().is_terminal() && !force {
                    return Err(
                        "refusing to write binary .gbp archive to a terminal; use -f/--force or -o <file>"
                            .into(),
                    );
                }
                let out = BufWriter::new(io::stdout().lock());
                stream_compress_inputs(&inputs, out, opts)?;
            } else if let Some(out_str) = output {
                let out_path = PathBuf::from(&out_str);
                ensure_distinct_output(&inputs, &out_path)?;
                ensure_overwrite_allowed(&out_path, force)?;
                stream_compress_to_file_atomic(&inputs, &out_path, opts)?;
                if !eff_keep {
                    remove_input_files(&inputs)?;
                }
            } else if inputs.len() == 1 && inputs[0] == "-" {
                if io::stdout().is_terminal() && !force {
                    return Err(
                        "refusing to write binary .gbp archive to a terminal; use -f/--force or -o <file>"
                            .into(),
                    );
                }
                let out = BufWriter::new(io::stdout().lock());
                stream_compress_inputs(&inputs, out, opts)?;
            } else {
                if inputs.iter().any(|p| p == "-") {
                    return Err("cannot mix stdin '-' with multiple inputs without -o".into());
                }
                for p in &inputs {
                    let inp_path = Path::new(p);
                    let (out_path, suffix) = derive_compress_output_and_suffix(inp_path);
                    ensure_distinct_output(std::slice::from_ref(p), &out_path)?;
                    ensure_overwrite_allowed(&out_path, force)?;
                    stream_compress_single_file_atomic(inp_path, &suffix, &out_path, opts.clone())?;
                    if !eff_keep {
                        fs::remove_file(inp_path)?;
                    }
                }
            }
        }
        Commands::Decompress {
            inputs,
            output,
            stdout,
            keep,
            force,
            threads,
        } => {
            let threads = resolve_threads(threads)?;
            let to_stdout = stdout || output.as_deref() == Some("-");
            let eff_keep = keep || to_stdout;

            if to_stdout {
                let mut out = io::stdout().lock();
                for inp in &inputs {
                    let arch = open_archive(inp)?;
                    for fid in 0..arch.manifest.files.len() {
                        arch.decompress_file_to_writer(fid, threads, &mut out)?;
                    }
                }
            } else if let Some(out_str) = output {
                let out_path = PathBuf::from(&out_str);
                if inputs.len() > 1 && !out_path.is_dir() {
                    return Err(
                        "--output must be an existing directory when decompressing multiple archives"
                            .into(),
                    );
                }
                for inp in &inputs {
                    let arch = open_archive(inp)?;
                    if arch.manifest.files.len() == 1 && !out_path.is_dir() {
                        ensure_distinct_output(std::slice::from_ref(inp), &out_path)?;
                        ensure_overwrite_allowed(&out_path, force)?;
                        arch.write_file_atomic(0, &out_path, threads)?;
                    } else {
                        for f in &arch.manifest.files {
                            let safe_name = Path::new(&f.filename)
                                .file_name()
                                .unwrap_or_else(|| std::ffi::OsStr::new("record.gbk"));
                            let dest = out_path.join(safe_name);
                            ensure_distinct_output(std::slice::from_ref(inp), &dest)?;
                            ensure_overwrite_allowed(&dest, force)?;
                        }
                        arch.extract_to_path(&out_path, threads)?;
                    }
                    if !eff_keep && inp != "-" {
                        fs::remove_file(inp)?;
                    }
                }
            } else {
                // No -o and not -c: decompress each archive independently using stored suffix
                for inp in &inputs {
                    if inp == "-" {
                        let arch = open_archive(inp)?;
                        let mut out = io::stdout().lock();
                        for fid in 0..arch.manifest.files.len() {
                            arch.decompress_file_to_writer(fid, threads, &mut out)?;
                        }
                        continue;
                    }
                    let arch = open_archive(inp)?;
                    if arch.manifest.files.len() != 1 {
                        return Err(
                            "--output directory is required when decompressing a multi-file archive"
                                .into(),
                        );
                    }
                    let f = &arch.manifest.files[0];
                    let out_path = derive_decompress_output_path(
                        Path::new(inp),
                        f.suffix.as_deref(),
                        f.format,
                    );
                    ensure_distinct_output(std::slice::from_ref(inp), &out_path)?;
                    ensure_overwrite_allowed(&out_path, force)?;
                    arch.write_file_atomic(0, &out_path, threads)?;
                    if !eff_keep {
                        fs::remove_file(inp)?;
                    }
                }
            }
        }
        Commands::Test {
            inputs,
            threads,
            json,
        } => {
            let threads = resolve_threads(threads)?;
            let mut failed = false;
            let mut results = Vec::new();
            for p in &inputs {
                match open_archive(p).and_then(|a| a.verify(threads)) {
                    Ok(()) => {
                        if json {
                            results.push(serde_json::json!({"archive": p, "ok": true}));
                        }
                    }
                    Err(e) => {
                        if json {
                            results.push(
                                serde_json::json!({"archive": p, "ok": false, "error": e.to_string()}),
                            );
                        } else {
                            eprintln!("error: {p}: {e}");
                        }
                        failed = true;
                    }
                }
            }
            if json {
                println!("{}", serde_json::to_string_pretty(&results)?);
            }
            if failed {
                process::exit(1);
            }
        }
        Commands::View {
            inputs,
            accession,
            region,
            feature,
            gene,
            locus_tag,
            product,
            organism,
            taxonomy,
            qualifiers,
            features_only,
            fasta,
            translate,
            format,
        } => {
            let mut stdout = io::stdout().lock();
            let registry = ExporterRegistry::with_defaults();
            let target_fmt = format.map(|f| f.as_str());

            let parsed_region = if let Some(reg) = &region {
                let (acc, coords) = reg
                    .split_once(':')
                    .ok_or_else(|| format!("invalid --region '{reg}', expected ACC:START-END"))?;
                let (s_str, e_str) = coords
                    .split_once('-')
                    .ok_or_else(|| format!("invalid --region '{reg}', expected ACC:START-END"))?;
                let start: u64 = s_str.trim().parse()?;
                let end: u64 = e_str.trim().parse()?;
                Some((acc.trim().to_string(), start, end))
            } else {
                None
            };

            let mut filter = QueryFilter::new();
            filter.accession = parsed_region
                .as_ref()
                .map(|(a, _, _)| a.clone())
                .or_else(|| accession.clone());
            filter.feature_key = feature;
            filter.gene = gene;
            filter.locus_tag = locus_tag;
            filter.product = product;
            filter.organism = organism;
            filter.taxonomy = taxonomy;
            if let Some((_, rs, re)) = parsed_region {
                filter.region = Some((rs, re));
            }
            for q in qualifiers {
                if let Some((k, v)) = q.split_once('~') {
                    filter.qualifier_patterns.push((
                        k.trim().to_string(),
                        QualifierMatch::Regex(v.trim().to_string()),
                    ));
                } else if let Some((k, v)) = q.split_once('^') {
                    filter.qualifier_patterns.push((
                        k.trim().to_string(),
                        QualifierMatch::Prefix(v.trim().to_string()),
                    ));
                } else if let Some((k, v)) = q.split_once('=') {
                    filter
                        .qualifiers
                        .push((k.trim().to_string(), v.trim().to_string()));
                } else {
                    return Err(format!(
                        "invalid --qualifier '{q}', expected NAME=VALUE, NAME^PREFIX, or NAME~REGEX"
                    )
                    .into());
                }
            }

            let has_non_region_predicates = filter.feature_key.is_some()
                || filter.gene.is_some()
                || filter.locus_tag.is_some()
                || filter.product.is_some()
                || filter.organism.is_some()
                || filter.taxonomy.is_some()
                || !filter.qualifiers.is_empty()
                || !filter.qualifier_patterns.is_empty()
                || features_only
                || fasta;

            for input in &inputs {
                let arch = open_archive(input)?;
                if let Some((ref acc, rs, re)) = parsed_region
                    && !has_non_region_predicates
                {
                    let rec = arch.fetch(acc, Some(rs), Some(re))?;
                    write_viewed_record(&rec, target_fmt, &registry, &mut stdout)?;
                    continue;
                }

                if filter.has_feature_predicates() {
                    let hits = arch.query(&filter)?;
                    for hit in hits {
                        let acc_label = hit
                            .accession
                            .clone()
                            .unwrap_or_else(|| format!("record_{}", hit.record_id));
                        if target_fmt == Some("json") || target_fmt == Some("jsonl") {
                            let val = export_feature_json(&acc_label, &hit.feature);
                            if target_fmt == Some("json") {
                                writeln!(stdout, "{}", serde_json::to_string_pretty(&val)?)?;
                            } else {
                                writeln!(stdout, "{}", serde_json::to_string(&val)?)?;
                            }
                        } else if features_only {
                            let rec_fmt = arch
                                .index
                                .records
                                .get(hit.record_id as usize)
                                .and_then(|e| arch.manifest.files.get(e.file_id as usize))
                                .map(|f| f.format)
                                .unwrap_or(FlatFileFormat::GenBank);
                            let is_embl = target_fmt == Some("embl")
                                || (target_fmt.is_none() && rec_fmt == FlatFileFormat::Embl);
                            let mut buf = Vec::new();
                            write_feature_lines_raw(&[hit.feature], is_embl, &mut buf);
                            stdout.write_all(&buf)?;
                        } else if fasta {
                            let header = format!(
                                ">{acc_label}|{}|{}",
                                hit.feature.key, hit.feature.location
                            );
                            writeln!(stdout, "{header}")?;
                            if translate {
                                let pep = arch
                                    .translate_feature_in_archive(hit.record_id, &hit.feature)?
                                    .unwrap_or_default();
                                write_fasta_wrapped(&pep, &mut stdout)?;
                            } else {
                                let dna = arch.extract_feature_dna(hit.record_id, &hit.feature)?;
                                let s = String::from_utf8_lossy(&dna);
                                write_fasta_wrapped(&s, &mut stdout)?;
                            }
                        } else if let Some((s, e)) = hit.feature.location.span() {
                            let rec = arch.fetch_record(hit.record_id, Some(s), Some(e))?;
                            write_viewed_record(&rec, target_fmt, &registry, &mut stdout)?;
                        }
                    }
                } else if let Some(acc) = &accession {
                    let rec = arch.fetch(acc, None, None)?;
                    write_viewed_record(&rec, target_fmt, &registry, &mut stdout)?;
                } else {
                    for rec_res in arch.records() {
                        let rec = rec_res?;
                        write_viewed_record(&rec, target_fmt, &registry, &mut stdout)?;
                    }
                }
            }
        }
        Commands::Info {
            input,
            verbose,
            json,
        } => {
            let arch = open_archive(&input)?;
            let total_raw: u64 = arch.manifest.files.iter().map(|f| f.original_size).sum();
            let ratio = if arch.archive_size > 0 {
                total_raw as f64 / arch.archive_size as f64
            } else {
                0.0
            };
            if json {
                let files_json: Vec<_> = arch
                    .manifest
                    .files
                    .iter()
                    .enumerate()
                    .map(|(i, f)| {
                        serde_json::json!({
                            "index": i,
                            "filename": f.filename,
                            "format": f.format.as_str(),
                            "original_size": f.original_size,
                            "record_count": f.record_count,
                            "crlf": f.crlf,
                            "was_gzip": f.was_gzip,
                            "xxh3_128": format!("{:032x}", f.xxh3_128),
                        })
                    })
                    .collect();
                let ext_ids: Vec<String> = arch
                    .extension_sections()
                    .iter()
                    .map(|e| format!("0x{:04x}", e.id))
                    .collect();
                let val = serde_json::json!({
                    "archive": input,
                    "archive_size": arch.archive_size,
                    "raw_size": total_raw,
                    "ratio": ratio,
                    "files": files_json,
                    "record_count": arch.record_count(),
                    "block_count": arch.index.blocks.len(),
                    "compat_flags": format!("0x{:08x}", arch.compat_flags),
                    "incompat_flags": format!("0x{:08x}", arch.incompat_flags),
                    "extension_sections": ext_ids,
                    "index_mode": arch.index.index_mode.as_str(),
                    "indexed_qualifiers": arch.index.indexed_qualifiers,
                    "fallbacks": {
                        "features": arch.manifest.fallbacks.feature_fallbacks,
                        "sequence": arch.manifest.fallbacks.sequence_fallbacks,
                        "total_records": arch.manifest.fallbacks.total_records,
                    }
                });
                println!("{}", serde_json::to_string_pretty(&val)?);
                return Ok(());
            }
            println!("Archive: {input}");
            println!(
                "Size: {} bytes compressed / {} bytes raw ({:.2}x ratio)",
                arch.archive_size, total_raw, ratio
            );
            println!(
                "Files: {}, Records: {}, Blocks: {}",
                arch.manifest.files.len(),
                arch.record_count(),
                arch.index.blocks.len()
            );
            println!(
                "Fallbacks: features={}, sequence={} (of {} records)",
                arch.manifest.fallbacks.feature_fallbacks,
                arch.manifest.fallbacks.sequence_fallbacks,
                arch.manifest.fallbacks.total_records
            );
            for (i, f) in arch.manifest.files.iter().enumerate() {
                println!(
                    "  [{i}] {} ({}, {} bytes, {} records, crlf={}, gzip_src={}, xxh3_128={:032x})",
                    f.filename,
                    f.format.as_str(),
                    f.original_size,
                    f.record_count,
                    f.crlf,
                    f.was_gzip,
                    f.xxh3_128
                );
            }
            if verbose {
                println!("Index mode: {}", arch.index.index_mode.as_str());
                println!(
                    "Indexed qualifiers: {}",
                    arch.index.indexed_qualifiers.join(", ")
                );
                println!(
                    "Flags: compat=0x{:08x}, incompat=0x{:08x}",
                    arch.compat_flags, arch.incompat_flags
                );
                let exts = arch.extension_sections();
                if !exts.is_empty() {
                    let ids: Vec<String> = exts.iter().map(|e| format!("0x{:04x}", e.id)).collect();
                    println!("Extension sections: {}", ids.join(", "));
                }
                if let Some(rd) = arch.dna_repeat_dict_section() {
                    println!(
                        "DNA repeat dictionary: comp={} raw={}",
                        rd.comp_len, rd.raw_len
                    );
                }
                println!("Per-stream compressed breakdown:");
                for &(sid, raw, comp) in &arch.manifest.stream_totals {
                    let name = StreamId::from_u8(sid).map(|s| s.name()).unwrap_or("?");
                    println!("  {name:<14}: raw={raw:>10}  comp={comp:>10}");
                }
            }
        }
        Commands::Validate { inputs, json } => {
            let mut has_errors = false;
            let mut json_diags = Vec::new();
            for p in &inputs {
                let raw = read_all_input(p)?;
                let diags = validate_bytes(p, &raw)?;
                for d in &diags {
                    if d.severity == Severity::Error {
                        has_errors = true;
                    }
                    if json {
                        json_diags.push(serde_json::json!({
                            "file": d.file,
                            "line": d.line,
                            "severity": d.severity.to_string(),
                            "rule_id": d.rule_id,
                            "message": d.message,
                            "spec_ref": d.spec_ref,
                        }));
                    } else {
                        println!("{d}");
                    }
                }
            }
            if json {
                println!("{}", serde_json::to_string_pretty(&json_diags)?);
            }
            if has_errors {
                process::exit(1);
            }
        }
        Commands::Merge {
            inputs,
            output,
            force,
            level,
            threads,
            index_mode,
            dna_codec,
            no_repeat_dict,
        } => {
            let threads = resolve_threads(threads)?;
            let out_path = PathBuf::from(&output);
            ensure_overwrite_allowed(&out_path, force)?;
            let mut opts = CompressOptions::new()
                .with_level(level)
                .with_threads(threads)
                .with_index_mode(index_mode.into())
                .with_dna_codec(dna_codec.into());
            if no_repeat_dict {
                opts = opts.with_repeat_dict(false);
            }
            let paths: Vec<PathBuf> = inputs.iter().map(PathBuf::from).collect();
            let refs: Vec<&Path> = paths.iter().map(|p| p.as_path()).collect();
            merge_archives(&refs, &out_path, &opts)?;
        }
        Commands::Append {
            archive,
            inputs,
            output,
            force,
            level,
            threads,
        } => {
            let threads = resolve_threads(threads)?;
            let arch_path = PathBuf::from(&archive);
            let out_path = output
                .map(PathBuf::from)
                .unwrap_or_else(|| arch_path.clone());
            if out_path != arch_path {
                ensure_overwrite_allowed(&out_path, force)?;
            }
            let opts = CompressOptions::new()
                .with_level(level)
                .with_threads(threads);
            let paths: Vec<PathBuf> = inputs.iter().map(PathBuf::from).collect();
            let pairs: Vec<(&Path, Option<String>)> =
                paths.iter().map(|p| (p.as_path(), None)).collect();
            append_to_archive(&arch_path, &pairs, &out_path, &opts)?;
        }
        Commands::Repack {
            input,
            output,
            force,
            level,
            threads,
            train_dict,
            index_mode,
            dna_codec,
            no_repeat_dict,
        } => {
            let threads = resolve_threads(threads)?;
            let in_path = PathBuf::from(&input);
            let out_path = output.map(PathBuf::from).unwrap_or_else(|| in_path.clone());
            if out_path != in_path {
                ensure_overwrite_allowed(&out_path, force)?;
            }
            let mut opts = CompressOptions::new()
                .with_level(level)
                .with_threads(threads)
                .with_train_dict(train_dict)
                .with_index_mode(index_mode.into())
                .with_dna_codec(dna_codec.into());
            if no_repeat_dict {
                opts = opts.with_repeat_dict(false);
            }
            repack_archive(&in_path, &out_path, &opts)?;
        }
        Commands::Completions { shell } => {
            let mut cmd = Cli::command();
            clap_complete::generate(shell, &mut cmd, "gbars", &mut io::stdout());
        }
        Commands::External(args) => {
            let Some((cmd_name, rest)) = args.split_first() else {
                return Err("missing external subcommand".into());
            };
            let name = cmd_name.to_string_lossy();
            let bin_name = format!("gbars-{name}{}", std::env::consts::EXE_SUFFIX);
            let status = process::Command::new(&bin_name).args(rest).status();
            match status {
                Ok(st) => {
                    if !st.success() {
                        process::exit(st.code().unwrap_or(1));
                    }
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {
                    return Err(format!(
                        "unknown subcommand '{name}' (no plugin '{bin_name}' found on PATH)"
                    )
                    .into());
                }
                Err(e) => return Err(e.into()),
            }
        }
    }
    Ok(())
}

fn resolve_threads(arg: Option<usize>) -> Result<usize, Box<dyn std::error::Error>> {
    if let Some(n) = arg {
        return Ok(n);
    }
    match std::env::var("GBARS_THREADS") {
        Ok(v) if !v.trim().is_empty() => Ok(v.trim().parse::<usize>()?),
        _ => Ok(0),
    }
}

fn stream_compress_inputs<W: Write>(
    inputs: &[String],
    out: W,
    opts: CompressOptions,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut writer = ArchiveWriter::new(out, opts)?;
    for p in inputs {
        if p == "-" {
            let mut stdin_bytes = Vec::new();
            io::stdin().read_to_end(&mut stdin_bytes)?;
            writer.add_file_reader("stdin.gbk".to_string(), None, io::Cursor::new(stdin_bytes))?;
        } else {
            let inp_path = Path::new(p);
            let name = inp_path
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| p.clone());
            let suf = extract_insdc_suffix(&name);
            writer.add_file_path(inp_path, Some(suf))?;
        }
    }
    writer.finish()?;
    Ok(())
}

fn stream_compress_to_file_atomic(
    inputs: &[String],
    dest: &Path,
    opts: CompressOptions,
) -> Result<(), Box<dyn std::error::Error>> {
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| -> Result<(), Box<dyn std::error::Error>> {
        let f = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, f);
        stream_compress_inputs(inputs, bw, opts)?;
        fs::rename(&tmp, dest)?;
        Ok(())
    })();
    if res.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    res
}

fn stream_compress_single_file_atomic(
    inp_path: &Path,
    suffix: &str,
    dest: &Path,
    opts: CompressOptions,
) -> Result<(), Box<dyn std::error::Error>> {
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| -> Result<(), Box<dyn std::error::Error>> {
        let f = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, f);
        let mut writer = ArchiveWriter::new(bw, opts)?;
        writer.add_file_path(inp_path, Some(suffix.to_string()))?;
        writer.finish()?;
        fs::rename(&tmp, dest)?;
        Ok(())
    })();
    if res.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    res
}

fn ensure_overwrite_allowed(
    out_path: &Path,
    force: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    if !force && out_path.exists() {
        return Err(format!(
            "output path '{}' already exists; pass -f/--force to overwrite",
            out_path.display()
        )
        .into());
    }
    Ok(())
}

fn normalize_for_cmp(p: &Path) -> PathBuf {
    if let Ok(canon) = fs::canonicalize(p) {
        return canon;
    }
    if let (Some(parent), Some(name)) = (p.parent(), p.file_name()) {
        let dir = if parent.as_os_str().is_empty() {
            Path::new(".")
        } else {
            parent
        };
        if let Ok(canon_dir) = fs::canonicalize(dir) {
            return canon_dir.join(name);
        }
    }
    p.to_path_buf()
}

fn ensure_distinct_output(
    inputs: &[String],
    out_path: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let out_norm = normalize_for_cmp(out_path);
    for inp in inputs {
        if inp == "-" {
            continue;
        }
        if normalize_for_cmp(Path::new(inp)) == out_norm {
            return Err(format!(
                "output path '{}' is the same as input path '{}'; specify a different --output",
                out_path.display(),
                inp
            )
            .into());
        }
    }
    Ok(())
}

fn remove_input_files(inputs: &[String]) -> io::Result<()> {
    let mut removed = HashSet::new();
    for p in inputs {
        if p == "-" {
            continue;
        }
        let norm = normalize_for_cmp(Path::new(p));
        if removed.insert(norm) {
            fs::remove_file(p)?;
        }
    }
    Ok(())
}

fn write_viewed_record(
    rec: &gbars_core::format::Record,
    target_fmt: Option<&str>,
    registry: &ExporterRegistry,
    out: &mut dyn Write,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut buf = Vec::new();
    match target_fmt {
        Some(fmt) => {
            let warnings = registry.export(fmt, rec, &mut buf)?;
            for w in warnings {
                eprintln!("warning: {w}");
            }
        }
        None => {
            rec.write_original(&mut buf);
        }
    }
    out.write_all(&buf)?;
    Ok(())
}

fn write_fasta_wrapped(seq: &str, out: &mut dyn Write) -> io::Result<()> {
    for chunk in seq.as_bytes().chunks(70) {
        out.write_all(chunk)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}
