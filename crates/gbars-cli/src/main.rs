use clap::{CommandFactory, Parser, Subcommand, ValueEnum};
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use gbars_core::container::{DEFAULT_ZSTD_LEVEL, StreamId};
use gbars_core::format::convert::convert_record;
use gbars_core::format::genbank::write_feature_lines_raw;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::io::FlatFileFormat;
use gbars_core::query::QueryFilter;
use std::collections::HashSet;
use std::fs;
use std::io::{self, Read, Write};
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

#[derive(Clone, Copy, ValueEnum)]
enum FormatArg {
    Genbank,
    Embl,
}

impl From<FormatArg> for FlatFileFormat {
    fn from(f: FormatArg) -> Self {
        match f {
            FormatArg::Genbank => FlatFileFormat::GenBank,
            FormatArg::Embl => FlatFileFormat::Embl,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Compress one or more GenBank/EMBL files (or .gz / stdin '-') into a .gbp archive
    Compress {
        /// Input file paths (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
        /// Output .gbp archive path (or '-' for stdout; defaults to input filename with .gbp)
        #[arg(short = 'o', long = "output")]
        output: Option<String>,
        /// Keep input file(s) instead of removing them after compression
        #[arg(short = 'k', long = "keep")]
        keep: bool,
        /// Zstd compression level (1-22)
        #[arg(short, long, default_value_t = DEFAULT_ZSTD_LEVEL, value_parser = clap::value_parser!(i32).range(1..=22))]
        level: i32,
        /// Additional qualifier name to index in the footer (repeatable)
        #[arg(long = "index-qualifier")]
        index_qualifiers: Vec<String>,
    },
    /// Decompress a .gbp archive back to exact original byte-for-byte files
    Decompress {
        /// Input .gbp archive (or '-' for stdin)
        input: String,
        /// Output file, directory (for multi-file archives), or '-' for stdout (defaults to input filename with .gbk)
        #[arg(short = 'o', long = "output")]
        output: Option<String>,
        /// Keep the input .gbp archive instead of removing it after decompression
        #[arg(short = 'k', long = "keep")]
        keep: bool,
    },
    /// View records, region slices, or feature/qualifier queries without full decompression
    View {
        /// Input .gbp archive (or '-' for stdin)
        input: String,
        /// Filter by accession, accession.version, or locus name
        #[arg(long)]
        accession: Option<String>,
        /// Genomic region ACC:START-END (1-based inclusive)
        #[arg(
            long,
            conflicts_with_all = [
                "accession",
                "feature",
                "gene",
                "locus_tag",
                "product",
                "qualifiers",
                "features_only",
                "fasta",
                "translate"
            ]
        )]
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
        /// Filter by arbitrary NAME=VALUE qualifier (repeatable)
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
        /// Convert output to target INSDC format (genbank or embl)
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
    },
    /// Validate GenBank/EMBL files against INSDC v11.4 / gbrel 274.0 / usrman 143
    Validate {
        /// Input flat files (or '-' for stdin)
        #[arg(required = true)]
        inputs: Vec<String>,
    },
    /// Generate shell completion scripts for bash, zsh, fish, elvish, or powershell
    Completions {
        /// Target shell
        #[arg(value_enum)]
        shell: clap_complete::Shell,
    },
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
            keep,
            level,
            index_qualifiers,
        } => {
            let target = resolve_compress_output(&inputs, output)?;
            if let OutputTarget::Path(ref out_path) = target {
                ensure_distinct_output(&inputs, out_path)?;
            }
            let mut pairs = Vec::with_capacity(inputs.len());
            for p in &inputs {
                let data = read_all_input(p)?;
                let name = if p == "-" {
                    "stdin.gbk".to_string()
                } else {
                    Path::new(p)
                        .file_name()
                        .map(|n| n.to_string_lossy().into_owned())
                        .unwrap_or_else(|| p.clone())
                };
                pairs.push((name, data));
            }
            let opts = CompressOptions {
                level,
                index_qualifiers,
            };
            let (bytes, _manifest) = compress_files(&pairs, &opts)?;
            match target {
                OutputTarget::Stdout => {
                    io::stdout().write_all(&bytes)?;
                }
                OutputTarget::Path(out_path) => {
                    fs::write(&out_path, &bytes)?;
                    if !keep {
                        remove_input_files(&inputs)?;
                    }
                }
            }
        }
        Commands::Decompress {
            input,
            output,
            keep,
        } => {
            let arch = open_archive(&input)?;
            let nfiles = arch.manifest.files.len();
            let target = resolve_decompress_output(&input, output, nfiles)?;
            match target {
                OutputTarget::Stdout => {
                    let mut stdout = io::stdout().lock();
                    for fid in 0..nfiles {
                        let data = arch.decompress_file(fid)?;
                        stdout.write_all(&data)?;
                    }
                }
                OutputTarget::Path(out_path) => {
                    ensure_distinct_output(std::slice::from_ref(&input), &out_path)?;
                    if nfiles == 1 && !out_path.is_dir() {
                        let data = arch.decompress_file(0)?;
                        if let Some(parent) = out_path.parent()
                            && !parent.as_os_str().is_empty()
                        {
                            fs::create_dir_all(parent)?;
                        }
                        fs::write(&out_path, &data)?;
                    } else {
                        fs::create_dir_all(&out_path)?;
                        for (fid, f) in arch.manifest.files.iter().enumerate() {
                            let data = arch.decompress_file(fid)?;
                            let safe_name = Path::new(&f.filename)
                                .file_name()
                                .unwrap_or_else(|| std::ffi::OsStr::new("record.gbk"));
                            fs::write(out_path.join(safe_name), &data)?;
                        }
                    }
                    if !keep && input != "-" {
                        fs::remove_file(&input)?;
                    }
                }
            }
        }
        Commands::View {
            input,
            accession,
            region,
            feature,
            gene,
            locus_tag,
            product,
            qualifiers,
            features_only,
            fasta,
            translate,
            format,
        } => {
            let arch = open_archive(&input)?;
            let mut stdout = io::stdout().lock();
            let target_fmt = format.map(FlatFileFormat::from);

            if let Some(reg) = region {
                let (acc, coords) = reg
                    .split_once(':')
                    .ok_or_else(|| format!("invalid --region '{reg}', expected ACC:START-END"))?;
                let (s_str, e_str) = coords
                    .split_once('-')
                    .ok_or_else(|| format!("invalid --region '{reg}', expected ACC:START-END"))?;
                let start: u64 = s_str.trim().parse()?;
                let end: u64 = e_str.trim().parse()?;
                let rec = arch.fetch(acc.trim(), Some(start), Some(end))?;
                write_viewed_record(&rec, target_fmt, &mut stdout)?;
                return Ok(());
            }

            let mut parsed_quals = Vec::new();
            for q in qualifiers {
                let (k, v) = q
                    .split_once('=')
                    .ok_or_else(|| format!("invalid --qualifier '{q}', expected NAME=VALUE"))?;
                parsed_quals.push((k.trim().to_string(), v.trim().to_string()));
            }
            let filter = QueryFilter {
                accession: accession.clone(),
                feature_key: feature,
                gene,
                locus_tag,
                product,
                qualifiers: parsed_quals,
            };

            let has_feat_query = filter.feature_key.is_some()
                || filter.gene.is_some()
                || filter.locus_tag.is_some()
                || filter.product.is_some()
                || !filter.qualifiers.is_empty();

            if has_feat_query {
                let hits = arch.query(&filter)?;
                for hit in hits {
                    let acc_label = hit
                        .accession
                        .clone()
                        .unwrap_or_else(|| format!("record_{}", hit.record_id));
                    if features_only {
                        let rec_fmt = arch
                            .index
                            .records
                            .get(hit.record_id as usize)
                            .and_then(|e| arch.manifest.files.get(e.file_id as usize))
                            .map(|f| f.format)
                            .unwrap_or(FlatFileFormat::GenBank);
                        let out_fmt = target_fmt.unwrap_or(rec_fmt);
                        let mut buf = Vec::new();
                        write_feature_lines_raw(
                            &[hit.feature],
                            out_fmt == FlatFileFormat::Embl,
                            &mut buf,
                        );
                        stdout.write_all(&buf)?;
                    } else if fasta {
                        let header =
                            format!(">{acc_label}|{}|{}", hit.feature.key, hit.feature.location);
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
                        write_viewed_record(&rec, target_fmt, &mut stdout)?;
                    }
                }
            } else if let Some(acc) = accession {
                let rec = arch.fetch(&acc, None, None)?;
                write_viewed_record(&rec, target_fmt, &mut stdout)?;
            } else {
                for rec_res in arch.records() {
                    let rec = rec_res?;
                    write_viewed_record(&rec, target_fmt, &mut stdout)?;
                }
            }
        }
        Commands::Info { input, verbose } => {
            let arch = open_archive(&input)?;
            let total_raw: u64 = arch.manifest.files.iter().map(|f| f.original_size).sum();
            let ratio = if arch.archive_size > 0 {
                total_raw as f64 / arch.archive_size as f64
            } else {
                0.0
            };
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
                "Fallbacks: header={}, features={}, sequence={} (of {} records)",
                arch.manifest.fallbacks.header_fallbacks,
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
                println!(
                    "Indexed qualifiers: {}",
                    arch.index.indexed_qualifiers.join(", ")
                );
                println!("Per-stream compressed breakdown:");
                for &(sid, raw, comp) in &arch.manifest.stream_totals {
                    let name = StreamId::from_u8(sid).map(|s| s.name()).unwrap_or("?");
                    println!("  {name:<14}: raw={raw:>10}  comp={comp:>10}");
                }
            }
        }
        Commands::Validate { inputs } => {
            let mut has_errors = false;
            for p in &inputs {
                let raw = read_all_input(p)?;
                let diags = validate_bytes(p, &raw)?;
                for d in &diags {
                    println!("{d}");
                    if d.severity == Severity::Error {
                        has_errors = true;
                    }
                }
            }
            if has_errors {
                process::exit(1);
            }
        }
        Commands::Completions { shell } => {
            let mut cmd = Cli::command();
            clap_complete::generate(shell, &mut cmd, "gbars", &mut io::stdout());
        }
    }
    Ok(())
}

enum OutputTarget {
    Stdout,
    Path(PathBuf),
}

fn resolve_compress_output(
    inputs: &[String],
    output: Option<String>,
) -> Result<OutputTarget, Box<dyn std::error::Error>> {
    match output.as_deref() {
        Some("-") => Ok(OutputTarget::Stdout),
        Some(path) => Ok(OutputTarget::Path(PathBuf::from(path))),
        None => {
            if inputs.len() > 1 {
                return Err("--output is required when compressing multiple input files".into());
            }
            let inp = &inputs[0];
            if inp == "-" {
                Ok(OutputTarget::Stdout)
            } else {
                Ok(OutputTarget::Path(Path::new(inp).with_extension("gbp")))
            }
        }
    }
}

fn resolve_decompress_output(
    input: &str,
    output: Option<String>,
    nfiles: usize,
) -> Result<OutputTarget, Box<dyn std::error::Error>> {
    match output.as_deref() {
        Some("-") => Ok(OutputTarget::Stdout),
        Some(path) => Ok(OutputTarget::Path(PathBuf::from(path))),
        None => {
            if input == "-" {
                Ok(OutputTarget::Stdout)
            } else if nfiles != 1 {
                Err("--output directory is required when decompressing a multi-file archive".into())
            } else {
                Ok(OutputTarget::Path(Path::new(input).with_extension("gbk")))
            }
        }
    }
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
    target_fmt: Option<FlatFileFormat>,
    out: &mut dyn Write,
) -> io::Result<()> {
    let mut buf = Vec::new();
    match target_fmt {
        Some(fmt) if fmt != rec.format => {
            let (converted, warnings) = convert_record(rec, fmt);
            for w in warnings {
                eprintln!("warning: {w}");
            }
            converted.write_canonical(fmt, &mut buf);
        }
        Some(fmt) => {
            rec.write_original(&mut buf);
            let _ = fmt;
        }
        None => {
            rec.write_original(&mut buf);
        }
    }
    out.write_all(&buf)
}

fn write_fasta_wrapped(seq: &str, out: &mut dyn Write) -> io::Result<()> {
    for chunk in seq.as_bytes().chunks(70) {
        out.write_all(chunk)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}
