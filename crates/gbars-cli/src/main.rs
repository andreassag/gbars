use clap::{CommandFactory, Parser, Subcommand, ValueEnum};
use gbars_core::container::index::IndexMode;
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{
    CompressOptions, InputFile, compress_inputs, write_file_atomic,
};
use gbars_core::container::{DEFAULT_ZSTD_LEVEL, StreamId};
use gbars_core::format::convert::convert_record;
use gbars_core::format::genbank::write_feature_lines_raw;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::io::{
    FlatFileFormat, derive_compress_output_and_suffix, derive_decompress_output_path,
    extract_insdc_suffix,
};
use gbars_core::query::QueryFilter;
use std::collections::HashSet;
use std::fs;
use std::io::{self, IsTerminal, Read, Write};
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
            stdout,
            keep,
            force,
            level,
            threads,
            index_mode,
            no_index,
            index_qualifiers,
        } => {
            let threads = resolve_threads(threads)?;
            let eff_index_mode = if no_index {
                IndexMode::None
            } else {
                index_mode.into()
            };
            let opts = CompressOptions {
                level,
                threads,
                index_mode: eff_index_mode,
                index_qualifiers,
            };
            let to_stdout = stdout || output.as_deref() == Some("-");
            let eff_keep = keep || to_stdout;

            if to_stdout {
                if io::stdout().is_terminal() && !force {
                    return Err(
                        "refusing to write binary .gbp archive to a terminal; use -f/--force or -o <file>"
                            .into(),
                    );
                }
                let items = load_input_files(&inputs)?;
                let (bytes, _manifest) = compress_inputs(&items, &opts)?;
                io::stdout().write_all(&bytes)?;
            } else if let Some(out_str) = output {
                // Explicit -o path bundles all inputs into a single archive
                let out_path = PathBuf::from(&out_str);
                ensure_distinct_output(&inputs, &out_path)?;
                ensure_overwrite_allowed(&out_path, force)?;
                let items = load_input_files(&inputs)?;
                let (bytes, _manifest) = compress_inputs(&items, &opts)?;
                write_file_atomic(&out_path, &bytes)?;
                if !eff_keep {
                    remove_input_files(&inputs)?;
                }
            } else {
                // No -o and not -c: compress each input independently (gzip/xz style)
                if inputs.len() == 1 && inputs[0] == "-" {
                    if io::stdout().is_terminal() && !force {
                        return Err(
                            "refusing to write binary .gbp archive to a terminal; use -f/--force or -o <file>"
                                .into(),
                        );
                    }
                    let items = load_input_files(&inputs)?;
                    let (bytes, _manifest) = compress_inputs(&items, &opts)?;
                    io::stdout().write_all(&bytes)?;
                } else {
                    if inputs.iter().any(|p| p == "-") {
                        return Err("cannot mix stdin '-' with multiple inputs without -o".into());
                    }
                    for p in &inputs {
                        let inp_path = Path::new(p);
                        let (out_path, suffix) = derive_compress_output_and_suffix(inp_path);
                        ensure_distinct_output(std::slice::from_ref(p), &out_path)?;
                        ensure_overwrite_allowed(&out_path, force)?;
                        let data = fs::read(inp_path)?;
                        let name = inp_path
                            .file_name()
                            .map(|n| n.to_string_lossy().into_owned())
                            .unwrap_or_else(|| p.clone());
                        let items = [InputFile {
                            filename: name,
                            suffix: Some(suffix),
                            bytes: data,
                        }];
                        let (bytes, _manifest) = compress_inputs(&items, &opts)?;
                        write_file_atomic(&out_path, &bytes)?;
                        if !eff_keep {
                            fs::remove_file(inp_path)?;
                        }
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
        Commands::Test { inputs, threads } => {
            let threads = resolve_threads(threads)?;
            let mut failed = false;
            for p in &inputs {
                match open_archive(p).and_then(|a| a.verify(threads)) {
                    Ok(()) => {}
                    Err(e) => {
                        eprintln!("error: {p}: {e}");
                        failed = true;
                    }
                }
            }
            if failed {
                process::exit(1);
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

            if filter.has_feature_predicates() {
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

fn resolve_threads(arg: Option<usize>) -> Result<usize, Box<dyn std::error::Error>> {
    if let Some(n) = arg {
        return Ok(n);
    }
    match std::env::var("GBARS_THREADS") {
        Ok(v) if !v.trim().is_empty() => Ok(v.trim().parse::<usize>()?),
        _ => Ok(0),
    }
}

fn load_input_files(inputs: &[String]) -> io::Result<Vec<InputFile>> {
    let mut items = Vec::with_capacity(inputs.len());
    for p in inputs {
        let bytes = read_all_input(p)?;
        let (filename, suffix) = if p == "-" {
            ("stdin.gbk".to_string(), None)
        } else {
            let name = Path::new(p)
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| p.clone());
            let suf = extract_insdc_suffix(&name);
            (name, Some(suf))
        };
        items.push(InputFile {
            filename,
            suffix,
            bytes,
        });
    }
    Ok(items)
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
        _ => {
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
