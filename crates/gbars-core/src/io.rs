use crate::error::Result;
use flate2::read::MultiGzDecoder;
use memchr::memchr;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

/// Recognized INSDC flat-file extensions replaced with `.gbp` on compression
/// (and stored in `FileEntry::suffix` for rename-safe restoration).
pub const KNOWN_INSDC_EXTENSIONS: &[&str] = &[
    "gb", "gbk", "gbff", "gbf", "genbank", "gp", "gpff", "embl", "emb", "dat", "seq",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FlatFileFormat {
    GenBank,
    Embl,
    UniProt,
}

impl FlatFileFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            FlatFileFormat::GenBank => "genbank",
            FlatFileFormat::Embl => "embl",
            FlatFileFormat::UniProt => "uniprot",
        }
    }

    pub fn default_extension(self) -> &'static str {
        match self {
            FlatFileFormat::GenBank => "gbk",
            FlatFileFormat::Embl => "embl",
            FlatFileFormat::UniProt => "dat",
        }
    }
}

#[derive(Debug, Clone)]
pub struct PreparedInput {
    /// Uncompressed bytes with CRLF normalized to LF (if `crlf` is true).
    pub normalized: Vec<u8>,
    /// True if the input was gzip-compressed (1f 8b magic).
    pub was_gzip: bool,
    /// True if every `\n` in the uncompressed input was preceded by `\r` (and no lone `\r`).
    pub crlf: bool,
    /// Uncompressed original size in bytes.
    pub original_size: usize,
    /// XXH3-128 checksum of the uncompressed original bytes (before LF normalization).
    pub xxh3_128: u128,
}

pub fn prepare_input(raw: &[u8]) -> Result<PreparedInput> {
    let (uncompressed, was_gzip) = if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        let mut decoder = MultiGzDecoder::new(raw);
        let mut out = Vec::new();
        decoder.read_to_end(&mut out)?;
        (out, true)
    } else {
        (raw.to_vec(), false)
    };

    let original_size = uncompressed.len();
    let xxh3_128 = xxhash_rust::xxh3::xxh3_128(&uncompressed);

    let crlf = is_uniform_crlf(&uncompressed);
    let normalized = if crlf {
        strip_crlf(&uncompressed)
    } else {
        uncompressed
    };

    Ok(PreparedInput {
        normalized,
        was_gzip,
        crlf,
        original_size,
        xxh3_128,
    })
}

pub fn restore_original_bytes(normalized: &[u8], crlf: bool) -> Vec<u8> {
    if !crlf {
        return normalized.to_vec();
    }
    let mut out = Vec::with_capacity(normalized.len() + normalized.len() / 32);
    for &b in normalized {
        if b == b'\n' {
            out.push(b'\r');
        }
        out.push(b);
    }
    out
}

pub fn into_restored_bytes(normalized: Vec<u8>, crlf: bool) -> Vec<u8> {
    if !crlf {
        return normalized;
    }
    restore_original_bytes(&normalized, true)
}

pub fn write_restored_bytes(normalized: &[u8], crlf: bool, out: &mut impl Write) -> io::Result<()> {
    if !crlf {
        return out.write_all(normalized);
    }
    let mut pos = 0usize;
    while pos < normalized.len() {
        match memchr(b'\n', &normalized[pos..]) {
            Some(rel) => {
                out.write_all(&normalized[pos..pos + rel])?;
                out.write_all(b"\r\n")?;
                pos += rel + 1;
            }
            None => {
                out.write_all(&normalized[pos..])?;
                break;
            }
        }
    }
    Ok(())
}

/// Strip a single trailing extension matching `ext` (ASCII case-insensitive) from `name`,
/// returning `(stem, matched_original_ext)` if found.
fn strip_ext_case_insensitive<'a>(name: &'a str, ext: &str) -> Option<(&'a str, &'a str)> {
    let dot = name.rfind('.')?;
    let actual = &name[dot + 1..];
    if actual.eq_ignore_ascii_case(ext) && dot > 0 {
        Some((&name[..dot], actual))
    } else {
        None
    }
}

/// Derive the default `.gbp` output path and the original suffix to record in `FileEntry::suffix`.
///
/// - Strips an optional trailing `.gz` (case-insensitive) first.
/// - If the remaining filename has an extension in [`KNOWN_INSDC_EXTENSIONS`], replaces it
///   with `.gbp` and returns that exact original extension (preserving case).
/// - Otherwise appends `.gbp` (preserving version dots like `NC_045512.2` -> `NC_045512.2.gbp`)
///   and returns `String::new()`.
pub fn derive_compress_output_and_suffix(input: &Path) -> (PathBuf, String) {
    let file_name = input
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| input.to_string_lossy().into_owned());
    let base_name = strip_ext_case_insensitive(&file_name, "gz")
        .map(|(stem, _)| stem)
        .unwrap_or(&file_name);

    let (out_name, suffix) = if let Some(dot) = base_name.rfind('.') {
        let ext = &base_name[dot + 1..];
        if dot > 0
            && KNOWN_INSDC_EXTENSIONS
                .iter()
                .any(|k| ext.eq_ignore_ascii_case(k))
        {
            (format!("{}.gbp", &base_name[..dot]), ext.to_string())
        } else {
            (format!("{base_name}.gbp"), String::new())
        }
    } else {
        (format!("{base_name}.gbp"), String::new())
    };

    let out_path = match input.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.join(out_name),
        _ => PathBuf::from(out_name),
    };
    (out_path, suffix)
}

/// Extract just the suffix to record in `FileEntry::suffix` for a filename.
pub fn extract_insdc_suffix(filename: &str) -> String {
    let name = Path::new(filename)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| filename.to_string());
    let base_name = strip_ext_case_insensitive(&name, "gz")
        .map(|(stem, _)| stem)
        .unwrap_or(&name);
    if let Some(dot) = base_name.rfind('.') {
        let ext = &base_name[dot + 1..];
        if dot > 0
            && KNOWN_INSDC_EXTENSIONS
                .iter()
                .any(|k| ext.eq_ignore_ascii_case(k))
        {
            return ext.to_string();
        }
    }
    String::new()
}

/// Derive the default decompressed output path from the *current* archive path and stored suffix.
///
/// - Strips a trailing `.gbp` (case-insensitive) from `archive_path` if present.
/// - `Some(ext)` with `!ext.is_empty()` -> `<stem>.<ext>`.
/// - `Some("")` -> `<stem>` (or `<archive_path>.<format_default>` if archive did not end in `.gbp`).
/// - `None` (stdin-sourced archive) -> `<stem>.<format_default>`.
pub fn derive_decompress_output_path(
    archive_path: &Path,
    suffix: Option<&str>,
    format: FlatFileFormat,
) -> PathBuf {
    let file_name = archive_path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| archive_path.to_string_lossy().into_owned());
    let (stem, had_gbp) = match strip_ext_case_insensitive(&file_name, "gbp") {
        Some((s, _)) => (s, true),
        None => (file_name.as_str(), false),
    };

    let out_name = match suffix {
        Some(ext) if !ext.is_empty() => format!("{stem}.{ext}"),
        Some(_) => {
            if had_gbp {
                stem.to_string()
            } else {
                format!("{stem}.{}", format.default_extension())
            }
        }
        None => format!("{stem}.{}", format.default_extension()),
    };

    match archive_path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.join(out_name),
        _ => PathBuf::from(out_name),
    }
}

fn is_uniform_crlf(data: &[u8]) -> bool {
    let mut has_lf = false;
    for (i, &b) in data.iter().enumerate() {
        if b == b'\n' {
            has_lf = true;
            if i == 0 || data[i - 1] != b'\r' {
                return false;
            }
        } else if b == b'\r' && (i + 1 >= data.len() || data[i + 1] != b'\n') {
            return false;
        }
    }
    has_lf
}

fn strip_crlf(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len());
    let mut i = 0;
    while i < data.len() {
        if data[i] == b'\r' && i + 1 < data.len() && data[i + 1] == b'\n' {
            out.push(b'\n');
            i += 2;
        } else {
            out.push(data[i]);
            i += 1;
        }
    }
    out
}

#[derive(Debug, Clone)]
pub struct SplitRecord<'a> {
    pub format: FlatFileFormat,
    pub raw: &'a [u8],
    pub gap_after: &'a [u8],
}

#[derive(Debug, Clone)]
pub struct SplitFile<'a> {
    pub preamble: &'a [u8],
    pub records: Vec<SplitRecord<'a>>,
    pub detected_format: Option<FlatFileFormat>,
}

/// Split a LF-normalized flat file into preamble + records + inter-record gaps.
/// Concatenating `preamble` + for each r in `records`: (r.raw + r.gap_after)
/// reproduces `data` byte-for-byte.
pub fn split_records(data: &[u8]) -> SplitFile<'_> {
    let mut preamble_end = data.len();
    let mut first_format = None;
    let mut records: Vec<(FlatFileFormat, usize, usize)> = Vec::new(); // (fmt, start, end)

    let mut pos = 0usize;
    while pos < data.len() {
        let end_with_nl = memchr(b'\n', &data[pos..])
            .map(|i| pos + i + 1)
            .unwrap_or(data.len());
        let line = strip_eol(&data[pos..end_with_nl]);
        let fmt = if line.starts_with(b"LOCUS       ") || line.starts_with(b"LOCUS ") {
            Some(FlatFileFormat::GenBank)
        } else if line.starts_with(b"ID   ") {
            let trimmed = line.strip_suffix(b"\r").unwrap_or(line);
            if trimmed.ends_with(b"AA.") {
                Some(FlatFileFormat::UniProt)
            } else {
                Some(FlatFileFormat::Embl)
            }
        } else {
            None
        };

        if let Some(f) = fmt {
            if first_format.is_none() {
                first_format = Some(f);
                preamble_end = pos;
            }
            let rec_start = pos;
            let mut rec_end = end_with_nl;
            let mut scan = end_with_nl;
            while scan < data.len() {
                let jend = memchr(b'\n', &data[scan..])
                    .map(|i| scan + i + 1)
                    .unwrap_or(data.len());
                let jline = strip_eol(&data[scan..jend]);
                rec_end = jend;
                scan = jend;
                if jline == b"//" {
                    break;
                }
            }
            records.push((f, rec_start, rec_end));
            pos = scan;
            continue;
        }
        pos = end_with_nl;
    }

    let preamble = &data[..preamble_end];
    let mut out_records = Vec::with_capacity(records.len());
    for idx in 0..records.len() {
        let (fmt, start, end) = records[idx];
        let next_start = if idx + 1 < records.len() {
            records[idx + 1].1
        } else {
            data.len()
        };
        out_records.push(SplitRecord {
            format: fmt,
            raw: &data[start..end],
            gap_after: &data[end..next_start],
        });
    }

    SplitFile {
        preamble,
        records: out_records,
        detected_format: first_format,
    }
}

pub(crate) fn strip_eol(line: &[u8]) -> &[u8] {
    if line.ends_with(b"\n") {
        &line[..line.len() - 1]
    } else {
        line
    }
}

/// A single record yielded by [`RecordScanner`] with its trailing inter-record gap.
#[derive(Debug, Clone)]
pub struct StreamedRecord {
    pub format: FlatFileFormat,
    /// LF-normalized record bytes if `crlf` is true, else verbatim bytes.
    pub raw: Vec<u8>,
    /// Verbatim trailing gap bytes after `//` (never stripped).
    pub gap_after: Vec<u8>,
    /// True if `raw` was uniformly CRLF-terminated before normalization.
    pub crlf: bool,
}

/// File-level metadata accumulated by [`RecordScanner`] at EOF.
#[derive(Debug, Clone)]
pub struct StreamedFileMeta {
    pub format: FlatFileFormat,
    pub was_gzip: bool,
    pub crlf: bool,
    pub original_size: u64,
    pub xxh3_128: u128,
    pub preamble: Vec<u8>,
}

struct HashingReader<R: Read> {
    inner: R,
    hasher: xxhash_rust::xxh3::Xxh3,
    total_bytes: u64,
    saw_lf: bool,
    prev_cr: bool,
    uniform_crlf: bool,
}

impl<R: Read> HashingReader<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            hasher: xxhash_rust::xxh3::Xxh3::new(),
            total_bytes: 0,
            saw_lf: false,
            prev_cr: false,
            uniform_crlf: true,
        }
    }

    fn is_crlf(&self) -> bool {
        self.uniform_crlf && self.saw_lf && !self.prev_cr
    }
}

impl<R: Read> Read for HashingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0 {
            let slice = &buf[..n];
            self.hasher.update(slice);
            self.total_bytes += n as u64;
            if self.uniform_crlf {
                for &b in slice {
                    if b == b'\n' {
                        self.saw_lf = true;
                        if !self.prev_cr {
                            self.uniform_crlf = false;
                            break;
                        }
                        self.prev_cr = false;
                    } else if self.prev_cr {
                        self.uniform_crlf = false;
                        break;
                    } else if b == b'\r' {
                        self.prev_cr = true;
                    }
                }
            }
        }
        Ok(n)
    }
}

struct PrefixReader<R: Read> {
    prefix: [u8; 2],
    prefix_len: usize,
    pos: usize,
    rest: R,
}

impl<R: Read> Read for PrefixReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.prefix_len {
            let n = (self.prefix_len - self.pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        self.rest.read(buf)
    }
}

/// Streaming, bounded-memory GenBank/EMBL flat-file record scanner.
///
/// Transparently decompresses `.gz` inputs, computes `XXH3-128` over the
/// uncompressed stream, and yields one [`StreamedRecord`] at a time.
pub struct RecordScanner {
    reader: io::BufReader<HashingReader<Box<dyn Read + 'static>>>,
    was_gzip: bool,
    preamble: Vec<u8>,
    detected_format: Option<FlatFileFormat>,
    pending_start: Option<(FlatFileFormat, Vec<u8>)>,
    eof: bool,
}

impl RecordScanner {
    pub fn new<R: Read + 'static>(mut input: R) -> Result<Self> {
        let mut magic = [0u8; 2];
        let mut read_n = 0usize;
        while read_n < 2 {
            let n = input.read(&mut magic[read_n..])?;
            if n == 0 {
                break;
            }
            read_n += n;
        }
        let was_gzip = read_n == 2 && magic == [0x1f, 0x8b];
        let prefix = PrefixReader {
            prefix: magic,
            prefix_len: read_n,
            pos: 0,
            rest: input,
        };
        let boxed: Box<dyn Read + 'static> = if was_gzip {
            Box::new(MultiGzDecoder::new(prefix))
        } else {
            Box::new(prefix)
        };
        Ok(Self {
            reader: io::BufReader::with_capacity(64 * 1024, HashingReader::new(boxed)),
            was_gzip,
            preamble: Vec::new(),
            detected_format: None,
            pending_start: None,
            eof: false,
        })
    }

    #[inline]
    fn detect_record_start(line: &[u8]) -> Option<FlatFileFormat> {
        let s = strip_eol_cr(line);
        if s.starts_with(b"LOCUS       ") || s.starts_with(b"LOCUS ") {
            Some(FlatFileFormat::GenBank)
        } else if s.starts_with(b"ID   ") {
            if s.ends_with(b"AA.") {
                Some(FlatFileFormat::UniProt)
            } else {
                Some(FlatFileFormat::Embl)
            }
        } else {
            None
        }
    }

    pub fn next_record(&mut self) -> Result<Option<StreamedRecord>> {
        use std::io::BufRead;

        if self.eof && self.pending_start.is_none() {
            return Ok(None);
        }

        let (fmt, mut rec_raw) = if let Some((f, buf)) = self.pending_start.take() {
            (f, buf)
        } else {
            let mut line = Vec::new();
            loop {
                line.clear();
                let n = self.reader.read_until(b'\n', &mut line)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(None);
                }
                if let Some(f) = Self::detect_record_start(&line) {
                    if self.detected_format.is_none() {
                        self.detected_format = Some(f);
                    }
                    break (f, line);
                }
                self.preamble.extend_from_slice(&line);
            }
        };

        let mut line = Vec::new();
        // Read until `//` terminator
        loop {
            line.clear();
            let n = self.reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            rec_raw.extend_from_slice(&line);
            if strip_eol_cr(&line) == b"//" {
                break;
            }
        }

        // Read trailing gap_after until next record start or EOF
        let mut gap_after = Vec::new();
        if !self.eof {
            loop {
                line.clear();
                let n = self.reader.read_until(b'\n', &mut line)?;
                if n == 0 {
                    self.eof = true;
                    break;
                }
                if let Some(next_fmt) = Self::detect_record_start(&line) {
                    self.pending_start = Some((next_fmt, line));
                    break;
                }
                gap_after.extend_from_slice(&line);
            }
        }

        let crlf = is_uniform_crlf(&rec_raw);
        let raw = if crlf { strip_crlf(&rec_raw) } else { rec_raw };

        Ok(Some(StreamedRecord {
            format: fmt,
            raw,
            gap_after,
            crlf,
        }))
    }

    pub fn finish(self) -> StreamedFileMeta {
        let hr = self.reader.into_inner();
        let xxh3_128 = hr.hasher.digest128();
        let crlf = hr.is_crlf();
        StreamedFileMeta {
            format: self.detected_format.unwrap_or(FlatFileFormat::GenBank),
            was_gzip: self.was_gzip,
            crlf,
            original_size: hr.total_bytes,
            xxh3_128,
            preamble: self.preamble,
        }
    }
}

#[inline]
fn strip_eol_cr(line: &[u8]) -> &[u8] {
    let s = strip_eol(line);
    if s.ends_with(b"\r") {
        &s[..s.len() - 1]
    } else {
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_split_and_crlf() {
        let sample = b"Preamble\r\n\r\nLOCUS       A 10 bp DNA linear BCT 01-JAN-2026\r\n//\r\n\r\nLOCUS       B 10 bp DNA linear BCT 01-JAN-2026\r\n//";
        let prep = prepare_input(sample).unwrap();
        assert!(prep.crlf);
        assert!(!prep.was_gzip);
        let split = split_records(&prep.normalized);
        assert_eq!(split.records.len(), 2);
        let mut rebuilt = Vec::new();
        rebuilt.extend_from_slice(split.preamble);
        for r in &split.records {
            rebuilt.extend_from_slice(r.raw);
            rebuilt.extend_from_slice(r.gap_after);
        }
        let restored = into_restored_bytes(rebuilt, prep.crlf);
        assert_eq!(restored, sample);
    }

    #[test]
    fn suffix_and_rename_safe_output_paths() {
        // Known extensions replaced with .gbp and suffix stored
        let (out, suf) = derive_compress_output_and_suffix(Path::new("/tmp/file1.gbk"));
        assert_eq!(out, PathBuf::from("/tmp/file1.gbp"));
        assert_eq!(suf, "gbk");
        // Renamed archive restores original suffix onto new stem
        assert_eq!(
            derive_decompress_output_path(
                Path::new("/tmp/file2.gbp"),
                Some(&suf),
                FlatFileFormat::GenBank
            ),
            PathBuf::from("/tmp/file2.gbk")
        );

        let (out, suf) = derive_compress_output_and_suffix(Path::new("seq.embl"));
        assert_eq!(out, PathBuf::from("seq.gbp"));
        assert_eq!(suf, "embl");
        assert_eq!(
            derive_decompress_output_path(
                Path::new("renamed.gbp"),
                Some(&suf),
                FlatFileFormat::Embl
            ),
            PathBuf::from("renamed.embl")
        );

        // .gz stripped first before checking INSDC extension
        let (out, suf) = derive_compress_output_and_suffix(Path::new("NC_045512.2.gb.gz"));
        assert_eq!(out, PathBuf::from("NC_045512.2.gbp"));
        assert_eq!(suf, "gb");
        assert_eq!(
            derive_decompress_output_path(
                Path::new("NC_045512.2.gbp"),
                Some(&suf),
                FlatFileFormat::GenBank
            ),
            PathBuf::from("NC_045512.2.gb")
        );

        // Numeric / unknown / missing extension appends .gbp and stores empty suffix
        let (out, suf) = derive_compress_output_and_suffix(Path::new("NC_045512.2"));
        assert_eq!(out, PathBuf::from("NC_045512.2.gbp"));
        assert_eq!(suf, "");
        assert_eq!(
            derive_decompress_output_path(
                Path::new("NC_045512.2.gbp"),
                Some(&suf),
                FlatFileFormat::GenBank
            ),
            PathBuf::from("NC_045512.2")
        );

        let (out, suf) = derive_compress_output_and_suffix(Path::new("ecoli"));
        assert_eq!(out, PathBuf::from("ecoli.gbp"));
        assert_eq!(suf, "");
        assert_eq!(
            derive_decompress_output_path(
                Path::new("ecoli.gbp"),
                Some(&suf),
                FlatFileFormat::GenBank
            ),
            PathBuf::from("ecoli")
        );

        // Stdin-sourced archive (suffix = None) imputes from format
        assert_eq!(
            derive_decompress_output_path(Path::new("stream.gbp"), None, FlatFileFormat::GenBank),
            PathBuf::from("stream.gbk")
        );
        assert_eq!(
            derive_decompress_output_path(Path::new("stream.gbp"), None, FlatFileFormat::Embl),
            PathBuf::from("stream.embl")
        );
    }
}
