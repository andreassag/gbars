use crate::error::Result;
use flate2::read::MultiGzDecoder;
use memchr::memchr;
use std::io::Read;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FlatFileFormat {
    GenBank,
    Embl,
}

impl FlatFileFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            FlatFileFormat::GenBank => "genbank",
            FlatFileFormat::Embl => "embl",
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
    /// True if the uncompressed input did not end with a newline.
    pub no_final_newline: bool,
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
    let no_final_newline = !uncompressed.is_empty() && !uncompressed.ends_with(b"\n");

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
        no_final_newline,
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

/// Detect format from the first non-blank line.
pub fn detect_format(data: &[u8]) -> Option<FlatFileFormat> {
    let mut pos = 0;
    while pos < data.len() {
        let end = memchr(b'\n', &data[pos..])
            .map(|i| pos + i)
            .unwrap_or(data.len());
        let line = &data[pos..end];
        let trimmed = trim_ascii_whitespace(line);
        if !trimmed.is_empty() {
            if line.starts_with(b"LOCUS       ") || line.starts_with(b"LOCUS ") || line == b"LOCUS"
            {
                return Some(FlatFileFormat::GenBank);
            }
            if line.starts_with(b"ID   ") {
                return Some(FlatFileFormat::Embl);
            }
            // Keep scanning in case of release-file preamble before first LOCUS/ID
        }
        pos = if end < data.len() {
            end + 1
        } else {
            data.len()
        };
    }
    None
}

/// Split a LF-normalized flat file into preamble + records + inter-record gaps.
/// Concatenating `preamble` + for each r in `records`: (r.raw + r.gap_after)
/// reproduces `data` byte-for-byte.
pub fn split_records(data: &[u8]) -> SplitFile<'_> {
    let mut line_starts: Vec<(usize, usize)> = Vec::new();
    let mut pos = 0;
    while pos < data.len() {
        let nl = memchr(b'\n', &data[pos..]).map(|i| pos + i);
        let end_with_nl = nl.map(|i| i + 1).unwrap_or(data.len());
        line_starts.push((pos, end_with_nl));
        pos = end_with_nl;
    }

    let mut preamble_end = data.len();
    let mut first_format = None;
    let mut records: Vec<(FlatFileFormat, usize, usize)> = Vec::new(); // (fmt, start, end)

    let mut i = 0;
    while i < line_starts.len() {
        let (ls, le) = line_starts[i];
        let line = strip_eol(&data[ls..le]);
        let fmt = if line.starts_with(b"LOCUS       ") || line.starts_with(b"LOCUS ") {
            Some(FlatFileFormat::GenBank)
        } else if line.starts_with(b"ID   ") {
            Some(FlatFileFormat::Embl)
        } else {
            None
        };

        if let Some(f) = fmt {
            if first_format.is_none() {
                first_format = Some(f);
                preamble_end = ls;
            }
            let rec_start = ls;
            let mut rec_end = le;
            let mut j = i + 1;
            let mut found_term = false;
            while j < line_starts.len() {
                let (js, je) = line_starts[j];
                let jline = strip_eol(&data[js..je]);
                rec_end = je;
                if jline == b"//" {
                    found_term = true;
                    j += 1;
                    break;
                }
                j += 1;
            }
            records.push((f, rec_start, rec_end));
            i = if found_term { j } else { line_starts.len() };
            continue;
        }
        i += 1;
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

pub(crate) fn trim_ascii_whitespace(mut s: &[u8]) -> &[u8] {
    while let Some(&b) = s.first() {
        if b.is_ascii_whitespace() {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&b) = s.last() {
        if b.is_ascii_whitespace() {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_split_and_crlf() {
        let sample = b"Preamble\r\n\r\nLOCUS       A 10 bp DNA linear BCT 01-JAN-2026\r\n//\r\n\r\nLOCUS       B 10 bp DNA linear BCT 01-JAN-2026\r\n//";
        let prep = prepare_input(sample).unwrap();
        assert!(prep.crlf);
        assert!(prep.no_final_newline);
        assert!(!prep.was_gzip);
        let split = split_records(&prep.normalized);
        assert_eq!(split.records.len(), 2);
        let mut rebuilt = Vec::new();
        rebuilt.extend_from_slice(split.preamble);
        for r in &split.records {
            rebuilt.extend_from_slice(r.raw);
            rebuilt.extend_from_slice(r.gap_after);
        }
        let restored = restore_original_bytes(&rebuilt, prep.crlf);
        assert_eq!(restored, sample);
    }
}
