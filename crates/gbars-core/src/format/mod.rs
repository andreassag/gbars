pub mod convert;
pub mod embl;
pub mod genbank;
pub mod header;
pub mod location;
pub mod qualifier;
pub mod slice;
pub mod validate;
pub mod wrap;

use crate::error::Result;
use crate::io::FlatFileFormat;
use header::Header;
use location::Location;
use qualifier::Qualifier;
use wrap::WrappedSegments;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    pub key: String,
    pub location: Location,
    /// Raw wrapped location segments (col 22+); `join_with_space = false`.
    pub location_raw: WrappedSegments,
    pub qualifiers: Vec<Qualifier>,
    /// If parsing a feature failed, raw bytes of that feature's lines are kept here.
    pub raw_fallback: Option<Vec<u8>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sequence {
    /// The `ORIGIN...` or `SQ   ...` header line (without trailing `\n`).
    pub header_line: Vec<u8>,
    /// Raw ASCII residues in sequence order, preserving case.
    pub residues: Vec<u8>,
    /// If the sequence body lines deviate from canonical GenBank/EMBL formatting,
    /// the raw body bytes (after `header_line\n` up to `//`) are stored here.
    pub body_fallback: Option<Vec<u8>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub format: FlatFileFormat,
    pub header: Header,
    /// `FEATURES             Location/Qualifiers` or EMBL `FH...` lines (without `\n`).
    pub features_header_lines: Vec<Vec<u8>>,
    pub features: Vec<Feature>,
    /// If the entire feature table could not be parsed cleanly, raw bytes here.
    pub features_fallback: Option<Vec<u8>>,
    /// Lines between features and sequence/terminator (e.g. `BASE COUNT`, `CONTIG`, `CO`, `XX`).
    pub mid_lines: Vec<Vec<u8>>,
    pub sequence: Option<Sequence>,
    /// Terminator line (typically `b"//\n"` or `b"//"`).
    pub terminator: Vec<u8>,
}

impl Record {
    pub fn parse(raw: &[u8], format: FlatFileFormat) -> Result<Self> {
        match format {
            FlatFileFormat::GenBank => genbank::parse_record(raw),
            FlatFileFormat::Embl => embl::parse_record(raw),
        }
    }

    pub fn write_original(&self, out: &mut Vec<u8>) {
        match self.format {
            FlatFileFormat::GenBank => genbank::write_original(self, out),
            FlatFileFormat::Embl => embl::write_original(self, out),
        }
    }

    pub fn write_canonical(&self, target_format: FlatFileFormat, out: &mut Vec<u8>) {
        match target_format {
            FlatFileFormat::GenBank => genbank::write_canonical(self, out),
            FlatFileFormat::Embl => embl::write_canonical(self, out),
        }
    }

    pub fn sequence_len(&self) -> u64 {
        if let Some(seq) = &self.sequence {
            return seq.residues.len() as u64;
        }
        if let Some(l) = self.header.locus() {
            return l.length;
        }
        if let Some(id) = self.header.embl_id() {
            return id.length;
        }
        0
    }
}

pub(crate) fn split_lines_no_eol(data: &[u8]) -> (Vec<&[u8]>, bool) {
    let mut lines = Vec::new();
    let mut pos = 0;
    let ends_with_nl = data.ends_with(b"\n");
    while pos < data.len() {
        let nl = memchr::memchr(b'\n', &data[pos..]).map(|i| pos + i);
        match nl {
            Some(i) => {
                lines.push(&data[pos..i]);
                pos = i + 1;
            }
            None => {
                lines.push(&data[pos..]);
                break;
            }
        }
    }
    (lines, ends_with_nl)
}
