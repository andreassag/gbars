pub mod convert;
pub mod embl;
pub mod export;
pub mod genbank;
pub mod header;
pub mod location;
pub mod qualifier;
pub mod slice;
pub mod uniprot;
pub mod validate;
pub mod wrap;

use crate::error::{GbarsError, Result};
use crate::io::FlatFileFormat;
use header::Header;
use location::Location;
use qualifier::Qualifier;
use std::borrow::Cow;
use wrap::{WrappedSegments, wrap_location};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    pub key: String,
    pub location: Location,
    /// Raw wrapped location segments (col 22+); `join_with_space = false`.
    pub location_raw: WrappedSegments,
    pub qualifiers: Vec<Qualifier>,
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
            FlatFileFormat::UniProt => uniprot::parse_record(raw),
        }
    }

    pub fn write_original(&self, out: &mut Vec<u8>) {
        match self.format {
            FlatFileFormat::GenBank => genbank::write_original(self, out),
            FlatFileFormat::Embl => embl::write_original(self, out),
            FlatFileFormat::UniProt => uniprot::write_original(self, out),
        }
    }

    pub fn write_canonical(&self, target_format: FlatFileFormat, out: &mut Vec<u8>) {
        match target_format {
            FlatFileFormat::GenBank => genbank::write_canonical(self, out),
            FlatFileFormat::Embl => embl::write_canonical(self, out),
            FlatFileFormat::UniProt => uniprot::write_canonical(self, out),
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
        if let Some(uid) = self.header.uniprot_id() {
            return uid.length;
        }
        0
    }

    pub fn is_circular(&self) -> bool {
        self.header.is_circular()
    }

    pub fn extract_feature_dna(&self, feat: &Feature) -> Result<Vec<u8>> {
        let seq = self
            .sequence
            .as_ref()
            .ok_or_else(|| GbarsError::NotFound("record has no sequence".into()))?;
        let gs = |s: u64, e: u64| slice_residues_borrowed(&seq.residues, s, e);
        crate::codec::translate::extract_spliced_dna(feat, &gs)
            .ok_or_else(|| GbarsError::Format("cannot extract spliced DNA for feature".into()))
    }

    pub fn translate_feature(&self, feat: &Feature) -> Option<String> {
        if let Some(tr) = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "translation")
            .and_then(|q| q.value.as_ref())
            .filter(|v| !v.is_empty())
        {
            return Some(tr.clone());
        }
        let seq = self.sequence.as_ref()?;
        let gs = |s: u64, e: u64| slice_residues_borrowed(&seq.residues, s, e);
        crate::codec::translate::translate_feature(feat, &gs)
    }
}

#[inline]
pub(crate) fn slice_residues_borrowed<'a>(
    residues: &'a [u8],
    start: u64,
    end: u64,
) -> Option<Cow<'a, [u8]>> {
    let si = start as usize;
    let ei = end as usize;
    if si == 0 || ei < si || ei > residues.len() {
        None
    } else {
        Some(Cow::Borrowed(&residues[si - 1..ei]))
    }
}

pub(crate) fn write_record_original(
    rec: &Record,
    is_embl: bool,
    seq_writer: fn(&[u8], &mut Vec<u8>),
    out: &mut Vec<u8>,
) {
    for f in &rec.header.fields {
        for l in &f.raw_lines {
            out.extend_from_slice(l);
            out.push(b'\n');
        }
    }
    for hl in &rec.features_header_lines {
        out.extend_from_slice(hl);
        out.push(b'\n');
    }
    if let Some(fb) = &rec.features_fallback {
        out.extend_from_slice(fb);
    } else {
        genbank::write_feature_lines_raw(&rec.features, is_embl, out);
    }
    for ml in &rec.mid_lines {
        out.extend_from_slice(ml);
        out.push(b'\n');
    }
    if let Some(seq) = &rec.sequence {
        out.extend_from_slice(&seq.header_line);
        out.push(b'\n');
        if let Some(fb) = &seq.body_fallback {
            out.extend_from_slice(fb);
        } else {
            seq_writer(&seq.residues, out);
        }
    }
    out.extend_from_slice(&rec.terminator);
}

pub(crate) fn write_features_canonical(
    features: &[Feature],
    is_embl: bool,
    max_width: usize,
    out: &mut Vec<u8>,
) {
    let (key_prefix, cont_prefix): (&[u8], &[u8]) = if is_embl {
        (b"FT   ", b"FT                   ")
    } else {
        (b"     ", b"                     ")
    };
    for feat in features {
        out.extend_from_slice(key_prefix);
        let kb = feat.key.as_bytes();
        out.extend_from_slice(kb);
        if kb.len() < 16 {
            out.resize(out.len() + (16 - kb.len()), b' ');
        }
        let loc_lines = wrap_location(&feat.location.to_string(), max_width);
        out.extend_from_slice(loc_lines[0].as_bytes());
        out.push(b'\n');
        for l in &loc_lines[1..] {
            out.extend_from_slice(cont_prefix);
            out.extend_from_slice(l.as_bytes());
            out.push(b'\n');
        }
        for q in &feat.qualifiers {
            for line in q.format_canonical(max_width) {
                out.extend_from_slice(cont_prefix);
                out.extend_from_slice(line.as_bytes());
                out.push(b'\n');
            }
        }
    }
}

pub(crate) fn parse_features_with_fallback(
    feat_lines: &[&[u8]],
    is_embl: bool,
) -> (Vec<Feature>, Option<Vec<u8>>) {
    let mut orig = Vec::new();
    for l in feat_lines {
        orig.extend_from_slice(l);
        orig.push(b'\n');
    }
    match genbank::parse_feature_lines(feat_lines, is_embl) {
        Some(parsed) => {
            let mut check = Vec::with_capacity(orig.len());
            genbank::write_feature_lines_raw(&parsed, is_embl, &mut check);
            if check == orig {
                (parsed, None)
            } else {
                (Vec::new(), Some(orig))
            }
        }
        None => (Vec::new(), Some(orig)),
    }
}

pub(crate) fn parse_sequence_with_fallback(
    header_line: Vec<u8>,
    seq_lines: &[&[u8]],
    seq_writer: fn(&[u8], &mut Vec<u8>),
) -> Sequence {
    let mut residues = Vec::with_capacity(seq_lines.len() * 60);
    let mut raw_body = Vec::with_capacity(seq_lines.len() * 76);
    for l in seq_lines {
        raw_body.extend_from_slice(l);
        raw_body.push(b'\n');
        for &b in *l {
            if b.is_ascii_alphabetic() {
                residues.push(b);
            }
        }
    }
    let mut canonical_body = Vec::with_capacity(raw_body.len());
    seq_writer(&residues, &mut canonical_body);
    let body_fallback = if canonical_body == raw_body {
        None
    } else {
        Some(raw_body)
    };
    Sequence {
        header_line,
        residues,
        body_fallback,
    }
}

/// Write `val` right-aligned in a field of width `width` using ASCII spaces on the stack.
#[inline]
pub(crate) fn write_right_aligned_usize(mut val: usize, width: usize, out: &mut Vec<u8>) {
    let mut buf = [b' '; 20];
    let mut i = 20;
    if val == 0 {
        i -= 1;
        buf[i] = b'0';
    } else {
        while val > 0 && i > 0 {
            i -= 1;
            buf[i] = b'0' + (val % 10) as u8;
            val /= 10;
        }
    }
    let digits = 20 - i;
    let start = if digits < width {
        20 - width.min(20)
    } else {
        i
    };
    out.extend_from_slice(&buf[start..20]);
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
