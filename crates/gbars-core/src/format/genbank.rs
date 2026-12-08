use crate::error::{GbarsError, Result};
use crate::format::header::{Header, HeaderField};
use crate::format::location::Location;
use crate::format::qualifier::Qualifier;
use crate::format::wrap::{WrappedSegments, wrap_location};
use crate::format::{Feature, Record, Sequence, split_lines_no_eol};
use crate::io::FlatFileFormat;

pub fn parse_record(raw: &[u8]) -> Result<Record> {
    let (lines, ends_with_nl) = split_lines_no_eol(raw);
    if lines.is_empty() {
        return Err(GbarsError::Format("empty GenBank record".into()));
    }

    let mut idx = 0;
    let mut header_fields: Vec<HeaderField> = Vec::new();

    // 1. Header section: until FEATURES, BASE COUNT, CONTIG, ORIGIN, or //
    while idx < lines.len() {
        let line = lines[idx];
        if line == b"//"
            || line.starts_with(b"FEATURES")
            || line.starts_with(b"ORIGIN")
            || line.starts_with(b"CONTIG")
            || line.starts_with(b"BASE COUNT")
        {
            break;
        }
        let is_cont = line.len() >= 12 && line[..12].iter().all(|&b| b == b' ');
        if is_cont && !header_fields.is_empty() {
            let last = header_fields.last_mut().unwrap();
            last.raw_lines.push(line.to_vec());
            let rest = String::from_utf8_lossy(&line[12..]).into_owned();
            if !last.value.is_empty() && !rest.is_empty() {
                last.value.push(' ');
            }
            last.value.push_str(rest.trim_end());
        } else {
            let kw_end = line.len().min(12);
            let kw = String::from_utf8_lossy(&line[..kw_end])
                .trim_end()
                .to_string();
            let val = if line.len() > 12 {
                String::from_utf8_lossy(&line[12..]).into_owned()
            } else {
                String::new()
            };
            header_fields.push(HeaderField {
                keyword: kw,
                raw_lines: vec![line.to_vec()],
                value: val,
            });
        }
        idx += 1;
    }

    // 2. FEATURES section
    let mut features_header_lines = Vec::new();
    let mut features = Vec::new();
    let mut features_fallback = None;

    if idx < lines.len() && lines[idx].starts_with(b"FEATURES") {
        features_header_lines.push(lines[idx].to_vec());
        idx += 1;
        let feat_start = idx;
        while idx < lines.len() {
            let line = lines[idx];
            if line == b"//"
                || line.starts_with(b"ORIGIN")
                || line.starts_with(b"CONTIG")
                || line.starts_with(b"BASE COUNT")
                || (!line.is_empty() && line[0] != b' ')
            {
                break;
            }
            idx += 1;
        }
        let feat_lines = &lines[feat_start..idx];
        match parse_feature_lines(feat_lines, false) {
            Some(parsed) => {
                // Verify exact round-trip of feature lines
                let mut check = Vec::new();
                write_feature_lines_raw(&parsed, false, &mut check);
                let mut orig = Vec::new();
                for l in feat_lines {
                    orig.extend_from_slice(l);
                    orig.push(b'\n');
                }
                if check == orig {
                    features = parsed;
                } else {
                    features_fallback = Some(orig);
                }
            }
            None => {
                let mut orig = Vec::new();
                for l in feat_lines {
                    orig.extend_from_slice(l);
                    orig.push(b'\n');
                }
                features_fallback = Some(orig);
            }
        }
    }

    // 3. Mid lines (BASE COUNT, CONTIG, etc.) before ORIGIN or //
    let mut mid_lines = Vec::new();
    while idx < lines.len() {
        let line = lines[idx];
        if line == b"//" || line.starts_with(b"ORIGIN") {
            break;
        }
        mid_lines.push(line.to_vec());
        idx += 1;
    }

    // 4. ORIGIN sequence section
    let mut sequence = None;
    if idx < lines.len() && lines[idx].starts_with(b"ORIGIN") {
        let header_line = lines[idx].to_vec();
        idx += 1;
        let seq_start = idx;
        while idx < lines.len() && lines[idx] != b"//" {
            idx += 1;
        }
        let seq_lines = &lines[seq_start..idx];
        let mut residues = Vec::with_capacity(seq_lines.len() * 60);
        let mut raw_body = Vec::new();
        for l in seq_lines {
            raw_body.extend_from_slice(l);
            raw_body.push(b'\n');
            for &b in *l {
                if b.is_ascii_alphabetic() {
                    residues.push(b);
                }
            }
        }
        let mut canonical_body = Vec::new();
        write_seq_body_preserving_case(&residues, &mut canonical_body);
        let body_fallback = if canonical_body == raw_body {
            None
        } else {
            Some(raw_body)
        };
        sequence = Some(Sequence {
            header_line,
            residues,
            body_fallback,
        });
    }

    // 5. Terminator
    let mut terminator = Vec::new();
    if idx < lines.len() && lines[idx] == b"//" {
        terminator.extend_from_slice(b"//");
        if ends_with_nl {
            terminator.push(b'\n');
        }
    }

    Ok(Record {
        format: FlatFileFormat::GenBank,
        header: Header {
            fields: header_fields,
        },
        features_header_lines,
        features,
        features_fallback,
        mid_lines,
        sequence,
        terminator,
    })
}

pub(crate) fn parse_feature_lines(lines: &[&[u8]], is_embl: bool) -> Option<Vec<Feature>> {
    let mut features = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let (key_bytes, content_start) = if is_embl {
            if !line.starts_with(b"FT   ") || line.len() < 21 {
                return None;
            }
            (&line[5..21], 21)
        } else {
            if line.len() < 21 || !line[..5].iter().all(|&b| b == b' ') {
                return None;
            }
            (&line[5..21], 21)
        };
        if key_bytes.iter().all(|&b| b == b' ') {
            return None;
        }
        let key = String::from_utf8_lossy(key_bytes).trim().to_string();
        let mut loc_segs = vec![line[content_start..].to_vec()];
        i += 1;

        // Collect continuation lines of location until a qualifier `/...` or next feature
        while i < lines.len() {
            let l = lines[i];
            let is_cont = if is_embl {
                l.starts_with(b"FT                   ") && l.len() >= 21
            } else {
                l.len() >= 21 && l[..21].iter().all(|&b| b == b' ')
            };
            if !is_cont {
                break;
            }
            let content = &l[21..];
            if content.starts_with(b"/") {
                break;
            }
            loc_segs.push(content.to_vec());
            i += 1;
        }

        let location_raw = WrappedSegments {
            segments: loc_segs,
            join_with_space: false,
        };
        let loc_str = location_raw.semantic_string_lossy();
        let location = Location::parse(&loc_str).ok()?;

        // Collect qualifiers
        let mut qualifiers = Vec::new();
        while i < lines.len() {
            let l = lines[i];
            let is_cont = if is_embl {
                l.starts_with(b"FT                   ") && l.len() >= 21
            } else {
                l.len() >= 21 && l[..21].iter().all(|&b| b == b' ')
            };
            if !is_cont {
                break;
            }
            let content = &l[21..];
            if !content.starts_with(b"/") {
                return None;
            }
            let mut q_segs = vec![content.to_vec()];
            let mut in_quotes = update_quote_state(false, content, true);
            i += 1;

            while i < lines.len() {
                let nl = lines[i];
                let n_cont = if is_embl {
                    nl.starts_with(b"FT                   ") && nl.len() >= 21
                } else {
                    nl.len() >= 21 && nl[..21].iter().all(|&b| b == b' ')
                };
                if !n_cont {
                    break;
                }
                let n_content = &nl[21..];
                if !in_quotes && n_content.starts_with(b"/") {
                    break;
                }
                in_quotes = update_quote_state(in_quotes, n_content, false);
                q_segs.push(n_content.to_vec());
                i += 1;
            }

            let qual = Qualifier::from_raw_segments(q_segs)?;
            qualifiers.push(qual);
        }

        features.push(Feature {
            key,
            location,
            location_raw,
            qualifiers,
            raw_fallback: None,
        });
    }
    Some(features)
}

/// Track whether we are inside an unclosed `"..."` qualifier value (where `""` is escaped).
fn update_quote_state(mut in_quotes: bool, segment: &[u8], is_first_line: bool) -> bool {
    let start = if is_first_line {
        match segment.iter().position(|&b| b == b'=') {
            Some(eq) => eq + 1,
            None => return false,
        }
    } else {
        0
    };
    let mut j = start;
    while j < segment.len() {
        if segment[j] == b'"' {
            if in_quotes && j + 1 < segment.len() && segment[j + 1] == b'"' {
                j += 2;
                continue;
            }
            in_quotes = !in_quotes;
        }
        j += 1;
    }
    in_quotes
}

pub fn write_feature_lines_raw(features: &[Feature], is_embl: bool, out: &mut Vec<u8>) {
    let cont_prefix: &[u8] = if is_embl {
        b"FT                   "
    } else {
        b"                     "
    };
    for feat in features {
        if let Some(raw) = &feat.raw_fallback {
            out.extend_from_slice(raw);
            continue;
        }
        // First line: prefix + key padded to 16 + loc_segs[0]
        if is_embl {
            out.extend_from_slice(b"FT   ");
        } else {
            out.extend_from_slice(b"     ");
        }
        let key_bytes = feat.key.as_bytes();
        out.extend_from_slice(key_bytes);
        if key_bytes.len() < 16 {
            out.resize(out.len() + (16 - key_bytes.len()), b' ');
        }
        if let Some(first_loc) = feat.location_raw.segments.first() {
            out.extend_from_slice(first_loc);
        }
        out.push(b'\n');
        for seg in feat.location_raw.segments.iter().skip(1) {
            out.extend_from_slice(cont_prefix);
            out.extend_from_slice(seg);
            out.push(b'\n');
        }
        for q in &feat.qualifiers {
            if let Some(raw_q) = &q.raw_segments {
                for seg in &raw_q.segments {
                    out.extend_from_slice(cont_prefix);
                    out.extend_from_slice(seg);
                    out.push(b'\n');
                }
            } else {
                for line in q.format_canonical(58) {
                    out.extend_from_slice(cont_prefix);
                    out.extend_from_slice(line.as_bytes());
                    out.push(b'\n');
                }
            }
        }
    }
}

pub fn write_original(rec: &Record, out: &mut Vec<u8>) {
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
        write_feature_lines_raw(&rec.features, false, out);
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
            write_seq_body_preserving_case(&seq.residues, out);
        }
    }
    out.extend_from_slice(&rec.terminator);
}

pub fn write_canonical(rec: &Record, out: &mut Vec<u8>) {
    for f in &rec.header.fields {
        for l in &f.raw_lines {
            out.extend_from_slice(l);
            out.push(b'\n');
        }
    }
    out.extend_from_slice(b"FEATURES             Location/Qualifiers\n");
    for feat in &rec.features {
        out.extend_from_slice(b"     ");
        let kb = feat.key.as_bytes();
        out.extend_from_slice(kb);
        if kb.len() < 16 {
            out.resize(out.len() + (16 - kb.len()), b' ');
        }
        let loc_lines = wrap_location(&feat.location.to_string(), 58);
        out.extend_from_slice(loc_lines[0].as_bytes());
        out.push(b'\n');
        for l in &loc_lines[1..] {
            out.extend_from_slice(b"                     ");
            out.extend_from_slice(l.as_bytes());
            out.push(b'\n');
        }
        for q in &feat.qualifiers {
            for line in q.format_canonical(58) {
                out.extend_from_slice(b"                     ");
                out.extend_from_slice(line.as_bytes());
                out.push(b'\n');
            }
        }
    }
    for ml in &rec.mid_lines {
        out.extend_from_slice(ml);
        out.push(b'\n');
    }
    if let Some(seq) = &rec.sequence {
        out.extend_from_slice(b"ORIGIN      \n");
        write_canonical_seq_body(&seq.residues, out);
    }
    out.extend_from_slice(b"//\n");
}

pub fn write_canonical_seq_body(residues: &[u8], out: &mut Vec<u8>) {
    write_seq_body_inner(residues, true, out);
}

pub fn write_seq_body_preserving_case(residues: &[u8], out: &mut Vec<u8>) {
    write_seq_body_inner(residues, false, out);
}

fn write_seq_body_inner(residues: &[u8], force_lower: bool, out: &mut Vec<u8>) {
    use std::io::Write;
    let mut pos = 1usize;
    for chunk in residues.chunks(60) {
        let _ = write!(out, "{:>9}", pos);
        for grp in chunk.chunks(10) {
            out.push(b' ');
            for &b in grp {
                out.push(if force_lower {
                    b.to_ascii_lowercase()
                } else {
                    b
                });
            }
        }
        out.push(b'\n');
        pos += chunk.len();
    }
}
