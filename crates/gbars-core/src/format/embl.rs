use crate::error::{GbarsError, Result};
use crate::format::genbank::{parse_feature_lines, write_feature_lines_raw};
use crate::format::header::{Header, HeaderField};
use crate::format::wrap::wrap_location;
use crate::format::{Record, Sequence, split_lines_no_eol};
use crate::io::FlatFileFormat;

pub fn parse_record(raw: &[u8]) -> Result<Record> {
    let (lines, ends_with_nl) = split_lines_no_eol(raw);
    if lines.is_empty() {
        return Err(GbarsError::Format("empty EMBL record".into()));
    }

    let mut idx = 0;
    let mut header_fields: Vec<HeaderField> = Vec::new();

    // 1. Header section: until FH, CO, SQ, or //
    while idx < lines.len() {
        let line = lines[idx];
        if line == b"//"
            || line.starts_with(b"FH")
            || line.starts_with(b"CO   ")
            || line.starts_with(b"SQ   ")
        {
            break;
        }
        let code = if line.len() >= 2 {
            String::from_utf8_lossy(&line[..2]).into_owned()
        } else {
            String::from_utf8_lossy(line).into_owned()
        };
        let val = if line.len() > 5 {
            String::from_utf8_lossy(&line[5..]).into_owned()
        } else {
            String::new()
        };

        // Group consecutive lines with the same 2-letter code (except XX, RN, DT, RX, DR)
        let should_merge = matches!(
            code.as_str(),
            "AC" | "DE" | "KW" | "OC" | "RA" | "RG" | "RT" | "RL" | "CC" | "AS"
        ) && header_fields
            .last()
            .map(|f| f.keyword == code)
            .unwrap_or(false);

        if should_merge {
            let last = header_fields.last_mut().unwrap();
            last.raw_lines.push(line.to_vec());
            if !last.value.is_empty() && !val.is_empty() {
                last.value.push(' ');
            }
            last.value.push_str(val.trim_end());
        } else {
            header_fields.push(HeaderField {
                keyword: code,
                raw_lines: vec![line.to_vec()],
                value: val,
            });
        }
        idx += 1;
    }

    // 2. FH / FT features section
    let mut features_header_lines = Vec::new();
    let mut features = Vec::new();
    let mut features_fallback = None;

    if idx < lines.len() && lines[idx].starts_with(b"FH") {
        while idx < lines.len() && lines[idx].starts_with(b"FH") {
            features_header_lines.push(lines[idx].to_vec());
            idx += 1;
        }
        let feat_start = idx;
        while idx < lines.len() && lines[idx].starts_with(b"FT") {
            idx += 1;
        }
        let feat_lines = &lines[feat_start..idx];
        match parse_feature_lines(feat_lines, true) {
            Some(parsed) => {
                let mut check = Vec::new();
                write_feature_lines_raw(&parsed, true, &mut check);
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

    // 3. Mid lines (XX, CO, etc.) before SQ or //
    let mut mid_lines = Vec::new();
    while idx < lines.len() {
        let line = lines[idx];
        if line == b"//" || line.starts_with(b"SQ") {
            break;
        }
        mid_lines.push(line.to_vec());
        idx += 1;
    }

    // 4. SQ sequence section
    let mut sequence = None;
    if idx < lines.len() && lines[idx].starts_with(b"SQ") {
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
        format: FlatFileFormat::Embl,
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
        write_feature_lines_raw(&rec.features, true, out);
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
    if !rec.features.is_empty() {
        out.extend_from_slice(b"FH   Key             Location/Qualifiers\nFH\n");
        for feat in &rec.features {
            out.extend_from_slice(b"FT   ");
            let kb = feat.key.as_bytes();
            out.extend_from_slice(kb);
            if kb.len() < 16 {
                out.resize(out.len() + (16 - kb.len()), b' ');
            }
            let loc_lines = wrap_location(&feat.location.to_string(), 59);
            out.extend_from_slice(loc_lines[0].as_bytes());
            out.push(b'\n');
            for l in &loc_lines[1..] {
                out.extend_from_slice(b"FT                   ");
                out.extend_from_slice(l.as_bytes());
                out.push(b'\n');
            }
            for q in &feat.qualifiers {
                for line in q.format_canonical(59) {
                    out.extend_from_slice(b"FT                   ");
                    out.extend_from_slice(line.as_bytes());
                    out.push(b'\n');
                }
            }
        }
        out.extend_from_slice(b"XX\n");
    }
    for ml in &rec.mid_lines {
        out.extend_from_slice(ml);
        out.push(b'\n');
    }
    if let Some(seq) = &rec.sequence {
        let (a, c, g, t, o) = count_bases(&seq.residues);
        let sq_line = format!(
            "SQ   Sequence {} BP; {} A; {} C; {} G; {} T; {} other;\n",
            seq.residues.len(),
            a,
            c,
            g,
            t,
            o
        );
        out.extend_from_slice(sq_line.as_bytes());
        write_canonical_seq_body(&seq.residues, out);
    }
    out.extend_from_slice(b"//\n");
}

pub fn count_bases(residues: &[u8]) -> (usize, usize, usize, usize, usize) {
    let (mut a, mut c, mut g, mut t, mut o) = (0, 0, 0, 0, 0);
    for &b in residues {
        match b.to_ascii_lowercase() {
            b'a' => a += 1,
            b'c' => c += 1,
            b'g' => g += 1,
            b't' => t += 1,
            _ => o += 1,
        }
    }
    (a, c, g, t, o)
}

pub fn write_canonical_seq_body(residues: &[u8], out: &mut Vec<u8>) {
    write_seq_body_inner(residues, true, out);
}

pub fn write_seq_body_preserving_case(residues: &[u8], out: &mut Vec<u8>) {
    write_seq_body_inner(residues, false, out);
}

fn write_seq_body_inner(residues: &[u8], force_lower: bool, out: &mut Vec<u8>) {
    use std::io::Write;
    let mut pos = 0usize;
    for chunk in residues.chunks(60) {
        let line_start = out.len();
        out.extend_from_slice(b"     ");
        for (idx, grp) in chunk.chunks(10).enumerate() {
            if idx > 0 {
                out.push(b' ');
            }
            for &b in grp {
                out.push(if force_lower {
                    b.to_ascii_lowercase()
                } else {
                    b
                });
            }
        }
        let cur_len = out.len() - line_start;
        if cur_len < 70 {
            out.resize(out.len() + (70 - cur_len), b' ');
        }
        pos += chunk.len();
        let _ = writeln!(out, "{:>10}", pos);
    }
}
