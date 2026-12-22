use crate::error::{GbarsError, Result};
use crate::format::header::{Header, HeaderField};
use crate::format::{
    Record, parse_features_with_fallback, parse_sequence_with_fallback, split_lines_no_eol,
    write_features_canonical, write_record_original, write_right_aligned_usize,
};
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
        let (parsed, fb) = parse_features_with_fallback(&lines[feat_start..idx], true);
        features = parsed;
        features_fallback = fb;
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
        sequence = Some(parse_sequence_with_fallback(
            header_line,
            &lines[seq_start..idx],
            write_seq_body_preserving_case,
        ));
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
    write_record_original(rec, true, write_seq_body_preserving_case, out);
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
        write_features_canonical(&rec.features, true, 59, out);
        out.extend_from_slice(b"XX\n");
    }
    for ml in &rec.mid_lines {
        out.extend_from_slice(ml);
        out.push(b'\n');
    }
    if let Some(seq) = &rec.sequence {
        out.extend_from_slice(format_sq_header(&seq.residues).as_bytes());
        out.push(b'\n');
        write_canonical_seq_body(&seq.residues, out);
    }
    out.extend_from_slice(b"//\n");
}

pub fn format_sq_header(residues: &[u8]) -> String {
    let (a, c, g, t, o) = count_bases(residues);
    format!(
        "SQ   Sequence {} BP; {} A; {} C; {} G; {} T; {} other;",
        residues.len(),
        a,
        c,
        g,
        t,
        o
    )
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
    let lines = residues.len().div_ceil(60);
    out.reserve(lines * 81);
    let mut pos = 0usize;
    let mut lower_buf = [0u8; 10];
    for chunk in residues.chunks(60) {
        let line_start = out.len();
        out.extend_from_slice(b"     ");
        for (idx, grp) in chunk.chunks(10).enumerate() {
            if idx > 0 {
                out.push(b' ');
            }
            if force_lower {
                for (d, &s) in lower_buf.iter_mut().zip(grp.iter()) {
                    *d = s.to_ascii_lowercase();
                }
                out.extend_from_slice(&lower_buf[..grp.len()]);
            } else {
                out.extend_from_slice(grp);
            }
        }
        let cur_len = out.len() - line_start;
        if cur_len < 70 {
            out.resize(out.len() + (70 - cur_len), b' ');
        }
        pos += chunk.len();
        write_right_aligned_usize(pos, 10, out);
        out.push(b'\n');
    }
}
