use crate::error::{GbarsError, Result};
use crate::format::header::{Header, HeaderField};
use crate::format::{
    Record, parse_features_with_fallback, parse_sequence_with_fallback, split_lines_no_eol,
    write_features_canonical, write_record_original,
};
use crate::io::FlatFileFormat;

pub fn parse_record(raw: &[u8]) -> Result<Record> {
    let (lines, ends_with_nl) = split_lines_no_eol(raw);
    if lines.is_empty() {
        return Err(GbarsError::Format("empty UniProt record".into()));
    }

    let mut idx = 0;
    let mut header_fields: Vec<HeaderField> = Vec::new();

    // 1. Header lines until FT, SQ, or //
    while idx < lines.len() {
        let line = lines[idx];
        if line == b"//" || line.starts_with(b"FT") || line.starts_with(b"SQ") {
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

        let should_merge = matches!(
            code.as_str(),
            "AC" | "DE" | "GN" | "OC" | "RA" | "RG" | "RT" | "RL" | "CC" | "KW"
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

    // 2. FT feature lines (UniProt has no FH header line)
    let mut features = Vec::new();
    let mut features_fallback = None;
    if idx < lines.len() && lines[idx].starts_with(b"FT") {
        let feat_start = idx;
        while idx < lines.len() && lines[idx].starts_with(b"FT") {
            idx += 1;
        }
        let (parsed, fb) = parse_features_with_fallback(&lines[feat_start..idx], true);
        features = parsed;
        features_fallback = fb;
    }

    // 3. Mid lines before SQ or //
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
            write_uniprot_seq_body,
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
        format: FlatFileFormat::UniProt,
        header: Header {
            fields: header_fields,
        },
        features_header_lines: Vec::new(),
        features,
        features_fallback,
        mid_lines,
        sequence,
        terminator,
    })
}

pub fn write_original(rec: &Record, out: &mut Vec<u8>) {
    write_record_original(rec, true, write_uniprot_seq_body, out);
}

pub fn write_canonical(rec: &Record, out: &mut Vec<u8>) {
    for f in &rec.header.fields {
        for l in &f.raw_lines {
            out.extend_from_slice(l);
            out.push(b'\n');
        }
    }
    write_features_canonical(&rec.features, true, 59, out);
    for ml in &rec.mid_lines {
        out.extend_from_slice(ml);
        out.push(b'\n');
    }
    if let Some(seq) = &rec.sequence {
        out.extend_from_slice(&seq.header_line);
        out.push(b'\n');
        write_uniprot_seq_body(&seq.residues, out);
    }
    out.extend_from_slice(&rec.terminator);
}

pub fn write_uniprot_seq_body(residues: &[u8], out: &mut Vec<u8>) {
    for line_chunk in residues.chunks(60) {
        out.extend_from_slice(b"    ");
        for grp in line_chunk.chunks(10) {
            out.push(b' ');
            out.extend_from_slice(grp);
        }
        out.push(b'\n');
    }
}
