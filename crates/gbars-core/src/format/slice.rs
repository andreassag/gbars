use crate::error::{GbarsError, Result};
use crate::format::embl::{count_bases, format_sq_header};
use crate::format::header::{Header, HeaderField};
use crate::format::location::Location;
use crate::format::qualifier::Qualifier;
use crate::format::wrap::{WrappedSegments, wrap_location};
use crate::format::{Feature, Record, Sequence};
use crate::io::FlatFileFormat;

/// Slice a `Record` to the 1-based inclusive range `[start, end]`.
/// Supports circular origin wrap-around when `start > end` and the record topology is `circular`.
pub fn slice_record(rec: &Record, start: u64, end: u64) -> Result<Record> {
    slice_record_with_residues(rec, start, end, None)
}

/// Slice a `Record` to `[start, end]`, optionally supplying already-sliced residues
/// (used for external `SeqChunk` records so the full chromosome is never materialized).
pub fn slice_record_with_residues(
    rec: &Record,
    start: u64,
    end: u64,
    pre_sliced_residues: Option<Vec<u8>>,
) -> Result<Record> {
    let total_len = rec.sequence_len();
    if start == 0 || end == 0 {
        return Err(GbarsError::Format(
            "slice coordinates must be 1-based (>= 1)".into(),
        ));
    }
    let is_circular = rec.is_circular();

    if start > end && !is_circular {
        return Err(GbarsError::Format(format!(
            "slice start ({start}) > end ({end}) on linear record"
        )));
    }
    if total_len > 0 && (start > total_len || end > total_len) {
        return Err(GbarsError::Format(format!(
            "slice {start}..{end} out of bounds for length {total_len}"
        )));
    }

    let (slice_len, segments_spec): (u64, Vec<(u64, u64, u64)>) = if start <= end {
        let len = end - start + 1;
        (len, vec![(start, end, 0)])
    } else {
        // Circular wrap: [start..=total_len] then [1..=end]
        let first_len = total_len - start + 1;
        (
            first_len + end,
            vec![(start, total_len, 0), (1, end, first_len)],
        )
    };

    // Slice sequence
    let new_seq = if let Some(residues) = pre_sliced_residues {
        let header_line = match rec.format {
            FlatFileFormat::GenBank => b"ORIGIN      ".to_vec(),
            FlatFileFormat::Embl | FlatFileFormat::UniProt => {
                format_sq_header(&residues).into_bytes()
            }
        };
        Some(Sequence {
            header_line,
            residues,
            body_fallback: None,
        })
    } else {
        rec.sequence.as_ref().map(|seq| {
            let mut residues = Vec::with_capacity(slice_len as usize);
            for &(s, e, _) in &segments_spec {
                let si = (s as usize).saturating_sub(1);
                let ei = (e as usize).min(seq.residues.len());
                if si < ei {
                    residues.extend_from_slice(&seq.residues[si..ei]);
                }
            }
            let header_line = match rec.format {
                FlatFileFormat::GenBank => b"ORIGIN      ".to_vec(),
                FlatFileFormat::Embl | FlatFileFormat::UniProt => {
                    format_sq_header(&residues).into_bytes()
                }
            };
            Sequence {
                header_line,
                residues,
                body_fallback: None,
            }
        })
    };

    // Slice features
    let mut new_features = Vec::new();
    for feat in &rec.features {
        if feat.key == "source" && feat.location.span() == Some((1, total_len)) {
            let new_loc = Location::Range {
                start: 1,
                end: slice_len,
                start_fuzzy: false,
                end_fuzzy: false,
            };
            let loc_str = new_loc.to_string();
            let mut quals = feat.qualifiers.clone();
            for q in &mut quals {
                q.raw_segments = None;
            }
            new_features.push(Feature {
                key: feat.key.clone(),
                location: new_loc,
                location_raw: WrappedSegments::from_single(loc_str.into_bytes(), false),
                qualifiers: quals,
            });
            continue;
        }

        // Slice against each segment in `segments_spec`
        let mut sliced_locs = Vec::new();
        let mut total_removed_5prime = 0u64;
        let mut any_truncated = false;
        for &(ws, we, out_offset) in &segments_spec {
            let (sloc, rem5, trunc) = slice_location(&feat.location, ws, we, out_offset);
            if let Some(l) = sloc {
                sliced_locs.push(l);
                total_removed_5prime = rem5;
                any_truncated |= trunc;
            }
        }
        if sliced_locs.is_empty() {
            continue;
        }
        let final_loc = if sliced_locs.len() == 1 {
            sliced_locs.into_iter().next().unwrap()
        } else {
            Location::Join(sliced_locs)
        };

        let loc_lines = wrap_location(&final_loc.to_string(), 58);
        let location_raw = WrappedSegments {
            segments: loc_lines.into_iter().map(|s| s.into_bytes()).collect(),
            join_with_space: false,
        };

        let mut quals = Vec::new();
        let mut old_cs: u8 = 1;
        for q in &feat.qualifiers {
            if q.name == "codon_start" {
                if let Some(v) = &q.value
                    && let Ok(cs) = v.trim().parse::<u8>()
                {
                    old_cs = cs;
                }
                if any_truncated && feat.key == "CDS" {
                    continue; // recomputed below
                }
            }
            if any_truncated && feat.key == "CDS" && q.name == "translation" {
                continue; // drop stale translation on truncated CDS
            }
            let mut qc = q.clone();
            qc.raw_segments = None;
            quals.push(qc);
        }
        if any_truncated && feat.key == "CDS" {
            let new_cs =
                ((old_cs as i64 - 1 - total_removed_5prime as i64).rem_euclid(3) + 1) as u8;
            quals.push(Qualifier::new_unquoted("codon_start", new_cs.to_string()));
        }

        new_features.push(Feature {
            key: feat.key.clone(),
            location: final_loc,
            location_raw,
            qualifiers: quals,
        });
    }

    // Update header: LOCUS/ID length & topology = linear, plus COMMENT/CC
    let acc_ver = rec
        .header
        .version()
        .or_else(|| rec.header.primary_accession())
        .unwrap_or_else(|| "unknown".into());
    let comment_text = format!("Region {start}..{end} extracted from {acc_ver} by gbars.");

    let mut new_fields = Vec::with_capacity(rec.header.fields.len() + 1);
    let mut added_comment = false;
    for f in &rec.header.fields {
        if f.keyword == "LOCUS" {
            if let Some(mut l) = rec.header.locus() {
                l.length = slice_len;
                l.topology = "linear".to_string();
                let strand_col = l.strand.as_deref().unwrap_or("   ");
                let line = format!(
                    "LOCUS       {:<16} {:>11} {} {}{:<7} {:<8} {:<3} {}",
                    l.name,
                    l.length,
                    l.unit,
                    strand_col,
                    l.mol_type,
                    l.topology,
                    l.division,
                    l.date
                );
                new_fields.push(HeaderField {
                    keyword: "LOCUS".into(),
                    value: line[12..].to_string(),
                    raw_lines: vec![line.into_bytes()],
                });
                continue;
            }
        } else if f.keyword == "ID"
            && let Some(mut id) = rec.header.embl_id()
        {
            id.length = slice_len;
            id.topology = "linear".to_string();
            let line = format!(
                "ID   {}; {}; {}; {}; {}; {}; {} {}.",
                id.accession,
                id.sv,
                id.topology,
                id.mol_type,
                id.data_class,
                id.division,
                id.length,
                id.unit
            );
            new_fields.push(HeaderField {
                keyword: "ID".into(),
                value: line[5..].to_string(),
                raw_lines: vec![line.into_bytes()],
            });
            continue;
        }
        new_fields.push(f.clone());
    }

    if !added_comment {
        match rec.format {
            FlatFileFormat::GenBank => {
                let line = format!("COMMENT     {comment_text}");
                new_fields.push(HeaderField {
                    keyword: "COMMENT".into(),
                    value: comment_text,
                    raw_lines: vec![line.into_bytes()],
                });
            }
            FlatFileFormat::Embl | FlatFileFormat::UniProt => {
                let line = format!("CC   {comment_text}");
                new_fields.push(HeaderField {
                    keyword: "CC".into(),
                    value: comment_text,
                    raw_lines: vec![line.into_bytes()],
                });
                new_fields.push(HeaderField {
                    keyword: "XX".into(),
                    value: String::new(),
                    raw_lines: vec![b"XX".to_vec()],
                });
            }
        }
        added_comment = true;
    }
    let _ = added_comment;

    // Recompute BASE COUNT if present in mid_lines
    let mut new_mid = Vec::new();
    for ml in &rec.mid_lines {
        if ml.starts_with(b"BASE COUNT") {
            if let Some(seq) = &new_seq {
                let (a, c, g, t, o) = count_bases(&seq.residues);
                if o > 0 {
                    new_mid.push(
                        format!(
                            "BASE COUNT  {:>7} a {:>7} c {:>7} g {:>7} t {:>7} others",
                            a, c, g, t, o
                        )
                        .into_bytes(),
                    );
                } else {
                    new_mid.push(
                        format!("BASE COUNT  {:>7} a {:>7} c {:>7} g {:>7} t", a, c, g, t)
                            .into_bytes(),
                    );
                }
            }
        } else if !ml.starts_with(b"CONTIG") && !ml.starts_with(b"CO   ") {
            new_mid.push(ml.clone());
        }
    }

    let features_header_lines = match rec.format {
        FlatFileFormat::GenBank => vec![b"FEATURES             Location/Qualifiers".to_vec()],
        FlatFileFormat::Embl => vec![
            b"FH   Key             Location/Qualifiers".to_vec(),
            b"FH".to_vec(),
        ],
        FlatFileFormat::UniProt => Vec::new(),
    };

    Ok(Record {
        format: rec.format,
        header: Header { fields: new_fields },
        features_header_lines,
        features: new_features,
        features_fallback: None,
        mid_lines: new_mid,
        sequence: new_seq,
        terminator: b"//\n".to_vec(),
    })
}

/// Slice `loc` to `[ws, we]` (1-based inclusive) and shift coordinates by `-(ws - 1) + out_offset`.
/// Returns `(sliced_loc, removed_5prime_bases, was_truncated)`.
fn slice_location(
    loc: &Location,
    ws: u64,
    we: u64,
    out_offset: u64,
) -> (Option<Location>, u64, bool) {
    slice_loc_inner(loc, ws, we, out_offset, false)
}

fn slice_loc_inner(
    loc: &Location,
    ws: u64,
    we: u64,
    out_offset: u64,
    complemented: bool,
) -> (Option<Location>, u64, bool) {
    match loc {
        Location::Single { pos, fuzzy } => {
            if *pos < ws || *pos > we {
                (None, 1, true)
            } else {
                (
                    Some(Location::Single {
                        pos: *pos - ws + 1 + out_offset,
                        fuzzy: *fuzzy,
                    }),
                    0,
                    false,
                )
            }
        }
        Location::Range {
            start,
            end,
            start_fuzzy,
            end_fuzzy,
        } => {
            if *end < ws || *start > we {
                (None, end - start + 1, true)
            } else {
                let ns = (*start).max(ws) - ws + 1 + out_offset;
                let ne = (*end).min(we) - ws + 1 + out_offset;
                let nsf = *start_fuzzy || (*start < ws);
                let nef = *end_fuzzy || (*end > we);
                let trunc = *start < ws || *end > we;
                let rem5 = if complemented {
                    end.saturating_sub(we)
                } else {
                    ws.saturating_sub(*start)
                };
                (
                    Some(Location::Range {
                        start: ns,
                        end: ne,
                        start_fuzzy: nsf,
                        end_fuzzy: nef,
                    }),
                    rem5,
                    trunc,
                )
            }
        }
        Location::Between { left, right } => {
            if *right < ws || *left > we {
                (None, 0, true)
            } else if *left >= ws && *right <= we {
                (
                    Some(Location::Between {
                        left: *left - ws + 1 + out_offset,
                        right: *right - ws + 1 + out_offset,
                    }),
                    0,
                    false,
                )
            } else {
                (None, 0, true)
            }
        }
        Location::OneOf { start, end } => {
            if *end < ws || *start > we {
                (None, 0, true)
            } else {
                (
                    Some(Location::OneOf {
                        start: (*start).max(ws) - ws + 1 + out_offset,
                        end: (*end).min(we) - ws + 1 + out_offset,
                    }),
                    0,
                    *start < ws || *end > we,
                )
            }
        }
        Location::Remote { .. } | Location::Gap { .. } => (None, 0, true),
        Location::Complement(inner) => {
            let (sl, rem5, trunc) = slice_loc_inner(inner, ws, we, out_offset, !complemented);
            (sl.map(|l| Location::Complement(Box::new(l))), rem5, trunc)
        }
        Location::Join(parts) | Location::Order(parts) => {
            let is_order = matches!(loc, Location::Order(_));
            let mut kept = Vec::new();
            let mut rem5_total = 0u64;
            let mut seen_kept = false;
            let mut trunc = false;

            let iter: Box<dyn Iterator<Item = &Location>> = if complemented {
                Box::new(parts.iter().rev())
            } else {
                Box::new(parts.iter())
            };

            for p in iter {
                let (sl, r5, t) = slice_loc_inner(p, ws, we, out_offset, complemented);
                trunc |= t;
                match sl {
                    Some(l) => {
                        if !seen_kept {
                            rem5_total += r5;
                            seen_kept = true;
                        }
                        kept.push(l);
                    }
                    None => {
                        if !seen_kept {
                            rem5_total += r5;
                        }
                    }
                }
            }
            if complemented {
                kept.reverse();
            }
            if kept.is_empty() {
                (None, rem5_total, true)
            } else if kept.len() == 1 {
                (Some(kept.into_iter().next().unwrap()), rem5_total, trunc)
            } else if is_order {
                (Some(Location::Order(kept)), rem5_total, trunc)
            } else {
                (Some(Location::Join(kept)), rem5_total, trunc)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codon_start_recompute_on_5prime_truncation() {
        // Plus strand CDS 10..30, slice 11..30 removes 1 base -> new codon_start = 3
        let loc = Location::parse("10..30").unwrap();
        let (sl, rem5, trunc) = slice_location(&loc, 11, 30, 0);
        assert!(trunc);
        assert_eq!(rem5, 1);
        assert_eq!(sl.unwrap().to_string(), "<1..20");
        let new_cs = ((1i64 - 1 - rem5 as i64).rem_euclid(3) + 1) as u8;
        assert_eq!(new_cs, 3);

        // Minus strand CDS complement(10..30), slice 10..28 removes 2 bases from 5' (right) -> new codon_start = 2
        let loc_m = Location::parse("complement(10..30)").unwrap();
        let (sl_m, rem5_m, trunc_m) = slice_location(&loc_m, 10, 28, 0);
        assert!(trunc_m);
        assert_eq!(rem5_m, 2);
        assert_eq!(sl_m.unwrap().to_string(), "complement(1..>19)");
        let new_cs_m = ((1i64 - 1 - rem5_m as i64).rem_euclid(3) + 1) as u8;
        assert_eq!(new_cs_m, 2);
    }
}
