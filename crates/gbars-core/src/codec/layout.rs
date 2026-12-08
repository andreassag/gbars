use crate::codec::varint::{read_bytes, read_uvarint, write_bytes, write_uvarint};
use crate::error::{GbarsError, Result};
use crate::format::qualifier::Qualifier;
use crate::format::wrap::{WrappedSegments, wrap_location};

/// Encode the wrapping layout of a location string relative to its canonical representation.
pub fn encode_location_layout(canonical_loc: &str, raw: &WrappedSegments, out: &mut Vec<u8>) {
    let w58 = wrap_location(canonical_loc, 58);
    if segments_match_strings(&raw.segments, &w58) {
        out.push(0); // canonical 58
        return;
    }
    let w59 = wrap_location(canonical_loc, 59);
    if segments_match_strings(&raw.segments, &w59) {
        out.push(1); // canonical 59
        return;
    }
    if can_reconstruct_from_lengths(canonical_loc.as_bytes(), &raw.segments, false) {
        out.push(2); // explicit lengths on canonical_loc
        write_uvarint(raw.segments.len() as u64, out);
        for s in &raw.segments {
            write_uvarint(s.len() as u64, out);
        }
        return;
    }
    out.push(3); // raw segments
    write_uvarint(raw.segments.len() as u64, out);
    for s in &raw.segments {
        write_bytes(s, out);
    }
}

pub fn decode_location_layout(
    canonical_loc: &str,
    data: &[u8],
    pos: &mut usize,
) -> Result<WrappedSegments> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading location layout".into(),
        ));
    }
    let tag = data[*pos];
    *pos += 1;
    let segments = match tag {
        0 => wrap_location(canonical_loc, 58)
            .into_iter()
            .map(|s| s.into_bytes())
            .collect(),
        1 => wrap_location(canonical_loc, 59)
            .into_iter()
            .map(|s| s.into_bytes())
            .collect(),
        2 => {
            let n = read_uvarint(data, pos)? as usize;
            let mut lens = Vec::with_capacity(n);
            for _ in 0..n {
                lens.push(read_uvarint(data, pos)? as usize);
            }
            reconstruct_from_lengths(canonical_loc.as_bytes(), &lens, false)?
        }
        3 => {
            let n = read_uvarint(data, pos)? as usize;
            let mut segs = Vec::with_capacity(n);
            for _ in 0..n {
                segs.push(read_bytes(data, pos)?.to_vec());
            }
            segs
        }
        _ => {
            return Err(GbarsError::InvalidArchive(
                "invalid location layout tag".into(),
            ));
        }
    };
    Ok(WrappedSegments {
        segments,
        join_with_space: false,
    })
}

/// Encode the wrapping layout of a `Qualifier` relative to `Qualifier::format_canonical`.
pub fn encode_qualifier_layout(qual: &Qualifier, out: &mut Vec<u8>) {
    let Some(raw) = &qual.raw_segments else {
        out.push(0);
        return;
    };
    let w58 = qual.format_canonical(58);
    if segments_match_strings(&raw.segments, &w58) {
        out.push(0); // canonical 58
        return;
    }
    let w59 = qual.format_canonical(59);
    if segments_match_strings(&raw.segments, &w59) {
        out.push(1); // canonical 59
        return;
    }
    let full = qual.format_canonical(usize::MAX);
    if full.len() == 1
        && can_reconstruct_from_lengths(full[0].as_bytes(), &raw.segments, raw.join_with_space)
    {
        out.push(2); // explicit lengths
        write_uvarint(raw.segments.len() as u64, out);
        for s in &raw.segments {
            write_uvarint(s.len() as u64, out);
        }
        return;
    }
    out.push(3); // raw segments
    write_uvarint(raw.segments.len() as u64, out);
    for s in &raw.segments {
        write_bytes(s, out);
    }
}

pub fn decode_qualifier_layout(
    qual: &Qualifier,
    join_with_space: bool,
    data: &[u8],
    pos: &mut usize,
) -> Result<WrappedSegments> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading qualifier layout".into(),
        ));
    }
    let tag = data[*pos];
    *pos += 1;
    let segments = match tag {
        0 => qual
            .format_canonical(58)
            .into_iter()
            .map(|s| s.into_bytes())
            .collect(),
        1 => qual
            .format_canonical(59)
            .into_iter()
            .map(|s| s.into_bytes())
            .collect(),
        2 => {
            let full = qual.format_canonical(usize::MAX);
            let n = read_uvarint(data, pos)? as usize;
            let mut lens = Vec::with_capacity(n);
            for _ in 0..n {
                lens.push(read_uvarint(data, pos)? as usize);
            }
            reconstruct_from_lengths(full[0].as_bytes(), &lens, join_with_space)?
        }
        3 => {
            let n = read_uvarint(data, pos)? as usize;
            let mut segs = Vec::with_capacity(n);
            for _ in 0..n {
                segs.push(read_bytes(data, pos)?.to_vec());
            }
            segs
        }
        _ => {
            return Err(GbarsError::InvalidArchive(
                "invalid qualifier layout tag".into(),
            ));
        }
    };
    Ok(WrappedSegments {
        segments,
        join_with_space,
    })
}

fn segments_match_strings(segs: &[Vec<u8>], strs: &[String]) -> bool {
    segs.len() == strs.len()
        && segs
            .iter()
            .zip(strs.iter())
            .all(|(a, b)| a.as_slice() == b.as_bytes())
}

fn can_reconstruct_from_lengths(full: &[u8], segs: &[Vec<u8>], join_with_space: bool) -> bool {
    let lens: Vec<usize> = segs.iter().map(|s| s.len()).collect();
    match reconstruct_from_lengths(full, &lens, join_with_space) {
        Ok(reconstructed) => reconstructed == segs,
        Err(_) => false,
    }
}

fn reconstruct_from_lengths(
    full: &[u8],
    lens: &[usize],
    join_with_space: bool,
) -> Result<Vec<Vec<u8>>> {
    let mut out = Vec::with_capacity(lens.len());
    let mut offset = 0usize;
    for (i, &l) in lens.iter().enumerate() {
        if i > 0 && join_with_space {
            if offset >= full.len() || full[offset] != b' ' {
                return Err(GbarsError::InvalidArchive("layout space mismatch".into()));
            }
            offset += 1;
        }
        if offset + l > full.len() {
            return Err(GbarsError::InvalidArchive("layout length overflow".into()));
        }
        out.push(full[offset..offset + l].to_vec());
        offset += l;
    }
    if offset != full.len() {
        return Err(GbarsError::InvalidArchive("layout trailing bytes".into()));
    }
    Ok(out)
}
