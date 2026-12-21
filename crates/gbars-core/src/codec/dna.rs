use crate::codec::varint::{read_uvarint, write_uvarint};
use crate::error::{GbarsError, Result};

/// Encoded representation of a nucleotide (2-bit ACGT + sparse IUPAC/case runs)
/// or raw residue sequence (e.g. protein `aa`).
#[derive(Debug, Clone)]
pub struct EncodedDna {
    pub is_raw: bool,
    pub is_protein_5bit: bool,
    pub len: usize,
    pub default_upper: bool,
    /// Packed 2-bit bases (A=0, C=1, G=2, T=3), 5-bit protein residues, or raw bytes if `is_raw`.
    pub packed: Vec<u8>,
    /// Sparse non-ACGT runs: `(delta_pos, run_len, uppercase_byte)`.
    pub non_acgt_runs: Vec<(usize, usize, u8)>,
    /// Sparse case-flip runs (positions where case != `default_upper`): `(delta_pos, run_len)`.
    pub case_runs: Vec<(usize, usize)>,
}

#[inline]
fn aa_to_5bit(b: u8) -> Option<u8> {
    match b {
        b'A'..=b'Z' => Some(b - b'A'),
        b'a'..=b'z' => Some(b - b'a'),
        b'*' => Some(26),
        b'-' => Some(27),
        _ => None,
    }
}

#[inline]
fn fivebit_to_aa(code: u8, upper: bool) -> Result<u8> {
    match code {
        0..=25 => Ok(if upper { b'A' + code } else { b'a' + code }),
        26 => Ok(b'*'),
        27 => Ok(b'-'),
        _ => Err(GbarsError::InvalidArchive(format!(
            "invalid 5-bit protein code {code}"
        ))),
    }
}

#[inline]
fn base_to_2bit(b: u8) -> Option<u8> {
    match b {
        b'a' | b'A' => Some(0),
        b'c' | b'C' => Some(1),
        b'g' | b'G' => Some(2),
        b't' | b'T' => Some(3),
        _ => None,
    }
}

#[inline]
const fn twobit_to_base_const(bits: u8, upper: bool) -> u8 {
    match (bits & 3, upper) {
        (0, false) => b'a',
        (1, false) => b'c',
        (2, false) => b'g',
        (3, false) => b't',
        (0, true) => b'A',
        (1, true) => b'C',
        (2, true) => b'G',
        (3, true) => b'T',
        _ => b'n',
    }
}

const fn build_lut(upper: bool) -> [[u8; 4]; 256] {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0usize;
    while byte < 256 {
        let b = byte as u8;
        table[byte] = [
            twobit_to_base_const(b & 3, upper),
            twobit_to_base_const((b >> 2) & 3, upper),
            twobit_to_base_const((b >> 4) & 3, upper),
            twobit_to_base_const((b >> 6) & 3, upper),
        ];
        byte += 1;
    }
    table
}

const LUT_LOWER: [[u8; 4]; 256] = build_lut(false);
const LUT_UPPER: [[u8; 4]; 256] = build_lut(true);

fn is_nucleotide_like(residues: &[u8]) -> bool {
    if residues.is_empty() {
        return true;
    }
    let acgt = residues
        .iter()
        .filter(|&&b| base_to_2bit(b).is_some())
        .count();
    // If at least 50% are ACGT (covers DNA/RNA with N/IUPAC runs, excludes proteins)
    acgt * 2 >= residues.len()
}

pub fn encode_residues(residues: &[u8]) -> EncodedDna {
    encode_residues_with_mode(residues, false)
}

pub fn encode_residues_with_mode(residues: &[u8], force_raw: bool) -> EncodedDna {
    if !force_raw
        && !is_nucleotide_like(residues)
        && residues.len() >= 16
        && residues.iter().all(|&b| aa_to_5bit(b).is_some())
    {
        return encode_protein_5bit(residues);
    }
    if force_raw || !is_nucleotide_like(residues) {
        return EncodedDna {
            is_raw: true,
            is_protein_5bit: false,
            len: residues.len(),
            default_upper: false,
            packed: residues.to_vec(),
            non_acgt_runs: Vec::new(),
            case_runs: Vec::new(),
        };
    }

    let upper_count = residues.iter().filter(|b| b.is_ascii_uppercase()).count();
    let default_upper = upper_count * 2 > residues.len();

    let packed_len = residues.len().div_ceil(4);
    let mut packed = vec![0u8; packed_len];
    let mut non_acgt_runs = Vec::new();
    let mut case_runs = Vec::new();

    let mut i = 0;
    let mut last_non_acgt_end = 0usize;
    let mut last_case_end = 0usize;

    while i < residues.len() {
        let b = residues[i];
        if let Some(bits) = base_to_2bit(b) {
            packed[i >> 2] |= bits << ((i & 3) * 2);
        } else {
            let ub = b.to_ascii_uppercase();
            let start = i;
            let mut j = i + 1;
            while j < residues.len()
                && residues[j].to_ascii_uppercase() == ub
                && base_to_2bit(residues[j]).is_none()
            {
                j += 1;
            }
            non_acgt_runs.push((start - last_non_acgt_end, j - start, ub));
            last_non_acgt_end = j;
            // Record case runs inside this non-ACGT span too
            let mut k = start;
            while k < j {
                let is_diff = residues[k].is_ascii_uppercase() != default_upper;
                if is_diff {
                    let c_start = k;
                    while k < j && (residues[k].is_ascii_uppercase() != default_upper) {
                        k += 1;
                    }
                    case_runs.push((c_start - last_case_end, k - c_start));
                    last_case_end = k;
                } else {
                    k += 1;
                }
            }
            i = j;
            continue;
        }

        if b.is_ascii_uppercase() != default_upper {
            let c_start = i;
            let mut k = i + 1;
            while k < residues.len()
                && base_to_2bit(residues[k]).is_some()
                && (residues[k].is_ascii_uppercase() != default_upper)
            {
                packed[k >> 2] |= base_to_2bit(residues[k]).unwrap() << ((k & 3) * 2);
                k += 1;
            }
            case_runs.push((c_start - last_case_end, k - c_start));
            last_case_end = k;
            i = k;
            continue;
        }

        i += 1;
    }

    EncodedDna {
        is_raw: false,
        is_protein_5bit: false,
        len: residues.len(),
        default_upper,
        packed,
        non_acgt_runs,
        case_runs,
    }
}

fn encode_protein_5bit(residues: &[u8]) -> EncodedDna {
    let upper_count = residues.iter().filter(|b| b.is_ascii_uppercase()).count();
    let alpha_count = residues.iter().filter(|b| b.is_ascii_alphabetic()).count();
    let default_upper = upper_count * 2 >= alpha_count;

    let packed_len = (residues.len() * 5).div_ceil(8);
    let mut packed = vec![0u8; packed_len];
    let mut case_runs = Vec::new();
    let mut last_case_end = 0usize;

    let mut i = 0usize;
    while i < residues.len() {
        let b = residues[i];
        let code = aa_to_5bit(b).unwrap_or(23) as u16;
        let bit_pos = i * 5;
        let byte_idx = bit_pos >> 3;
        let bit_off = bit_pos & 7;
        packed[byte_idx] |= (code << bit_off) as u8;
        if bit_off > 3 && byte_idx + 1 < packed.len() {
            packed[byte_idx + 1] |= (code >> (8 - bit_off)) as u8;
        }

        if b.is_ascii_alphabetic() && (b.is_ascii_uppercase() != default_upper) {
            let c_start = i;
            let mut k = i + 1;
            while k < residues.len()
                && residues[k].is_ascii_alphabetic()
                && (residues[k].is_ascii_uppercase() != default_upper)
            {
                let c2 = aa_to_5bit(residues[k]).unwrap_or(23) as u16;
                let bp = k * 5;
                let bi = bp >> 3;
                let bo = bp & 7;
                packed[bi] |= (c2 << bo) as u8;
                if bo > 3 && bi + 1 < packed.len() {
                    packed[bi + 1] |= (c2 >> (8 - bo)) as u8;
                }
                k += 1;
            }
            case_runs.push((c_start - last_case_end, k - c_start));
            last_case_end = k;
            i = k;
            continue;
        }
        i += 1;
    }

    EncodedDna {
        is_raw: false,
        is_protein_5bit: true,
        len: residues.len(),
        default_upper,
        packed,
        non_acgt_runs: Vec::new(),
        case_runs,
    }
}

pub fn decode_residues(enc: &EncodedDna) -> Result<Vec<u8>> {
    if enc.is_raw {
        return Ok(enc.packed.clone());
    }
    if enc.is_protein_5bit {
        let expected_packed = (enc.len * 5).div_ceil(8);
        if enc.packed.len() != expected_packed {
            return Err(GbarsError::InvalidArchive(
                "corrupt 5-bit protein packed length".into(),
            ));
        }
        let mut out = Vec::with_capacity(enc.len);
        for i in 0..enc.len {
            let bit_pos = i * 5;
            let byte_idx = bit_pos >> 3;
            let bit_off = bit_pos & 7;
            let mut val = (enc.packed[byte_idx] as u16) >> bit_off;
            if bit_off > 3 && byte_idx + 1 < enc.packed.len() {
                val |= (enc.packed[byte_idx + 1] as u16) << (8 - bit_off);
            }
            out.push(fivebit_to_aa((val & 0x1F) as u8, enc.default_upper)?);
        }
        let mut cpos = 0usize;
        for &(delta, run_len) in &enc.case_runs {
            cpos += delta;
            if cpos + run_len > out.len() {
                return Err(GbarsError::InvalidArchive("case run out of bounds".into()));
            }
            for b in &mut out[cpos..cpos + run_len] {
                *b = if enc.default_upper {
                    b.to_ascii_lowercase()
                } else {
                    b.to_ascii_uppercase()
                };
            }
            cpos += run_len;
        }
        return Ok(out);
    }
    let expected_packed = enc.len.div_ceil(4);
    if enc.packed.len() != expected_packed {
        return Err(GbarsError::InvalidArchive(
            "corrupt 2-bit DNA packed length".into(),
        ));
    }
    let lut = if enc.default_upper {
        &LUT_UPPER
    } else {
        &LUT_LOWER
    };
    let mut out = Vec::with_capacity(enc.len);
    let full_bytes = enc.len >> 2;
    for &byte in &enc.packed[..full_bytes] {
        out.extend_from_slice(&lut[byte as usize]);
    }
    let rem = enc.len & 3;
    if rem > 0 {
        let last = enc.packed[full_bytes];
        out.extend_from_slice(&lut[last as usize][..rem]);
    }

    let mut pos = 0usize;
    for &(delta, run_len, ub) in &enc.non_acgt_runs {
        pos += delta;
        if pos + run_len > out.len() {
            return Err(GbarsError::InvalidArchive(
                "non-ACGT run out of bounds".into(),
            ));
        }
        let ch = if enc.default_upper {
            ub.to_ascii_uppercase()
        } else {
            ub.to_ascii_lowercase()
        };
        out[pos..pos + run_len].fill(ch);
        pos += run_len;
    }

    let mut cpos = 0usize;
    for &(delta, run_len) in &enc.case_runs {
        cpos += delta;
        if cpos + run_len > out.len() {
            return Err(GbarsError::InvalidArchive("case run out of bounds".into()));
        }
        for b in &mut out[cpos..cpos + run_len] {
            *b = if enc.default_upper {
                b.to_ascii_lowercase()
            } else {
                b.to_ascii_uppercase()
            };
        }
        cpos += run_len;
    }

    Ok(out)
}

pub fn serialize_encoded_dna(enc: &EncodedDna, packed_out: &mut Vec<u8>, side_out: &mut Vec<u8>) {
    let flags =
        (enc.is_raw as u8) | ((enc.default_upper as u8) << 1) | ((enc.is_protein_5bit as u8) << 2);
    side_out.push(flags);
    write_uvarint(enc.len as u64, side_out);
    if enc.is_raw {
        packed_out.extend_from_slice(&enc.packed);
        return;
    }
    packed_out.extend_from_slice(&enc.packed);

    if !enc.is_protein_5bit {
        write_uvarint(enc.non_acgt_runs.len() as u64, side_out);
        for &(delta, run_len, ub) in &enc.non_acgt_runs {
            write_uvarint(delta as u64, side_out);
            write_uvarint(run_len as u64, side_out);
            side_out.push(ub);
        }
    }
    write_uvarint(enc.case_runs.len() as u64, side_out);
    for &(delta, run_len) in &enc.case_runs {
        write_uvarint(delta as u64, side_out);
        write_uvarint(run_len as u64, side_out);
    }
}

pub fn deserialize_encoded_dna(
    packed_data: &[u8],
    packed_pos: &mut usize,
    side_data: &[u8],
    side_pos: &mut usize,
) -> Result<Vec<u8>> {
    if *side_pos >= side_data.len() {
        return Err(GbarsError::InvalidArchive("EOF reading DNA flags".into()));
    }
    let flags = side_data[*side_pos];
    *side_pos += 1;
    let is_raw = (flags & 1) != 0;
    let default_upper = (flags & 2) != 0;
    let is_protein_5bit = (flags & 4) != 0;
    let len = read_uvarint(side_data, side_pos)? as usize;

    if is_raw {
        if *packed_pos + len > packed_data.len() {
            return Err(GbarsError::InvalidArchive(
                "EOF reading raw residues".into(),
            ));
        }
        let out = packed_data[*packed_pos..*packed_pos + len].to_vec();
        *packed_pos += len;
        return Ok(out);
    }

    let packed_len = if is_protein_5bit {
        (len * 5).div_ceil(8)
    } else {
        len.div_ceil(4)
    };
    if *packed_pos + packed_len > packed_data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading packed residues".into(),
        ));
    }
    let packed = packed_data[*packed_pos..*packed_pos + packed_len].to_vec();
    *packed_pos += packed_len;

    let mut non_acgt_runs = Vec::new();
    if !is_protein_5bit {
        let non_acgt_count = read_uvarint(side_data, side_pos)? as usize;
        non_acgt_runs.reserve(non_acgt_count);
        for _ in 0..non_acgt_count {
            let delta = read_uvarint(side_data, side_pos)? as usize;
            let run_len = read_uvarint(side_data, side_pos)? as usize;
            if *side_pos >= side_data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading non-ACGT byte".into(),
                ));
            }
            let ub = side_data[*side_pos];
            *side_pos += 1;
            non_acgt_runs.push((delta, run_len, ub));
        }
    }

    let case_count = read_uvarint(side_data, side_pos)? as usize;
    let mut case_runs = Vec::with_capacity(case_count);
    for _ in 0..case_count {
        let delta = read_uvarint(side_data, side_pos)? as usize;
        let run_len = read_uvarint(side_data, side_pos)? as usize;
        case_runs.push((delta, run_len));
    }

    let enc = EncodedDna {
        is_raw,
        is_protein_5bit,
        len,
        default_upper,
        packed,
        non_acgt_runs,
        case_runs,
    };
    decode_residues(&enc)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_iupac_and_case() {
        let seq = b"ACGTnnnnnnRykmswbdhvACgtacgtACGT";
        let enc = encode_residues(seq);
        let mut p = Vec::new();
        let mut s = Vec::new();
        serialize_encoded_dna(&enc, &mut p, &mut s);
        let mut pp = 0;
        let mut sp = 0;
        let dec = deserialize_encoded_dna(&p, &mut pp, &s, &mut sp).unwrap();
        assert_eq!(dec, seq);
    }

    #[test]
    fn round_trip_protein_raw() {
        let seq = b"mkvlwaallvtf";
        let enc = encode_residues(seq);
        assert!(enc.is_raw);
        let mut p = Vec::new();
        let mut s = Vec::new();
        serialize_encoded_dna(&enc, &mut p, &mut s);
        let mut pp = 0;
        let mut sp = 0;
        let dec = deserialize_encoded_dna(&p, &mut pp, &s, &mut sp).unwrap();
        assert_eq!(dec, seq);
    }

    #[test]
    fn round_trip_protein_5bit_mixed_and_specials() {
        let seq = b"MKVLWAALLVTF*abc-DEF";
        let enc = encode_residues(seq);
        assert!(enc.is_protein_5bit);
        let mut p = Vec::new();
        let mut s = Vec::new();
        serialize_encoded_dna(&enc, &mut p, &mut s);
        let mut pp = 0;
        let mut sp = 0;
        let dec = deserialize_encoded_dna(&p, &mut pp, &s, &mut sp).unwrap();
        assert_eq!(dec, seq);
    }
}
