use crate::codec::gencode::{GeneticCodes, base_idx, expand_iupac_indices};
use crate::codec::varint::{read_bytes, read_uvarint, write_bytes, write_uvarint};
use crate::error::{GbarsError, Result};
use crate::format::Feature;
use crate::format::location::Location;
use crate::format::qualifier::Qualifier;
use std::borrow::Cow;

#[inline]
fn complement_iupac(b: u8) -> u8 {
    match b {
        b'a' => b't',
        b't' => b'a',
        b'u' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        b'A' => b'T',
        b'T' => b'A',
        b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'r' => b'y',
        b'y' => b'r',
        b'R' => b'Y',
        b'Y' => b'R',
        b'm' => b'k',
        b'k' => b'm',
        b'M' => b'K',
        b'K' => b'M',
        b's' => b's',
        b'S' => b'S',
        b'w' => b'w',
        b'W' => b'W',
        b'h' => b'd',
        b'd' => b'h',
        b'H' => b'D',
        b'D' => b'H',
        b'b' => b'v',
        b'v' => b'b',
        b'B' => b'V',
        b'V' => b'B',
        other => other,
    }
}

/// Extract spliced coding nucleotide sequence (5'->3') from a feature's location.
/// `get_slice(start, end)` takes 1-based inclusive coordinates.
pub fn extract_spliced_dna<'a, F>(feat: &Feature, get_slice: &F) -> Option<Vec<u8>>
where
    F: Fn(u64, u64) -> Option<Cow<'a, [u8]>>,
{
    let parts = feat.location.coding_parts()?;
    let mut spliced = Vec::new();
    for &(start, end, is_minus, _, _) in &parts {
        if start == 0 || end < start {
            return None;
        }
        let seg = get_slice(start, end)?;
        if is_minus {
            for &b in seg.iter().rev() {
                spliced.push(complement_iupac(b));
            }
        } else {
            spliced.extend_from_slice(&seg);
        }
    }
    Some(spliced)
}

/// Translate a `CDS` (or any coding) feature into its amino-acid sequence using
/// NCBI `gc.prt` tables, `/codon_start`, `/transl_table`, and `/transl_except`.
pub fn translate_feature<'a, F>(feat: &Feature, get_slice: &F) -> Option<String>
where
    F: Fn(u64, u64) -> Option<Cow<'a, [u8]>>,
{
    translate_location_and_qualifiers(&feat.location, &feat.qualifiers, get_slice)
}

/// Translate a coding feature directly from borrowed `location` and `qualifiers`
/// without cloning `Feature` metadata.
pub fn translate_location_and_qualifiers<'a, F>(
    location: &Location,
    qualifiers: &[Qualifier],
    get_slice: &F,
) -> Option<String>
where
    F: Fn(u64, u64) -> Option<Cow<'a, [u8]>>,
{
    let parts = location.coding_parts()?;
    let mut spliced = Vec::new();
    // Map each part to its starting 0-based offset in `spliced`
    let mut part_offsets = Vec::with_capacity(parts.len());
    for &(start, end, is_minus, _, _) in &parts {
        if start == 0 || end < start {
            return None;
        }
        let seg = get_slice(start, end)?;
        let offset = spliced.len();
        part_offsets.push((start, end, is_minus, offset));
        if is_minus {
            for &b in seg.iter().rev() {
                spliced.push(complement_iupac(b));
            }
        } else {
            spliced.extend_from_slice(&seg);
        }
    }

    let codon_start = qualifiers
        .iter()
        .find(|q| q.name == "codon_start")
        .and_then(|q| q.value.as_deref())
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or(1);
    if !(1..=3).contains(&codon_start) {
        return None;
    }
    let skip = codon_start - 1;
    if skip >= spliced.len() {
        return Some(String::new());
    }

    let transl_table = qualifiers
        .iter()
        .find(|q| q.name == "transl_table")
        .and_then(|q| q.value.as_deref())
        .and_then(|v| v.trim().parse::<u32>().ok())
        .unwrap_or(1);

    let codes = GeneticCodes::global();
    let table = codes.get(transl_table)?;
    let is_5prime_partial = location.is_5prime_partial();
    let check_start = codon_start == 1 && !is_5prime_partial;

    let coding = &spliced[skip..];
    let num_codons = coding.len() / 3;
    let mut peptide = Vec::with_capacity(num_codons);

    for (cidx, codon) in coding.as_chunks::<3>().0.iter().enumerate() {
        let aa = if let (Some(i1), Some(i2), Some(i3)) =
            (base_idx(codon[0]), base_idx(codon[1]), base_idx(codon[2]))
        {
            let idx = (i1 << 4) | (i2 << 2) | i3;
            if cidx == 0 && check_start && table.sncbieaa[idx] == b'M' {
                b'M'
            } else {
                table.ncbieaa[idx]
            }
        } else {
            // Ambiguous IUPAC codon: emit AA only if all expansions agree
            let e1 = expand_iupac_indices(codon[0]);
            let e2 = expand_iupac_indices(codon[1]);
            let e3 = expand_iupac_indices(codon[2]);
            let mut agreed: Option<u8> = None;
            let mut conflict = false;
            'outer: for &i1 in e1 {
                for &i2 in e2 {
                    for &i3 in e3 {
                        let idx = (i1 << 4) | (i2 << 2) | i3;
                        let aa = if cidx == 0 && check_start && table.sncbieaa[idx] == b'M' {
                            b'M'
                        } else {
                            table.ncbieaa[idx]
                        };
                        match agreed {
                            None => agreed = Some(aa),
                            Some(prev) if prev != aa => {
                                conflict = true;
                                break 'outer;
                            }
                            _ => {}
                        }
                    }
                }
            }
            if conflict {
                b'X'
            } else {
                agreed.unwrap_or(b'X')
            }
        };
        peptide.push(aa);
    }

    // Apply /transl_except overrides
    let mut except_overrode_last = false;
    for q in qualifiers {
        if q.name == "transl_except"
            && let Some(val) = &q.value
            && let Some((pos_str, aa_byte)) = parse_transl_except(val)
            && let Ok(loc) = Location::parse(pos_str)
            && let Some((ex_start, _)) = loc.span()
            && let Some(spliced_pos) = map_genomic_to_spliced(ex_start, &part_offsets)
            && spliced_pos >= skip
        {
            let codon_idx = (spliced_pos - skip) / 3;
            if codon_idx < peptide.len() {
                peptide[codon_idx] = aa_byte;
                if codon_idx + 1 == peptide.len() {
                    except_overrode_last = true;
                }
            }
        }
    }

    // Strip terminal stop codon `*` unless overridden by transl_except
    if !except_overrode_last && peptide.last() == Some(&b'*') {
        peptide.pop();
    }

    String::from_utf8(peptide).ok()
}

fn map_genomic_to_spliced(
    genomic_pos: u64,
    part_offsets: &[(u64, u64, bool, usize)],
) -> Option<usize> {
    for &(start, end, is_minus, offset) in part_offsets {
        if genomic_pos >= start && genomic_pos <= end {
            let rel = if is_minus {
                (end - genomic_pos) as usize
            } else {
                (genomic_pos - start) as usize
            };
            return Some(offset + rel);
        }
    }
    None
}

fn parse_transl_except(val: &str) -> Option<(&str, u8)> {
    let inner = val.trim().strip_prefix('(')?.strip_suffix(')')?;
    let mut pos_part = None;
    let mut aa_part = None;
    for item in inner.split(',') {
        let item = item.trim();
        if let Some(p) = item.strip_prefix("pos:") {
            pos_part = Some(p.trim());
        } else if let Some(a) = item.strip_prefix("aa:") {
            aa_part = Some(a.trim());
        }
    }
    let aa = match aa_part? {
        "Ala" => b'A',
        "Arg" => b'R',
        "Asn" => b'N',
        "Asp" => b'D',
        "Cys" => b'C',
        "Gln" => b'Q',
        "Glu" => b'E',
        "Gly" => b'G',
        "His" => b'H',
        "Ile" => b'I',
        "Leu" => b'L',
        "Lys" => b'K',
        "Met" => b'M',
        "Phe" => b'F',
        "Pro" => b'P',
        "Ser" => b'S',
        "Thr" => b'T',
        "Trp" => b'W',
        "Tyr" => b'Y',
        "Val" => b'V',
        "Sec" => b'U',
        "Pyl" => b'O',
        "TERM" => b'*',
        "Xaa" | "OTHER" => b'X',
        _ => return None,
    };
    Some((pos_part?, aa))
}

/// Result of decoding a `/translation` qualifier when the computed peptide may be deferred.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DecodedTranslation {
    Resolved(String),
    PendingExact,
    PendingSubstitutions(Vec<(usize, u8)>),
}

pub fn encode_translation(computed: Option<&str>, actual: &str, out: &mut Vec<u8>) {
    if let Some(comp) = computed {
        if comp == actual {
            out.push(0);
            return;
        }
        if comp.len() == actual.len() {
            let cb = comp.as_bytes();
            let ab = actual.as_bytes();
            let mut diffs = Vec::new();
            for i in 0..cb.len() {
                if cb[i] != ab[i] {
                    diffs.push((i, ab[i]));
                    if diffs.len() > 8 {
                        break;
                    }
                }
            }
            if diffs.len() <= 8 {
                out.push(1);
                out.push(diffs.len() as u8);
                for (pos, aa) in diffs {
                    write_uvarint(pos as u64, out);
                    out.push(aa);
                }
                return;
            }
        }
    }
    out.push(2);
    write_bytes(actual.as_bytes(), out);
}

pub fn apply_translation_substitutions(computed: &str, diffs: &[(usize, u8)]) -> Result<String> {
    let mut bytes = computed.as_bytes().to_vec();
    for &(idx, aa) in diffs {
        if idx >= bytes.len() {
            return Err(GbarsError::InvalidArchive(
                "invalid translation diff".into(),
            ));
        }
        bytes[idx] = aa;
    }
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

pub fn decode_translation_deferred(
    computed: Option<&str>,
    data: &[u8],
    pos: &mut usize,
) -> Result<DecodedTranslation> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading translation tag".into(),
        ));
    }
    let tag = data[*pos];
    *pos += 1;
    match tag {
        0 => match computed {
            Some(c) => Ok(DecodedTranslation::Resolved(c.to_string())),
            None => Ok(DecodedTranslation::PendingExact),
        },
        1 => {
            if *pos >= data.len() {
                return Err(GbarsError::InvalidArchive("EOF reading diff count".into()));
            }
            let count = data[*pos] as usize;
            *pos += 1;
            let mut diffs = Vec::with_capacity(count);
            for _ in 0..count {
                let idx = read_uvarint(data, pos)? as usize;
                if *pos >= data.len() {
                    return Err(GbarsError::InvalidArchive(
                        "invalid translation diff".into(),
                    ));
                }
                let aa = data[*pos];
                *pos += 1;
                diffs.push((idx, aa));
            }
            match computed {
                Some(c) => Ok(DecodedTranslation::Resolved(
                    apply_translation_substitutions(c, &diffs)?,
                )),
                None => Ok(DecodedTranslation::PendingSubstitutions(diffs)),
            }
        }
        2 => {
            let b = read_bytes(data, pos)?;
            Ok(DecodedTranslation::Resolved(
                String::from_utf8_lossy(b).into_owned(),
            ))
        }
        _ => Err(GbarsError::InvalidArchive("invalid translation tag".into())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::format::wrap::WrappedSegments;

    #[test]
    fn translates_standard_and_alt_start_and_transl_except() {
        // GTG (Val, alt start -> M in table 11) + GCT (A) + TGA (stop, or Sec with transl_except) + TAA (stop)
        let dna = b"gtggcttgataa";
        let feat = Feature {
            key: "CDS".into(),
            location: Location::parse("1..12").unwrap(),
            location_raw: WrappedSegments::from_single(b"1..12".to_vec(), false),
            qualifiers: vec![
                Qualifier::new_unquoted("transl_table", "11"),
                Qualifier::new_unquoted("transl_except", "(pos:7..9,aa:Sec)"),
            ],
        };
        let pep = translate_feature(&feat, &|s, e| {
            Some(Cow::Borrowed(&dna[(s as usize - 1)..(e as usize)]))
        })
        .unwrap();
        assert_eq!(pep, "MAU");

        // Partial 5' (<1..9) on gtggcttaa must NOT convert GTG to M!
        let dna_partial = b"gtggcttaa";
        let feat_partial = Feature {
            key: "CDS".into(),
            location: Location::parse("<1..9").unwrap(),
            location_raw: WrappedSegments::from_single(b"<1..9".to_vec(), false),
            qualifiers: vec![Qualifier::new_unquoted("transl_table", "11")],
        };
        let pep2 = translate_feature(&feat_partial, &|s, e| {
            Some(Cow::Borrowed(&dna_partial[(s as usize - 1)..(e as usize)]))
        })
        .unwrap();
        assert_eq!(pep2, "VA");
    }

    #[test]
    fn deferred_translation_preserves_substitutions() {
        let mut buf = Vec::new();
        encode_translation(Some("MGOAU"), "MXOAU", &mut buf);
        let mut pos = 0;
        let dec = decode_translation_deferred(None, &buf, &mut pos).unwrap();
        assert_eq!(
            dec,
            DecodedTranslation::PendingSubstitutions(vec![(1, b'X')])
        );
        if let DecodedTranslation::PendingSubstitutions(diffs) = dec {
            assert_eq!(
                apply_translation_substitutions("MGOAU", &diffs).unwrap(),
                "MXOAU"
            );
        }
    }
}
