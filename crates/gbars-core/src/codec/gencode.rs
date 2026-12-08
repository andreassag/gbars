//! NCBI genetic code tables parsed from `data/gc.prt`
//! (<https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt>).

use std::collections::HashMap;
use std::sync::OnceLock;

const GC_PRT: &str = include_str!("../../data/gc.prt");

#[derive(Debug, Clone)]
pub struct GeneticCode {
    pub id: u32,
    pub name: String,
    /// 64-entry amino acid table indexed by `(b1 << 4) | (b2 << 2) | b3`
    /// where `T=0, C=1, A=2, G=3`.
    pub ncbieaa: [u8; 64],
    /// 64-entry start codon table (`b'M'` for valid start codons, `b'-'` or `b'*'` otherwise).
    pub sncbieaa: [u8; 64],
}

pub struct GeneticCodes {
    tables: HashMap<u32, GeneticCode>,
}

static CODES: OnceLock<GeneticCodes> = OnceLock::new();

impl GeneticCodes {
    pub fn global() -> &'static GeneticCodes {
        CODES.get_or_init(|| Self::parse(GC_PRT))
    }

    pub fn get(&self, id: u32) -> Option<&GeneticCode> {
        self.tables.get(&id)
    }

    fn parse(src: &str) -> Self {
        let mut tables = HashMap::new();
        let mut cur_name: Option<String> = None;
        let mut cur_id: Option<u32> = None;
        let mut cur_ncbieaa: Option<[u8; 64]> = None;
        let mut cur_sncbieaa: Option<[u8; 64]> = None;
        let mut in_table = false;

        for raw_line in src.lines() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with("--") {
                continue;
            }
            if line.starts_with("Genetic-code-table") {
                in_table = true;
                continue;
            }
            if !in_table {
                continue;
            }
            if line == "{" {
                cur_name = None;
                cur_id = None;
                cur_ncbieaa = None;
                cur_sncbieaa = None;
            } else if line.starts_with("name ") && cur_name.is_none() {
                if let Some(q) = extract_quoted(line) {
                    cur_name = Some(q);
                }
            } else if let Some(rest) = line.strip_prefix("id ") {
                let num_str = rest.trim().trim_end_matches(',').trim();
                if let Ok(id) = num_str.parse::<u32>() {
                    cur_id = Some(id);
                }
            } else if line.starts_with("ncbieaa") {
                if let Some(q) = extract_quoted(line)
                    && let Ok(arr) = <[u8; 64]>::try_from(q.as_bytes())
                {
                    cur_ncbieaa = Some(arr);
                }
            } else if line.starts_with("sncbieaa") {
                if let Some(q) = extract_quoted(line)
                    && let Ok(arr) = <[u8; 64]>::try_from(q.as_bytes())
                {
                    cur_sncbieaa = Some(arr);
                }
            } else if line.starts_with('}')
                && let (Some(id), Some(ncbieaa), Some(sncbieaa)) =
                    (cur_id, cur_ncbieaa, cur_sncbieaa)
            {
                tables.insert(
                    id,
                    GeneticCode {
                        id,
                        name: cur_name.take().unwrap_or_else(|| format!("Table {id}")),
                        ncbieaa,
                        sncbieaa,
                    },
                );
            }
        }

        GeneticCodes { tables }
    }
}

fn extract_quoted(line: &str) -> Option<String> {
    let start = line.find('"')? + 1;
    let end = line[start..].find('"')? + start;
    Some(line[start..end].to_string())
}

#[inline]
pub fn base_idx(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Expand an IUPAC nucleotide character into its possible `0..4` (`T,C,A,G`) indices.
pub fn expand_iupac_indices(b: u8) -> &'static [usize] {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => &[0],
        b'C' => &[1],
        b'A' => &[2],
        b'G' => &[3],
        b'Y' => &[0, 1],
        b'W' => &[0, 2],
        b'K' => &[0, 3],
        b'M' => &[1, 2],
        b'S' => &[1, 3],
        b'R' => &[2, 3],
        b'H' => &[0, 1, 2],
        b'B' => &[0, 1, 3],
        b'D' => &[0, 2, 3],
        b'V' => &[1, 2, 3],
        b'N' => &[0, 1, 2, 3],
        _ => &[0, 1, 2, 3],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_standard_and_bacterial_tables() {
        let codes = GeneticCodes::global();
        let t1 = codes.get(1).expect("table 1");
        // ATG -> idx (2*16 + 0*4 + 3) = 35 -> M
        assert_eq!(t1.ncbieaa[(2 * 16) + 3], b'M');
        assert_eq!(t1.sncbieaa[(2 * 16) + 3], b'M');
        // Table 11 (Bacterial): GTG (3*16 + 0*4 + 3 = 51) is start M, encodes V
        let t11 = codes.get(11).expect("table 11");
        assert_eq!(t11.ncbieaa[(3 * 16) + 3], b'V');
        assert_eq!(t11.sncbieaa[(3 * 16) + 3], b'M');
        // Table 33 exists
        assert!(codes.get(33).is_some());
    }
}
