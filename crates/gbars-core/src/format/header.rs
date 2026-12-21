#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeaderField {
    pub keyword: String,
    /// Exact original lines (without trailing `\n`) for lossless round-trip.
    pub raw_lines: Vec<Vec<u8>>,
    /// Unwrapped semantic value.
    pub value: String,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Header {
    pub fields: Vec<HeaderField>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusInfo {
    pub name: String,
    pub length: u64,
    pub unit: String,           // "bp" or "aa"
    pub strand: Option<String>, // e.g. "ss-", "ds-", "ms-"
    pub mol_type: String,       // e.g. "DNA", "RNA", "mRNA", ""
    pub topology: String,       // "linear" or "circular"
    pub division: String,       // e.g. "BCT", "VRL", "PRI", ...
    pub date: String,           // e.g. "18-JUL-2020"
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UniProtIdInfo {
    pub entry_name: String,
    pub status: String,
    pub length: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EmblIdInfo {
    pub accession: String,
    pub sv: String,         // e.g. "SV 3" or "3"
    pub topology: String,   // "linear" or "circular"
    pub mol_type: String,   // e.g. "genomic DNA", "genomic RNA", "mRNA"
    pub data_class: String, // e.g. "STD", "WGS", "CON"
    pub division: String,   // e.g. "PRO", "VRL", "HUM"
    pub length: u64,
    pub unit: String, // "BP." / "BP" / "AA"
}

impl Header {
    pub fn first_value(&self, keyword: &str) -> Option<&str> {
        self.fields
            .iter()
            .find(|f| f.keyword == keyword)
            .map(|f| f.value.as_str())
    }

    pub fn locus(&self) -> Option<LocusInfo> {
        let val = self.first_value("LOCUS")?;
        parse_locus(val)
    }

    pub fn topology(&self) -> String {
        self.locus()
            .map(|l| l.topology)
            .or_else(|| self.embl_id().map(|id| id.topology))
            .unwrap_or_else(|| "linear".into())
    }

    pub fn is_circular(&self) -> bool {
        self.locus()
            .map(|l| l.topology == "circular")
            .or_else(|| self.embl_id().map(|id| id.topology == "circular"))
            .unwrap_or(false)
    }

    pub fn embl_id(&self) -> Option<EmblIdInfo> {
        let val = self.first_value("ID")?;
        if val.trim_end().ends_with("AA.") {
            return None;
        }
        parse_embl_id(val)
    }

    pub fn uniprot_id(&self) -> Option<UniProtIdInfo> {
        let val = self.first_value("ID")?;
        let trimmed = val.trim();
        if !trimmed.ends_with("AA.") {
            return None;
        }
        let parts: Vec<&str> = trimmed.split(';').map(|s| s.trim()).collect();
        let first_tokens: Vec<&str> = parts.first()?.split_whitespace().collect();
        let entry_name = first_tokens.first()?.to_string();
        let status = first_tokens.get(1).copied().unwrap_or("").to_string();
        let len_tok = parts.get(1)?.split_whitespace().next()?;
        let length = len_tok.parse::<u64>().ok()?;
        Some(UniProtIdInfo {
            entry_name,
            status,
            length,
        })
    }

    pub fn accessions(&self) -> Vec<String> {
        let mut out = Vec::new();
        for f in &self.fields {
            if f.keyword == "ACCESSION" {
                for tok in f.value.split_whitespace() {
                    if !tok.is_empty() {
                        out.push(tok.to_string());
                    }
                }
            } else if f.keyword == "AC" {
                for part in f.value.split(';') {
                    let t = part.trim();
                    if !t.is_empty() {
                        out.push(t.to_string());
                    }
                }
            }
        }
        out
    }

    pub fn primary_accession(&self) -> Option<String> {
        self.accessions().into_iter().next().or_else(|| {
            self.embl_id()
                .map(|id| id.accession)
                .or_else(|| self.uniprot_id().map(|u| u.entry_name))
                .or_else(|| self.locus().map(|l| l.name))
        })
    }

    pub fn version(&self) -> Option<String> {
        if let Some(v) = self.first_value("VERSION") {
            let tok = v.split_whitespace().next()?;
            return Some(tok.to_string());
        }
        if let Some(id) = self.embl_id() {
            let sv_num = id.sv.trim_start_matches("SV").trim();
            if !sv_num.is_empty() {
                return Some(format!("{}.{}", id.accession, sv_num));
            }
            return Some(id.accession);
        }
        None
    }

    pub fn definition(&self) -> Option<String> {
        if let Some(d) = self.first_value("DEFINITION") {
            return Some(d.to_string());
        }
        let de_parts: Vec<&str> = self
            .fields
            .iter()
            .filter(|f| f.keyword == "DE")
            .map(|f| f.value.as_str())
            .collect();
        if !de_parts.is_empty() {
            return Some(de_parts.join(" "));
        }
        None
    }

    pub fn organism(&self) -> Option<String> {
        if let Some(f) = self.fields.iter().find(|f| f.keyword == "  ORGANISM") {
            // First line of ORGANISM is the species name
            if let Some(first) = f.raw_lines.first() {
                let s = String::from_utf8_lossy(first);
                let trimmed = s.get(12..).unwrap_or("").trim();
                if !trimmed.is_empty() {
                    return Some(trimmed.to_string());
                }
            }
            return Some(f.value.clone());
        }
        if let Some(os) = self.first_value("OS") {
            return Some(os.to_string());
        }
        None
    }

    pub fn taxonomy(&self) -> Vec<String> {
        // GenBank: ORGANISM lines after the first
        if let Some(f) = self.fields.iter().find(|f| f.keyword == "  ORGANISM")
            && f.raw_lines.len() > 1
        {
            let mut joined = String::new();
            for l in &f.raw_lines[1..] {
                let s = String::from_utf8_lossy(l);
                let part = s.get(12..).unwrap_or("").trim();
                if !joined.is_empty() && !part.is_empty() {
                    joined.push(' ');
                }
                joined.push_str(part);
            }
            return split_lineage(&joined);
        }
        // EMBL: OC lines
        let oc_parts: Vec<&str> = self
            .fields
            .iter()
            .filter(|f| f.keyword == "OC")
            .map(|f| f.value.as_str())
            .collect();
        if !oc_parts.is_empty() {
            return split_lineage(&oc_parts.join(" "));
        }
        Vec::new()
    }
}

fn split_lineage(s: &str) -> Vec<String> {
    s.trim_end_matches('.')
        .split(';')
        .map(|p| p.trim().to_string())
        .filter(|p| !p.is_empty())
        .collect()
}

/// Parse GenBank LOCUS line content (after `LOCUS       `) by whitespace tokens.
/// Standard format (gbrel §3.4.4):
///   `<name> <length> bp|aa [ss-|ds-|ms-]<moltype> [linear|circular] <division> <date>`
pub fn parse_locus(val: &str) -> Option<LocusInfo> {
    let tokens: Vec<&str> = val.split_whitespace().collect();
    if tokens.len() < 4 {
        return None;
    }
    let name = tokens[0].to_string();
    let length = tokens[1].parse::<u64>().ok()?;
    let unit = tokens[2].to_string();
    let mut idx = 3;

    // Optional mol_type token (may have ss-/ds-/ms- prefix). Note protein records have no mol_type token.
    let mut strand = None;
    let mut mol_type = String::new();
    let mut topology = "linear".to_string();
    let mut division = String::new();
    let mut date = String::new();

    if idx < tokens.len() && tokens[idx] != "linear" && tokens[idx] != "circular" {
        let mt = tokens[idx];
        if let Some(rest) = mt
            .strip_prefix("ss-")
            .or_else(|| mt.strip_prefix("ds-"))
            .or_else(|| mt.strip_prefix("ms-"))
        {
            strand = Some(mt[..3].to_string());
            mol_type = rest.to_string();
        } else {
            mol_type = mt.to_string();
        }
        idx += 1;
    }

    if idx < tokens.len() && (tokens[idx] == "linear" || tokens[idx] == "circular") {
        topology = tokens[idx].to_string();
        idx += 1;
    }

    if idx < tokens.len() {
        // Remaining tokens: optional division (3 uppercase letters) + date (DD-MMM-YYYY)
        if tokens.len() - idx >= 2 {
            division = tokens[idx].to_string();
            date = tokens[idx + 1].to_string();
        } else {
            let t = tokens[idx];
            if t.contains('-') {
                date = t.to_string();
            } else {
                division = t.to_string();
            }
        }
    }

    Some(LocusInfo {
        name,
        length,
        unit,
        strand,
        mol_type,
        topology,
        division,
        date,
    })
}

/// Parse EMBL ID line content (after `ID   `):
/// `MN908947; SV 3; linear; genomic RNA; STD; VRL; 29903 BP.`
pub fn parse_embl_id(val: &str) -> Option<EmblIdInfo> {
    let parts: Vec<&str> = val.split(';').map(|s| s.trim()).collect();
    if parts.len() < 7 {
        return None;
    }
    let accession = parts[0].to_string();
    let sv = parts[1].to_string();
    let topology = parts[2].to_string();
    let mol_type = parts[3].to_string();
    let data_class = parts[4].to_string();
    let division = parts[5].to_string();
    let len_part = parts[6].trim_end_matches('.');
    let mut len_tokens = len_part.split_whitespace();
    let length = len_tokens.next()?.parse::<u64>().ok()?;
    let unit = len_tokens.next().unwrap_or("BP").to_string();

    Some(EmblIdInfo {
        accession,
        sv,
        topology,
        mol_type,
        data_class,
        division,
        length,
        unit,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_locus_variants() {
        let l1 = parse_locus("NC_045512              29903 bp ss-RNA     linear   VRL 18-JUL-2020")
            .unwrap();
        assert_eq!(l1.name, "NC_045512");
        assert_eq!(l1.length, 29903);
        assert_eq!(l1.strand.as_deref(), Some("ss-"));
        assert_eq!(l1.mol_type, "RNA");
        assert_eq!(l1.topology, "linear");
        assert_eq!(l1.division, "VRL");
        assert_eq!(l1.date, "18-JUL-2020");

        let l2 = parse_locus("TEST_PROT                 12 aa            linear   BCT 01-JAN-2026")
            .unwrap();
        assert_eq!(l2.unit, "aa");
        assert_eq!(l2.mol_type, "");
        assert_eq!(l2.division, "BCT");
    }

    #[test]
    fn parse_embl_id_standard() {
        let id = parse_embl_id("MN908947; SV 3; linear; genomic RNA; STD; VRL; 29903 BP.").unwrap();
        assert_eq!(id.accession, "MN908947");
        assert_eq!(id.sv, "SV 3");
        assert_eq!(id.topology, "linear");
        assert_eq!(id.mol_type, "genomic RNA");
        assert_eq!(id.data_class, "STD");
        assert_eq!(id.division, "VRL");
        assert_eq!(id.length, 29903);
    }
}
