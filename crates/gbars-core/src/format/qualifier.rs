use crate::format::wrap::{WrappedSegments, wrap_no_space, wrap_text};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Qualifier {
    pub name: String,
    /// Unescaped semantic value (None for free-standing qualifiers like `/pseudo`).
    pub value: Option<String>,
    /// Whether the value was quoted in the source file.
    pub quoted: bool,
    /// Raw wrapped lines (starting with `/name...`) for exact byte-level reconstruction.
    pub raw_segments: Option<WrappedSegments>,
}

impl Qualifier {
    pub fn new_unquoted(name: impl Into<String>, value: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            value: Some(value.into()),
            quoted: false,
            raw_segments: None,
        }
    }

    /// Parse a qualifier from its raw segments (each line's content starting at col 22,
    /// where segment 0 begins with `/`).
    pub fn from_raw_segments(segments: Vec<Vec<u8>>) -> Option<Self> {
        if segments.is_empty() {
            return None;
        }
        let first = &segments[0];
        if !first.starts_with(b"/") {
            return None;
        }
        let eq_pos = first.iter().position(|&b| b == b'=');
        match eq_pos {
            None => {
                let name = String::from_utf8_lossy(&first[1..]).into_owned();
                let join_with_space = !is_no_space_qualifier(&name);
                Some(Self {
                    name,
                    value: None,
                    quoted: false,
                    raw_segments: Some(WrappedSegments {
                        segments,
                        join_with_space,
                    }),
                })
            }
            Some(eq) => {
                let name = String::from_utf8_lossy(&first[1..eq]).into_owned();
                let join_with_space = !is_no_space_qualifier(&name);
                let wrapped = WrappedSegments {
                    segments,
                    join_with_space,
                };
                let full = wrapped.semantic_bytes();
                let after_eq = &full[eq + 1..];
                let (quoted, unescaped) = if after_eq.len() >= 2
                    && after_eq.first() == Some(&b'"')
                    && after_eq.last() == Some(&b'"')
                {
                    let inner = &after_eq[1..after_eq.len() - 1];
                    (true, unescape_quotes(inner))
                } else {
                    (false, String::from_utf8_lossy(after_eq).into_owned())
                };
                Some(Self {
                    name,
                    value: Some(unescaped),
                    quoted,
                    raw_segments: Some(wrapped),
                })
            }
        }
    }

    /// Format this qualifier canonically into lines (without leading 21-char indent).
    pub fn format_canonical(&self, max_width: usize) -> Vec<String> {
        let Some(val) = &self.value else {
            return vec![format!("/{}", self.name)];
        };
        if !self.quoted {
            let full = format!("/{}={}", self.name, val);
            if is_no_space_qualifier(&self.name) {
                return wrap_no_space(&full, max_width);
            }
            return wrap_text(&full, max_width);
        }
        let escaped = escape_quotes(val);
        let full = format!("/{}=\"{}\"", self.name, escaped);
        if is_no_space_qualifier(&self.name) {
            wrap_no_space(&full, max_width)
        } else {
            wrap_text(&full, max_width)
        }
    }
}

pub const GENPEPT_FEATURE_KEYS: &[&str] = &[
    "Bond",
    "Het",
    "MatPeptide",
    "Preprotein",
    "Proprotein",
    "Protein",
    "Region",
    "SecStr",
    "SigPeptide",
    "Site",
];

pub fn is_known_genpept_feature_key(key: &str) -> bool {
    GENPEPT_FEATURE_KEYS.binary_search(&key).is_ok()
}

pub fn is_no_space_qualifier(name: &str) -> bool {
    matches!(
        name,
        "translation"
            | "anticodon"
            | "transl_except"
            | "rpt_unit_seq"
            | "replace"
            | "compare"
            | "artificial_location"
    )
}

pub fn escape_quotes(s: &str) -> String {
    if s.contains('"') {
        s.replace('"', "\"\"")
    } else {
        s.to_string()
    }
}

pub fn unescape_quotes(bytes: &[u8]) -> String {
    let s = String::from_utf8_lossy(bytes);
    if s.contains("\"\"") {
        s.replace("\"\"", "\"")
    } else {
        s.into_owned()
    }
}

/// INSDC Feature Table Definition v11.4 (§7.2) feature keys, sorted in strict ASCII byte order.
pub const INSDC_FEATURE_KEYS: &[&str] = &[
    "3'UTR",
    "5'UTR",
    "CDS",
    "C_region",
    "D-loop",
    "D_segment",
    "J_segment",
    "N_region",
    "STS",
    "S_region",
    "V_region",
    "V_segment",
    "assembly_gap",
    "centromere",
    "exon",
    "gap",
    "gene",
    "iDNA",
    "intron",
    "mRNA",
    "mat_peptide",
    "misc_RNA",
    "misc_binding",
    "misc_difference",
    "misc_feature",
    "misc_recomb",
    "misc_structure",
    "mobile_element",
    "modified_base",
    "ncRNA",
    "old_sequence",
    "operon",
    "oriT",
    "polyA_site",
    "precursor_RNA",
    "prim_transcript",
    "primer_bind",
    "propeptide",
    "protein_bind",
    "rRNA",
    "regulatory",
    "rep_origin",
    "repeat_region",
    "sig_peptide",
    "source",
    "stem_loop",
    "tRNA",
    "telomere",
    "tmRNA",
    "transit_peptide",
    "unsure",
    "variation",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QualifierValueKind {
    QuotedText,
    Unquoted,
    NoValue,
}

/// INSDC Feature Table Definition v11.4 (§7.3) qualifiers and their value forms,
/// sorted in strict ASCII byte order.
pub const INSDC_QUALIFIERS: &[(&str, QualifierValueKind)] = &[
    ("EC_number", QualifierValueKind::QuotedText),
    ("PCR_conditions", QualifierValueKind::QuotedText),
    ("PCR_primers", QualifierValueKind::QuotedText),
    ("allele", QualifierValueKind::QuotedText),
    ("altitude", QualifierValueKind::QuotedText),
    ("anticodon", QualifierValueKind::Unquoted),
    ("artificial_location", QualifierValueKind::QuotedText),
    ("bio_material", QualifierValueKind::QuotedText),
    ("bound_moiety", QualifierValueKind::QuotedText),
    ("cell_line", QualifierValueKind::QuotedText),
    ("cell_type", QualifierValueKind::QuotedText),
    ("chromosome", QualifierValueKind::QuotedText),
    ("citation", QualifierValueKind::Unquoted),
    ("clone", QualifierValueKind::QuotedText),
    ("clone_lib", QualifierValueKind::QuotedText),
    ("codon_start", QualifierValueKind::Unquoted),
    ("collected_by", QualifierValueKind::QuotedText),
    ("collection_date", QualifierValueKind::QuotedText),
    ("compare", QualifierValueKind::Unquoted),
    ("country", QualifierValueKind::QuotedText),
    ("cultivar", QualifierValueKind::QuotedText),
    ("culture_collection", QualifierValueKind::QuotedText),
    ("db_xref", QualifierValueKind::QuotedText),
    ("dev_stage", QualifierValueKind::QuotedText),
    ("direction", QualifierValueKind::Unquoted),
    ("ecotype", QualifierValueKind::QuotedText),
    ("environmental_sample", QualifierValueKind::NoValue),
    ("estimated_length", QualifierValueKind::Unquoted),
    ("exception", QualifierValueKind::QuotedText),
    ("experiment", QualifierValueKind::QuotedText),
    ("focus", QualifierValueKind::NoValue),
    ("frequency", QualifierValueKind::QuotedText),
    ("function", QualifierValueKind::QuotedText),
    ("gap_type", QualifierValueKind::QuotedText),
    ("gene", QualifierValueKind::QuotedText),
    ("gene_synonym", QualifierValueKind::QuotedText),
    ("geo_loc_name", QualifierValueKind::QuotedText),
    ("germline", QualifierValueKind::NoValue),
    ("haplogroup", QualifierValueKind::QuotedText),
    ("haplotype", QualifierValueKind::QuotedText),
    ("host", QualifierValueKind::QuotedText),
    ("inference", QualifierValueKind::QuotedText),
    ("isolate", QualifierValueKind::QuotedText),
    ("isolation_source", QualifierValueKind::QuotedText),
    ("lab_host", QualifierValueKind::QuotedText),
    ("lat_lon", QualifierValueKind::QuotedText),
    ("linkage_evidence", QualifierValueKind::QuotedText),
    ("locus_tag", QualifierValueKind::QuotedText),
    ("macronuclear", QualifierValueKind::NoValue),
    ("map", QualifierValueKind::QuotedText),
    ("mating_type", QualifierValueKind::QuotedText),
    ("metagenome_source", QualifierValueKind::QuotedText),
    ("mobile_element_type", QualifierValueKind::QuotedText),
    ("mod_base", QualifierValueKind::Unquoted),
    ("mol_type", QualifierValueKind::QuotedText),
    ("ncRNA_class", QualifierValueKind::QuotedText),
    ("note", QualifierValueKind::QuotedText),
    ("number", QualifierValueKind::Unquoted),
    ("old_locus_tag", QualifierValueKind::QuotedText),
    ("operon", QualifierValueKind::QuotedText),
    ("organelle", QualifierValueKind::QuotedText),
    ("organism", QualifierValueKind::QuotedText),
    ("partial", QualifierValueKind::NoValue),
    ("phenotype", QualifierValueKind::QuotedText),
    ("plasmid", QualifierValueKind::QuotedText),
    ("pop_variant", QualifierValueKind::QuotedText),
    ("product", QualifierValueKind::QuotedText),
    ("protein_id", QualifierValueKind::QuotedText),
    ("proviral", QualifierValueKind::NoValue),
    ("pseudo", QualifierValueKind::NoValue),
    ("pseudogene", QualifierValueKind::QuotedText),
    ("rearranged", QualifierValueKind::NoValue),
    ("recombination_class", QualifierValueKind::QuotedText),
    ("regulatory_class", QualifierValueKind::QuotedText),
    ("replace", QualifierValueKind::QuotedText),
    ("ribosomal_slippage", QualifierValueKind::NoValue),
    ("rpt_family", QualifierValueKind::QuotedText),
    ("rpt_type", QualifierValueKind::Unquoted),
    ("rpt_unit_range", QualifierValueKind::Unquoted),
    ("rpt_unit_seq", QualifierValueKind::QuotedText),
    ("satellite", QualifierValueKind::QuotedText),
    ("segment", QualifierValueKind::QuotedText),
    ("serotype", QualifierValueKind::QuotedText),
    ("serovar", QualifierValueKind::QuotedText),
    ("sex", QualifierValueKind::QuotedText),
    ("specimen_voucher", QualifierValueKind::QuotedText),
    ("standard_name", QualifierValueKind::QuotedText),
    ("strain", QualifierValueKind::QuotedText),
    ("sub_clone", QualifierValueKind::QuotedText),
    ("sub_species", QualifierValueKind::QuotedText),
    ("submitter_seqid", QualifierValueKind::QuotedText),
    ("tag_peptide", QualifierValueKind::Unquoted),
    ("tissue_lib", QualifierValueKind::QuotedText),
    ("tissue_type", QualifierValueKind::QuotedText),
    ("trans_splicing", QualifierValueKind::NoValue),
    ("transcript_id", QualifierValueKind::QuotedText),
    ("transgenic", QualifierValueKind::NoValue),
    ("transl_except", QualifierValueKind::Unquoted),
    ("transl_table", QualifierValueKind::Unquoted),
    ("translation", QualifierValueKind::QuotedText),
    ("type_material", QualifierValueKind::QuotedText),
    ("variety", QualifierValueKind::QuotedText),
];

pub fn lookup_qualifier_kind(name: &str) -> Option<QualifierValueKind> {
    INSDC_QUALIFIERS
        .binary_search_by_key(&name, |(k, _)| *k)
        .ok()
        .map(|i| INSDC_QUALIFIERS[i].1)
}

pub fn is_known_feature_key(key: &str) -> bool {
    INSDC_FEATURE_KEYS.binary_search(&key).is_ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insdc_tables_are_strictly_sorted_ascii() {
        assert!(INSDC_FEATURE_KEYS.windows(2).all(|w| w[0] < w[1]));
        assert!(INSDC_QUALIFIERS.windows(2).all(|w| w[0].0 < w[1].0));
        assert_eq!(
            lookup_qualifier_kind("EC_number"),
            Some(QualifierValueKind::QuotedText)
        );
        assert_eq!(
            lookup_qualifier_kind("pseudo"),
            Some(QualifierValueKind::NoValue)
        );
        assert!(is_known_feature_key("CDS"));
        assert!(is_known_feature_key("5'UTR"));
    }
}
