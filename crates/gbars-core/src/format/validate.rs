use crate::error::Result;
use crate::format::Record;
use crate::format::embl::format_sq_header;
use crate::format::qualifier::{
    QualifierValueKind, is_known_feature_key, is_known_genpept_feature_key, lookup_qualifier_kind,
};
use crate::io::{FlatFileFormat, prepare_input, split_records};
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Severity {
    Error,
    Warning,
}

impl fmt::Display for Severity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Severity::Error => write!(f, "error"),
            Severity::Warning => write!(f, "warning"),
        }
    }
}

#[derive(Debug, Clone)]
pub struct Diagnostic {
    pub file: String,
    pub line: usize,
    pub severity: Severity,
    pub rule_id: &'static str,
    pub message: String,
    pub spec_ref: &'static str,
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}:{}: {} [{}] {} ({})",
            self.file, self.line, self.severity, self.rule_id, self.message, self.spec_ref
        )
    }
}

/// Pluggable validation rule for extending `gbars validate` (e.g. GxP / ST.26 packs).
pub trait ValidationRule: Send + Sync {
    fn name(&self) -> &str;
    fn validate_record(
        &self,
        filename: &str,
        rec_line: usize,
        rec: &Record,
        diags: &mut Vec<Diagnostic>,
    );
}

struct DefaultInsdcRule;

impl ValidationRule for DefaultInsdcRule {
    fn name(&self) -> &str {
        "insdc-v11.4"
    }

    fn validate_record(
        &self,
        filename: &str,
        rec_line: usize,
        rec: &Record,
        diags: &mut Vec<Diagnostic>,
    ) {
        validate_record(filename, rec_line, rec, diags);
    }
}

/// Extensible validator combining built-in INSDC rules with custom [`ValidationRule`]s.
pub struct Validator {
    rules: Vec<Box<dyn ValidationRule>>,
}

impl Default for Validator {
    fn default() -> Self {
        Self::with_defaults()
    }
}

impl Validator {
    pub fn new() -> Self {
        Self { rules: Vec::new() }
    }

    pub fn with_defaults() -> Self {
        let mut v = Self::new();
        v.register(Box::new(DefaultInsdcRule));
        v
    }

    pub fn register(&mut self, rule: Box<dyn ValidationRule>) {
        self.rules.push(rule);
    }

    pub fn validate_bytes(&self, filename: &str, raw: &[u8]) -> Result<Vec<Diagnostic>> {
        let prep = prepare_input(raw)?;
        let split = split_records(&prep.normalized);
        let mut diags = Vec::new();

        if split.records.is_empty() {
            diags.push(Diagnostic {
                file: filename.to_string(),
                line: 1,
                severity: Severity::Error,
                rule_id: "REC000",
                message: "no GenBank (LOCUS) or EMBL (ID) records found".into(),
                spec_ref: "gbrel §3.4 / usrman §3.1",
            });
            return Ok(diags);
        }

        let mut base_line = 1usize + split.preamble.iter().filter(|&&b| b == b'\n').count();

        for sr in &split.records {
            let max_len = match sr.format {
                FlatFileFormat::GenBank => 79,
                FlatFileFormat::Embl | FlatFileFormat::UniProt => 80,
            };
            for (idx, line) in sr.raw.split(|&b| b == b'\n').enumerate() {
                if line.len() > max_len {
                    diags.push(Diagnostic {
                        file: filename.to_string(),
                        line: base_line + idx,
                        severity: Severity::Warning,
                        rule_id: if sr.format == FlatFileFormat::GenBank {
                            "GB001"
                        } else {
                            "EMBL001"
                        },
                        message: format!("line length {} exceeds {max_len} characters", line.len()),
                        spec_ref: if sr.format == FlatFileFormat::GenBank {
                            "gbrel §3.4.1"
                        } else {
                            "usrman §3.2"
                        },
                    });
                }
            }

            let rec = Record::parse(sr.raw, sr.format)?;
            for rule in &self.rules {
                rule.validate_record(filename, base_line, &rec, &mut diags);
            }

            base_line += sr.raw.iter().filter(|&&b| b == b'\n').count();
            base_line += sr.gap_after.iter().filter(|&&b| b == b'\n').count();
        }

        Ok(diags)
    }
}

pub fn validate_bytes(filename: &str, raw: &[u8]) -> Result<Vec<Diagnostic>> {
    Validator::with_defaults().validate_bytes(filename, raw)
}

fn validate_record(filename: &str, rec_line: usize, rec: &Record, diags: &mut Vec<Diagnostic>) {
    if rec.terminator.is_empty() {
        diags.push(Diagnostic {
            file: filename.to_string(),
            line: rec_line,
            severity: Severity::Error,
            rule_id: "REC001",
            message: "missing '//' record terminator".into(),
            spec_ref: "gbrel §3.4 / usrman §3.4.14",
        });
    }

    let declared_len: Option<u64> = match rec.format {
        FlatFileFormat::GenBank => {
            if let Some(l) = rec.header.locus() {
                if !matches!(l.topology.as_str(), "linear" | "circular") {
                    diags.push(Diagnostic {
                        file: filename.to_string(),
                        line: rec_line,
                        severity: Severity::Error,
                        rule_id: "GB002",
                        message: format!("invalid LOCUS topology '{}'", l.topology),
                        spec_ref: "gbrel §3.4.4",
                    });
                }
                if !l.date.is_empty() && !is_valid_insdc_date(&l.date) {
                    diags.push(Diagnostic {
                        file: filename.to_string(),
                        line: rec_line,
                        severity: Severity::Warning,
                        rule_id: "GB003",
                        message: format!("non-standard LOCUS date '{}'", l.date),
                        spec_ref: "gbrel §3.4.4",
                    });
                }
                Some(l.length)
            } else {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Error,
                    rule_id: "GB002",
                    message: "malformed or missing LOCUS line".into(),
                    spec_ref: "gbrel §3.4.4",
                });
                None
            }
        }
        FlatFileFormat::Embl => {
            if let Some(id) = rec.header.embl_id() {
                if !matches!(id.topology.as_str(), "linear" | "circular") {
                    diags.push(Diagnostic {
                        file: filename.to_string(),
                        line: rec_line,
                        severity: Severity::Error,
                        rule_id: "EMBL002",
                        message: format!("invalid ID topology '{}'", id.topology),
                        spec_ref: "usrman §3.4.1",
                    });
                }
                Some(id.length)
            } else {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Error,
                    rule_id: "EMBL002",
                    message: "malformed or missing ID line".into(),
                    spec_ref: "usrman §3.4.1",
                });
                None
            }
        }
        FlatFileFormat::UniProt => {
            if let Some(uid) = rec.header.uniprot_id() {
                Some(uid.length)
            } else {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Error,
                    rule_id: "UP001",
                    message: "malformed or missing UniProt ID line".into(),
                    spec_ref: "UniProtKB flat file manual",
                });
                None
            }
        }
    };

    if let (Some(dlen), Some(seq)) = (declared_len, &rec.sequence) {
        if seq.residues.len() as u64 != dlen {
            diags.push(Diagnostic {
                file: filename.to_string(),
                line: rec_line,
                severity: Severity::Error,
                rule_id: "SEQ001",
                message: format!(
                    "sequence length {} does not match declared length {dlen}",
                    seq.residues.len()
                ),
                spec_ref: "gbrel §3.4.4 / usrman §3.4.13",
            });
        }
        if rec.format == FlatFileFormat::Embl {
            let expected_sq = format_sq_header(&seq.residues);
            if seq.header_line != expected_sq.as_bytes() {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Warning,
                    rule_id: "SEQ002",
                    message: "EMBL SQ line base counts differ from actual sequence".into(),
                    spec_ref: "usrman §3.4.13",
                });
            }
        }
    }

    // Validate features
    let is_protein = rec.format == FlatFileFormat::UniProt
        || rec.header.locus().map(|l| l.unit == "aa").unwrap_or(false);
    let mut has_source = false;
    let max_coord = declared_len.or_else(|| rec.sequence.as_ref().map(|s| s.residues.len() as u64));

    for feat in &rec.features {
        if feat.key == "source" {
            has_source = true;
            let has_org = feat.qualifiers.iter().any(|q| q.name == "organism");
            let has_mol = feat.qualifiers.iter().any(|q| q.name == "mol_type");
            if !has_org || !has_mol {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Warning,
                    rule_id: "FT004",
                    message: "source feature missing mandatory /organism or /mol_type".into(),
                    spec_ref: "FT v11.4 §7.2",
                });
            }
        } else if is_protein && rec.format == FlatFileFormat::GenBank {
            if feat.key == "Protein" && !feat.qualifiers.iter().any(|q| q.name == "product") {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Warning,
                    rule_id: "GP002",
                    message: "GenPept Protein feature missing /product qualifier".into(),
                    spec_ref: "NCBI GenPept",
                });
            } else if !is_known_genpept_feature_key(&feat.key) && !is_known_feature_key(&feat.key) {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Warning,
                    rule_id: "GP001",
                    message: format!("unknown GenPept feature key '{}'", feat.key),
                    spec_ref: "NCBI GenPept",
                });
            }
        } else if !is_protein && !is_known_feature_key(&feat.key) {
            diags.push(Diagnostic {
                file: filename.to_string(),
                line: rec_line,
                severity: Severity::Warning,
                rule_id: "FT001",
                message: format!("unknown feature key '{}'", feat.key),
                spec_ref: "FT v11.4 §7.2",
            });
        }

        if let (Some((s, e)), Some(mc)) = (feat.location.span(), max_coord)
            && (s == 0 || e > mc || s > e)
        {
            diags.push(Diagnostic {
                file: filename.to_string(),
                line: rec_line,
                severity: Severity::Error,
                rule_id: "FT005",
                message: format!(
                    "feature '{}' location {}..{} out of bounds (1..{mc})",
                    feat.key, s, e
                ),
                spec_ref: "FT v11.4 §3.4",
            });
        }

        for q in &feat.qualifiers {
            if let Some(expected_kind) = lookup_qualifier_kind(&q.name) {
                match (expected_kind, q.value.is_some(), q.quoted) {
                    (QualifierValueKind::NoValue, true, _) => {
                        diags.push(Diagnostic {
                            file: filename.to_string(),
                            line: rec_line,
                            severity: Severity::Warning,
                            rule_id: "FT003",
                            message: format!("qualifier '/{}' should not have a value", q.name),
                            spec_ref: "FT v11.4 §7.3",
                        });
                    }
                    (QualifierValueKind::QuotedText, true, false) => {
                        diags.push(Diagnostic {
                            file: filename.to_string(),
                            line: rec_line,
                            severity: Severity::Warning,
                            rule_id: "FT003",
                            message: format!("qualifier '/{}' value should be quoted", q.name),
                            spec_ref: "FT v11.4 §3.3",
                        });
                    }
                    _ => {}
                }
            } else if !is_protein {
                diags.push(Diagnostic {
                    file: filename.to_string(),
                    line: rec_line,
                    severity: Severity::Warning,
                    rule_id: "FT002",
                    message: format!("non-standard qualifier '/{}'", q.name),
                    spec_ref: "FT v11.4 §7.3",
                });
            }
        }
    }

    if !rec.features.is_empty() && !has_source && !is_protein {
        diags.push(Diagnostic {
            file: filename.to_string(),
            line: rec_line,
            severity: Severity::Warning,
            rule_id: "FT004",
            message: "record has features but no 'source' feature".into(),
            spec_ref: "FT v11.4 §7.2",
        });
    }
}

fn is_valid_insdc_date(d: &str) -> bool {
    let b = d.as_bytes();
    b.len() == 11
        && b[0].is_ascii_digit()
        && b[1].is_ascii_digit()
        && b[2] == b'-'
        && b[3..6].iter().all(|c| c.is_ascii_uppercase())
        && b[6] == b'-'
        && b[7..11].iter().all(|c| c.is_ascii_digit())
}
