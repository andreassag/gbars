use crate::error::{GbarsError, Result};
use crate::format::embl::format_sq_header;
use crate::format::export::{export_bed, export_fasta, export_gff3, export_gtf, export_json};
use crate::format::header::{Header, HeaderField};
use crate::format::wrap::{WrappedSegments, wrap_location, wrap_text};
use crate::format::{Feature, Record, Sequence};
use crate::io::FlatFileFormat;

/// Pluggable record exporter for extending `gbars view --format <fmt>` and Python `Record.export`.
pub trait RecordExporter: Send + Sync {
    fn format_name(&self) -> &str;
    fn export(&self, rec: &Record, out: &mut Vec<u8>) -> Result<Vec<String>>;
}

struct BuiltinFlatExporter(FlatFileFormat);

impl RecordExporter for BuiltinFlatExporter {
    fn format_name(&self) -> &str {
        self.0.as_str()
    }

    fn export(&self, rec: &Record, out: &mut Vec<u8>) -> Result<Vec<String>> {
        if rec.format == self.0 {
            rec.write_original(out);
            Ok(Vec::new())
        } else {
            let (converted, warnings) = convert_record(rec, self.0);
            converted.write_canonical(self.0, out);
            Ok(warnings)
        }
    }
}

struct TextExporter {
    name: &'static str,
    func: fn(&Record) -> String,
}

impl RecordExporter for TextExporter {
    fn format_name(&self) -> &str {
        self.name
    }

    fn export(&self, rec: &Record, out: &mut Vec<u8>) -> Result<Vec<String>> {
        out.extend_from_slice((self.func)(rec).as_bytes());
        Ok(Vec::new())
    }
}

/// Registry of built-in and plugin [`RecordExporter`]s.
pub struct ExporterRegistry {
    exporters: Vec<Box<dyn RecordExporter>>,
}

impl Default for ExporterRegistry {
    fn default() -> Self {
        Self::with_defaults()
    }
}

impl ExporterRegistry {
    pub fn new() -> Self {
        Self {
            exporters: Vec::new(),
        }
    }

    pub fn with_defaults() -> Self {
        let mut reg = Self::new();
        reg.register(Box::new(BuiltinFlatExporter(FlatFileFormat::GenBank)));
        reg.register(Box::new(BuiltinFlatExporter(FlatFileFormat::Embl)));
        reg.register(Box::new(BuiltinFlatExporter(FlatFileFormat::UniProt)));
        reg.register(Box::new(TextExporter {
            name: "gff3",
            func: export_gff3,
        }));
        reg.register(Box::new(TextExporter {
            name: "gtf",
            func: export_gtf,
        }));
        reg.register(Box::new(TextExporter {
            name: "bed",
            func: export_bed,
        }));
        reg.register(Box::new(TextExporter {
            name: "fasta",
            func: export_fasta,
        }));
        reg.register(Box::new(TextExporter {
            name: "json",
            func: |r| export_json(r, true),
        }));
        reg.register(Box::new(TextExporter {
            name: "jsonl",
            func: |r| export_json(r, false),
        }));
        reg
    }

    pub fn register(&mut self, exporter: Box<dyn RecordExporter>) {
        self.exporters.push(exporter);
    }

    pub fn formats(&self) -> Vec<&str> {
        self.exporters.iter().map(|e| e.format_name()).collect()
    }

    pub fn export(
        &self,
        format_name: &str,
        rec: &Record,
        out: &mut Vec<u8>,
    ) -> Result<Vec<String>> {
        let exp = self
            .exporters
            .iter()
            .find(|e| e.format_name().eq_ignore_ascii_case(format_name))
            .ok_or_else(|| GbarsError::Format(format!("unknown export format '{format_name}'")))?;
        exp.export(rec, out)
    }
}

pub fn convert_record(rec: &Record, target: FlatFileFormat) -> (Record, Vec<String>) {
    if rec.format == target {
        return (rec.clone(), Vec::new());
    }
    match (rec.format, target) {
        (FlatFileFormat::GenBank, FlatFileFormat::Embl) => gb_to_embl(rec),
        (FlatFileFormat::Embl, FlatFileFormat::GenBank) => embl_to_gb(rec),
        _ => (rec.clone(), Vec::new()),
    }
}

fn gb_to_embl(rec: &Record) -> (Record, Vec<String>) {
    let mut warnings = Vec::new();
    let mut fields: Vec<HeaderField> = Vec::new();

    let locus = rec.header.locus();
    let accession = rec.header.primary_accession().unwrap_or_else(|| {
        locus
            .as_ref()
            .map(|l| l.name.clone())
            .unwrap_or_else(|| "UNKNOWN".into())
    });
    let sv_num = rec
        .header
        .version()
        .and_then(|v| v.split_once('.').map(|(_, s)| s.to_string()))
        .unwrap_or_else(|| "1".into());
    let topology = locus
        .as_ref()
        .map(|l| l.topology.clone())
        .unwrap_or_else(|| "linear".into());
    let length = rec.sequence_len();
    let unit = locus
        .as_ref()
        .map(|l| l.unit.to_ascii_uppercase())
        .unwrap_or_else(|| "BP".into());

    // mol_type from source /mol_type or LOCUS
    let mol_type = rec
        .features
        .iter()
        .find(|f| f.key == "source")
        .and_then(|f| f.qualifiers.iter().find(|q| q.name == "mol_type"))
        .and_then(|q| q.value.clone())
        .unwrap_or_else(|| {
            locus
                .as_ref()
                .map(|l| match l.mol_type.as_str() {
                    "DNA" => "genomic DNA".into(),
                    "RNA" => "genomic RNA".into(),
                    "" => "unassigned DNA".into(),
                    other => other.to_string(),
                })
                .unwrap_or_else(|| "genomic DNA".into())
        });

    let gb_div = locus.as_ref().map(|l| l.division.as_str()).unwrap_or("UNA");
    let organism = rec.header.organism().unwrap_or_default();
    let taxonomy = rec.header.taxonomy();
    let (data_class, embl_div) = map_gb_div_to_embl(gb_div, &organism, &taxonomy);

    // ID
    let id_val = format!(
        "{accession}; SV {sv_num}; {topology}; {mol_type}; {data_class}; {embl_div}; {length} {unit}."
    );
    fields.push(embl_field("ID", &id_val));
    fields.push(embl_xx());

    // AC
    let accs = rec.header.accessions();
    let ac_str = if accs.is_empty() {
        format!("{accession};")
    } else {
        format!("{};", accs.join("; "))
    };
    fields.push(embl_wrapped("AC", &ac_str));
    fields.push(embl_xx());

    // DBLINK -> PR / DR
    let mut pr_lines = Vec::new();
    let mut dr_lines = Vec::new();
    for f in &rec.header.fields {
        if f.keyword == "DBLINK" {
            for line in &f.raw_lines {
                let txt = String::from_utf8_lossy(line);
                let body = txt.get(12..).unwrap_or("").trim();
                if let Some(proj) = body.strip_prefix("BioProject:") {
                    pr_lines.push(format!("Project:{};", proj.trim()));
                } else if let Some((db, id)) = body.split_once(':') {
                    dr_lines.push(format!("{}; {}.", db.trim(), id.trim()));
                }
            }
        }
    }
    if !pr_lines.is_empty() {
        for p in &pr_lines {
            fields.push(embl_field("PR", p));
        }
        fields.push(embl_xx());
    }

    // DT (synthesized from LOCUS date)
    let date = locus
        .as_ref()
        .map(|l| l.date.as_str())
        .filter(|d| !d.is_empty())
        .unwrap_or("01-JAN-1970");
    warnings.push(format!(
        "EMBL DT lines synthesized from GenBank LOCUS date ({date})"
    ));
    fields.push(embl_field("DT", &format!("{date} (Rel. 143, Created)")));
    fields.push(embl_field(
        "DT",
        &format!("{date} (Rel. 143, Last updated, Version {sv_num})"),
    ));
    fields.push(embl_xx());

    // DE
    if let Some(def) = rec.header.definition() {
        fields.push(embl_wrapped("DE", &def));
        fields.push(embl_xx());
    }

    // KW
    if let Some(kw) = rec.header.first_value("KEYWORDS") {
        fields.push(embl_wrapped("KW", kw.trim()));
        fields.push(embl_xx());
    }

    // OS / OC
    if !organism.is_empty() {
        let os_str = if let Some(src) = rec.header.first_value("SOURCE") {
            if let Some(start) = src.find('(') {
                if let Some(end) = src[start..].find(')') {
                    let common = &src[start..=start + end];
                    format!("{organism} {common}")
                } else {
                    organism.clone()
                }
            } else {
                organism.clone()
            }
        } else {
            organism.clone()
        };
        fields.push(embl_field("OS", &os_str));
        if !taxonomy.is_empty() {
            let oc_str = format!("{}.", taxonomy.join("; "));
            fields.push(embl_wrapped("OC", &oc_str));
        }
        fields.push(embl_xx());
    }

    // REFERENCE -> RN/RP/RX/RG/RA/RT/RL/RC
    let mut i = 0;
    let src_fields = &rec.header.fields;
    while i < src_fields.len() {
        if src_fields[i].keyword == "REFERENCE" {
            let rval = src_fields[i].value.trim();
            let mut tokens = rval.splitn(2, char::is_whitespace);
            let rnum = tokens.next().unwrap_or("1");
            let rbases = tokens.next().map(|s| s.trim());
            fields.push(embl_field("RN", &format!("[{rnum}]")));
            if let Some(b) = rbases
                && let Some(inner) = b.strip_prefix("(bases ").and_then(|s| s.strip_suffix(')'))
            {
                let rp = inner.replace(" to ", "-").replace("; ", ", ");
                fields.push(embl_field("RP", &rp));
            }
            let mut authors = None;
            let mut consrtm = None;
            let mut title = None;
            let mut journal = None;
            let mut pubmed = None;
            let mut remark = None;
            i += 1;
            while i < src_fields.len() && src_fields[i].keyword.starts_with("  ") {
                match src_fields[i].keyword.as_str() {
                    "  AUTHORS" => authors = Some(src_fields[i].value.trim().to_string()),
                    "  CONSRTM" => consrtm = Some(src_fields[i].value.trim().to_string()),
                    "  TITLE" => title = Some(src_fields[i].value.trim().to_string()),
                    "  JOURNAL" => journal = Some(src_fields[i].value.trim().to_string()),
                    "   PUBMED" => pubmed = Some(src_fields[i].value.trim().to_string()),
                    "  REMARK" => remark = Some(src_fields[i].value.trim().to_string()),
                    _ => {}
                }
                i += 1;
            }
            if let Some(rc) = remark {
                fields.push(embl_wrapped("RC", &rc));
            }
            if let Some(pm) = pubmed {
                fields.push(embl_field("RX", &format!("PUBMED; {pm}.")));
            }
            if let Some(rg) = consrtm {
                fields.push(embl_wrapped("RG", &rg));
            }
            if let Some(ra) = authors {
                let formatted = format_authors_gb_to_embl(&ra);
                fields.push(embl_wrapped("RA", &formatted));
            }
            if let Some(rt) = title {
                if rt.is_empty() || rt == "Direct Submission" {
                    fields.push(embl_field("RT", ";"));
                } else {
                    fields.push(embl_wrapped("RT", &format!("\"{rt}\";")));
                }
            } else {
                fields.push(embl_field("RT", ";"));
            }
            if let Some(rl) = journal {
                fields.push(embl_wrapped("RL", &rl));
            }
            fields.push(embl_xx());
            continue;
        }
        if src_fields[i].keyword == "SEGMENT" {
            warnings.push("GenBank SEGMENT field dropped (no EMBL equivalent)".into());
        }
        i += 1;
    }

    if !dr_lines.is_empty() {
        for d in &dr_lines {
            fields.push(embl_field("DR", d));
        }
        fields.push(embl_xx());
    }

    // COMMENT -> CC
    for f in &rec.header.fields {
        if f.keyword == "COMMENT" {
            fields.push(embl_wrapped("CC", f.value.trim()));
            fields.push(embl_xx());
        }
    }

    // Re-wrap features canonically for EMBL (59 cols)
    let features = rewrap_features(&rec.features, 59);
    let mut mid_lines = Vec::new();
    for ml in &rec.mid_lines {
        if ml.starts_with(b"BASE COUNT") {
            warnings.push("GenBank BASE COUNT dropped (recomputed in EMBL SQ line)".into());
        } else if ml.starts_with(b"CONTIG") {
            let body = String::from_utf8_lossy(&ml[12.min(ml.len())..]);
            for line in wrap_text(body.trim(), 75) {
                mid_lines.push(format!("CO   {line}").into_bytes());
            }
        }
    }

    let sequence = rec.sequence.as_ref().map(|seq| Sequence {
        header_line: format_sq_header(&seq.residues).into_bytes(),
        residues: seq.residues.clone(),
        body_fallback: None,
    });

    (
        Record {
            format: FlatFileFormat::Embl,
            header: Header { fields },
            features_header_lines: vec![
                b"FH   Key             Location/Qualifiers".to_vec(),
                b"FH".to_vec(),
            ],
            features,
            features_fallback: None,
            mid_lines,
            sequence,
            terminator: b"//\n".to_vec(),
        },
        warnings,
    )
}

fn embl_to_gb(rec: &Record) -> (Record, Vec<String>) {
    let mut warnings = Vec::new();
    let mut fields: Vec<HeaderField> = Vec::new();

    let id = rec.header.embl_id();
    let accession = id
        .as_ref()
        .map(|i| i.accession.clone())
        .or_else(|| rec.header.primary_accession())
        .unwrap_or_else(|| "UNKNOWN".into());
    let sv_num = id
        .as_ref()
        .map(|i| i.sv.trim_start_matches("SV").trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "1".into());
    let length = rec.sequence_len();
    let unit = id
        .as_ref()
        .map(|i| i.unit.to_ascii_lowercase())
        .unwrap_or_else(|| "bp".into());
    let topology = id
        .as_ref()
        .map(|i| i.topology.clone())
        .unwrap_or_else(|| "linear".into());
    let gb_mol = id
        .as_ref()
        .map(|i| map_embl_mol_to_gb(&i.mol_type))
        .unwrap_or_else(|| "DNA".into());
    let gb_div = id
        .as_ref()
        .map(|i| map_embl_div_to_gb(&i.data_class, &i.division))
        .unwrap_or("UNA");

    // Date from last DT line
    let date = rec
        .header
        .fields
        .iter()
        .rev()
        .find(|f| f.keyword == "DT")
        .and_then(|f| f.value.split_whitespace().next())
        .unwrap_or("01-JAN-1970");

    let locus_line = format!(
        "LOCUS       {:<16} {:>11} {}    {:<7} {:<8} {:<3} {}",
        accession, length, unit, gb_mol, topology, gb_div, date
    );
    let locus_val = locus_line[12..].to_string();
    fields.push(gb_field("LOCUS", &locus_val, vec![locus_line.into_bytes()]));

    if let Some(def) = rec.header.definition() {
        fields.push(gb_wrapped("DEFINITION", &def));
    }

    let accs = rec.header.accessions();
    let ac_str = if accs.is_empty() {
        accession.clone()
    } else {
        accs.join(" ")
    };
    fields.push(gb_wrapped("ACCESSION", &ac_str));

    let ver_str = format!("{accession}.{sv_num}");
    fields.push(gb_wrapped("VERSION", &ver_str));

    // PR / DR -> DBLINK
    let mut dblinks = Vec::new();
    for f in &rec.header.fields {
        if f.keyword == "PR" {
            for part in f.value.split(';') {
                let t = part.trim();
                if let Some(p) = t.strip_prefix("Project:") {
                    dblinks.push(format!("BioProject: {}", p.trim()));
                }
            }
        } else if f.keyword == "DR" {
            let t = f.value.trim().trim_end_matches('.');
            if let Some((db, val)) = t.split_once(';') {
                let db_t = db.trim();
                if matches!(db_t, "BioSample" | "SRA" | "Assembly") {
                    dblinks.push(format!("{db_t}: {}", val.trim()));
                } else {
                    warnings.push(format!(
                        "EMBL DR '{t}' dropped (no GenBank DBLINK counterpart)"
                    ));
                }
            }
        } else if f.keyword == "OG" {
            warnings.push("EMBL OG line dropped (GenBank uses source /organelle)".into());
        }
    }
    if !dblinks.is_empty() {
        let mut raw_lines = Vec::new();
        for (idx, d) in dblinks.iter().enumerate() {
            if idx == 0 {
                raw_lines.push(format!("DBLINK      {d}").into_bytes());
            } else {
                raw_lines.push(format!("            {d}").into_bytes());
            }
        }
        fields.push(gb_field("DBLINK", &dblinks.join(" "), raw_lines));
    }

    if let Some(kw) = rec.header.first_value("KW") {
        fields.push(gb_wrapped("KEYWORDS", kw.trim()));
    }

    // OS / OC -> SOURCE / ORGANISM
    if let Some(os) = rec.header.first_value("OS") {
        fields.push(gb_wrapped("SOURCE", os.trim()));
        let species = os.split('(').next().unwrap_or(os).trim();
        let tax = rec.header.taxonomy();
        let mut org_lines = vec![format!("  ORGANISM  {species}").into_bytes()];
        if !tax.is_empty() {
            let lin = format!("{}.", tax.join("; "));
            for l in wrap_text(&lin, 67) {
                org_lines.push(format!("            {l}").into_bytes());
            }
        }
        fields.push(gb_field("  ORGANISM", species, org_lines));
    }

    // RN..RL -> REFERENCE
    let mut i = 0;
    let src_fields = &rec.header.fields;
    while i < src_fields.len() {
        if src_fields[i].keyword == "RN" {
            let rnum = src_fields[i]
                .value
                .trim()
                .trim_start_matches('[')
                .trim_end_matches(']');
            let mut rp = None;
            let mut ra = None;
            let mut rg = None;
            let mut rt = None;
            let mut rl = None;
            let mut pubmed = None;
            let mut rc = None;
            i += 1;
            while i < src_fields.len()
                && matches!(
                    src_fields[i].keyword.as_str(),
                    "RC" | "RP" | "RX" | "RG" | "RA" | "RT" | "RL"
                )
            {
                match src_fields[i].keyword.as_str() {
                    "RP" => rp = Some(src_fields[i].value.trim().to_string()),
                    "RA" => ra = Some(src_fields[i].value.trim().to_string()),
                    "RG" => rg = Some(src_fields[i].value.trim().to_string()),
                    "RT" => rt = Some(src_fields[i].value.trim().to_string()),
                    "RL" => rl = Some(src_fields[i].value.trim().to_string()),
                    "RC" => rc = Some(src_fields[i].value.trim().to_string()),
                    "RX" => {
                        if let Some(pm) = src_fields[i].value.strip_prefix("PUBMED;") {
                            pubmed = Some(pm.trim().trim_end_matches('.').trim().to_string());
                        }
                    }
                    _ => {}
                }
                i += 1;
            }
            let ref_val = if let Some(b) = rp {
                let bases = b.replace('-', " to ");
                format!("{rnum}  (bases {bases})")
            } else {
                rnum.to_string()
            };
            fields.push(gb_wrapped("REFERENCE", &ref_val));
            if let Some(a) = ra {
                let clean = a.trim_end_matches(';').trim();
                fields.push(gb_wrapped("  AUTHORS", clean));
            }
            if let Some(g) = rg {
                fields.push(gb_wrapped("  CONSRTM", &g));
            }
            if let Some(t) = rt {
                let clean = t.trim_end_matches(';').trim().trim_matches('"');
                if !clean.is_empty() {
                    fields.push(gb_wrapped("  TITLE", clean));
                }
            }
            if let Some(l) = rl {
                fields.push(gb_wrapped("  JOURNAL", &l));
            }
            if let Some(pm) = pubmed {
                fields.push(gb_wrapped("   PUBMED", &pm));
            }
            if let Some(c) = rc {
                fields.push(gb_wrapped("  REMARK", &c));
            }
            continue;
        }
        i += 1;
    }

    for f in &rec.header.fields {
        if f.keyword == "CC" {
            fields.push(gb_wrapped("COMMENT", f.value.trim()));
        }
    }

    let features = rewrap_features(&rec.features, 58);
    let mut mid_lines = Vec::new();
    for ml in &rec.mid_lines {
        if ml.starts_with(b"CO   ") {
            let body = String::from_utf8_lossy(&ml[5..]);
            for line in wrap_text(body.trim(), 67) {
                mid_lines.push(format!("CONTIG      {line}").into_bytes());
            }
        }
    }

    let sequence = rec.sequence.as_ref().map(|seq| Sequence {
        header_line: b"ORIGIN      ".to_vec(),
        residues: seq.residues.clone(),
        body_fallback: None,
    });

    (
        Record {
            format: FlatFileFormat::GenBank,
            header: Header { fields },
            features_header_lines: vec![b"FEATURES             Location/Qualifiers".to_vec()],
            features,
            features_fallback: None,
            mid_lines,
            sequence,
            terminator: b"//\n".to_vec(),
        },
        warnings,
    )
}

fn rewrap_features(features: &[Feature], max_w: usize) -> Vec<Feature> {
    features
        .iter()
        .map(|f| {
            let loc_lines = wrap_location(&f.location.to_string(), max_w);
            let mut quals = f.qualifiers.clone();
            for q in &mut quals {
                let q_lines = q.format_canonical(max_w);
                q.raw_segments = Some(WrappedSegments {
                    segments: q_lines.into_iter().map(|s| s.into_bytes()).collect(),
                    join_with_space: !crate::format::qualifier::is_no_space_qualifier(&q.name),
                });
            }
            Feature {
                key: f.key.clone(),
                location: f.location.clone(),
                location_raw: WrappedSegments {
                    segments: loc_lines.into_iter().map(|s| s.into_bytes()).collect(),
                    join_with_space: false,
                },
                qualifiers: quals,
            }
        })
        .collect()
}

fn embl_field(code: &str, val: &str) -> HeaderField {
    HeaderField {
        keyword: code.to_string(),
        raw_lines: vec![format!("{code:<2}   {val}").into_bytes()],
        value: val.to_string(),
    }
}

fn embl_xx() -> HeaderField {
    HeaderField {
        keyword: "XX".into(),
        raw_lines: vec![b"XX".to_vec()],
        value: String::new(),
    }
}

fn embl_wrapped(code: &str, val: &str) -> HeaderField {
    let lines = wrap_text(val, 75);
    let raw_lines = lines
        .iter()
        .map(|l| format!("{code:<2}   {l}").into_bytes())
        .collect();
    HeaderField {
        keyword: code.to_string(),
        raw_lines,
        value: val.to_string(),
    }
}

fn gb_field(kw: &str, val: &str, raw_lines: Vec<Vec<u8>>) -> HeaderField {
    HeaderField {
        keyword: kw.to_string(),
        raw_lines,
        value: val.to_string(),
    }
}

fn gb_wrapped(kw: &str, val: &str) -> HeaderField {
    let lines = wrap_text(val, 67);
    let mut raw_lines = Vec::with_capacity(lines.len());
    for (idx, l) in lines.iter().enumerate() {
        if idx == 0 {
            raw_lines.push(format!("{kw:<12}{l}").into_bytes());
        } else {
            raw_lines.push(format!("            {l}").into_bytes());
        }
    }
    HeaderField {
        keyword: kw.to_string(),
        raw_lines,
        value: val.to_string(),
    }
}

fn format_authors_gb_to_embl(ra: &str) -> String {
    let s = ra.replace(" and ", ", ");
    let parts: Vec<String> = s.split(',').map(|p| p.trim().to_string()).collect();
    // Convert `Last,F.M.` -> `Last F.M.` where possible
    let mut out = Vec::new();
    let mut i = 0;
    while i < parts.len() {
        let p = &parts[i];
        if i + 1 < parts.len() && parts[i + 1].contains('.') && !p.contains('.') {
            out.push(format!("{} {}", p, parts[i + 1]));
            i += 2;
        } else {
            out.push(p.clone());
            i += 1;
        }
    }
    format!("{};", out.join(", "))
}

fn map_gb_div_to_embl<'a>(
    div: &'a str,
    organism: &str,
    taxonomy: &[String],
) -> (&'static str, &'a str) {
    let div_from_tax = || {
        if organism.starts_with("Homo sapiens") {
            "HUM"
        } else if organism.starts_with("Mus musculus") {
            "MUS"
        } else if taxonomy.iter().any(|t| t == "Fungi") {
            "FUN"
        } else if taxonomy.iter().any(|t| t == "Bacteria" || t == "Archaea") {
            "PRO"
        } else if taxonomy.iter().any(|t| t == "Viridiplantae") {
            "PLN"
        } else if taxonomy.iter().any(|t| t == "Viruses") {
            "VRL"
        } else {
            "UNC"
        }
    };
    match div {
        "BCT" => ("STD", "PRO"),
        "PRI" => (
            "STD",
            if organism.starts_with("Homo sapiens") {
                "HUM"
            } else {
                "MAM"
            },
        ),
        "ROD" => (
            "STD",
            if organism.starts_with("Mus musculus") {
                "MUS"
            } else {
                "ROD"
            },
        ),
        "PLN" => (
            "STD",
            if taxonomy.iter().any(|t| t == "Fungi") {
                "FUN"
            } else {
                "PLN"
            },
        ),
        "UNA" => ("STD", "UNC"),
        "MAM" | "VRT" | "INV" | "VRL" | "PHG" | "SYN" | "ENV" => ("STD", div),
        "EST" => ("EST", div_from_tax()),
        "PAT" => ("PAT", div_from_tax()),
        "STS" => ("STS", div_from_tax()),
        "GSS" => ("GSS", div_from_tax()),
        "HTG" => ("HTG", div_from_tax()),
        "HTC" => ("HTC", div_from_tax()),
        "CON" => ("CON", div_from_tax()),
        "TSA" => ("TSA", div_from_tax()),
        _ => ("STD", "UNC"),
    }
}

fn map_embl_div_to_gb<'a>(data_class: &'a str, division: &'a str) -> &'a str {
    if data_class != "STD" {
        return data_class;
    }
    match division {
        "HUM" => "PRI",
        "MUS" => "ROD",
        "FUN" => "PLN",
        "PRO" => "BCT",
        "TGN" => "SYN",
        "UNC" => "UNA",
        other => other,
    }
}

fn map_embl_mol_to_gb(mol: &str) -> String {
    let lower = mol.to_ascii_lowercase();
    if lower.contains("mrna") {
        "mRNA".into()
    } else if lower.contains("rna") {
        "RNA".into()
    } else {
        "DNA".into()
    }
}
