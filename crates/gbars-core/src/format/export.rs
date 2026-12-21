use crate::format::{Feature, Record};
use serde_json::{Value, json};
use std::fmt::Write as _;

fn record_seq_id(rec: &Record) -> String {
    rec.header
        .version()
        .or_else(|| rec.header.primary_accession())
        .or_else(|| rec.header.locus().map(|l| l.name))
        .unwrap_or_else(|| "unknown".into())
}

fn gff3_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        match b {
            b';' | b'=' | b'&' | b',' | b'%' | b'\t' | b'\n' | b'\r' => {
                let _ = write!(out, "%{b:02X}");
            }
            _ => out.push(b as char),
        }
    }
    out
}

pub fn export_gff3(rec: &Record) -> String {
    let seqid = record_seq_id(rec);
    let len = rec.sequence_len().max(1);
    let mut out = String::new();
    out.push_str("##gff-version 3\n");
    let _ = writeln!(out, "##sequence-region {seqid} 1 {len}");

    for (idx, feat) in rec.features.iter().enumerate() {
        let Some((s, e)) = feat.location.span() else {
            continue;
        };
        let strand = match feat.location.strand() {
            crate::format::location::Strand::Plus => '+',
            crate::format::location::Strand::Minus => '-',
            crate::format::location::Strand::Mixed => '.',
        };
        let phase = if feat.key == "CDS" {
            let cs = feat
                .qualifiers
                .iter()
                .find(|q| q.name == "codon_start")
                .and_then(|q| q.value.as_deref())
                .and_then(|v| v.trim().parse::<u8>().ok())
                .unwrap_or(1);
            match cs {
                2 => "1",
                3 => "2",
                _ => "0",
            }
        } else {
            "."
        };

        let mut attrs = Vec::new();
        let fid = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "locus_tag" || q.name == "protein_id" || q.name == "gene")
            .and_then(|q| q.value.as_deref())
            .map(gff3_escape)
            .unwrap_or_else(|| format!("{}_{}", feat.key, idx + 1));
        attrs.push(format!("ID={fid}"));
        for q in &feat.qualifiers {
            if q.name == "translation" {
                continue;
            }
            if let Some(v) = &q.value {
                attrs.push(format!("{}={}", gff3_escape(&q.name), gff3_escape(v)));
            } else {
                attrs.push(format!("{}=true", gff3_escape(&q.name)));
            }
        }
        let _ = writeln!(
            out,
            "{seqid}\tgbars\t{}\t{s}\t{e}\t.\t{strand}\t{phase}\t{}",
            feat.key,
            attrs.join(";")
        );
    }
    out
}

pub fn export_gtf(rec: &Record) -> String {
    let seqid = record_seq_id(rec);
    let mut out = String::new();
    for (idx, feat) in rec.features.iter().enumerate() {
        let Some((s, e)) = feat.location.span() else {
            continue;
        };
        let strand = match feat.location.strand() {
            crate::format::location::Strand::Plus => '+',
            crate::format::location::Strand::Minus => '-',
            crate::format::location::Strand::Mixed => '.',
        };
        let gene_id = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "gene" || q.name == "locus_tag")
            .and_then(|q| q.value.as_deref())
            .unwrap_or("unknown_gene");
        let tx_id = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "protein_id" || q.name == "locus_tag")
            .and_then(|q| q.value.as_deref())
            .map(|v| v.to_string())
            .unwrap_or_else(|| format!("{}_{}", feat.key, idx + 1));
        let _ = writeln!(
            out,
            "{seqid}\tgbars\t{}\t{s}\t{e}\t.\t{strand}\t.\tgene_id \"{}\"; transcript_id \"{}\";",
            feat.key,
            gene_id.replace('"', "\\\""),
            tx_id.replace('"', "\\\"")
        );
    }
    out
}

pub fn export_bed(rec: &Record) -> String {
    let chrom = record_seq_id(rec);
    let mut out = String::new();
    for (idx, feat) in rec.features.iter().enumerate() {
        let Some((s, e)) = feat.location.span() else {
            continue;
        };
        let start0 = s.saturating_sub(1);
        let name = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "gene" || q.name == "locus_tag" || q.name == "product")
            .and_then(|q| q.value.as_deref())
            .map(|v| v.replace(['\t', '\n', ' '], "_"))
            .unwrap_or_else(|| format!("{}_{}", feat.key, idx + 1));
        let strand = match feat.location.strand() {
            crate::format::location::Strand::Plus => '+',
            crate::format::location::Strand::Minus => '-',
            crate::format::location::Strand::Mixed => '.',
        };
        let parts = feat.location.coding_parts().unwrap_or_default();
        if parts.is_empty() {
            let _ = writeln!(
                out,
                "{chrom}\t{start0}\t{e}\t{name}\t0\t{strand}\t{start0}\t{e}\t0\t1\t{}\t0",
                e.saturating_sub(start0)
            );
        } else {
            let mut sorted = parts;
            sorted.sort_by_key(|p| p.0);
            let sizes: Vec<String> = sorted
                .iter()
                .map(|p| (p.1.saturating_sub(p.0) + 1).to_string())
                .collect();
            let starts: Vec<String> = sorted
                .iter()
                .map(|p| p.0.saturating_sub(1).saturating_sub(start0).to_string())
                .collect();
            let _ = writeln!(
                out,
                "{chrom}\t{start0}\t{e}\t{name}\t0\t{strand}\t{start0}\t{e}\t0\t{}\t{}\t{}",
                sorted.len(),
                sizes.join(","),
                starts.join(",")
            );
        }
    }
    out
}

pub fn export_fasta(rec: &Record) -> String {
    let id = record_seq_id(rec);
    let def = rec.header.definition().unwrap_or_default();
    let mut out = String::new();
    if def.is_empty() {
        let _ = writeln!(out, ">{id}");
    } else {
        let _ = writeln!(out, ">{id} {def}");
    }
    if let Some(seq) = &rec.sequence {
        let s = String::from_utf8_lossy(&seq.residues);
        for chunk in s.as_bytes().chunks(70) {
            out.push_str(&String::from_utf8_lossy(chunk));
            out.push('\n');
        }
    }
    out
}

pub fn export_feature_json(accession: &str, feat: &Feature) -> Value {
    let mut quals = serde_json::Map::new();
    for q in &feat.qualifiers {
        let entry = quals
            .entry(q.name.clone())
            .or_insert_with(|| Value::Array(Vec::new()));
        if let Value::Array(arr) = entry {
            arr.push(match &q.value {
                Some(v) => Value::String(v.clone()),
                None => Value::Null,
            });
        }
    }
    json!({
        "accession": accession,
        "key": feat.key,
        "location": feat.location.to_string(),
        "start": feat.location.span().map(|(s, _)| s),
        "end": feat.location.span().map(|(_, e)| e),
        "qualifiers": quals,
    })
}

pub fn record_to_json_value(rec: &Record) -> Value {
    let acc = record_seq_id(rec);
    let features: Vec<Value> = rec
        .features
        .iter()
        .map(|f| export_feature_json(&acc, f))
        .collect();
    json!({
        "accession": rec.header.primary_accession(),
        "version": rec.header.version(),
        "format": rec.format.as_str(),
        "length": rec.sequence_len(),
        "topology": rec.header.topology(),
        "definition": rec.header.definition(),
        "organism": rec.header.organism(),
        "taxonomy": rec.header.taxonomy(),
        "feature_count": rec.features.len(),
        "features": features,
    })
}

pub fn export_json(rec: &Record, pretty: bool) -> String {
    let val = record_to_json_value(rec);
    if pretty {
        serde_json::to_string_pretty(&val).unwrap_or_default() + "\n"
    } else {
        serde_json::to_string(&val).unwrap_or_default() + "\n"
    }
}
