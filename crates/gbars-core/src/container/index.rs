use crate::codec::varint::{read_bytes, read_uvarint, write_bytes, write_uvarint};
use crate::container::BlockKind;
use crate::error::{GbarsError, Result};
use std::collections::HashMap;

pub const DEFAULT_INDEXED_QUALIFIERS: &[&str] = &[
    "gene",
    "locus_tag",
    "protein_id",
    "old_locus_tag",
    "gene_synonym",
    "db_xref",
    "product",
];

#[derive(Debug, Clone)]
pub struct BlockLocation {
    pub offset: u64,
    pub len: u64,
    pub kind: BlockKind,
}

#[derive(Debug, Clone)]
pub struct RecordIndexEntry {
    pub file_id: u32,
    pub accession: Option<String>,
    pub version: Option<String>,
    pub locus_name: Option<String>,
    pub length: u64,
    pub is_circular: bool,
    pub record_block_id: u32,
    pub record_idx_in_block: u32,
    /// `(block_id, start_1based, len_bp)` for external sequence chunks (> 1 Mbp records).
    pub seq_chunks: Vec<(u32, u64, u64)>,
    /// Feature intervals sorted by `start`: `(start, end, prefix_max_end, feat_idx)`.
    pub feature_intervals: Vec<(u64, u64, u64, u32)>,
}

#[derive(Debug, Clone, Default)]
pub struct ArchiveIndex {
    pub blocks: Vec<BlockLocation>,
    pub records: Vec<RecordIndexEntry>,
    pub acc_map: HashMap<String, u32>,
    pub indexed_qualifiers: Vec<String>,
    /// `(qual_name, exact_value) -> [(record_id, feat_idx)]`
    pub qual_index: HashMap<(String, String), Vec<(u32, u32)>>,
    pub distinct_products: Vec<String>,
}

impl ArchiveIndex {
    pub fn build_acc_map(&mut self) {
        self.acc_map.clear();
        for (rid, rec) in self.records.iter().enumerate() {
            let id = rid as u32;
            if let Some(v) = &rec.version {
                self.acc_map.entry(v.clone()).or_insert(id);
            }
            if let Some(a) = &rec.accession {
                self.acc_map.entry(a.clone()).or_insert(id);
            }
            if let Some(l) = &rec.locus_name {
                self.acc_map.entry(l.clone()).or_insert(id);
            }
        }
    }

    pub fn lookup_record(&self, name: &str) -> Option<u32> {
        self.acc_map.get(name).copied().or_else(|| {
            // Also try stripping `.version` if caller passed `ACC.V` or vice versa
            if let Some((stem, _)) = name.split_once('.') {
                self.acc_map.get(stem).copied()
            } else {
                None
            }
        })
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        write_uvarint(self.blocks.len() as u64, &mut out);
        for b in &self.blocks {
            write_uvarint(b.offset, &mut out);
            write_uvarint(b.len, &mut out);
            out.push(b.kind as u8);
        }

        write_uvarint(self.records.len() as u64, &mut out);
        for r in &self.records {
            write_uvarint(r.file_id as u64, &mut out);
            write_opt_str(r.accession.as_deref(), &mut out);
            write_opt_str(r.version.as_deref(), &mut out);
            write_opt_str(r.locus_name.as_deref(), &mut out);
            write_uvarint(r.length, &mut out);
            out.push(r.is_circular as u8);
            write_uvarint(r.record_block_id as u64, &mut out);
            write_uvarint(r.record_idx_in_block as u64, &mut out);

            write_uvarint(r.seq_chunks.len() as u64, &mut out);
            for &(bid, st, ln) in &r.seq_chunks {
                write_uvarint(bid as u64, &mut out);
                write_uvarint(st, &mut out);
                write_uvarint(ln, &mut out);
            }

            write_uvarint(r.feature_intervals.len() as u64, &mut out);
            let mut prev_s = 0u64;
            for &(s, e, pmax, fidx) in &r.feature_intervals {
                write_uvarint(s - prev_s, &mut out);
                write_uvarint(e.saturating_sub(s), &mut out);
                write_uvarint(pmax, &mut out);
                write_uvarint(fidx as u64, &mut out);
                prev_s = s;
            }
        }

        write_uvarint(self.indexed_qualifiers.len() as u64, &mut out);
        for q in &self.indexed_qualifiers {
            write_bytes(q.as_bytes(), &mut out);
        }

        // Group qual_index by qualifier name and prefix-compress sorted values
        type QualPostingsMap<'a> =
            std::collections::BTreeMap<&'a str, Vec<(&'a str, &'a [(u32, u32)])>>;
        let mut by_name: QualPostingsMap<'_> = std::collections::BTreeMap::new();
        for ((qn, qv), postings) in &self.qual_index {
            by_name
                .entry(qn.as_str())
                .or_default()
                .push((qv.as_str(), postings.as_slice()));
        }
        write_uvarint(by_name.len() as u64, &mut out);
        for (qn, mut entries) in by_name {
            write_bytes(qn.as_bytes(), &mut out);
            entries.sort_by_key(|(qv, _)| *qv);
            write_uvarint(entries.len() as u64, &mut out);
            let mut prev_qv: &[u8] = b"";
            for (qv, postings) in entries {
                let qb = qv.as_bytes();
                let lcp = prev_qv
                    .iter()
                    .zip(qb.iter())
                    .take_while(|(a, b)| a == b)
                    .count();
                write_uvarint(lcp as u64, &mut out);
                write_bytes(&qb[lcp..], &mut out);
                write_uvarint(postings.len() as u64, &mut out);
                let mut prev_rid = 0u32;
                for &(rid, fidx) in postings {
                    write_uvarint((rid - prev_rid) as u64, &mut out);
                    write_uvarint(fidx as u64, &mut out);
                    prev_rid = rid;
                }
                prev_qv = qb;
            }
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        let mut pos = 0;
        let nb = read_uvarint(data, &mut pos)? as usize;
        let mut blocks = Vec::with_capacity(nb);
        for _ in 0..nb {
            let offset = read_uvarint(data, &mut pos)?;
            let len = read_uvarint(data, &mut pos)?;
            if pos >= data.len() {
                return Err(GbarsError::InvalidArchive("EOF reading block kind".into()));
            }
            let kind = match data[pos] {
                0 => BlockKind::RecordBatch,
                1 => BlockKind::SeqChunk,
                other => {
                    return Err(GbarsError::InvalidArchive(format!(
                        "invalid block kind {other}"
                    )));
                }
            };
            pos += 1;
            blocks.push(BlockLocation { offset, len, kind });
        }

        let nr = read_uvarint(data, &mut pos)? as usize;
        let mut records = Vec::with_capacity(nr);
        for _ in 0..nr {
            let file_id = read_uvarint(data, &mut pos)? as u32;
            let accession = read_opt_str(data, &mut pos)?;
            let version = read_opt_str(data, &mut pos)?;
            let locus_name = read_opt_str(data, &mut pos)?;
            let length = read_uvarint(data, &mut pos)?;
            if pos >= data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading circular flag".into(),
                ));
            }
            let is_circular = data[pos] != 0;
            pos += 1;
            let record_block_id = read_uvarint(data, &mut pos)? as u32;
            let record_idx_in_block = read_uvarint(data, &mut pos)? as u32;

            let nc = read_uvarint(data, &mut pos)? as usize;
            let mut seq_chunks = Vec::with_capacity(nc);
            for _ in 0..nc {
                let bid = read_uvarint(data, &mut pos)? as u32;
                let st = read_uvarint(data, &mut pos)?;
                let ln = read_uvarint(data, &mut pos)?;
                seq_chunks.push((bid, st, ln));
            }

            let ni = read_uvarint(data, &mut pos)? as usize;
            let mut feature_intervals = Vec::with_capacity(ni);
            let mut prev_s = 0u64;
            for _ in 0..ni {
                let ds = read_uvarint(data, &mut pos)?;
                let s = prev_s + ds;
                let dlen = read_uvarint(data, &mut pos)?;
                let e = s + dlen;
                let pmax = read_uvarint(data, &mut pos)?;
                let fidx = read_uvarint(data, &mut pos)? as u32;
                feature_intervals.push((s, e, pmax, fidx));
                prev_s = s;
            }

            records.push(RecordIndexEntry {
                file_id,
                accession,
                version,
                locus_name,
                length,
                is_circular,
                record_block_id,
                record_idx_in_block,
                seq_chunks,
                feature_intervals,
            });
        }

        let niq = read_uvarint(data, &mut pos)? as usize;
        let mut indexed_qualifiers = Vec::with_capacity(niq);
        for _ in 0..niq {
            indexed_qualifiers
                .push(String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned());
        }

        let nqn = read_uvarint(data, &mut pos)? as usize;
        let mut qual_index = HashMap::new();
        let mut distinct_products = Vec::new();
        for _ in 0..nqn {
            let qn = String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned();
            let ne = read_uvarint(data, &mut pos)? as usize;
            let mut prev_qv: Vec<u8> = Vec::new();
            for _ in 0..ne {
                let lcp = read_uvarint(data, &mut pos)? as usize;
                let suffix = read_bytes(data, &mut pos)?;
                let mut qv_bytes = Vec::with_capacity(lcp + suffix.len());
                qv_bytes.extend_from_slice(&prev_qv[..lcp]);
                qv_bytes.extend_from_slice(suffix);
                let qv = String::from_utf8_lossy(&qv_bytes).into_owned();
                if qn == "product" {
                    distinct_products.push(qv.clone());
                }
                let np = read_uvarint(data, &mut pos)? as usize;
                let mut postings = Vec::with_capacity(np);
                let mut prev_rid = 0u32;
                for _ in 0..np {
                    let drid = read_uvarint(data, &mut pos)? as u32;
                    let rid = prev_rid + drid;
                    let fidx = read_uvarint(data, &mut pos)? as u32;
                    postings.push((rid, fidx));
                    prev_rid = rid;
                }
                qual_index.insert((qn.clone(), qv), postings);
                prev_qv = qv_bytes;
            }
        }

        let mut idx = Self {
            blocks,
            records,
            acc_map: HashMap::new(),
            indexed_qualifiers,
            qual_index,
            distinct_products,
        };
        idx.build_acc_map();
        Ok(idx)
    }
}

fn write_opt_str(s: Option<&str>, out: &mut Vec<u8>) {
    match s {
        Some(v) => {
            out.push(1);
            write_bytes(v.as_bytes(), out);
        }
        None => out.push(0),
    }
}

fn read_opt_str(data: &[u8], pos: &mut usize) -> Result<Option<String>> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive("EOF reading opt str".into()));
    }
    let tag = data[*pos];
    *pos += 1;
    if tag == 0 {
        Ok(None)
    } else {
        Ok(Some(
            String::from_utf8_lossy(read_bytes(data, pos)?).into_owned(),
        ))
    }
}
