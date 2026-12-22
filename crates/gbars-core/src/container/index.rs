use crate::codec::varint::{
    read_bytes, read_opt_str, read_uvarint, write_bytes, write_opt_str, write_uvarint,
};
use crate::error::{GbarsError, Result};
use std::collections::{BTreeMap, HashMap};

pub const DEFAULT_INDEXED_QUALIFIERS: &[&str] = &[
    "gene",
    "locus_tag",
    "protein_id",
    "old_locus_tag",
    "gene_synonym",
    "db_xref",
    "product",
];

/// Controls whether a lazy compact query index is written into the archive footer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum IndexMode {
    /// Store compact 64-bit hash postings + trigram Bloom filters on multi-record/multi-block archives;
    /// omit query postings on single-block, single-record archives where direct scan is already sub-millisecond.
    #[default]
    Compact,
    /// Omit the query index completely (`Archive::query` always scans blocks).
    None,
}

impl IndexMode {
    pub fn as_str(self) -> &'static str {
        match self {
            IndexMode::Compact => "compact",
            IndexMode::None => "none",
        }
    }
}

#[derive(Debug, Clone)]
pub struct BlockLocation {
    pub offset: u64,
    pub len: u64,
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
}

/// Eager structural index loaded on `Archive::open`.
#[derive(Debug, Clone, Default)]
pub struct ArchiveIndex {
    pub index_mode: IndexMode,
    pub blocks: Vec<BlockLocation>,
    pub records: Vec<RecordIndexEntry>,
    pub acc_map: HashMap<String, u32>,
    pub indexed_qualifiers: Vec<String>,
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
            if let Some((stem, _)) = name.split_once('.') {
                self.acc_map.get(stem).copied()
            } else {
                None
            }
        })
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        out.push(match self.index_mode {
            IndexMode::Compact => 0,
            IndexMode::None => 1,
        });
        write_uvarint(self.blocks.len() as u64, &mut out);
        for b in &self.blocks {
            write_uvarint(b.offset, &mut out);
            write_uvarint(b.len, &mut out);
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
        }

        write_uvarint(self.indexed_qualifiers.len() as u64, &mut out);
        for q in &self.indexed_qualifiers {
            write_bytes(q.as_bytes(), &mut out);
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        let mut pos = 0;
        if pos >= data.len() {
            return Err(GbarsError::InvalidArchive("EOF reading index mode".into()));
        }
        let index_mode = match data[pos] {
            0 => IndexMode::Compact,
            1 => IndexMode::None,
            other => {
                return Err(GbarsError::InvalidArchive(format!(
                    "invalid index mode {other}"
                )));
            }
        };
        pos += 1;

        let nb = read_uvarint(data, &mut pos)? as usize;
        let mut blocks = Vec::with_capacity(nb);
        for _ in 0..nb {
            let offset = read_uvarint(data, &mut pos)?;
            let len = read_uvarint(data, &mut pos)?;
            blocks.push(BlockLocation { offset, len });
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
            });
        }

        let niq = read_uvarint(data, &mut pos)? as usize;
        let mut indexed_qualifiers = Vec::with_capacity(niq);
        for _ in 0..niq {
            indexed_qualifiers
                .push(String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned());
        }

        let mut idx = Self {
            index_mode,
            blocks,
            records,
            acc_map: HashMap::new(),
            indexed_qualifiers,
        };
        idx.build_acc_map();
        Ok(idx)
    }
}

/// Hash a `(qual_name, value)` pair into a 64-bit `XXH3` key for compact query postings.
#[inline]
pub fn hash_qual_pair(qual_name: &str, value: &str) -> u64 {
    let mut h = xxhash_rust::xxh3::Xxh3::new();
    h.update(qual_name.as_bytes());
    h.update(&[0]);
    h.update(value.as_bytes());
    h.digest()
}

/// Add all ASCII-lowercased 3-grams of `text` to a 512-byte (4096-bit) Bloom filter.
pub fn insert_trigrams(bloom: &mut [u8; 512], text: &str) {
    let lower = text.to_ascii_lowercase();
    let bytes = lower.as_bytes();
    if bytes.len() < 3 {
        return;
    }
    for tri in bytes.windows(3) {
        let h = xxhash_rust::xxh3::xxh3_64(tri);
        let b1 = (h & 4095) as usize;
        let b2 = ((h >> 12) & 4095) as usize;
        bloom[b1 >> 3] |= 1 << (b1 & 7);
        bloom[b2 >> 3] |= 1 << (b2 & 7);
    }
}

/// Return `true` if all ASCII-lowercased 3-grams of `needle` are present in `bloom`.
pub fn bloom_may_contain(bloom: &[u8; 512], needle: &str) -> bool {
    let lower = needle.to_ascii_lowercase();
    let bytes = lower.as_bytes();
    if bytes.len() < 3 {
        return true;
    }
    for tri in bytes.windows(3) {
        let h = xxhash_rust::xxh3::xxh3_64(tri);
        let b1 = (h & 4095) as usize;
        let b2 = ((h >> 12) & 4095) as usize;
        if (bloom[b1 >> 3] & (1 << (b1 & 7))) == 0 || (bloom[b2 >> 3] & (1 << (b2 & 7))) == 0 {
            return false;
        }
    }
    true
}

/// Lazy compact query index stored in its own footer section and loaded only on `Archive::query()`.
#[derive(Debug, Clone, Default)]
pub struct QueryIndex {
    /// Sorted by `u64` hash of `qual_name\0value`; postings are sorted unique `record_id`s.
    pub hash_postings: Vec<(u64, Vec<u32>)>,
    /// Per-`RecordBatch` block 4096-bit Bloom filter over lowercased `/product` trigrams.
    pub product_trigrams: Vec<(u32, [u8; 512])>,
}

impl QueryIndex {
    pub fn is_empty(&self) -> bool {
        self.hash_postings.is_empty() && self.product_trigrams.is_empty()
    }

    pub fn lookup_hash(&self, h: u64) -> Option<&[u32]> {
        self.hash_postings
            .binary_search_by_key(&h, |(k, _)| *k)
            .ok()
            .map(|i| self.hash_postings[i].1.as_slice())
    }

    pub fn from_maps(
        postings_map: BTreeMap<u64, Vec<u32>>,
        trigrams_map: BTreeMap<u32, [u8; 512]>,
    ) -> Self {
        let mut hash_postings = Vec::with_capacity(postings_map.len());
        for (h, mut rids) in postings_map {
            rids.sort_unstable();
            rids.dedup();
            hash_postings.push((h, rids));
        }
        let product_trigrams = trigrams_map.into_iter().collect();
        Self {
            hash_postings,
            product_trigrams,
        }
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        write_uvarint(self.hash_postings.len() as u64, &mut out);
        let mut prev_h = 0u64;
        for (h, rids) in &self.hash_postings {
            write_uvarint(h - prev_h, &mut out);
            prev_h = *h;
            write_uvarint(rids.len() as u64, &mut out);
            let mut prev_r = 0u32;
            for &rid in rids {
                write_uvarint((rid - prev_r) as u64, &mut out);
                prev_r = rid;
            }
        }
        write_uvarint(self.product_trigrams.len() as u64, &mut out);
        for (bid, bloom) in &self.product_trigrams {
            write_uvarint(*bid as u64, &mut out);
            out.extend_from_slice(bloom);
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        if data.is_empty() {
            return Ok(Self::default());
        }
        let mut pos = 0usize;
        let nh = read_uvarint(data, &mut pos)? as usize;
        let mut hash_postings = Vec::with_capacity(nh);
        let mut prev_h = 0u64;
        for _ in 0..nh {
            let dh = read_uvarint(data, &mut pos)?;
            let h = prev_h + dh;
            prev_h = h;
            let nr = read_uvarint(data, &mut pos)? as usize;
            let mut rids = Vec::with_capacity(nr);
            let mut prev_r = 0u32;
            for _ in 0..nr {
                let dr = read_uvarint(data, &mut pos)? as u32;
                let rid = prev_r + dr;
                prev_r = rid;
                rids.push(rid);
            }
            hash_postings.push((h, rids));
        }

        let nt = read_uvarint(data, &mut pos)? as usize;
        let mut product_trigrams = Vec::with_capacity(nt);
        for _ in 0..nt {
            let bid = read_uvarint(data, &mut pos)? as u32;
            if pos + 512 > data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading trigram bloom".into(),
                ));
            }
            let mut bloom = [0u8; 512];
            bloom.copy_from_slice(&data[pos..pos + 512]);
            pos += 512;
            product_trigrams.push((bid, bloom));
        }

        Ok(Self {
            hash_postings,
            product_trigrams,
        })
    }
}
