use crate::codec::varint::{read_uvarint, write_uvarint};
use crate::error::Result;
use std::collections::BTreeMap;

/// Number of consecutive features summarized by each `(min_start, max_end)` spatial bucket.
pub const SPATIAL_BUCKET_SIZE: usize = 64;

#[derive(Debug, Clone)]
pub struct RecordSpatialEntry {
    pub record_id: u32,
    pub buckets: Vec<(u64, u64)>,
}

/// Lazy per-record feature interval bucket index for fast `--region` queries on large genomes.
#[derive(Debug, Clone, Default)]
pub struct SpatialIndex {
    pub entries: Vec<RecordSpatialEntry>,
}

impl SpatialIndex {
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn from_map(map: BTreeMap<u32, Vec<(u64, u64)>>) -> Self {
        let entries = map
            .into_iter()
            .filter(|(_, b)| !b.is_empty())
            .map(|(record_id, buckets)| RecordSpatialEntry { record_id, buckets })
            .collect();
        Self { entries }
    }

    pub fn record_may_overlap(
        &self,
        record_id: u32,
        start: u64,
        end: u64,
        is_circular: bool,
    ) -> bool {
        let Ok(idx) = self
            .entries
            .binary_search_by_key(&record_id, |e| e.record_id)
        else {
            return true;
        };
        let buckets = &self.entries[idx].buckets;
        if buckets.is_empty() {
            return false;
        }
        buckets
            .iter()
            .any(|&(bs, be)| ranges_overlap(bs, be, start, end, is_circular))
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        write_uvarint(self.entries.len() as u64, &mut out);
        let mut prev_rid = 0u32;
        for e in &self.entries {
            write_uvarint((e.record_id - prev_rid) as u64, &mut out);
            prev_rid = e.record_id;
            write_uvarint(e.buckets.len() as u64, &mut out);
            for &(s, en) in &e.buckets {
                write_uvarint(s, &mut out);
                write_uvarint(en.saturating_sub(s), &mut out);
            }
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        if data.is_empty() {
            return Ok(Self::default());
        }
        let mut pos = 0usize;
        let ne = read_uvarint(data, &mut pos)? as usize;
        let mut entries = Vec::with_capacity(ne);
        let mut prev_rid = 0u32;
        for _ in 0..ne {
            let dr = read_uvarint(data, &mut pos)? as u32;
            let record_id = prev_rid + dr;
            prev_rid = record_id;
            let nb = read_uvarint(data, &mut pos)? as usize;
            let mut buckets = Vec::with_capacity(nb);
            for _ in 0..nb {
                let s = read_uvarint(data, &mut pos)?;
                let len = read_uvarint(data, &mut pos)?;
                buckets.push((s, s + len));
            }
            entries.push(RecordSpatialEntry { record_id, buckets });
        }
        Ok(Self { entries })
    }
}

#[inline]
pub fn ranges_overlap(
    a_start: u64,
    a_end: u64,
    q_start: u64,
    q_end: u64,
    is_circular: bool,
) -> bool {
    if q_start <= q_end || !is_circular {
        a_end >= q_start && a_start <= q_end
    } else {
        // Circular wrap query: [q_start..=MAX] U [1..=q_end]
        a_end >= q_start || a_start <= q_end
    }
}
