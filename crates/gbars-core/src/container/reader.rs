use crate::codec::dna::deserialize_encoded_dna;
use crate::codec::features::{
    FeatureBatchDecoder, FeatureStreams, PendingTranslation, PendingTranslationList,
};
use crate::codec::translate::{
    apply_translation_substitutions, extract_spliced_dna, translate_feature,
};
use crate::codec::varint::{read_bytes, read_uvarint};
use crate::container::block::decompress_block;
use crate::container::dict::GlobalDict;
use crate::container::index::{ArchiveIndex, QueryIndex, bloom_may_contain, hash_qual_pair};
use crate::container::manifest::ArchiveManifest;
use crate::container::writer::deserialize_header_paragraph;
use crate::container::{
    FOOTER_SIZE, GBP_MAGIC, GBP_VERSION, GBPF_MAGIC, StreamId, run_with_threads,
};
use crate::error::{GbarsError, Result};
use crate::format::embl::format_sq_header;
use crate::format::genbank::parse_feature_lines;
use crate::format::header::Header;
use crate::format::slice::{slice_record, slice_record_with_residues};
use crate::format::{Feature, Record, Sequence, slice_residues_borrowed};
use crate::io::{FlatFileFormat, write_restored_bytes};
use crate::query::{QueryFilter, QueryHit, feature_matches};
use rayon::prelude::*;
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::OnceLock;

const QUERY_STREAMS: &[StreamId] = &[
    StreamId::Headers,
    StreamId::FeatKeys,
    StreamId::Locations,
    StreamId::QualKeys,
    StreamId::Translations,
    StreamId::Ids,
    StreamId::QualDbXref,
    StreamId::QualValues,
    StreamId::Fallback,
];

pub struct Archive {
    data: ArchiveSource,
    pub dict: GlobalDict,
    pub manifest: ArchiveManifest,
    pub index: ArchiveIndex,
    pub archive_size: u64,
    qindex_loc: (u64, u64),
    query_index: OnceLock<QueryIndex>,
}

enum ArchiveSource {
    Memory(Vec<u8>),
    File(std::sync::Mutex<File>),
}

impl ArchiveSource {
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>> {
        match self {
            ArchiveSource::Memory(buf) => {
                let start = offset as usize;
                let end = start
                    .checked_add(len as usize)
                    .ok_or_else(|| GbarsError::InvalidArchive("archive offset overflow".into()))?;
                if end > buf.len() {
                    return Err(GbarsError::InvalidArchive(
                        "archive read out of bounds".into(),
                    ));
                }
                Ok(buf[start..end].to_vec())
            }
            ArchiveSource::File(mtx) => {
                let mut f = mtx
                    .lock()
                    .map_err(|_| GbarsError::InvalidArchive("file lock poisoned".into()))?;
                f.seek(SeekFrom::Start(offset))?;
                let mut buf = vec![0u8; len as usize];
                f.read_exact(&mut buf)?;
                Ok(buf)
            }
        }
    }
}

fn zstd_decode_section(bytes: &[u8], label: &str) -> Result<Vec<u8>> {
    zstd::stream::decode_all(bytes)
        .map_err(|e| GbarsError::InvalidArchive(format!("{label} zstd: {e}")))
}

impl Archive {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let f = File::open(path)?;
        let archive_size = f.metadata()?.len();
        Self::from_source(ArchiveSource::File(std::sync::Mutex::new(f)), archive_size)
    }

    pub fn from_bytes(bytes: Vec<u8>) -> Result<Self> {
        let len = bytes.len() as u64;
        Self::from_source(ArchiveSource::Memory(bytes), len)
    }

    fn from_source(source: ArchiveSource, archive_size: u64) -> Result<Self> {
        if archive_size < (8 + FOOTER_SIZE) as u64 {
            return Err(GbarsError::InvalidArchive(
                "file too small to be a .gbp archive".into(),
            ));
        }
        let header = source.read_range(0, 8)?;
        if &header[0..4] != GBP_MAGIC {
            return Err(GbarsError::InvalidArchive("invalid GBP1 magic".into()));
        }
        let version = u16::from_le_bytes(header[4..6].try_into().unwrap());
        if version != GBP_VERSION {
            return Err(GbarsError::InvalidArchive(format!(
                "unsupported archive version {version}"
            )));
        }

        let footer = source.read_range(archive_size - FOOTER_SIZE as u64, FOOTER_SIZE as u64)?;
        if &footer[64..68] != GBPF_MAGIC {
            return Err(GbarsError::InvalidArchive(
                "invalid GBPF footer magic".into(),
            ));
        }
        let dict_offset = u64::from_le_bytes(footer[0..8].try_into().unwrap());
        let dict_len = u64::from_le_bytes(footer[8..16].try_into().unwrap());
        let manifest_offset = u64::from_le_bytes(footer[16..24].try_into().unwrap());
        let manifest_len = u64::from_le_bytes(footer[24..32].try_into().unwrap());
        let index_offset = u64::from_le_bytes(footer[32..40].try_into().unwrap());
        let index_len = u64::from_le_bytes(footer[40..48].try_into().unwrap());
        let qindex_offset = u64::from_le_bytes(footer[48..56].try_into().unwrap());
        let qindex_len = u64::from_le_bytes(footer[56..64].try_into().unwrap());

        let dict_raw = zstd_decode_section(&source.read_range(dict_offset, dict_len)?, "dict")?;
        let dict = GlobalDict::deserialize(&dict_raw)?;

        let manifest_raw = zstd_decode_section(
            &source.read_range(manifest_offset, manifest_len)?,
            "manifest",
        )?;
        let manifest = ArchiveManifest::deserialize(&manifest_raw)?;

        let index_raw = zstd_decode_section(&source.read_range(index_offset, index_len)?, "index")?;
        let index = ArchiveIndex::deserialize(&index_raw)?;

        Ok(Self {
            data: source,
            dict,
            manifest,
            index,
            archive_size,
            qindex_loc: (qindex_offset, qindex_len),
            query_index: OnceLock::new(),
        })
    }

    fn load_query_index(&self) -> Result<&QueryIndex> {
        if let Some(q) = self.query_index.get() {
            return Ok(q);
        }
        let (off, len) = self.qindex_loc;
        let qi = if len == 0 {
            QueryIndex::default()
        } else {
            let raw = zstd_decode_section(&self.data.read_range(off, len)?, "qindex")?;
            QueryIndex::deserialize(&raw)?
        };
        let _ = self.query_index.set(qi);
        Ok(self.query_index.get().unwrap())
    }

    pub fn record_count(&self) -> usize {
        self.index.records.len()
    }

    pub fn record(&self, record_id: u32) -> Result<Record> {
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        let mut recs =
            self.decode_record_batch_inner(entry.record_block_id, Some(record_id), None, false)?;
        recs.pop()
            .map(|(r, _)| r)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id} in block")))
    }

    pub fn decode_record_batch(
        &self,
        block_id: u32,
        only_record_id: Option<u32>,
    ) -> Result<Vec<Record>> {
        let items = self.decode_record_batch_inner(block_id, only_record_id, None, false)?;
        Ok(items.into_iter().map(|(r, _)| r).collect())
    }

    /// Fetch a full record or a 1-based inclusive `[start, end]` slice by accession/version/locus.
    pub fn fetch(&self, accession: &str, start: Option<u64>, end: Option<u64>) -> Result<Record> {
        let record_id = self
            .index
            .lookup_record(accession)
            .ok_or_else(|| GbarsError::NotFound(accession.to_string()))?;
        self.fetch_record(record_id, start, end)
    }

    /// Fetch a full record or a 1-based inclusive `[start, end]` slice by `record_id`.
    pub fn fetch_record(
        &self,
        record_id: u32,
        start: Option<u64>,
        end: Option<u64>,
    ) -> Result<Record> {
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        match (start, end) {
            (None, None) => self.record(record_id),
            (s, e) => {
                let st = s.unwrap_or(1);
                let en = e.unwrap_or(entry.length);
                if st == 0 || en == 0 {
                    return Err(GbarsError::Format(
                        "slice coordinates must be 1-based (>= 1)".into(),
                    ));
                }
                if st > en && !entry.is_circular {
                    return Err(GbarsError::Format(format!(
                        "slice start ({st}) > end ({en}) on linear record"
                    )));
                }
                if entry.length > 0 && (st > entry.length || en > entry.length) {
                    return Err(GbarsError::Format(format!(
                        "slice {st}..{en} out of bounds for length {}",
                        entry.length
                    )));
                }
                let (mut recs, shared_cache) = self.decode_record_batch_with_cache(
                    entry.record_block_id,
                    Some(record_id),
                    Some((st, en)),
                    false,
                )?;
                let (rec, _) = recs
                    .pop()
                    .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
                if entry.seq_chunks.is_empty() {
                    slice_record(&rec, st, en)
                } else {
                    // Build only the requested [st..=en] (or circular wrap) bytes from the shared chunk cache
                    let cache = RefCell::new(shared_cache);
                    let residues = if st <= en {
                        self.slice_from_external_chunks(&entry.seq_chunks, &cache, st, en)?
                    } else {
                        let mut first = self.slice_from_external_chunks(
                            &entry.seq_chunks,
                            &cache,
                            st,
                            entry.length,
                        )?;
                        let second =
                            self.slice_from_external_chunks(&entry.seq_chunks, &cache, 1, en)?;
                        first.extend_from_slice(&second);
                        first
                    };
                    slice_record_with_residues(&rec, st, en, Some(residues))
                }
            }
        }
    }

    /// Query features across the archive using the lazy compact query index
    /// (with metadata-only block scan fallback for single-block or unindexed queries).
    pub fn query(&self, filter: &QueryFilter) -> Result<Vec<QueryHit>> {
        let target_rid = if let Some(acc) = &filter.accession {
            Some(
                self.index
                    .lookup_record(acc)
                    .ok_or_else(|| GbarsError::NotFound(acc.clone()))?,
            )
        } else {
            None
        };

        let qindex = self.load_query_index()?;

        // Narrow candidate record IDs via compact 64-bit hash postings when available
        let mut candidate_rids: Option<BTreeSet<u32>> = None;
        let mut intersect_rids = |rids: &[u32]| {
            let set: BTreeSet<u32> = rids
                .iter()
                .copied()
                .filter(|&rid| target_rid.map(|t| t == rid).unwrap_or(true))
                .collect();
            candidate_rids = Some(match candidate_rids.take() {
                None => set,
                Some(prev) => prev.intersection(&set).copied().collect(),
            });
        };

        if !qindex.hash_postings.is_empty() {
            if let Some(g) = &filter.gene {
                let h = hash_qual_pair("gene", g);
                intersect_rids(qindex.lookup_hash(h).unwrap_or(&[]));
            }
            if let Some(lt) = &filter.locus_tag {
                let h = hash_qual_pair("locus_tag", lt);
                intersect_rids(qindex.lookup_hash(h).unwrap_or(&[]));
            }
            for (qn, qv) in &filter.qualifiers {
                if self.index.indexed_qualifiers.iter().any(|iq| iq == qn) {
                    let h = hash_qual_pair(qn, qv);
                    intersect_rids(qindex.lookup_hash(h).unwrap_or(&[]));
                }
            }
        }

        // Determine candidate RecordBatch blocks using /product trigram Bloom filter if present
        let allowed_blocks: Option<BTreeSet<u32>> = if let Some(prod) = &filter.product
            && prod.len() >= 3
            && !qindex.product_trigrams.is_empty()
        {
            Some(
                qindex
                    .product_trigrams
                    .iter()
                    .filter(|(_, bloom)| bloom_may_contain(bloom, prod))
                    .map(|(bid, _)| *bid)
                    .collect(),
            )
        } else {
            None
        };

        // Group candidate records by block so each needed RecordBatch is decoded at most once
        let mut by_block: HashMap<u32, BTreeSet<u32>> = HashMap::new();
        match (target_rid, candidate_rids) {
            (Some(rid), Some(cset)) => {
                if cset.contains(&rid) {
                    let bid = self.index.records[rid as usize].record_block_id;
                    if allowed_blocks
                        .as_ref()
                        .map(|ab| ab.contains(&bid))
                        .unwrap_or(true)
                    {
                        by_block.entry(bid).or_default().insert(rid);
                    }
                }
            }
            (Some(rid), None) => {
                let bid = self.index.records[rid as usize].record_block_id;
                if allowed_blocks
                    .as_ref()
                    .map(|ab| ab.contains(&bid))
                    .unwrap_or(true)
                {
                    by_block.entry(bid).or_default().insert(rid);
                }
            }
            (None, Some(cset)) => {
                for rid in cset {
                    let bid = self.index.records[rid as usize].record_block_id;
                    if allowed_blocks
                        .as_ref()
                        .map(|ab| ab.contains(&bid))
                        .unwrap_or(true)
                    {
                        by_block.entry(bid).or_default().insert(rid);
                    }
                }
            }
            (None, None) => {
                for (rid, entry) in self.index.records.iter().enumerate() {
                    let bid = entry.record_block_id;
                    if allowed_blocks
                        .as_ref()
                        .map(|ab| ab.contains(&bid))
                        .unwrap_or(true)
                    {
                        by_block.entry(bid).or_default().insert(rid as u32);
                    }
                }
            }
        }

        let mut hits = Vec::new();
        let mut pending_hits: Vec<(usize, Vec<(usize, PendingTranslation)>)> = Vec::new();

        let mut block_ids: Vec<u32> = by_block.keys().copied().collect();
        block_ids.sort_unstable();

        for bid in block_ids {
            let wanted = &by_block[&bid];
            let decoded = self.decode_record_batch_inner(bid, None, Some((0, 0)), true)?;
            let first_rid = self
                .index
                .records
                .iter()
                .position(|r| r.record_block_id == bid)
                .unwrap_or(0) as u32;
            for (local_idx, (rec, pending_tr)) in decoded.into_iter().enumerate() {
                let rid = first_rid + local_idx as u32;
                if !wanted.contains(&rid) {
                    continue;
                }
                let entry = &self.index.records[rid as usize];
                for (fidx, feat) in rec.features.iter().enumerate() {
                    if feature_matches(feat, filter) {
                        let feat_pending: Vec<(usize, PendingTranslation)> = pending_tr
                            .iter()
                            .filter(|(pf, _, _)| *pf == fidx)
                            .map(|(_, pq, pt)| (*pq, pt.clone()))
                            .collect();
                        let hit_idx = hits.len();
                        hits.push(QueryHit {
                            record_id: rid,
                            feat_idx: fidx as u32,
                            feature: feat.clone(),
                            accession: entry.version.clone().or_else(|| entry.accession.clone()),
                        });
                        if !feat_pending.is_empty() {
                            pending_hits.push((hit_idx, feat_pending));
                        }
                    }
                }
            }
        }

        // Resolve deferred /translation qualifiers (both Exact and Substitutions!) accurately
        for (hit_idx, feat_pending) in pending_hits {
            let hit = &mut hits[hit_idx];
            if let Some(computed) = self.compute_feature_translation(hit.record_id, &hit.feature)? {
                for (qidx, pt) in feat_pending {
                    let resolved = match pt {
                        PendingTranslation::Exact => computed.clone(),
                        PendingTranslation::Substitutions(diffs) => {
                            apply_translation_substitutions(&computed, &diffs)?
                        }
                    };
                    if let Some(q) = hit.feature.qualifiers.get_mut(qidx) {
                        q.value = Some(resolved);
                    }
                }
            }
        }

        hits.sort_by_key(|h| (h.record_id, h.feat_idx));
        Ok(hits)
    }

    pub fn extract_feature_dna(&self, record_id: u32, feat: &Feature) -> Result<Vec<u8>> {
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        if entry.seq_chunks.is_empty() {
            let rec = self.record(record_id)?;
            rec.extract_feature_dna(feat)
        } else {
            let cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
            let gs = |s: u64, e: u64| -> Option<Cow<'_, [u8]>> {
                self.slice_from_external_chunks(&entry.seq_chunks, &cache, s, e)
                    .ok()
                    .map(Cow::Owned)
            };
            extract_spliced_dna(feat, &gs)
                .ok_or_else(|| GbarsError::Format("cannot extract spliced DNA for feature".into()))
        }
    }

    pub fn translate_feature_in_archive(
        &self,
        record_id: u32,
        feat: &Feature,
    ) -> Result<Option<String>> {
        if let Some(tr) = feat
            .qualifiers
            .iter()
            .find(|q| q.name == "translation")
            .and_then(|q| q.value.as_ref())
            .filter(|v| !v.is_empty())
        {
            return Ok(Some(tr.clone()));
        }
        self.compute_feature_translation(record_id, feat)
    }

    fn compute_feature_translation(
        &self,
        record_id: u32,
        feat: &Feature,
    ) -> Result<Option<String>> {
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        if entry.seq_chunks.is_empty() {
            let rec = self.record(record_id)?;
            let seq = rec
                .sequence
                .as_ref()
                .ok_or_else(|| GbarsError::NotFound("record has no sequence".into()))?;
            let gs = |s: u64, e: u64| slice_residues_borrowed(&seq.residues, s, e);
            Ok(translate_feature(feat, &gs))
        } else {
            let cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
            let gs = |s: u64, e: u64| -> Option<Cow<'_, [u8]>> {
                self.slice_from_external_chunks(&entry.seq_chunks, &cache, s, e)
                    .ok()
                    .map(Cow::Owned)
            };
            Ok(translate_feature(feat, &gs))
        }
    }

    fn slice_from_external_chunks(
        &self,
        chunks: &[(u32, u64, u64)],
        cache: &RefCell<HashMap<u32, Vec<u8>>>,
        start: u64,
        end: u64,
    ) -> Result<Vec<u8>> {
        let mut out = Vec::with_capacity((end.saturating_sub(start) + 1) as usize);
        for &(bid, c_start, c_len) in chunks {
            let c_end = c_start + c_len - 1;
            if c_end < start || c_start > end {
                continue;
            }
            let mut c = cache.borrow_mut();
            if let std::collections::hash_map::Entry::Vacant(e) = c.entry(bid) {
                let decoded = self.decode_seq_chunk(bid)?;
                e.insert(decoded);
            }
            let chunk = &c[&bid];
            let local_s = start.saturating_sub(c_start) as usize;
            let local_e = ((end.min(c_end)) - c_start + 1) as usize;
            out.extend_from_slice(&chunk[local_s..local_e]);
        }
        Ok(out)
    }

    fn decode_record_batch_inner(
        &self,
        block_id: u32,
        only_record_id: Option<u32>,
        window_filter: Option<(u64, u64)>,
        metadata_only: bool,
    ) -> Result<Vec<(Record, PendingTranslationList)>> {
        let (items, _) = self.decode_record_batch_with_cache(
            block_id,
            only_record_id,
            window_filter,
            metadata_only,
        )?;
        Ok(items)
    }

    #[allow(clippy::type_complexity)]
    fn decode_record_batch_with_cache(
        &self,
        block_id: u32,
        only_record_id: Option<u32>,
        window_filter: Option<(u64, u64)>,
        metadata_only: bool,
    ) -> Result<(Vec<(Record, PendingTranslationList)>, HashMap<u32, Vec<u8>>)> {
        let bloc = self
            .index
            .blocks
            .get(block_id as usize)
            .ok_or_else(|| GbarsError::InvalidArchive(format!("missing block {block_id}")))?;
        let block_bytes = self.data.read_range(bloc.offset, bloc.len)?;
        let filter = if metadata_only {
            Some(QUERY_STREAMS)
        } else {
            None
        };
        let (_kind, streams_map) = decompress_block(&block_bytes, block_id as usize, filter)?;
        self.decode_record_batch_from_streams(
            block_id,
            streams_map,
            only_record_id,
            window_filter,
            metadata_only,
            0,
        )
    }

    #[allow(clippy::type_complexity)]
    fn decode_record_batch_from_streams(
        &self,
        block_id: u32,
        mut streams_map: HashMap<StreamId, Vec<u8>>,
        only_record_id: Option<u32>,
        window_filter: Option<(u64, u64)>,
        metadata_only: bool,
        threads: usize,
    ) -> Result<(Vec<(Record, PendingTranslationList)>, HashMap<u32, Vec<u8>>)> {
        let hdr_bytes = streams_map.remove(&StreamId::Headers).unwrap_or_default();
        let mut hpos = 0usize;
        let rec_count = read_uvarint(&hdr_bytes, &mut hpos)? as usize;

        let fstreams = FeatureStreams {
            feat_keys: streams_map.remove(&StreamId::FeatKeys).unwrap_or_default(),
            locations: streams_map.remove(&StreamId::Locations).unwrap_or_default(),
            qual_keys: streams_map.remove(&StreamId::QualKeys).unwrap_or_default(),
            translations: streams_map
                .remove(&StreamId::Translations)
                .unwrap_or_default(),
            ids: streams_map.remove(&StreamId::Ids).unwrap_or_default(),
            q_db_xref: streams_map
                .remove(&StreamId::QualDbXref)
                .unwrap_or_default(),
            q_values: streams_map
                .remove(&StreamId::QualValues)
                .unwrap_or_default(),
            layouts: streams_map.remove(&StreamId::Layouts).unwrap_or_default(),
        };
        let mut fdec = FeatureBatchDecoder::new(&fstreams, metadata_only, false, false)?;

        let seq_packed = streams_map.remove(&StreamId::SeqPacked).unwrap_or_default();
        let seq_side = streams_map.remove(&StreamId::SeqSide).unwrap_or_default();
        let fallback = streams_map.remove(&StreamId::Fallback).unwrap_or_default();
        let mut sp_pos = 0usize;
        let mut ss_pos = 0usize;
        let mut fb_pos = 0usize;

        let first_global_id = self
            .index
            .records
            .iter()
            .position(|r| r.record_block_id == block_id)
            .unwrap_or(0) as u32;

        let shared_chunk_cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
        let mut out = Vec::new();

        for local_idx in 0..rec_count {
            let global_id = first_global_id + local_idx as u32;
            if hpos >= hdr_bytes.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading record format".into(),
                ));
            }
            let format = match hdr_bytes[hpos] {
                0 => FlatFileFormat::GenBank,
                1 => FlatFileFormat::Embl,
                other => {
                    return Err(GbarsError::InvalidArchive(format!(
                        "invalid record format {other}"
                    )));
                }
            };
            hpos += 1;

            let n_paras = read_uvarint(&hdr_bytes, &mut hpos)? as usize;
            let mut header_fields = Vec::new();
            for _ in 0..n_paras {
                if hpos >= hdr_bytes.len() {
                    return Err(GbarsError::InvalidArchive("EOF reading para tag".into()));
                }
                let tag = hdr_bytes[hpos];
                hpos += 1;
                if tag == 0 {
                    let pid = read_uvarint(&hdr_bytes, &mut hpos)? as u32;
                    let pbytes = self.dict.get_paragraph(pid)?;
                    let mut pp = 0;
                    header_fields.extend(deserialize_header_paragraph(pbytes, &mut pp)?);
                } else {
                    let pbytes = read_bytes(&hdr_bytes, &mut hpos)?;
                    let mut pp = 0;
                    header_fields.extend(deserialize_header_paragraph(pbytes, &mut pp)?);
                }
            }

            let nfhl = read_uvarint(&hdr_bytes, &mut hpos)? as usize;
            let mut features_header_lines = Vec::with_capacity(nfhl);
            for _ in 0..nfhl {
                features_header_lines.push(read_bytes(&hdr_bytes, &mut hpos)?.to_vec());
            }
            let nml = read_uvarint(&hdr_bytes, &mut hpos)? as usize;
            let mut mid_lines = Vec::with_capacity(nml);
            for _ in 0..nml {
                mid_lines.push(read_bytes(&hdr_bytes, &mut hpos)?.to_vec());
            }
            let terminator = read_bytes(&hdr_bytes, &mut hpos)?.to_vec();

            if hpos >= hdr_bytes.len() {
                return Err(GbarsError::InvalidArchive("EOF reading sec_flags".into()));
            }
            let sec_flags = hdr_bytes[hpos];
            hpos += 1;
            let feat_is_fallback = (sec_flags & 1) != 0;
            let has_sequence = (sec_flags & 2) != 0;
            let seq_is_external = (sec_flags & 4) != 0;
            let seq_is_fallback = (sec_flags & 8) != 0;

            let seq_chunks_ref = &self.index.records[global_id as usize].seq_chunks;

            let sequence = if metadata_only {
                None
            } else if has_sequence {
                if seq_is_fallback {
                    let header_line = read_bytes(&fallback, &mut fb_pos)?.to_vec();
                    let body = read_bytes(&fallback, &mut fb_pos)?.to_vec();
                    let mut residues = Vec::new();
                    for &b in &body {
                        if b.is_ascii_alphabetic() {
                            residues.push(b);
                        }
                    }
                    Some(Sequence {
                        header_line,
                        residues,
                        body_fallback: Some(body),
                    })
                } else {
                    if ss_pos >= seq_side.len() {
                        return Err(GbarsError::InvalidArchive(
                            "EOF reading seq header tag".into(),
                        ));
                    }
                    let stag = seq_side[ss_pos];
                    ss_pos += 1;
                    let explicit_header = match stag {
                        0 => Some(b"ORIGIN      ".to_vec()),
                        1 => None,
                        2 => Some(read_bytes(&seq_side, &mut ss_pos)?.to_vec()),
                        _ => {
                            return Err(GbarsError::InvalidArchive(
                                "invalid seq header tag".into(),
                            ));
                        }
                    };

                    if seq_is_external {
                        let total_len = read_uvarint(&seq_side, &mut ss_pos)? as usize;
                        if window_filter.is_some() {
                            // External windowed fetch slices directly from `shared_chunk_cache`
                            // and returns `sequence: None` so `rec.sequence_len()` reflects
                            // the declared LOCUS/ID length instead of 0.
                            None
                        } else {
                            let res = if seq_chunks_ref.len() > 1 {
                                let raw_chunks: Vec<(u32, Vec<u8>)> = seq_chunks_ref
                                    .iter()
                                    .map(|&(chunk_bid, _, _)| {
                                        let bloc =
                                            self.index.blocks.get(chunk_bid as usize).ok_or_else(
                                                || {
                                                    GbarsError::InvalidArchive(format!(
                                                        "missing chunk block {chunk_bid}"
                                                    ))
                                                },
                                            )?;
                                        let bytes = self.data.read_range(bloc.offset, bloc.len)?;
                                        Ok((chunk_bid, bytes))
                                    })
                                    .collect::<Result<Vec<_>>>()?;
                                let decoded_chunks: Vec<Result<Vec<u8>>> =
                                    run_with_threads(threads, || {
                                        raw_chunks
                                            .par_iter()
                                            .map(|(bid, bytes)| {
                                                Self::decode_seq_chunk_bytes(*bid, bytes)
                                            })
                                            .collect()
                                    });
                                let mut out_res = Vec::with_capacity(total_len);
                                for ch in decoded_chunks {
                                    out_res.extend_from_slice(&ch?);
                                }
                                out_res
                            } else {
                                let mut out_res = Vec::with_capacity(total_len);
                                for &(chunk_bid, _, _) in seq_chunks_ref {
                                    out_res.extend_from_slice(&self.decode_seq_chunk(chunk_bid)?);
                                }
                                out_res
                            };
                            let header_line = match explicit_header {
                                Some(h) => h,
                                None => format_sq_header(&res).into_bytes(),
                            };
                            Some(Sequence {
                                header_line,
                                residues: res,
                                body_fallback: None,
                            })
                        }
                    } else {
                        let res = deserialize_encoded_dna(
                            &seq_packed,
                            &mut sp_pos,
                            &seq_side,
                            &mut ss_pos,
                        )?;
                        let header_line = match explicit_header {
                            Some(h) => h,
                            None => format_sq_header(&res).into_bytes(),
                        };
                        Some(Sequence {
                            header_line,
                            residues: res,
                            body_fallback: None,
                        })
                    }
                }
            } else {
                None
            };

            let (features, features_fallback, pending_tr) = if feat_is_fallback {
                let fb = read_bytes(&fallback, &mut fb_pos)?.to_vec();
                let lines: Vec<&[u8]> = fb
                    .split(|&b| b == b'\n')
                    .filter(|l| !l.is_empty())
                    .collect();
                let parsed =
                    parse_feature_lines(&lines, format == FlatFileFormat::Embl).unwrap_or_default();
                (parsed, Some(fb), Vec::new())
            } else {
                let seq_ref = sequence.as_ref().map(|s| s.residues.as_slice());
                let have_seq_access = if seq_is_external && window_filter.is_some() {
                    !matches!(window_filter, Some((0, 0)))
                } else {
                    seq_ref.is_some()
                };
                let gs = |start: u64, end: u64| -> Option<Cow<'_, [u8]>> {
                    if seq_is_external && window_filter.is_some() {
                        return self
                            .slice_from_external_chunks(
                                seq_chunks_ref,
                                &shared_chunk_cache,
                                start,
                                end,
                            )
                            .ok()
                            .map(Cow::Owned);
                    }
                    let res = seq_ref?;
                    slice_residues_borrowed(res, start, end)
                };
                let (feats, pending) = fdec.decode_next_record(
                    &self.dict.symbols,
                    if have_seq_access { Some(&gs) } else { None },
                    window_filter,
                    metadata_only,
                )?;
                (feats, None, pending)
            };

            let rec = Record {
                format,
                header: Header {
                    fields: header_fields,
                },
                features_header_lines,
                features,
                features_fallback,
                mid_lines,
                sequence,
                terminator,
            };

            if only_record_id.is_none() || only_record_id == Some(global_id) {
                out.push((rec, pending_tr));
            }
        }

        Ok((out, shared_chunk_cache.into_inner()))
    }

    fn decode_seq_chunk_bytes(block_id: u32, block_bytes: &[u8]) -> Result<Vec<u8>> {
        let (_kind, streams_map) = decompress_block(block_bytes, block_id as usize, None)?;
        let empty = Vec::new();
        let packed = streams_map.get(&StreamId::SeqPacked).unwrap_or(&empty);
        let side = streams_map.get(&StreamId::SeqSide).unwrap_or(&empty);
        let mut pp = 0;
        let mut sp = 0;
        deserialize_encoded_dna(packed, &mut pp, side, &mut sp)
    }

    pub fn decode_seq_chunk(&self, block_id: u32) -> Result<Vec<u8>> {
        let bloc =
            self.index.blocks.get(block_id as usize).ok_or_else(|| {
                GbarsError::InvalidArchive(format!("missing chunk block {block_id}"))
            })?;
        let block_bytes = self.data.read_range(bloc.offset, bloc.len)?;
        Self::decode_seq_chunk_bytes(block_id, &block_bytes)
    }

    /// Reconstruct a file in the archive byte-for-byte into `out`, verifying every block
    /// checksum and the file's full `XXH3-128` checksum in streaming memory.
    pub fn decompress_file_to_writer(
        &self,
        file_id: usize,
        threads: usize,
        out: &mut impl Write,
    ) -> Result<()> {
        let f = self
            .manifest
            .files
            .get(file_id)
            .ok_or_else(|| GbarsError::NotFound(format!("file {file_id}")))?;

        let end_id = f.record_start_id + f.record_count;
        let mut block_plan: Vec<(u32, usize)> = Vec::new(); // (block_id, skip_in_block)
        let mut rid = f.record_start_id;
        while rid < end_id {
            let entry = &self.index.records[rid as usize];
            let block_id = entry.record_block_id;
            let skip_in_block = entry.record_idx_in_block as usize;
            block_plan.push((block_id, skip_in_block));
            rid += 1;
            while rid < end_id && self.index.records[rid as usize].record_block_id == block_id {
                rid += 1;
            }
        }

        let mut hasher = xxhash_rust::xxh3::Xxh3::new();
        let mut write_chunk = |bytes: &[u8]| -> std::io::Result<()> {
            hasher.update(bytes);
            out.write_all(bytes)
        };

        let mut preamble_buf = Vec::new();
        write_restored_bytes(&f.preamble, f.crlf, &mut preamble_buf)?;
        write_chunk(&preamble_buf)?;

        let mut cur_rid = f.record_start_id;
        let mut rec_buf = Vec::new();
        let mut restored_buf = Vec::new();

        // Decode record batches in parallel waves of up to 8 blocks to bound memory
        for wave in block_plan.chunks(8) {
            let raw_blocks: Vec<(u32, Vec<u8>)> = wave
                .iter()
                .map(|&(bid, _)| {
                    let bloc = self.index.blocks.get(bid as usize).ok_or_else(|| {
                        GbarsError::InvalidArchive(format!("missing block {bid}"))
                    })?;
                    let b = self.data.read_range(bloc.offset, bloc.len)?;
                    Ok((bid, b))
                })
                .collect::<Result<Vec<_>>>()?;

            let decoded_wave: Vec<Result<Vec<Record>>> = if raw_blocks.len() > 1 {
                run_with_threads(threads, || {
                    raw_blocks
                        .par_iter()
                        .map(|(bid, bytes)| {
                            let (_kind, smap) = decompress_block(bytes, *bid as usize, None)?;
                            let (recs, _) = self.decode_record_batch_from_streams(
                                *bid, smap, None, None, false, threads,
                            )?;
                            Ok(recs.into_iter().map(|(r, _)| r).collect())
                        })
                        .collect()
                })
            } else {
                raw_blocks
                    .iter()
                    .map(|(bid, bytes)| {
                        let (_kind, smap) = decompress_block(bytes, *bid as usize, None)?;
                        let (recs, _) = self.decode_record_batch_from_streams(
                            *bid, smap, None, None, false, threads,
                        )?;
                        Ok(recs.into_iter().map(|(r, _)| r).collect())
                    })
                    .collect()
            };

            for (res, &(_, skip)) in decoded_wave.into_iter().zip(wave.iter()) {
                let recs = res?;
                for rec in recs.into_iter().skip(skip) {
                    let local_idx = (cur_rid - f.record_start_id) as usize;
                    rec_buf.clear();
                    rec.write_original(&mut rec_buf);
                    rec_buf.extend_from_slice(&f.gap_afters[local_idx]);
                    if f.crlf {
                        restored_buf.clear();
                        write_restored_bytes(&rec_buf, true, &mut restored_buf)?;
                        write_chunk(&restored_buf)?;
                    } else {
                        write_chunk(&rec_buf)?;
                    }
                    cur_rid += 1;
                    if cur_rid >= end_id {
                        break;
                    }
                }
            }
        }

        let actual_hash = hasher.digest128();
        if actual_hash != f.xxh3_128 {
            return Err(GbarsError::ChecksumMismatch {
                expected: f.xxh3_128,
                actual: actual_hash,
            });
        }
        Ok(())
    }

    /// Reconstruct a file in the archive byte-for-byte and verify its `XXH3-128` checksum.
    pub fn decompress_file(&self, file_id: usize) -> Result<Vec<u8>> {
        let f = self
            .manifest
            .files
            .get(file_id)
            .ok_or_else(|| GbarsError::NotFound(format!("file {file_id}")))?;
        let mut out = Vec::with_capacity(f.original_size as usize);
        self.decompress_file_to_writer(file_id, 0, &mut out)?;
        Ok(out)
    }

    /// Verify every block checksum (`XXH3-64`) and every file payload checksum (`XXH3-128`)
    /// without writing any output files to disk.
    pub fn verify(&self, threads: usize) -> Result<()> {
        for fid in 0..self.manifest.files.len() {
            let mut sink = std::io::sink();
            self.decompress_file_to_writer(fid, threads, &mut sink)?;
        }
        Ok(())
    }

    /// Extract a single-file archive to a file (or directory if `out_path` is an existing dir),
    /// or a multi-file archive into directory `out_path`, using atomic temp-file writes.
    pub fn extract_to_path(&self, out_path: &Path, threads: usize) -> Result<()> {
        let nfiles = self.manifest.files.len();
        if nfiles == 1 && !out_path.is_dir() {
            self.write_file_atomic(0, out_path, threads)
        } else {
            std::fs::create_dir_all(out_path)?;
            for (fid, f) in self.manifest.files.iter().enumerate() {
                let safe_name = Path::new(&f.filename)
                    .file_name()
                    .unwrap_or_else(|| std::ffi::OsStr::new("record.gbk"));
                self.write_file_atomic(fid, &out_path.join(safe_name), threads)?;
            }
            Ok(())
        }
    }

    /// Stream-decompress `file_id` to a sibling temp file and atomically rename onto `dest`.
    pub fn write_file_atomic(&self, file_id: usize, dest: &Path, threads: usize) -> Result<()> {
        if let Some(parent) = dest.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent)?;
        }
        let tmp = crate::container::writer::temp_sibling_path(dest);
        let res = (|| -> Result<()> {
            let file = File::create(&tmp)?;
            let mut bw = BufWriter::with_capacity(256 * 1024, file);
            self.decompress_file_to_writer(file_id, threads, &mut bw)?;
            bw.flush()?;
            drop(bw);
            std::fs::rename(&tmp, dest)?;
            Ok(())
        })();
        if res.is_err() {
            let _ = std::fs::remove_file(&tmp);
        }
        res
    }

    pub fn records(&self) -> ArchiveRecordIter<'_> {
        ArchiveRecordIter {
            archive: self,
            next_id: 0,
        }
    }
}

pub struct ArchiveRecordIter<'a> {
    archive: &'a Archive,
    next_id: u32,
}

impl<'a> Iterator for ArchiveRecordIter<'a> {
    type Item = Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if (self.next_id as usize) >= self.archive.record_count() {
            return None;
        }
        let id = self.next_id;
        self.next_id += 1;
        Some(self.archive.record(id))
    }
}
