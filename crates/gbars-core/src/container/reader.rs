use crate::codec::dna::deserialize_encoded_dna;
use crate::codec::features::{FeatureCursors, FeatureStreams, decode_features};
use crate::codec::translate::{extract_spliced_dna, translate_feature};
use crate::codec::varint::{read_bytes, read_uvarint};
use crate::container::block::decompress_block;
use crate::container::dict::GlobalDict;
use crate::container::index::ArchiveIndex;
use crate::container::manifest::ArchiveManifest;
use crate::container::writer::deserialize_header_paragraph;
use crate::container::{GBP_MAGIC, GBP_VERSION, GBPF_MAGIC, SEQ_CHUNK_SIZE, StreamId};
use crate::error::{GbarsError, Result};
use crate::format::embl::count_bases;
use crate::format::genbank::parse_feature_lines;
use crate::format::header::Header;
use crate::format::slice::slice_record;
use crate::format::{Feature, Record, Sequence};
use crate::io::{FlatFileFormat, restore_original_bytes};
use crate::query::{QueryFilter, QueryHit, feature_matches};
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

pub struct Archive {
    data: ArchiveSource,
    pub dict: GlobalDict,
    pub manifest: ArchiveManifest,
    pub index: ArchiveIndex,
    pub archive_size: u64,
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
                let end = start + len as usize;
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

impl Archive {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let f = File::open(path)?;
        let archive_size = f.metadata()?.len();
        Self::from_source(
            ArchiveSource::File(std::sync::Mutex::new(f)),
            archive_size,
            &mut None,
        )
    }

    pub fn from_bytes(bytes: Vec<u8>) -> Result<Self> {
        let len = bytes.len() as u64;
        Self::from_source(ArchiveSource::Memory(bytes), len, &mut None)
    }

    fn from_source(
        source: ArchiveSource,
        archive_size: u64,
        _unused: &mut Option<()>,
    ) -> Result<Self> {
        if archive_size < 60 {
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

        let footer = source.read_range(archive_size - 52, 52)?;
        if &footer[48..52] != GBPF_MAGIC {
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

        let dict_raw =
            zstd::bulk::decompress(&source.read_range(dict_offset, dict_len)?, 64 * 1024 * 1024)
                .map_err(|e| GbarsError::InvalidArchive(format!("dict zstd: {e}")))?;
        let dict = GlobalDict::deserialize(&dict_raw)?;

        let manifest_raw = zstd::bulk::decompress(
            &source.read_range(manifest_offset, manifest_len)?,
            64 * 1024 * 1024,
        )
        .map_err(|e| GbarsError::InvalidArchive(format!("manifest zstd: {e}")))?;
        let manifest = ArchiveManifest::deserialize(&manifest_raw)?;

        let index_raw = zstd::bulk::decompress(
            &source.read_range(index_offset, index_len)?,
            128 * 1024 * 1024,
        )
        .map_err(|e| GbarsError::InvalidArchive(format!("index zstd: {e}")))?;
        let index = ArchiveIndex::deserialize(&index_raw)?;

        Ok(Self {
            data: source,
            dict,
            manifest,
            index,
            archive_size,
        })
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
            self.decode_record_batch_inner(entry.record_block_id, Some(record_id), None)?;
        recs.pop()
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id} in block")))
    }

    pub fn decode_record_batch(
        &self,
        block_id: u32,
        only_record_id: Option<u32>,
    ) -> Result<Vec<Record>> {
        self.decode_record_batch_inner(block_id, only_record_id, None)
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
                let mut recs = self.decode_record_batch_inner(
                    entry.record_block_id,
                    Some(record_id),
                    Some((st, en)),
                )?;
                let rec = recs
                    .pop()
                    .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
                slice_record(&rec, st, en)
            }
        }
    }

    /// Query features across the archive using the footer index (with block scan fallback for unindexed qualifiers).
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

        // Gather candidate (record_id, feat_idx) pairs from the index if any indexed predicate is present
        let mut candidates: Option<BTreeSet<(u32, u32)>> = None;

        let mut intersect_postings = |postings: Vec<(u32, u32)>| {
            let set: BTreeSet<(u32, u32)> = postings
                .into_iter()
                .filter(|&(rid, _)| target_rid.map(|t| t == rid).unwrap_or(true))
                .collect();
            candidates = Some(match candidates.take() {
                None => set,
                Some(prev) => prev.intersection(&set).copied().collect(),
            });
        };

        if let Some(g) = &filter.gene {
            let p = self
                .index
                .qual_index
                .get(&("gene".to_string(), g.clone()))
                .cloned()
                .unwrap_or_default();
            intersect_postings(p);
        }
        if let Some(lt) = &filter.locus_tag {
            let p = self
                .index
                .qual_index
                .get(&("locus_tag".to_string(), lt.clone()))
                .cloned()
                .unwrap_or_default();
            intersect_postings(p);
        }
        if let Some(prod) = &filter.product {
            let prod_lower = prod.to_ascii_lowercase();
            let mut matched = Vec::new();
            for dp in &self.index.distinct_products {
                if dp.to_ascii_lowercase().contains(&prod_lower)
                    && let Some(p) = self
                        .index
                        .qual_index
                        .get(&("product".to_string(), dp.clone()))
                {
                    matched.extend_from_slice(p);
                }
            }
            intersect_postings(matched);
        }
        for (qn, qv) in &filter.qualifiers {
            if self.index.indexed_qualifiers.iter().any(|iq| iq == qn) {
                let p = self
                    .index
                    .qual_index
                    .get(&(qn.clone(), qv.clone()))
                    .cloned()
                    .unwrap_or_default();
                intersect_postings(p);
            }
        }

        let mut hits = Vec::new();
        if let Some(cand_set) = candidates {
            // Group candidates by record_id so we decode each needed record batch once
            let mut by_rec: HashMap<u32, Vec<u32>> = HashMap::new();
            for (rid, fidx) in cand_set {
                by_rec.entry(rid).or_default().push(fidx);
            }
            for (rid, fidxs) in by_rec {
                let entry = &self.index.records[rid as usize];
                // Use windowed decode with empty window (0,0) when external seq, or translate only matched features if needed
                let mut recs =
                    self.decode_record_batch_inner(entry.record_block_id, Some(rid), Some((0, 0)))?;
                if let Some(rec) = recs.pop() {
                    for fidx in fidxs {
                        if let Some(feat) = rec.features.get(fidx as usize)
                            && feature_matches(feat, filter)
                        {
                            hits.push(QueryHit {
                                record_id: rid,
                                feat_idx: fidx,
                                feature: feat.clone(),
                                accession: entry
                                    .version
                                    .clone()
                                    .or_else(|| entry.accession.clone()),
                            });
                        }
                    }
                }
            }
        } else {
            // Scan target record or all records
            let rids: Vec<u32> = if let Some(rid) = target_rid {
                vec![rid]
            } else {
                (0..self.index.records.len() as u32).collect()
            };
            for rid in rids {
                let entry = &self.index.records[rid as usize];
                let mut recs =
                    self.decode_record_batch_inner(entry.record_block_id, Some(rid), Some((0, 0)))?;
                if let Some(rec) = recs.pop() {
                    for (fidx, feat) in rec.features.iter().enumerate() {
                        if feature_matches(feat, filter) {
                            hits.push(QueryHit {
                                record_id: rid,
                                feat_idx: fidx as u32,
                                feature: feat.clone(),
                                accession: entry
                                    .version
                                    .clone()
                                    .or_else(|| entry.accession.clone()),
                            });
                        }
                    }
                }
            }
        }

        for hit in &mut hits {
            if hit.feature.key == "CDS" {
                let needs_tr = hit
                    .feature
                    .qualifiers
                    .iter()
                    .any(|q| q.name == "translation" && q.value.as_deref() == Some(""));
                if needs_tr
                    && let Some(pep) =
                        self.translate_feature_in_archive(hit.record_id, &hit.feature)?
                {
                    for q in &mut hit.feature.qualifiers {
                        if q.name == "translation" && q.value.as_deref() == Some("") {
                            q.value = Some(pep.clone());
                        }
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
            let res = rec
                .sequence
                .as_ref()
                .ok_or_else(|| GbarsError::NotFound("record has no sequence".into()))?;
            let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
                let si = s as usize;
                let ei = e as usize;
                if si == 0 || ei < si || ei > res.residues.len() {
                    None
                } else {
                    Some(res.residues[si - 1..ei].to_vec())
                }
            };
            extract_spliced_dna(feat, &gs)
                .ok_or_else(|| GbarsError::Format("cannot extract spliced DNA for feature".into()))
        } else {
            let cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
            let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
                self.slice_from_external_chunks(&entry.seq_chunks, &cache, s, e)
                    .ok()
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
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        if entry.seq_chunks.is_empty() {
            let rec = self.record(record_id)?;
            let res = rec
                .sequence
                .as_ref()
                .ok_or_else(|| GbarsError::NotFound("record has no sequence".into()))?;
            let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
                let si = s as usize;
                let ei = e as usize;
                if si == 0 || ei < si || ei > res.residues.len() {
                    None
                } else {
                    Some(res.residues[si - 1..ei].to_vec())
                }
            };
            Ok(translate_feature(feat, &gs))
        } else {
            let cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
            let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
                self.slice_from_external_chunks(&entry.seq_chunks, &cache, s, e)
                    .ok()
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
    ) -> Result<Vec<Record>> {
        let bloc = self
            .index
            .blocks
            .get(block_id as usize)
            .ok_or_else(|| GbarsError::InvalidArchive(format!("missing block {block_id}")))?;
        let block_bytes = self.data.read_range(bloc.offset, bloc.len)?;
        let (_kind, streams_map) = decompress_block(&block_bytes, block_id as usize, None)?;

        let empty: Vec<u8> = Vec::new();
        let hdr_bytes = streams_map.get(&StreamId::Headers).unwrap_or(&empty);
        let mut hpos = 0usize;
        let rec_count = read_uvarint(hdr_bytes, &mut hpos)? as usize;

        let fstreams = FeatureStreams {
            feat_keys: streams_map
                .get(&StreamId::FeatKeys)
                .cloned()
                .unwrap_or_default(),
            locations: streams_map
                .get(&StreamId::Locations)
                .cloned()
                .unwrap_or_default(),
            qual_keys: streams_map
                .get(&StreamId::QualKeys)
                .cloned()
                .unwrap_or_default(),
            translations: streams_map
                .get(&StreamId::Translations)
                .cloned()
                .unwrap_or_default(),
            ids: streams_map.get(&StreamId::Ids).cloned().unwrap_or_default(),
            q_product: streams_map
                .get(&StreamId::QualProduct)
                .cloned()
                .unwrap_or_default(),
            q_note: streams_map
                .get(&StreamId::QualNote)
                .cloned()
                .unwrap_or_default(),
            q_db_xref: streams_map
                .get(&StreamId::QualDbXref)
                .cloned()
                .unwrap_or_default(),
            q_inference: streams_map
                .get(&StreamId::QualInference)
                .cloned()
                .unwrap_or_default(),
            q_gene: streams_map
                .get(&StreamId::QualGene)
                .cloned()
                .unwrap_or_default(),
            q_other: streams_map
                .get(&StreamId::QualOther)
                .cloned()
                .unwrap_or_default(),
            layouts: streams_map
                .get(&StreamId::Layouts)
                .cloned()
                .unwrap_or_default(),
        };
        let mut fcursors = FeatureCursors::default();

        let seq_packed = streams_map.get(&StreamId::SeqPacked).unwrap_or(&empty);
        let seq_side = streams_map.get(&StreamId::SeqSide).unwrap_or(&empty);
        let fallback = streams_map.get(&StreamId::Fallback).unwrap_or(&empty);
        let mut sp_pos = 0usize;
        let mut ss_pos = 0usize;
        let mut fb_pos = 0usize;

        // Find the starting global record_id for this block
        let first_global_id = self
            .index
            .records
            .iter()
            .position(|r| r.record_block_id == block_id)
            .unwrap_or(0) as u32;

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

            let n_paras = read_uvarint(hdr_bytes, &mut hpos)? as usize;
            let mut header_fields = Vec::new();
            for _ in 0..n_paras {
                if hpos >= hdr_bytes.len() {
                    return Err(GbarsError::InvalidArchive("EOF reading para tag".into()));
                }
                let tag = hdr_bytes[hpos];
                hpos += 1;
                if tag == 0 {
                    let pid = read_uvarint(hdr_bytes, &mut hpos)? as u32;
                    let pbytes = self.dict.get_paragraph(pid)?;
                    let mut pp = 0;
                    header_fields.extend(deserialize_header_paragraph(pbytes, &mut pp)?);
                } else {
                    let pbytes = read_bytes(hdr_bytes, &mut hpos)?;
                    let mut pp = 0;
                    header_fields.extend(deserialize_header_paragraph(pbytes, &mut pp)?);
                }
            }

            let nfhl = read_uvarint(hdr_bytes, &mut hpos)? as usize;
            let mut features_header_lines = Vec::with_capacity(nfhl);
            for _ in 0..nfhl {
                features_header_lines.push(read_bytes(hdr_bytes, &mut hpos)?.to_vec());
            }
            let nml = read_uvarint(hdr_bytes, &mut hpos)? as usize;
            let mut mid_lines = Vec::with_capacity(nml);
            for _ in 0..nml {
                mid_lines.push(read_bytes(hdr_bytes, &mut hpos)?.to_vec());
            }
            let terminator = read_bytes(hdr_bytes, &mut hpos)?.to_vec();

            if hpos >= hdr_bytes.len() {
                return Err(GbarsError::InvalidArchive("EOF reading sec_flags".into()));
            }
            let sec_flags = hdr_bytes[hpos];
            hpos += 1;
            let feat_is_fallback = (sec_flags & 1) != 0;
            let has_sequence = (sec_flags & 2) != 0;
            let seq_is_external = (sec_flags & 4) != 0;
            let seq_is_fallback = (sec_flags & 8) != 0;

            // Decode sequence first so CDS /translation elision can use it
            let sequence = if has_sequence {
                if seq_is_fallback {
                    let header_line = read_bytes(fallback, &mut fb_pos)?.to_vec();
                    let body = read_bytes(fallback, &mut fb_pos)?.to_vec();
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
                        1 => None, // computed from SQ counts
                        2 => Some(read_bytes(seq_side, &mut ss_pos)?.to_vec()),
                        _ => {
                            return Err(GbarsError::InvalidArchive(
                                "invalid seq header tag".into(),
                            ));
                        }
                    };

                    let chunk_cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
                    let seq_chunks = &self.index.records[global_id as usize].seq_chunks;

                    let residues = if seq_is_external {
                        let total_len = read_uvarint(seq_side, &mut ss_pos)? as usize;
                        if window_filter.is_some() {
                            if let Some((ws, we)) = window_filter {
                                if ws == 0 && we == 0 {
                                    Vec::new()
                                } else {
                                    let mut res = vec![b'n'; total_len];
                                    for &(chunk_bid, c_start, c_len) in seq_chunks {
                                        let c_end = c_start + c_len - 1;
                                        let overlaps = if ws <= we {
                                            c_end >= ws && c_start <= we
                                        } else {
                                            c_end >= ws || c_start <= we
                                        };
                                        if overlaps {
                                            let chunk = self.decode_seq_chunk(chunk_bid)?;
                                            let dst_s = (c_start - 1) as usize;
                                            res[dst_s..dst_s + chunk.len()].copy_from_slice(&chunk);
                                            chunk_cache.borrow_mut().insert(chunk_bid, chunk);
                                        }
                                    }
                                    res
                                }
                            } else {
                                Vec::new()
                            }
                        } else {
                            let mut res = Vec::with_capacity(total_len);
                            for &(chunk_bid, _, _) in seq_chunks {
                                res.extend_from_slice(&self.decode_seq_chunk(chunk_bid)?);
                            }
                            res
                        }
                    } else {
                        deserialize_encoded_dna(seq_packed, &mut sp_pos, seq_side, &mut ss_pos)?
                    };

                    let header_line = match explicit_header {
                        Some(h) => h,
                        None => {
                            let (a, c, g, t, o) = count_bases(&residues);
                            format!(
                                "SQ   Sequence {} BP; {} A; {} C; {} G; {} T; {} other;",
                                residues.len(),
                                a,
                                c,
                                g,
                                t,
                                o
                            )
                            .into_bytes()
                        }
                    };
                    Some(Sequence {
                        header_line,
                        residues,
                        body_fallback: None,
                    })
                }
            } else {
                None
            };

            let (features, features_fallback) = if feat_is_fallback {
                let fb = read_bytes(fallback, &mut fb_pos)?.to_vec();
                // Try best-effort parse for Python/query inspection if possible
                let lines: Vec<&[u8]> = fb
                    .split(|&b| b == b'\n')
                    .filter(|l| !l.is_empty())
                    .collect();
                let parsed =
                    parse_feature_lines(&lines, format == FlatFileFormat::Embl).unwrap_or_default();
                (parsed, Some(fb))
            } else {
                let seq_ref = sequence.as_ref().map(|s| s.residues.as_slice());
                let seq_chunks_ref = &self.index.records[global_id as usize].seq_chunks;
                let lazy_cache: RefCell<HashMap<u32, Vec<u8>>> = RefCell::new(HashMap::new());
                let gs = |start: u64, end: u64| -> Option<Vec<u8>> {
                    if seq_is_external && window_filter.is_some() {
                        return self
                            .slice_from_external_chunks(seq_chunks_ref, &lazy_cache, start, end)
                            .ok();
                    }
                    let res = seq_ref?;
                    let s = start as usize;
                    let e = end as usize;
                    if s == 0 || e < s || e > res.len() {
                        return None;
                    }
                    Some(res[s - 1..e].to_vec())
                };
                let feats = decode_features(
                    &self.dict.symbols,
                    if seq_ref.is_some() { Some(&gs) } else { None },
                    window_filter,
                    &fstreams,
                    &mut fcursors,
                )?;
                (feats, None)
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
                out.push(rec);
            }
        }

        Ok(out)
    }

    pub fn decode_seq_chunk(&self, block_id: u32) -> Result<Vec<u8>> {
        let bloc =
            self.index.blocks.get(block_id as usize).ok_or_else(|| {
                GbarsError::InvalidArchive(format!("missing chunk block {block_id}"))
            })?;
        let block_bytes = self.data.read_range(bloc.offset, bloc.len)?;
        let (_kind, streams_map) = decompress_block(&block_bytes, block_id as usize, None)?;
        let empty = Vec::new();
        let packed = streams_map.get(&StreamId::SeqPacked).unwrap_or(&empty);
        let side = streams_map.get(&StreamId::SeqSide).unwrap_or(&empty);
        let mut pp = 0;
        let mut sp = 0;
        deserialize_encoded_dna(packed, &mut pp, side, &mut sp)
    }

    /// Decode only the 1-based inclusive sequence range `[start, end]` for `record_id`,
    /// reading only overlapping `SeqChunk` blocks when the sequence is external.
    pub fn fetch_sequence_slice(&self, record_id: u32, start: u64, end: u64) -> Result<Vec<u8>> {
        let entry = self
            .index
            .records
            .get(record_id as usize)
            .ok_or_else(|| GbarsError::NotFound(format!("record {record_id}")))?;
        if entry.seq_chunks.is_empty() {
            let rec = self.record(record_id)?;
            let seq = rec
                .sequence
                .ok_or_else(|| GbarsError::NotFound("record has no sequence".into()))?;
            let s = (start as usize).saturating_sub(1);
            let e = (end as usize).min(seq.residues.len());
            return Ok(seq.residues[s..e].to_vec());
        }

        let mut out = Vec::with_capacity((end.saturating_sub(start) + 1) as usize);
        for &(chunk_bid, c_start, c_len) in &entry.seq_chunks {
            let c_end = c_start + c_len - 1;
            if c_end < start || c_start > end {
                continue;
            }
            let chunk = self.decode_seq_chunk(chunk_bid)?;
            let local_s = start.saturating_sub(c_start) as usize;
            let local_e = ((end.min(c_end)) - c_start + 1) as usize;
            out.extend_from_slice(&chunk[local_s..local_e]);
        }
        Ok(out)
    }

    /// Reconstruct a file in the archive byte-for-byte and verify its `XXH3-128` checksum.
    pub fn decompress_file(&self, file_id: usize) -> Result<Vec<u8>> {
        let f = self
            .manifest
            .files
            .get(file_id)
            .ok_or_else(|| GbarsError::NotFound(format!("file {file_id}")))?;
        let mut normalized = Vec::with_capacity(f.original_size as usize);
        normalized.extend_from_slice(&f.preamble);

        let end_id = f.record_start_id + f.record_count;
        let mut rid = f.record_start_id;
        while rid < end_id {
            let entry = &self.index.records[rid as usize];
            let block_id = entry.record_block_id;
            let skip_in_block = entry.record_idx_in_block as usize;
            let recs = self.decode_record_batch(block_id, None)?;
            for rec in recs.into_iter().skip(skip_in_block) {
                let local_idx = (rid - f.record_start_id) as usize;
                rec.write_original(&mut normalized);
                normalized.extend_from_slice(&f.gap_afters[local_idx]);
                rid += 1;
                if rid >= end_id {
                    break;
                }
            }
        }

        let restored = restore_original_bytes(&normalized, f.crlf);
        let actual_hash = xxhash_rust::xxh3::xxh3_128(&restored);
        if actual_hash != f.xxh3_128 {
            return Err(GbarsError::ChecksumMismatch {
                expected: f.xxh3_128,
                actual: actual_hash,
            });
        }
        Ok(restored)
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

#[allow(dead_code)]
fn _unused_seq_chunk_size() -> usize {
    SEQ_CHUNK_SIZE
}
