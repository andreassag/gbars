use crate::codec::dna::{encode_residues, serialize_encoded_dna};
use crate::codec::features::{FeatureStreams, encode_features};
use crate::codec::varint::{write_bytes, write_uvarint};
use crate::container::block::{RawBlock, compress_block};
use crate::container::dict::GlobalDict;
use crate::container::index::{
    ArchiveIndex, BlockLocation, DEFAULT_INDEXED_QUALIFIERS, RecordIndexEntry,
};
use crate::container::manifest::{ArchiveManifest, FallbackCounts, FileEntry};
use crate::container::{
    BlockKind, DEFAULT_ZSTD_LEVEL, GBP_MAGIC, GBP_VERSION, GBPF_MAGIC, RECORD_BATCH_TARGET_BYTES,
    SEQ_CHUNK_SIZE, StreamId,
};
use crate::error::{GbarsError, Result};
use crate::format::embl::count_bases;
use crate::format::genbank::write_feature_lines_raw;
use crate::format::header::HeaderField;
use crate::format::{Feature, Record};
use crate::io::{FlatFileFormat, prepare_input, split_records};
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap};

#[derive(Debug, Clone)]
pub struct CompressOptions {
    pub level: i32,
    pub index_qualifiers: Vec<String>,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            level: DEFAULT_ZSTD_LEVEL,
            index_qualifiers: Vec::new(),
        }
    }
}

pub fn compress_files(
    inputs: &[(String, Vec<u8>)],
    opts: &CompressOptions,
) -> Result<(Vec<u8>, ArchiveManifest)> {
    let mut dict = GlobalDict::new();
    let mut manifest = ArchiveManifest::default();
    let mut index = ArchiveIndex::default();

    let mut indexed_set: BTreeSet<String> = DEFAULT_INDEXED_QUALIFIERS
        .iter()
        .map(|s| s.to_string())
        .collect();
    for q in &opts.index_qualifiers {
        indexed_set.insert(q.clone());
    }
    index.indexed_qualifiers = indexed_set.iter().cloned().collect();
    let mut distinct_products: BTreeSet<String> = BTreeSet::new();

    let mut raw_blocks: Vec<RawBlock> = Vec::new();
    let mut cur_batch = BatchBuilder::new();

    let mut global_rec_id: u32 = 0;

    for (file_id, (filename, raw_bytes)) in inputs.iter().enumerate() {
        let prep = prepare_input(raw_bytes)?;
        let split = split_records(&prep.normalized);
        let format = split.detected_format.unwrap_or(FlatFileFormat::GenBank);

        let clean_name = if prep.was_gzip && filename.ends_with(".gz") {
            filename[..filename.len() - 3].to_string()
        } else {
            filename.clone()
        };

        let record_start_id = global_rec_id;
        let mut gap_afters = Vec::with_capacity(split.records.len());

        for sr in &split.records {
            let rec = Record::parse(sr.raw, sr.format)?;
            gap_afters.push(sr.gap_after.to_vec());

            // Index record metadata & qualifiers
            let rec_len = rec.sequence_len();
            let is_circular = rec
                .header
                .locus()
                .map(|l| l.topology == "circular")
                .or_else(|| rec.header.embl_id().map(|id| id.topology == "circular"))
                .unwrap_or(false);
            let accession = rec.header.primary_accession();
            let version = rec.header.version();
            let locus_name = rec.header.locus().map(|l| l.name);

            let mut feature_intervals: Vec<(u64, u64, u64, u32)> = Vec::new();
            if rec.features_fallback.is_none() {
                for (fidx, feat) in rec.features.iter().enumerate() {
                    if let Some((s, e)) = feat.location.span() {
                        feature_intervals.push((s, e, e, fidx as u32));
                    }
                    for q in &feat.qualifiers {
                        if let Some(val) = &q.value {
                            if indexed_set.contains(&q.name) {
                                index
                                    .qual_index
                                    .entry((q.name.clone(), val.clone()))
                                    .or_default()
                                    .push((global_rec_id, fidx as u32));
                            }
                            if q.name == "product" {
                                distinct_products.insert(val.clone());
                            }
                        }
                    }
                }
            }
            feature_intervals.sort_by_key(|x| (x.0, x.1));
            let mut max_e = 0u64;
            for iv in &mut feature_intervals {
                max_e = max_e.max(iv.1);
                iv.2 = max_e;
            }

            let is_external_seq = rec
                .sequence
                .as_ref()
                .map(|s| s.body_fallback.is_none() && s.residues.len() > SEQ_CHUNK_SIZE)
                .unwrap_or(false);

            // If external seq or batch would exceed target, flush current batch first
            let approx_rec_size = sr.raw.len();
            if !cur_batch.is_empty()
                && (is_external_seq
                    || cur_batch.approx_bytes + approx_rec_size > RECORD_BATCH_TARGET_BYTES)
            {
                raw_blocks.push(cur_batch.finish());
                cur_batch = BatchBuilder::new();
            }

            let block_id = raw_blocks.len() as u32;
            let idx_in_block = cur_batch.record_count;

            encode_record_into_batch(&rec, &mut dict, &mut cur_batch, &mut manifest.fallbacks)?;

            let mut seq_chunks = Vec::new();
            if is_external_seq {
                // Flush the RecordBatch containing this large record
                raw_blocks.push(cur_batch.finish());
                cur_batch = BatchBuilder::new();

                let seq = rec.sequence.as_ref().unwrap();
                let mut offset_bp = 0usize;
                for chunk in seq.residues.chunks(SEQ_CHUNK_SIZE) {
                    let chunk_block_id = raw_blocks.len() as u32;
                    let enc = encode_residues(chunk);
                    let mut packed = Vec::new();
                    let mut side = Vec::new();
                    serialize_encoded_dna(&enc, &mut packed, &mut side);
                    raw_blocks.push(RawBlock {
                        kind: BlockKind::SeqChunk,
                        streams: vec![(StreamId::SeqPacked, packed), (StreamId::SeqSide, side)],
                    });
                    seq_chunks.push((chunk_block_id, (offset_bp + 1) as u64, chunk.len() as u64));
                    offset_bp += chunk.len();
                }
            }

            index.records.push(RecordIndexEntry {
                file_id: file_id as u32,
                accession,
                version,
                locus_name,
                length: rec_len,
                is_circular,
                record_block_id: block_id,
                record_idx_in_block: idx_in_block,
                seq_chunks,
                feature_intervals,
            });

            manifest.fallbacks.total_records += 1;
            global_rec_id += 1;
        }

        manifest.files.push(FileEntry {
            filename: clean_name,
            format,
            was_gzip: prep.was_gzip,
            crlf: prep.crlf,
            no_final_newline: prep.no_final_newline,
            original_size: prep.original_size as u64,
            xxh3_128: prep.xxh3_128,
            preamble: split.preamble.to_vec(),
            record_start_id,
            record_count: global_rec_id - record_start_id,
            gap_afters,
        });
    }

    if !cur_batch.is_empty() {
        raw_blocks.push(cur_batch.finish());
    }

    index.distinct_products = distinct_products.into_iter().collect();
    index.build_acc_map();

    // Compress all blocks in parallel with rayon
    let compressed_blocks: Vec<_> = raw_blocks
        .par_iter()
        .map(|b| compress_block(b, opts.level))
        .collect::<Result<Vec<_>>>()?;

    let mut out = Vec::new();
    out.extend_from_slice(GBP_MAGIC);
    out.extend_from_slice(&GBP_VERSION.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes()); // flags

    let mut stream_accum: HashMap<u8, (u64, u64)> = HashMap::new();
    for cb in compressed_blocks {
        let offset = out.len() as u64;
        let len = cb.encoded_bytes.len() as u64;
        index.blocks.push(BlockLocation {
            offset,
            len,
            kind: cb.kind,
        });
        for (sid, raw_len, comp_len) in cb.stream_sizes {
            let entry = stream_accum.entry(sid as u8).or_insert((0, 0));
            entry.0 += raw_len as u64;
            entry.1 += comp_len as u64;
        }
        out.extend_from_slice(&cb.encoded_bytes);
    }

    let mut stream_totals: Vec<(u8, u64, u64)> = stream_accum
        .into_iter()
        .map(|(sid, (r, c))| (sid, r, c))
        .collect();
    stream_totals.sort_by_key(|x| x.0);
    manifest.stream_totals = stream_totals;

    // Write GlobalDict
    let dict_raw = dict.serialize();
    let dict_comp = zstd::bulk::compress(&dict_raw, opts.level)
        .map_err(|e| GbarsError::InvalidArchive(format!("dict zstd: {e}")))?;
    let dict_offset = out.len() as u64;
    let dict_len = dict_comp.len() as u64;
    out.extend_from_slice(&dict_comp);

    // Write Manifest
    let manifest_raw = manifest.serialize();
    let manifest_comp = zstd::bulk::compress(&manifest_raw, opts.level)
        .map_err(|e| GbarsError::InvalidArchive(format!("manifest zstd: {e}")))?;
    let manifest_offset = out.len() as u64;
    let manifest_len = manifest_comp.len() as u64;
    out.extend_from_slice(&manifest_comp);

    // Write Index
    let index_raw = index.serialize();
    let index_comp = zstd::bulk::compress(&index_raw, opts.level)
        .map_err(|e| GbarsError::InvalidArchive(format!("index zstd: {e}")))?;
    let index_offset = out.len() as u64;
    let index_len = index_comp.len() as u64;
    out.extend_from_slice(&index_comp);

    // Fixed 52-byte Footer
    out.extend_from_slice(&dict_offset.to_le_bytes());
    out.extend_from_slice(&dict_len.to_le_bytes());
    out.extend_from_slice(&manifest_offset.to_le_bytes());
    out.extend_from_slice(&manifest_len.to_le_bytes());
    out.extend_from_slice(&index_offset.to_le_bytes());
    out.extend_from_slice(&index_len.to_le_bytes());
    out.extend_from_slice(GBPF_MAGIC);

    Ok((out, manifest))
}

struct BatchBuilder {
    record_count: u32,
    approx_bytes: usize,
    headers: Vec<u8>,
    features: FeatureStreams,
    seq_packed: Vec<u8>,
    seq_side: Vec<u8>,
    fallback: Vec<u8>,
}

impl BatchBuilder {
    fn new() -> Self {
        Self {
            record_count: 0,
            approx_bytes: 0,
            headers: Vec::new(),
            features: FeatureStreams::default(),
            seq_packed: Vec::new(),
            seq_side: Vec::new(),
            fallback: Vec::new(),
        }
    }

    fn is_empty(&self) -> bool {
        self.record_count == 0
    }

    fn finish(self) -> RawBlock {
        let mut hdr = Vec::new();
        write_uvarint(self.record_count as u64, &mut hdr);
        hdr.extend_from_slice(&self.headers);
        RawBlock {
            kind: BlockKind::RecordBatch,
            streams: vec![
                (StreamId::Headers, hdr),
                (StreamId::FeatKeys, self.features.feat_keys),
                (StreamId::Locations, self.features.locations),
                (StreamId::QualKeys, self.features.qual_keys),
                (StreamId::Translations, self.features.translations),
                (StreamId::Ids, self.features.ids),
                (StreamId::QualProduct, self.features.q_product),
                (StreamId::QualNote, self.features.q_note),
                (StreamId::QualDbXref, self.features.q_db_xref),
                (StreamId::QualInference, self.features.q_inference),
                (StreamId::QualGene, self.features.q_gene),
                (StreamId::QualOther, self.features.q_other),
                (StreamId::Layouts, self.features.layouts),
                (StreamId::SeqPacked, self.seq_packed),
                (StreamId::SeqSide, self.seq_side),
                (StreamId::Fallback, self.fallback),
            ],
        }
    }
}

fn encode_record_into_batch(
    rec: &Record,
    dict: &mut GlobalDict,
    batch: &mut BatchBuilder,
    fallbacks: &mut FallbackCounts,
) -> Result<()> {
    batch.record_count += 1;

    // 1. Encode Header (with paragraph deduplication)
    batch.headers.push(match rec.format {
        FlatFileFormat::GenBank => 0,
        FlatFileFormat::Embl => 1,
    });
    let paras = split_header_paragraphs(&rec.header.fields, rec.format);
    write_uvarint(paras.len() as u64, &mut batch.headers);
    for p in paras {
        let mut pbuf = Vec::new();
        serialize_header_paragraph(p, &mut pbuf);
        if pbuf.len() >= 48 {
            let pid = dict.intern_paragraph(&pbuf);
            batch.headers.push(0);
            write_uvarint(pid as u64, &mut batch.headers);
        } else {
            batch.headers.push(1);
            write_bytes(&pbuf, &mut batch.headers);
        }
        batch.approx_bytes += pbuf.len();
    }

    write_uvarint(rec.features_header_lines.len() as u64, &mut batch.headers);
    for hl in &rec.features_header_lines {
        write_bytes(hl, &mut batch.headers);
    }
    write_uvarint(rec.mid_lines.len() as u64, &mut batch.headers);
    for ml in &rec.mid_lines {
        write_bytes(ml, &mut batch.headers);
    }
    write_bytes(&rec.terminator, &mut batch.headers);

    // 2. Encode Features (with encode-verify-fallback safety net)
    let is_embl = rec.format == FlatFileFormat::Embl;
    let mut feat_is_fallback = rec.features_fallback.is_some();
    if !feat_is_fallback {
        let mut test_streams = FeatureStreams::default();
        let seq_ref = rec.sequence.as_ref().map(|s| s.residues.as_slice());
        let gs = |start: u64, end: u64| -> Option<Vec<u8>> {
            let res = seq_ref?;
            let s = start as usize;
            let e = end as usize;
            if s == 0 || e < s || e > res.len() {
                return None;
            }
            Some(res[s - 1..e].to_vec())
        };
        encode_features(
            &rec.features,
            &mut dict.symbols,
            if seq_ref.is_some() { Some(&gs) } else { None },
            &mut test_streams,
        );
        // Verify round-trip in memory
        let mut cursors = crate::codec::features::FeatureCursors::default();
        let decoded = crate::codec::features::decode_features(
            &dict.symbols,
            if seq_ref.is_some() { Some(&gs) } else { None },
            None,
            &test_streams,
            &mut cursors,
        );
        let verified = match decoded {
            Ok(dec_feats) => {
                let mut orig_txt = Vec::new();
                let mut dec_txt = Vec::new();
                write_feature_lines_raw(&rec.features, is_embl, &mut orig_txt);
                write_feature_lines_raw(&dec_feats, is_embl, &mut dec_txt);
                orig_txt == dec_txt
            }
            Err(_) => false,
        };
        if verified {
            append_feature_streams(&mut batch.features, &test_streams);
        } else {
            feat_is_fallback = true;
        }
    }
    if feat_is_fallback {
        fallbacks.feature_fallbacks += 1;
        if let Some(fb) = &rec.features_fallback {
            write_bytes(fb, &mut batch.fallback);
        } else {
            let mut orig_txt = Vec::new();
            write_feature_lines_raw(&rec.features, is_embl, &mut orig_txt);
            write_bytes(&orig_txt, &mut batch.fallback);
        }
    }

    // 3. Encode Sequence
    let has_sequence = rec.sequence.is_some();
    let mut seq_is_external = false;
    let mut seq_is_fallback = false;
    if let Some(seq) = &rec.sequence {
        if let Some(fb) = &seq.body_fallback {
            seq_is_fallback = true;
            fallbacks.sequence_fallbacks += 1;
            write_bytes(&seq.header_line, &mut batch.fallback);
            write_bytes(fb, &mut batch.fallback);
        } else {
            // Encode seq header line compactly
            encode_seq_header_line(
                &seq.header_line,
                &seq.residues,
                rec.format,
                &mut batch.seq_side,
            );
            if seq.residues.len() > SEQ_CHUNK_SIZE {
                seq_is_external = true;
                write_uvarint(seq.residues.len() as u64, &mut batch.seq_side);
            } else {
                let enc = encode_residues(&seq.residues);
                serialize_encoded_dna(&enc, &mut batch.seq_packed, &mut batch.seq_side);
            }
            batch.approx_bytes += seq.residues.len() / 4;
        }
    }

    let sec_flags = (feat_is_fallback as u8)
        | ((has_sequence as u8) << 1)
        | ((seq_is_external as u8) << 2)
        | ((seq_is_fallback as u8) << 3);
    batch.headers.push(sec_flags);

    Ok(())
}

fn append_feature_streams(dst: &mut FeatureStreams, src: &FeatureStreams) {
    dst.feat_keys.extend_from_slice(&src.feat_keys);
    dst.locations.extend_from_slice(&src.locations);
    dst.qual_keys.extend_from_slice(&src.qual_keys);
    dst.translations.extend_from_slice(&src.translations);
    dst.ids.extend_from_slice(&src.ids);
    dst.q_product.extend_from_slice(&src.q_product);
    dst.q_note.extend_from_slice(&src.q_note);
    dst.q_db_xref.extend_from_slice(&src.q_db_xref);
    dst.q_inference.extend_from_slice(&src.q_inference);
    dst.q_gene.extend_from_slice(&src.q_gene);
    dst.q_other.extend_from_slice(&src.q_other);
    dst.layouts.extend_from_slice(&src.layouts);
}

fn encode_seq_header_line(
    header_line: &[u8],
    residues: &[u8],
    format: FlatFileFormat,
    out: &mut Vec<u8>,
) {
    if format == FlatFileFormat::GenBank && header_line == b"ORIGIN      " {
        out.push(0);
        return;
    }
    if format == FlatFileFormat::Embl {
        let (a, c, g, t, o) = count_bases(residues);
        let canonical_sq = format!(
            "SQ   Sequence {} BP; {} A; {} C; {} G; {} T; {} other;",
            residues.len(),
            a,
            c,
            g,
            t,
            o
        );
        if header_line == canonical_sq.as_bytes() {
            out.push(1);
            return;
        }
    }
    out.push(2);
    write_bytes(header_line, out);
}

fn split_header_paragraphs(fields: &[HeaderField], format: FlatFileFormat) -> Vec<&[HeaderField]> {
    let mut paras = Vec::new();
    let mut i = 0;
    while i < fields.len() {
        let kw = fields[i].keyword.as_str();
        if format == FlatFileFormat::GenBank {
            if kw == "SOURCE" {
                let mut j = i + 1;
                while j < fields.len() && fields[j].keyword == "  ORGANISM" {
                    j += 1;
                }
                paras.push(&fields[i..j]);
                i = j;
                continue;
            }
            if kw == "REFERENCE" {
                let mut j = i + 1;
                while j < fields.len()
                    && matches!(
                        fields[j].keyword.as_str(),
                        "  AUTHORS"
                            | "  CONSRTM"
                            | "  TITLE"
                            | "  JOURNAL"
                            | "   PUBMED"
                            | "  REMARK"
                    )
                {
                    j += 1;
                }
                paras.push(&fields[i..j]);
                i = j;
                continue;
            }
        } else {
            if kw == "OS" {
                let mut j = i + 1;
                while j < fields.len() && matches!(fields[j].keyword.as_str(), "OC" | "OG") {
                    j += 1;
                }
                paras.push(&fields[i..j]);
                i = j;
                continue;
            }
            if kw == "RN" {
                let mut j = i + 1;
                while j < fields.len()
                    && matches!(
                        fields[j].keyword.as_str(),
                        "RC" | "RP" | "RX" | "RG" | "RA" | "RT" | "RL"
                    )
                {
                    j += 1;
                }
                paras.push(&fields[i..j]);
                i = j;
                continue;
            }
        }
        paras.push(&fields[i..i + 1]);
        i += 1;
    }
    paras
}

fn serialize_header_paragraph(fields: &[HeaderField], out: &mut Vec<u8>) {
    write_uvarint(fields.len() as u64, out);
    for f in fields {
        write_bytes(f.keyword.as_bytes(), out);
        write_bytes(f.value.as_bytes(), out);
        write_uvarint(f.raw_lines.len() as u64, out);
        for l in &f.raw_lines {
            write_bytes(l, out);
        }
    }
}

pub(crate) fn deserialize_header_paragraph(
    data: &[u8],
    pos: &mut usize,
) -> Result<Vec<HeaderField>> {
    use crate::codec::varint::{read_bytes, read_uvarint};
    let n = read_uvarint(data, pos)? as usize;
    let mut fields = Vec::with_capacity(n);
    for _ in 0..n {
        let keyword = String::from_utf8_lossy(read_bytes(data, pos)?).into_owned();
        let value = String::from_utf8_lossy(read_bytes(data, pos)?).into_owned();
        let nl = read_uvarint(data, pos)? as usize;
        let mut raw_lines = Vec::with_capacity(nl);
        for _ in 0..nl {
            raw_lines.push(read_bytes(data, pos)?.to_vec());
        }
        fields.push(HeaderField {
            keyword,
            raw_lines,
            value,
        });
    }
    Ok(fields)
}

#[allow(dead_code)]
fn _unused_feature_check(_f: &Feature) {}
