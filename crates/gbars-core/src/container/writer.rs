use crate::codec::dna::{encode_residues, encode_residues_with_mode, serialize_encoded_dna};
use crate::codec::features::{FeatureBatchBuilder, FeatureBatchDecoder, encode_features};
use crate::codec::varint::{write_bytes, write_uvarint};
use crate::container::block::{RawBlock, compress_block};
use crate::container::dict::GlobalDict;
use crate::container::index::{
    ArchiveIndex, BlockLocation, DEFAULT_INDEXED_QUALIFIERS, IndexMode, QueryIndex,
    RecordIndexEntry, hash_qual_pair, insert_trigrams,
};
use crate::container::manifest::{ArchiveManifest, FallbackCounts, FileEntry};
use crate::container::{
    BlockKind, DEFAULT_ZSTD_LEVEL, GBP_MAGIC, GBP_VERSION, GBPF_MAGIC, RECORD_BATCH_TARGET_BYTES,
    SEQ_CHUNK_SIZE, StreamId, run_with_threads,
};
use crate::error::{GbarsError, Result};
use crate::format::Record;
use crate::format::embl::format_sq_header;
use crate::format::genbank::write_feature_lines_raw;
use crate::format::header::HeaderField;
use crate::format::slice_residues_borrowed;
use crate::io::{FlatFileFormat, extract_insdc_suffix, prepare_input, split_records};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct InputFile {
    pub filename: String,
    /// Original extension without leading dot (`Some("gbk")`, `Some("")`, or `None` for stdin).
    pub suffix: Option<String>,
    pub bytes: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct CompressOptions {
    pub level: i32,
    /// Worker thread count (`0` = auto / all available cores).
    pub threads: usize,
    pub index_mode: IndexMode,
    pub index_qualifiers: Vec<String>,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            level: DEFAULT_ZSTD_LEVEL,
            threads: 0,
            index_mode: IndexMode::Compact,
            index_qualifiers: Vec::new(),
        }
    }
}

pub fn compress_files(
    inputs: &[(String, Vec<u8>)],
    opts: &CompressOptions,
) -> Result<(Vec<u8>, ArchiveManifest)> {
    let wrapped: Vec<InputFile> = inputs
        .iter()
        .map(|(name, bytes)| InputFile {
            filename: name.clone(),
            suffix: Some(extract_insdc_suffix(name)),
            bytes: bytes.clone(),
        })
        .collect();
    compress_inputs(&wrapped, opts)
}

pub fn compress_inputs(
    inputs: &[InputFile],
    opts: &CompressOptions,
) -> Result<(Vec<u8>, ArchiveManifest)> {
    let mut dict = GlobalDict::new();
    let mut manifest = ArchiveManifest::default();
    let mut index = ArchiveIndex {
        index_mode: opts.index_mode,
        ..Default::default()
    };

    let mut indexed_set: BTreeSet<String> = DEFAULT_INDEXED_QUALIFIERS
        .iter()
        .map(|s| s.to_string())
        .collect();
    for q in &opts.index_qualifiers {
        indexed_set.insert(q.clone());
    }
    index.indexed_qualifiers = indexed_set.iter().cloned().collect();

    let mut postings_map: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
    let mut trigrams_map: BTreeMap<u32, [u8; 512]> = BTreeMap::new();

    let mut raw_blocks: Vec<RawBlock> = Vec::new();
    let mut cur_batch = BatchBuilder::new();
    let mut record_batch_count = 0usize;

    let mut global_rec_id: u32 = 0;

    for (file_id, inp) in inputs.iter().enumerate() {
        let prep = prepare_input(&inp.bytes)?;
        let split = split_records(&prep.normalized);
        let format = split.detected_format.unwrap_or(FlatFileFormat::GenBank);

        let clean_name = if prep.was_gzip && inp.filename.ends_with(".gz") {
            inp.filename[..inp.filename.len() - 3].to_string()
        } else {
            inp.filename.clone()
        };

        let record_start_id = global_rec_id;
        let mut gap_afters = Vec::with_capacity(split.records.len());

        for sr in &split.records {
            let rec = Record::parse(sr.raw, sr.format)?;
            gap_afters.push(sr.gap_after.to_vec());

            let rec_len = rec.sequence_len();
            let is_circular = rec.is_circular();
            let accession = rec.header.primary_accession();
            let version = rec.header.version();
            let locus_name = rec.header.locus().map(|l| l.name);

            let is_external_seq = rec
                .sequence
                .as_ref()
                .map(|s| s.body_fallback.is_none() && s.residues.len() > SEQ_CHUNK_SIZE)
                .unwrap_or(false);

            // Flush current batch before an external-seq record or when encoded bytes exceed target
            let approx_add = rec
                .sequence
                .as_ref()
                .map(|s| s.residues.len() / 4)
                .unwrap_or(0)
                + (sr.raw.len() / 4);
            if !cur_batch.is_empty()
                && (is_external_seq
                    || cur_batch.approx_bytes() + approx_add > RECORD_BATCH_TARGET_BYTES)
            {
                raw_blocks.push(cur_batch.finish());
                record_batch_count += 1;
                cur_batch = BatchBuilder::new();
            }

            let block_id = raw_blocks.len() as u32;
            let idx_in_block = cur_batch.record_count;

            if opts.index_mode == IndexMode::Compact && rec.features_fallback.is_none() {
                for feat in &rec.features {
                    for q in &feat.qualifiers {
                        if let Some(val) = &q.value {
                            if indexed_set.contains(&q.name) && q.name != "product" {
                                let h = hash_qual_pair(&q.name, val);
                                postings_map.entry(h).or_default().push(global_rec_id);
                            }
                            if q.name == "product" {
                                let bloom = trigrams_map.entry(block_id).or_insert([0u8; 512]);
                                insert_trigrams(bloom, val);
                            }
                        }
                    }
                }
            }

            encode_record_into_batch(&rec, &mut dict, &mut cur_batch, &mut manifest.fallbacks)?;

            let mut seq_chunks = Vec::new();
            if is_external_seq {
                raw_blocks.push(cur_batch.finish());
                record_batch_count += 1;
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
            });

            manifest.fallbacks.total_records += 1;
            global_rec_id += 1;
        }

        manifest.files.push(FileEntry {
            filename: clean_name,
            suffix: inp.suffix.clone(),
            format,
            was_gzip: prep.was_gzip,
            crlf: prep.crlf,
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
        record_batch_count += 1;
    }

    index.build_acc_map();

    // Compress all blocks in parallel with scoped Rayon pool
    let compressed_blocks: Vec<_> = run_with_threads(opts.threads, || {
        raw_blocks
            .par_iter()
            .map(|b| compress_block(b, opts.level))
            .collect::<Result<Vec<_>>>()
    })?;

    let mut out = Vec::new();
    out.extend_from_slice(GBP_MAGIC);
    out.extend_from_slice(&GBP_VERSION.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes()); // flags

    let mut stream_accum: HashMap<u8, (u64, u64)> = HashMap::new();
    for cb in compressed_blocks {
        let offset = out.len() as u64;
        let len = cb.encoded_bytes.len() as u64;
        index.blocks.push(BlockLocation { offset, len });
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

    // Write Structural Index
    let index_raw = index.serialize();
    let index_comp = zstd::bulk::compress(&index_raw, opts.level)
        .map_err(|e| GbarsError::InvalidArchive(format!("index zstd: {e}")))?;
    let index_offset = out.len() as u64;
    let index_len = index_comp.len() as u64;
    out.extend_from_slice(&index_comp);

    // Write optional Lazy Compact Query Index (omitted when IndexMode::None or single-record/single-block)
    let write_qindex = opts.index_mode == IndexMode::Compact
        && (record_batch_count > 1 || index.records.len() > 1);
    let (qindex_offset, qindex_len) = if write_qindex {
        let qindex = QueryIndex::from_maps(postings_map, trigrams_map);
        if qindex.is_empty() {
            (0u64, 0u64)
        } else {
            let qraw = qindex.serialize();
            let qcomp = zstd::bulk::compress(&qraw, opts.level)
                .map_err(|e| GbarsError::InvalidArchive(format!("qindex zstd: {e}")))?;
            let off = out.len() as u64;
            let len = qcomp.len() as u64;
            out.extend_from_slice(&qcomp);
            (off, len)
        }
    } else {
        (0u64, 0u64)
    };

    // Fixed 68-byte Footer
    out.extend_from_slice(&dict_offset.to_le_bytes());
    out.extend_from_slice(&dict_len.to_le_bytes());
    out.extend_from_slice(&manifest_offset.to_le_bytes());
    out.extend_from_slice(&manifest_len.to_le_bytes());
    out.extend_from_slice(&index_offset.to_le_bytes());
    out.extend_from_slice(&index_len.to_le_bytes());
    out.extend_from_slice(&qindex_offset.to_le_bytes());
    out.extend_from_slice(&qindex_len.to_le_bytes());
    out.extend_from_slice(GBPF_MAGIC);

    Ok((out, manifest))
}

/// Write `bytes` to a sibling temporary file and atomically rename onto `dest`.
pub fn write_file_atomic(dest: &Path, bytes: &[u8]) -> std::io::Result<()> {
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(bytes)?;
        f.flush()?;
        drop(f);
        std::fs::rename(&tmp, dest)
    })();
    if res.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    res
}

pub fn temp_sibling_path(dest: &Path) -> std::path::PathBuf {
    let fname = dest
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "out".into());
    let pid = std::process::id();
    let tmp_name = format!(".{fname}.gbars.tmp.{pid}");
    match dest.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.join(tmp_name),
        _ => std::path::PathBuf::from(tmp_name),
    }
}

struct InlineSeqEntry {
    header_tag: u8,
    explicit_header: Vec<u8>,
    residues: Vec<u8>,
}

struct BatchBuilder {
    record_count: u32,
    header_bytes: usize,
    headers: Vec<u8>,
    features: FeatureBatchBuilder,
    /// Inline non-fallback sequences buffered so multi-record batches can adaptively pick
    /// byte-aligned (raw) vs 2-bit packed DNA encoding.
    inline_seqs: Vec<InlineSeqEntry>,
    inline_seq_bases: usize,
    external_seq_side: Vec<u8>,
    fallback: Vec<u8>,
}

impl BatchBuilder {
    fn new() -> Self {
        Self {
            record_count: 0,
            header_bytes: 0,
            headers: Vec::new(),
            features: FeatureBatchBuilder::default(),
            inline_seqs: Vec::new(),
            inline_seq_bases: 0,
            external_seq_side: Vec::new(),
            fallback: Vec::new(),
        }
    }

    fn is_empty(&self) -> bool {
        self.record_count == 0
    }

    fn approx_bytes(&self) -> usize {
        self.header_bytes
            + self.features.approx_bytes()
            + (self.inline_seq_bases / 4)
            + self.external_seq_side.len()
            + self.fallback.len()
    }

    fn finish(self) -> RawBlock {
        let mut hdr = Vec::with_capacity(self.headers.len() + 5);
        write_uvarint(self.record_count as u64, &mut hdr);
        hdr.extend_from_slice(&self.headers);

        // Adaptive sequence mode probe for multi-record homologous batches
        let force_raw = self.should_use_byte_aligned_seq();
        let fstreams = self.features.finish();
        let mut seq_packed = Vec::new();
        let mut seq_side = self.external_seq_side;
        for entry in &self.inline_seqs {
            seq_side.push(entry.header_tag);
            if entry.header_tag == 2 {
                write_bytes(&entry.explicit_header, &mut seq_side);
            }
            let enc = encode_residues_with_mode(&entry.residues, force_raw);
            serialize_encoded_dna(&enc, &mut seq_packed, &mut seq_side);
        }

        RawBlock {
            kind: BlockKind::RecordBatch,
            streams: vec![
                (StreamId::Headers, hdr),
                (StreamId::FeatKeys, fstreams.feat_keys),
                (StreamId::Locations, fstreams.locations),
                (StreamId::QualKeys, fstreams.qual_keys),
                (StreamId::Translations, fstreams.translations),
                (StreamId::Ids, fstreams.ids),
                (StreamId::QualDbXref, fstreams.q_db_xref),
                (StreamId::QualValues, fstreams.q_values),
                (StreamId::Layouts, fstreams.layouts),
                (StreamId::SeqPacked, seq_packed),
                (StreamId::SeqSide, seq_side),
                (StreamId::Fallback, self.fallback),
            ],
        }
    }

    fn should_use_byte_aligned_seq(&self) -> bool {
        if self.inline_seqs.len() < 2 || self.inline_seq_bases < 8_192 {
            return false;
        }
        const SAMPLE_LIMIT_BASES: usize = 262_144;
        let mut raw_sample = Vec::with_capacity(self.inline_seq_bases.min(SAMPLE_LIMIT_BASES));
        let mut packed_sample =
            Vec::with_capacity((self.inline_seq_bases / 4).min(SAMPLE_LIMIT_BASES / 4));
        for entry in &self.inline_seqs {
            let take = entry
                .residues
                .len()
                .min(SAMPLE_LIMIT_BASES.saturating_sub(raw_sample.len()));
            if take == 0 {
                break;
            }
            let slice = &entry.residues[..take];
            let enc2 = encode_residues_with_mode(slice, false);
            if enc2.is_raw {
                continue;
            }
            raw_sample.extend_from_slice(slice);
            packed_sample.extend_from_slice(&enc2.packed);
        }
        if raw_sample.len() < 8_192 || packed_sample.is_empty() {
            return false;
        }
        let Ok(c_raw) = zstd::bulk::compress(&raw_sample, 1) else {
            return false;
        };
        let Ok(c_packed) = zstd::bulk::compress(&packed_sample, 1) else {
            return false;
        };
        // Prefer byte-aligned when it is at least 10% smaller than 2-bit packed at zstd L1
        c_raw.len() * 10 < c_packed.len() * 9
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
        batch.header_bytes += pbuf.len();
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
        let mut test_builder = FeatureBatchBuilder::default();
        let seq_ref = rec.sequence.as_ref().map(|s| s.residues.as_slice());
        let gs =
            |start: u64, end: u64| seq_ref.and_then(|r| slice_residues_borrowed(r, start, end));
        encode_features(
            &rec.features,
            &mut dict.symbols,
            if seq_ref.is_some() { Some(&gs) } else { None },
            &mut test_builder,
        );
        // Verify round-trip in memory on this isolated record before committing to batch
        let verify_builder = clone_feature_builder(&test_builder);
        let test_streams = verify_builder.finish();
        let verified = match FeatureBatchDecoder::new(&test_streams, false, false, false) {
            Ok(mut dec) => {
                match dec.decode_next_record(
                    &dict.symbols,
                    if seq_ref.is_some() { Some(&gs) } else { None },
                    None,
                    false,
                ) {
                    Ok((dec_feats, _)) => {
                        let mut orig_txt = Vec::new();
                        let mut dec_txt = Vec::new();
                        write_feature_lines_raw(&rec.features, is_embl, &mut orig_txt);
                        write_feature_lines_raw(&dec_feats, is_embl, &mut dec_txt);
                        orig_txt == dec_txt
                    }
                    Err(_) => false,
                }
            }
            Err(_) => false,
        };
        if verified {
            batch.features.append(test_builder);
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
            let (header_tag, explicit_header) =
                classify_seq_header_line(&seq.header_line, &seq.residues, rec.format);
            if seq.residues.len() > SEQ_CHUNK_SIZE {
                seq_is_external = true;
                batch.external_seq_side.push(header_tag);
                if header_tag == 2 {
                    write_bytes(&explicit_header, &mut batch.external_seq_side);
                }
                write_uvarint(seq.residues.len() as u64, &mut batch.external_seq_side);
            } else {
                batch.inline_seq_bases += seq.residues.len();
                batch.inline_seqs.push(InlineSeqEntry {
                    header_tag,
                    explicit_header,
                    residues: seq.residues.clone(),
                });
            }
        }
    }

    let sec_flags = (feat_is_fallback as u8)
        | ((has_sequence as u8) << 1)
        | ((seq_is_external as u8) << 2)
        | ((seq_is_fallback as u8) << 3);
    batch.headers.push(sec_flags);

    Ok(())
}

fn clone_feature_builder(src: &FeatureBatchBuilder) -> FeatureBatchBuilder {
    FeatureBatchBuilder {
        feat_keys: src.feat_keys.clone(),
        loc_tags: src.loc_tags.clone(),
        loc_dstarts: src.loc_dstarts.clone(),
        loc_lens: src.loc_lens.clone(),
        loc_lits: src.loc_lits.clone(),
        qual_keys: src.qual_keys.clone(),
        translations: src.translations.clone(),
        ids: src.ids.clone(),
        db_xrefs: src.db_xrefs.clone(),
        q_values_by_qid: src.q_values_by_qid.clone(),
        layouts: src.layouts.clone(),
    }
}

fn classify_seq_header_line(
    header_line: &[u8],
    residues: &[u8],
    format: FlatFileFormat,
) -> (u8, Vec<u8>) {
    if format == FlatFileFormat::GenBank && header_line == b"ORIGIN      " {
        return (0, Vec::new());
    }
    if format == FlatFileFormat::Embl {
        let canonical_sq = format_sq_header(residues);
        if header_line == canonical_sq.as_bytes() {
            return (1, Vec::new());
        }
    }
    (2, header_line.to_vec())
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
