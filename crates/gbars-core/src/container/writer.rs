use crate::codec::dna::{
    encode_residues, encode_residues_with_mode, is_dna_candidate, serialize_dna_lz_entry,
    serialize_encoded_dna, split_dna_acgt,
};
use crate::codec::dna_lz::{
    DnaCodecMode, DnaLzConfig, RepeatDict, encode_dna_lz, serialize_repeat_dict,
};
use crate::codec::features::{FeatureBatchBuilder, FeatureBatchDecoder, encode_features};
use crate::codec::varint::{write_bytes, write_uvarint};
use crate::container::block::{RawBlock, compress_block_with_dict};
use crate::container::dict::GlobalDict;
use crate::container::index::{
    ArchiveIndex, BlockLocation, DEFAULT_INDEXED_QUALIFIERS, IndexMode, QueryIndex,
    RecordIndexEntry, hash_qual_pair, insert_trigrams,
};
use crate::container::manifest::{ArchiveManifest, FallbackCounts, FileEntry};
use crate::container::spatial::{SPATIAL_BUCKET_SIZE, SpatialIndex};
use crate::container::{
    BlockKind, DEFAULT_ZSTD_LEVEL, GBP_MAGIC, GBP_VERSION, GBPF_MAGIC, RECORD_BATCH_TARGET_BYTES,
    SEQ_CHUNK_SIZE, SectionDirectory, SectionEntry, StreamCodec, StreamId, compat_flags,
    incompat_flags, run_with_threads, section_id,
};
use crate::error::{GbarsError, Result};
use crate::format::Record;
use crate::format::embl::format_sq_header;
use crate::format::genbank::write_feature_lines_raw;
use crate::format::header::HeaderField;
use crate::format::slice_residues_borrowed;
use crate::io::{FlatFileFormat, RecordScanner, extract_insdc_suffix};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{Cursor, Read, Write};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct InputFile {
    pub filename: String,
    /// Original extension without leading dot (`Some("gbk")`, `Some("")`, or `None` for stdin).
    pub suffix: Option<String>,
    pub bytes: Vec<u8>,
}

#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct CompressOptions {
    pub level: i32,
    /// Worker thread count (`0` = auto / all available cores).
    pub threads: usize,
    pub index_mode: IndexMode,
    pub index_qualifiers: Vec<String>,
    pub train_dict: bool,
    pub dna_codec: DnaCodecMode,
    pub repeat_dict: Option<bool>,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            level: DEFAULT_ZSTD_LEVEL,
            threads: 0,
            index_mode: IndexMode::Compact,
            index_qualifiers: Vec::new(),
            train_dict: false,
            dna_codec: DnaCodecMode::Auto,
            repeat_dict: None,
        }
    }
}

impl CompressOptions {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_level(mut self, level: i32) -> Self {
        self.level = level;
        self
    }

    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    pub fn with_index_mode(mut self, index_mode: IndexMode) -> Self {
        self.index_mode = index_mode;
        self
    }

    pub fn with_index_qualifiers(mut self, index_qualifiers: Vec<String>) -> Self {
        self.index_qualifiers = index_qualifiers;
        self
    }

    pub fn with_train_dict(mut self, train_dict: bool) -> Self {
        self.train_dict = train_dict;
        self
    }

    pub fn with_dna_codec(mut self, dna_codec: DnaCodecMode) -> Self {
        self.dna_codec = dna_codec;
        self
    }

    pub fn with_repeat_dict(mut self, repeat_dict: bool) -> Self {
        self.repeat_dict = Some(repeat_dict);
        self
    }

    pub(crate) fn use_dna_lz(&self) -> bool {
        match self.dna_codec {
            DnaCodecMode::TwoBit => false,
            DnaCodecMode::DnaLz => true,
            DnaCodecMode::Auto => self.level >= 10,
        }
    }

    pub(crate) fn use_repeat_dict(&self) -> bool {
        self.repeat_dict.unwrap_or_else(|| self.use_dna_lz())
    }
}

struct PendingExtensionSection {
    id: u16,
    raw: Vec<u8>,
    compress: bool,
}

#[allow(clippy::large_enum_variant)]
enum PendingItem {
    SeqChunk { residues: Vec<u8> },
    RecordBatch { batch: BatchBuilder },
}

/// Streaming, bounded-memory `.gbp` v1-final archive writer.
pub struct ArchiveWriter<W: Write> {
    writer: W,
    bytes_written: u64,
    opts: CompressOptions,
    dict: GlobalDict,
    manifest: ArchiveManifest,
    index: ArchiveIndex,
    indexed_set: BTreeSet<String>,
    postings_map: BTreeMap<u64, Vec<u32>>,
    trigrams_map: BTreeMap<u32, [u8; 512]>,
    spatial_map: BTreeMap<u32, Vec<(u64, u64)>>,
    zstd_dict: Option<Vec<u8>>,
    dna_repeat_dict: Option<RepeatDict>,
    dna_repeat_dict_used: bool,
    repeat_dict_decided: bool,
    cur_batch: BatchBuilder,
    pending_items: Vec<PendingItem>,
    pending_seq_chunks: usize,
    pending_bytes: usize,
    record_batch_count: usize,
    global_rec_id: u32,
    stream_accum: HashMap<u8, (u64, u64)>,
    extension_sections: Vec<PendingExtensionSection>,
    compat_flags: u32,
    incompat_flags: u32,
    wave_limit: usize,
}

impl<W: Write> ArchiveWriter<W> {
    pub fn new(mut writer: W, opts: CompressOptions) -> Result<Self> {
        // Write 16-byte header: GBP1 (4B) | ver (u16) | reserved (u16) | compat_flags (u32) | incompat_flags (u32)
        writer.write_all(GBP_MAGIC)?;
        writer.write_all(&GBP_VERSION.to_le_bytes())?;
        writer.write_all(&0u16.to_le_bytes())?;
        writer.write_all(&0u32.to_le_bytes())?;
        writer.write_all(&0u32.to_le_bytes())?;

        let mut indexed_set: BTreeSet<String> = DEFAULT_INDEXED_QUALIFIERS
            .iter()
            .map(|s| s.to_string())
            .collect();
        for q in &opts.index_qualifiers {
            indexed_set.insert(q.clone());
        }
        let mut index = ArchiveIndex {
            index_mode: opts.index_mode,
            ..Default::default()
        };
        index.indexed_qualifiers = indexed_set.iter().cloned().collect();

        let eff_threads = if opts.threads == 0 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(4)
        } else {
            opts.threads
        };
        let wave_limit = (eff_threads * 2).clamp(2, 16);

        let repeat_dict_decided = !(opts.use_dna_lz() && opts.use_repeat_dict());

        Ok(Self {
            writer,
            bytes_written: 16,
            opts,
            dict: GlobalDict::new(),
            manifest: ArchiveManifest::default(),
            index,
            indexed_set,
            postings_map: BTreeMap::new(),
            trigrams_map: BTreeMap::new(),
            spatial_map: BTreeMap::new(),
            zstd_dict: None,
            dna_repeat_dict: None,
            dna_repeat_dict_used: false,
            repeat_dict_decided,
            cur_batch: BatchBuilder::new(),
            pending_items: Vec::with_capacity(wave_limit),
            pending_seq_chunks: 0,
            pending_bytes: 0,
            record_batch_count: 0,
            global_rec_id: 0,
            stream_accum: HashMap::new(),
            extension_sections: Vec::new(),
            compat_flags: 0,
            incompat_flags: 0,
            wave_limit,
        })
    }

    /// Seed a new [`ArchiveWriter`] by copying all compressed `GBLK` blocks from an existing
    /// `.gbp` archive verbatim (zero decompression/recompression), preserving its `GlobalDict`,
    /// `Manifest`, `ArchiveIndex`, `zstd_dict`, and query/spatial index entries.
    pub(crate) fn from_existing_archive(
        arch_path: &Path,
        writer: W,
        opts: CompressOptions,
    ) -> Result<Self> {
        let arch = crate::container::reader::Archive::open(arch_path)?;
        let mut w = Self::new(writer, opts)?;
        w.dict = arch.dict.clone();
        w.zstd_dict = arch.zstd_dict_bytes().map(|s| s.to_vec());
        if let Some(rd_seq) = arch.dna_repeat_dict_bytes()? {
            w.dna_repeat_dict = Some(RepeatDict::build(rd_seq));
            w.dna_repeat_dict_used = true;
            w.repeat_dict_decided = true;
        }
        w.copy_compatible_archive_verbatim(arch_path, &arch)?;
        Ok(w)
    }

    /// Copy all compressed `GBLK` blocks of a compatible `Archive` verbatim into this writer.
    pub(crate) fn copy_compatible_archive_verbatim(
        &mut self,
        arch_path: &Path,
        arch: &crate::container::reader::Archive,
    ) -> Result<()> {
        use std::io::{Read, Seek, SeekFrom};
        if !self.cur_batch.is_empty() {
            let batch = std::mem::replace(&mut self.cur_batch, BatchBuilder::new());
            self.push_item(PendingItem::RecordBatch { batch })?;
            self.record_batch_count += 1;
        }
        self.flush_wave(true)?;

        let mut f = File::open(arch_path)?;
        let block_id_offset = self.index.blocks.len() as u32;
        let rec_id_offset = self.global_rec_id;
        let file_id_offset = self.manifest.files.len() as u32;

        for bloc in &arch.index.blocks {
            f.seek(SeekFrom::Start(bloc.offset))?;
            let mut buf = vec![0u8; bloc.len as usize];
            f.read_exact(&mut buf)?;
            let offset = self.bytes_written;
            self.writer.write_all(&buf)?;
            self.bytes_written += bloc.len;
            self.index.blocks.push(BlockLocation {
                offset,
                len: bloc.len,
            });
            if buf.len() >= 5 && buf[4] == 0 {
                self.record_batch_count += 1;
            }
        }

        for fe in &arch.manifest.files {
            let mut cloned = fe.clone();
            cloned.record_start_id += rec_id_offset;
            self.manifest.files.push(cloned);
        }
        self.manifest.fallbacks.feature_fallbacks += arch.manifest.fallbacks.feature_fallbacks;
        self.manifest.fallbacks.sequence_fallbacks += arch.manifest.fallbacks.sequence_fallbacks;
        self.manifest.fallbacks.total_records += arch.manifest.fallbacks.total_records;
        for &(sid, r, c) in &arch.manifest.stream_totals {
            let entry = self.stream_accum.entry(sid).or_insert((0, 0));
            entry.0 += r;
            entry.1 += c;
        }

        self.compat_flags |= arch.compat_flags;
        self.incompat_flags |= arch.incompat_flags;
        for q in &arch.index.indexed_qualifiers {
            if self.indexed_set.insert(q.clone()) {
                self.index.indexed_qualifiers.push(q.clone());
            }
        }

        for (local_rid, re) in arch.index.records.iter().enumerate() {
            let global_rid = rec_id_offset + local_rid as u32;
            let new_chunks = re
                .seq_chunks
                .iter()
                .map(|&(bid, s, l)| (bid + block_id_offset, s, l))
                .collect();
            self.index.records.push(RecordIndexEntry {
                file_id: re.file_id + file_id_offset,
                accession: re.accession.clone(),
                version: re.version.clone(),
                locus_name: re.locus_name.clone(),
                length: re.length,
                is_circular: re.is_circular,
                record_block_id: re.record_block_id + block_id_offset,
                record_idx_in_block: re.record_idx_in_block,
                seq_chunks: new_chunks,
            });
            self.global_rec_id += 1;

            if self.opts.index_mode == IndexMode::Compact
                && let Ok(rec) = arch.record(local_rid as u32)
            {
                let mut buckets = Vec::new();
                for chunk in rec.features.chunks(SPATIAL_BUCKET_SIZE) {
                    let mut min_s = u64::MAX;
                    let mut max_e = 0u64;
                    let mut any = false;
                    for feat in chunk {
                        if let Some((s, e)) = feat.location.span() {
                            min_s = min_s.min(s);
                            max_e = max_e.max(e);
                            any = true;
                        }
                    }
                    if any {
                        buckets.push((min_s, max_e));
                    }
                }
                if !buckets.is_empty() {
                    self.spatial_map.insert(global_rid, buckets);
                }
                let new_bid = re.record_block_id + block_id_offset;
                for feat in &rec.features {
                    for q in &feat.qualifiers {
                        if let Some(val) = &q.value {
                            if self.indexed_set.contains(&q.name) && q.name != "product" {
                                self.postings_map
                                    .entry(hash_qual_pair(&q.name, val))
                                    .or_default()
                                    .push(global_rid);
                            }
                            if q.name == "product" {
                                let bloom = self.trigrams_map.entry(new_bid).or_insert([0u8; 512]);
                                insert_trigrams(bloom, val);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Add an optional extension section (`id >= 0x8000`) to be written in the archive footer.
    pub fn add_extension_section(&mut self, id: u16, raw: Vec<u8>, compress: bool) -> Result<()> {
        if id < section_id::EXTENSION_START {
            return Err(GbarsError::InvalidArchive(format!(
                "extension section id 0x{id:04x} must be >= 0x8000"
            )));
        }
        self.compat_flags |= compat_flags::HAS_EXTENSIONS;
        self.extension_sections
            .push(PendingExtensionSection { id, raw, compress });
        Ok(())
    }

    /// Stream-compress a flat-file from a `Path`.
    pub fn add_file_path(&mut self, path: &Path, suffix: Option<String>) -> Result<()> {
        let filename = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| path.to_string_lossy().into_owned());
        let file = File::open(path)?;
        self.add_file_reader(filename, suffix, file)
    }

    /// Stream-compress a flat-file from any `Read` source with bounded memory.
    pub fn add_file_reader<R: Read + 'static>(
        &mut self,
        filename: String,
        suffix: Option<String>,
        reader: R,
    ) -> Result<()> {
        let file_id = self.manifest.files.len() as u32;
        let record_start_id = self.global_rec_id;
        let mut scanner = RecordScanner::new(reader)?;
        let mut gap_afters = Vec::new();

        while let Some(sr) = scanner.next_record()? {
            if sr.format == FlatFileFormat::UniProt {
                self.incompat_flags |= incompat_flags::UNIPROT_FORMAT;
            }
            let rec = Record::parse(&sr.raw, sr.format)?;
            gap_afters.push(sr.gap_after);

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

            let approx_add = rec
                .sequence
                .as_ref()
                .map(|s| s.residues.len() / 4)
                .unwrap_or(0)
                + (sr.raw.len() / 4);
            if !self.cur_batch.is_empty()
                && (is_external_seq
                    || self.cur_batch.approx_bytes() + approx_add > RECORD_BATCH_TARGET_BYTES)
            {
                let batch = std::mem::replace(&mut self.cur_batch, BatchBuilder::new());
                self.push_item(PendingItem::RecordBatch { batch })?;
                self.record_batch_count += 1;
            }

            let block_id = self.index.blocks.len() as u32 + self.pending_items.len() as u32;
            let idx_in_block = self.cur_batch.record_count;

            if self.opts.index_mode == IndexMode::Compact && rec.features_fallback.is_none() {
                let mut buckets = Vec::new();
                for chunk in rec.features.chunks(SPATIAL_BUCKET_SIZE) {
                    let mut min_s = u64::MAX;
                    let mut max_e = 0u64;
                    let mut any = false;
                    for feat in chunk {
                        if let Some((s, e)) = feat.location.span() {
                            min_s = min_s.min(s);
                            max_e = max_e.max(e);
                            any = true;
                        }
                    }
                    if any {
                        buckets.push((min_s, max_e));
                    }
                }
                if !buckets.is_empty() {
                    self.spatial_map.insert(self.global_rec_id, buckets);
                }
                for feat in &rec.features {
                    for q in &feat.qualifiers {
                        if let Some(val) = &q.value {
                            if self.indexed_set.contains(&q.name) && q.name != "product" {
                                let h = hash_qual_pair(&q.name, val);
                                self.postings_map
                                    .entry(h)
                                    .or_default()
                                    .push(self.global_rec_id);
                            }
                            if q.name == "product" {
                                let bloom = self.trigrams_map.entry(block_id).or_insert([0u8; 512]);
                                insert_trigrams(bloom, val);
                            }
                        }
                    }
                }
            }

            encode_record_into_batch(
                &rec,
                sr.crlf,
                &mut self.dict,
                &mut self.cur_batch,
                &mut self.manifest.fallbacks,
            )?;

            let mut seq_chunks = Vec::new();
            if is_external_seq {
                let batch = std::mem::replace(&mut self.cur_batch, BatchBuilder::new());
                self.push_item(PendingItem::RecordBatch { batch })?;
                self.record_batch_count += 1;

                let seq = rec.sequence.as_ref().unwrap();
                let mut offset_bp = 0usize;
                for chunk in seq.residues.chunks(SEQ_CHUNK_SIZE) {
                    let chunk_block_id =
                        self.index.blocks.len() as u32 + self.pending_items.len() as u32;
                    self.push_item(PendingItem::SeqChunk {
                        residues: chunk.to_vec(),
                    })?;
                    seq_chunks.push((chunk_block_id, (offset_bp + 1) as u64, chunk.len() as u64));
                    offset_bp += chunk.len();
                }
            }

            self.index.records.push(RecordIndexEntry {
                file_id,
                accession,
                version,
                locus_name,
                length: rec_len,
                is_circular,
                record_block_id: block_id,
                record_idx_in_block: idx_in_block,
                seq_chunks,
            });

            self.manifest.fallbacks.total_records += 1;
            self.global_rec_id += 1;
        }

        let meta = scanner.finish();
        let clean_name = if meta.was_gzip && filename.ends_with(".gz") {
            filename[..filename.len() - 3].to_string()
        } else {
            filename
        };

        self.manifest.files.push(FileEntry {
            filename: clean_name,
            suffix,
            format: meta.format,
            was_gzip: meta.was_gzip,
            crlf: meta.crlf,
            original_size: meta.original_size,
            xxh3_128: meta.xxh3_128,
            preamble: meta.preamble,
            record_start_id,
            record_count: self.global_rec_id - record_start_id,
            gap_afters,
        });

        Ok(())
    }

    fn push_item(&mut self, item: PendingItem) -> Result<()> {
        match &item {
            PendingItem::SeqChunk { residues } => {
                self.pending_seq_chunks += 1;
                self.pending_bytes += residues.len();
            }
            PendingItem::RecordBatch { batch } => {
                self.pending_bytes += batch.approx_bytes();
            }
        }
        self.pending_items.push(item);

        if !self.repeat_dict_decided {
            if self.pending_seq_chunks >= 40 || self.pending_bytes >= 64 * 1024 * 1024 {
                self.flush_wave(false)?;
            }
        } else if self.pending_items.len() >= self.wave_limit {
            self.flush_wave(false)?;
        }
        Ok(())
    }

    fn flush_wave(&mut self, is_finishing: bool) -> Result<()> {
        if self.pending_items.is_empty() {
            return Ok(());
        }
        if !self.repeat_dict_decided {
            if !is_finishing
                && self.pending_seq_chunks < 40
                && self.pending_bytes < 64 * 1024 * 1024
            {
                return Ok(());
            }
            self.repeat_dict_decided = true;
            if self.pending_seq_chunks >= 16 {
                let sample_acgts: Vec<Vec<u8>> = run_with_threads(self.opts.threads, || {
                    self.pending_items
                        .par_iter()
                        .filter_map(|it| match it {
                            PendingItem::SeqChunk { residues, .. }
                                if is_dna_candidate(residues) && residues.len() >= 16_384 =>
                            {
                                Some(split_dna_acgt(residues).1)
                            }
                            _ => None,
                        })
                        .collect()
                });
                if sample_acgts.len() >= 16 {
                    let dict_seq = RepeatDict::extract_from_chunks(&sample_acgts, 2_000_000);
                    if dict_seq.len() >= 16_384 {
                        self.dna_repeat_dict = Some(RepeatDict::build(dict_seq));
                    }
                }
            }
        }

        let items = std::mem::take(&mut self.pending_items);
        self.pending_seq_chunks = 0;
        self.pending_bytes = 0;

        let use_dna_lz = self.opts.use_dna_lz();
        let level = self.opts.level;
        let lz_cfg = if level >= 10 {
            DnaLzConfig::balanced(level)
        } else {
            DnaLzConfig::fast()
        };

        let rdict_ref = self.dna_repeat_dict.as_ref();
        let probe_level = level.min(3);

        struct BuiltBlockOut {
            rb: RawBlock,
            used_p5: bool,
            used_lz: bool,
            used_rdict: bool,
        }

        let built: Vec<BuiltBlockOut> = run_with_threads(self.opts.threads, || {
            items
                .into_par_iter()
                .map(|item| -> Result<BuiltBlockOut> {
                    match item {
                        PendingItem::SeqChunk { residues } => {
                            let enc2 = encode_residues(&residues);
                            let mut packed2 = Vec::new();
                            let mut side2 = Vec::new();
                            serialize_encoded_dna(&enc2, &mut packed2, &mut side2);

                            let mut best_raw_block: Option<RawBlock> = None;
                            let mut used_lz = false;
                            let mut used_rdict = false;

                            if use_dna_lz && is_dna_candidate(&residues) && residues.len() >= 16_384
                            {
                                let comp2_probe_len = zstd::bulk::compress(&packed2, probe_level)
                                    .map(|c| c.len().min(packed2.len()))
                                    .unwrap_or(packed2.len());
                                let (du, acgt, nruns, cruns) = split_dna_acgt(&residues);
                                let lz = encode_dna_lz(&acgt, rdict_ref, lz_cfg)?;
                                if lz.len() < comp2_probe_len {
                                    let used_d =
                                        (lz[0] & crate::codec::dna_lz::LZ_FLAG_REPEAT_DICT) != 0;
                                    let mut p = Vec::new();
                                    let mut s = Vec::new();
                                    serialize_dna_lz_entry(
                                        residues.len(),
                                        du,
                                        &nruns,
                                        &cruns,
                                        &lz,
                                        &mut p,
                                        &mut s,
                                    );
                                    let mut rb = RawBlock::new(
                                        BlockKind::SeqChunk,
                                        vec![(StreamId::SeqPacked, p), (StreamId::SeqSide, s)],
                                    );
                                    rb.skip_zstd_streams = 1u16 << (StreamId::SeqPacked as u8);
                                    best_raw_block = Some(rb);
                                    used_lz = true;
                                    used_rdict = used_d;
                                }
                            }

                            let (rb, used_p5) = if let Some(b) = best_raw_block {
                                (b, false)
                            } else {
                                (
                                    RawBlock::new(
                                        BlockKind::SeqChunk,
                                        vec![
                                            (StreamId::SeqPacked, packed2),
                                            (StreamId::SeqSide, side2),
                                        ],
                                    ),
                                    enc2.is_protein_5bit,
                                )
                            };
                            Ok(BuiltBlockOut {
                                rb,
                                used_p5,
                                used_lz,
                                used_rdict,
                            })
                        }
                        PendingItem::RecordBatch { batch } => {
                            let force_raw = batch.should_use_byte_aligned_seq();
                            let (rb, used_p5) = batch.finish(force_raw);
                            Ok(BuiltBlockOut {
                                rb,
                                used_p5,
                                used_lz: false,
                                used_rdict: false,
                            })
                        }
                    }
                })
                .collect::<Result<Vec<_>>>()
        })?;

        if self.opts.train_dict && self.zstd_dict.is_none() {
            let samples: Vec<&[u8]> = built
                .iter()
                .flat_map(|b| b.rb.streams.iter().map(|(_, d)| d.as_slice()))
                .filter(|d| d.len() >= 64)
                .collect();
            if samples.len() >= 4
                && let Ok(dict) = zstd::dict::from_samples(&samples, 32 * 1024)
                && !dict.is_empty()
            {
                self.zstd_dict = Some(dict);
                self.incompat_flags |= incompat_flags::ZSTD_DICT_STREAMS;
            }
        }

        let dict_ref = self.zstd_dict.as_deref();
        let compressed: Vec<crate::container::block::CompressedBlock> =
            run_with_threads(self.opts.threads, || {
                built
                    .par_iter()
                    .map(|b| compress_block_with_dict(&b.rb, level, dict_ref))
                    .collect::<Result<Vec<_>>>()
            })?;

        for (out, cb) in built.into_iter().zip(compressed) {
            if out.used_p5 {
                self.incompat_flags |= incompat_flags::PROTEIN_5BIT_PACKING;
            }
            if out.used_lz {
                self.incompat_flags |= incompat_flags::DNA_LZ_CODEC;
            }
            if out.used_rdict {
                self.dna_repeat_dict_used = true;
            }
            let offset = self.bytes_written;
            let len = cb.encoded_bytes.len() as u64;
            self.index.blocks.push(BlockLocation { offset, len });
            for (sid, raw_len, comp_len) in cb.stream_sizes {
                let entry = self.stream_accum.entry(sid as u8).or_insert((0, 0));
                entry.0 += raw_len as u64;
                entry.1 += comp_len as u64;
            }
            self.writer.write_all(&cb.encoded_bytes)?;
            self.bytes_written += len;
        }
        Ok(())
    }

    fn write_section(
        &mut self,
        id: u16,
        raw: &[u8],
        compress: bool,
        entries: &mut Vec<SectionEntry>,
    ) -> Result<()> {
        let raw_xxh3_64 = xxhash_rust::xxh3::xxh3_64(raw);
        let (codec, payload): (StreamCodec, Vec<u8>) = if compress && !raw.is_empty() {
            let comp = zstd::bulk::compress(raw, self.opts.level)
                .map_err(|e| GbarsError::InvalidArchive(format!("section 0x{id:04x} zstd: {e}")))?;
            if comp.len() < raw.len() {
                (StreamCodec::Zstd, comp)
            } else {
                (StreamCodec::Raw, raw.to_vec())
            }
        } else {
            (StreamCodec::Raw, raw.to_vec())
        };
        let offset = self.bytes_written;
        let comp_len = payload.len() as u64;
        self.writer.write_all(&payload)?;
        self.bytes_written += comp_len;
        entries.push(SectionEntry {
            id,
            codec,
            flags: 0,
            offset,
            comp_len,
            raw_len: raw.len() as u64,
            raw_xxh3_64,
        });
        Ok(())
    }

    pub fn finish(mut self) -> Result<ArchiveManifest> {
        if !self.cur_batch.is_empty() {
            let batch = std::mem::replace(&mut self.cur_batch, BatchBuilder::new());
            self.push_item(PendingItem::RecordBatch { batch })?;
            self.record_batch_count += 1;
        }
        self.flush_wave(true)?;

        self.index.build_acc_map();

        let mut stream_totals: Vec<(u8, u64, u64)> = std::mem::take(&mut self.stream_accum)
            .into_iter()
            .map(|(sid, (r, c))| (sid, r, c))
            .collect();
        stream_totals.sort_by_key(|x| x.0);
        self.manifest.stream_totals = stream_totals;

        let mut entries = Vec::new();

        // 1. Lazy/optional sections FIRST so eager sections sit contiguous at EOF for 1-RTT prefetch
        let write_qindex = self.opts.index_mode == IndexMode::Compact
            && (self.record_batch_count > 1 || self.index.records.len() > 1);
        if write_qindex {
            let postings = std::mem::take(&mut self.postings_map);
            let trigrams = std::mem::take(&mut self.trigrams_map);
            let qindex = QueryIndex::from_maps(postings, trigrams);
            if !qindex.is_empty() {
                self.compat_flags |= compat_flags::HAS_QUERY_INDEX;
                let qraw = qindex.serialize();
                self.write_section(section_id::QUERY_INDEX, &qraw, true, &mut entries)?;
            }
        }

        if self.opts.index_mode == IndexMode::Compact {
            let smap = std::mem::take(&mut self.spatial_map);
            let sindex = SpatialIndex::from_map(smap);
            if !sindex.is_empty() {
                self.compat_flags |= compat_flags::HAS_SPATIAL_INDEX;
                let sraw = sindex.serialize();
                self.write_section(section_id::SPATIAL_INDEX, &sraw, true, &mut entries)?;
            }
        }

        // 2. Extension sections (0x8000+)
        let exts = std::mem::take(&mut self.extension_sections);
        for ext in exts {
            self.write_section(ext.id, &ext.raw, ext.compress, &mut entries)?;
        }

        // 2b. Lazy DNA RepeatDict section (loaded on demand when decoding DNA-LZ blocks)
        if self.dna_repeat_dict_used
            && let Some(rdict) = self.dna_repeat_dict.take()
        {
            let rd_raw = serialize_repeat_dict(&rdict.seq);
            self.write_section(section_id::DNA_REPEAT_DICT, &rd_raw, true, &mut entries)?;
        }

        // 3. Eager sections LAST (contiguous right before SectionDirectory + 32B Trailer)
        if let Some(zd) = self.zstd_dict.take() {
            self.write_section(section_id::ZSTD_DICT, &zd, false, &mut entries)?;
        }
        let dict_raw = self.dict.serialize();
        self.write_section(section_id::GLOBAL_DICT, &dict_raw, true, &mut entries)?;

        let manifest_raw = self.manifest.serialize();
        self.write_section(section_id::MANIFEST, &manifest_raw, true, &mut entries)?;

        let index_raw = self.index.serialize();
        self.write_section(section_id::STRUCTURAL_INDEX, &index_raw, true, &mut entries)?;

        // 4. TLV Section Directory
        let dir = SectionDirectory {
            compat_flags: self.compat_flags,
            incompat_flags: self.incompat_flags,
            entries,
        };
        let dir_raw = dir.serialize();
        let dir_xxh3_64 = xxhash_rust::xxh3::xxh3_64(&dir_raw);
        let dir_offset = self.bytes_written;
        let dir_len = dir_raw.len() as u64;
        self.writer.write_all(&dir_raw)?;
        self.bytes_written += dir_len;

        // 5. 32-byte Fixed Trailer
        self.writer.write_all(&dir_offset.to_le_bytes())?;
        self.writer.write_all(&dir_len.to_le_bytes())?;
        self.writer.write_all(&dir_xxh3_64.to_le_bytes())?;
        self.writer.write_all(&0u32.to_le_bytes())?; // trailer_flags
        self.writer.write_all(GBPF_MAGIC)?;
        self.writer.flush()?;

        Ok(self.manifest)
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
    let mut out = Vec::new();
    let mut writer = ArchiveWriter::new(&mut out, opts.clone())?;
    for inp in inputs {
        writer.add_file_reader(
            inp.filename.clone(),
            inp.suffix.clone(),
            Cursor::new(inp.bytes.clone()),
        )?;
    }
    let manifest = writer.finish()?;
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
        let mut f = File::create(&tmp)?;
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

    fn finish(self, force_raw: bool) -> (RawBlock, bool) {
        let mut hdr = Vec::with_capacity(self.headers.len() + 5);
        write_uvarint(self.record_count as u64, &mut hdr);
        hdr.extend_from_slice(&self.headers);

        let fstreams = self.features.finish();
        let mut seq_packed = Vec::new();
        let mut seq_side = self.external_seq_side;
        let mut used_p5 = false;

        for entry in &self.inline_seqs {
            seq_side.push(entry.header_tag);
            if entry.header_tag == 2 {
                write_bytes(&entry.explicit_header, &mut seq_side);
            }
            let enc = encode_residues_with_mode(&entry.residues, force_raw);
            if enc.is_protein_5bit {
                used_p5 = true;
            }
            serialize_encoded_dna(&enc, &mut seq_packed, &mut seq_side);
        }

        let rb = RawBlock::new(
            BlockKind::RecordBatch,
            vec![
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
        );
        (rb, used_p5)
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
        c_raw.len() * 10 < c_packed.len() * 9
    }
}

fn encode_record_into_batch(
    rec: &Record,
    rec_crlf: bool,
    dict: &mut GlobalDict,
    batch: &mut BatchBuilder,
    fallbacks: &mut FallbackCounts,
) -> Result<()> {
    batch.record_count += 1;

    batch.headers.push(match rec.format {
        FlatFileFormat::GenBank => 0,
        FlatFileFormat::Embl => 1,
        FlatFileFormat::UniProt => 2,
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
                        if dec_feats == rec.features {
                            true
                        } else {
                            let mut orig_txt = Vec::new();
                            let mut dec_txt = Vec::new();
                            write_feature_lines_raw(&rec.features, is_embl, &mut orig_txt);
                            write_feature_lines_raw(&dec_feats, is_embl, &mut dec_txt);
                            orig_txt == dec_txt
                        }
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
        | ((seq_is_fallback as u8) << 3)
        | ((rec_crlf as u8) << 4);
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
