use crate::codec::varint::{read_uvarint, write_uvarint};
use crate::container::{BlockKind, GBLK_MAGIC, StreamCodec, StreamId, incompat_flags};
use crate::error::{GbarsError, Result};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct RawBlock {
    pub kind: BlockKind,
    pub streams: Vec<(StreamId, Vec<u8>)>,
    /// Bitmask of `(1 << stream_id_u8)` for streams that are already self-compressed
    /// (e.g., `DNA-LZ` in `SeqPacked`) and should be stored as `StreamCodec::Raw`.
    pub skip_zstd_streams: u16,
}

impl RawBlock {
    pub fn new(kind: BlockKind, streams: Vec<(StreamId, Vec<u8>)>) -> Self {
        Self {
            kind,
            streams,
            skip_zstd_streams: 0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CompressedBlock {
    pub encoded_bytes: Vec<u8>,
    pub stream_sizes: Vec<(StreamId, usize, usize)>, // (id, raw_len, comp_len)
}

pub fn compress_block(block: &RawBlock, level: i32) -> Result<CompressedBlock> {
    compress_block_with_dict(block, level, None)
}

pub fn compress_block_with_dict(
    block: &RawBlock,
    level: i32,
    dict: Option<&[u8]>,
) -> Result<CompressedBlock> {
    let mut hasher = xxhash_rust::xxh3::Xxh3::new();
    let mut comp_streams = Vec::with_capacity(block.streams.len());
    let mut stream_sizes = Vec::with_capacity(block.streams.len());

    for (sid, raw) in &block.streams {
        if raw.is_empty() {
            continue;
        }
        hasher.update(&[*sid as u8]);
        hasher.update(raw);
        let stream_xxh3_32 = xxhash_rust::xxh3::xxh3_64(raw) as u32;
        let skip_zstd = (block.skip_zstd_streams & (1u16 << (*sid as u8))) != 0;
        let mut best = if skip_zstd {
            (StreamCodec::Raw, raw.clone())
        } else {
            let compressed = zstd::bulk::compress(raw, level)
                .map_err(|e| GbarsError::InvalidArchive(format!("zstd compress failed: {e}")))?;
            if compressed.len() < raw.len() {
                (StreamCodec::Zstd, compressed)
            } else {
                (StreamCodec::Raw, raw.clone())
            }
        };
        if !skip_zstd
            && let Some(d) = dict
            && let Ok(mut comp) = zstd::bulk::Compressor::with_dictionary(level, d)
            && let Ok(dict_comp) = comp.compress(raw)
            && dict_comp.len() < best.1.len()
        {
            best = (StreamCodec::ZstdDict, dict_comp);
        }
        let (codec, payload) = best;
        stream_sizes.push((*sid, raw.len(), payload.len()));
        comp_streams.push((*sid, codec, raw.len(), stream_xxh3_32, payload));
    }

    let raw_xxh3_64 = hasher.digest();

    let mut out = Vec::new();
    out.extend_from_slice(GBLK_MAGIC);
    out.push(block.kind as u8);
    out.extend_from_slice(&raw_xxh3_64.to_le_bytes());
    write_uvarint(comp_streams.len() as u64, &mut out);
    for (sid, codec, raw_len, stream_hash, payload) in &comp_streams {
        out.push(*sid as u8);
        out.push(*codec as u8);
        write_uvarint(*raw_len as u64, &mut out);
        write_uvarint(payload.len() as u64, &mut out);
        out.extend_from_slice(&stream_hash.to_le_bytes());
    }
    for (_, _, _, _, payload) in comp_streams {
        out.extend_from_slice(&payload);
    }

    Ok(CompressedBlock {
        encoded_bytes: out,
        stream_sizes,
    })
}

pub fn decompress_block(
    block_bytes: &[u8],
    block_id: usize,
    filter: Option<&[StreamId]>,
) -> Result<(BlockKind, HashMap<StreamId, Vec<u8>>)> {
    decompress_block_with_dict(block_bytes, block_id, filter, None)
}

pub fn decompress_block_with_dict(
    block_bytes: &[u8],
    block_id: usize,
    filter: Option<&[StreamId]>,
    dict: Option<&[u8]>,
) -> Result<(BlockKind, HashMap<StreamId, Vec<u8>>)> {
    if block_bytes.len() < 13 || &block_bytes[..4] != GBLK_MAGIC {
        return Err(GbarsError::InvalidArchive(format!(
            "invalid block magic in block {block_id}"
        )));
    }
    let kind = match block_bytes[4] {
        0 => BlockKind::RecordBatch,
        1 => BlockKind::SeqChunk,
        other => {
            return Err(GbarsError::InvalidArchive(format!(
                "unknown block kind {other}"
            )));
        }
    };
    let expected_hash = u64::from_le_bytes(block_bytes[5..13].try_into().unwrap());
    let mut pos = 13usize;
    let stream_count = read_uvarint(block_bytes, &mut pos)? as usize;

    let mut entries = Vec::with_capacity(stream_count);
    for _ in 0..stream_count {
        if pos + 2 > block_bytes.len() {
            return Err(GbarsError::InvalidArchive(
                "truncated block stream directory".into(),
            ));
        }
        let sid = StreamId::from_u8(block_bytes[pos]).ok_or_else(|| {
            GbarsError::InvalidArchive(format!("unknown stream id {}", block_bytes[pos]))
        })?;
        let codec = StreamCodec::from_u8(block_bytes[pos + 1])?;
        pos += 2;
        let raw_len = read_uvarint(block_bytes, &mut pos)? as usize;
        let comp_len = read_uvarint(block_bytes, &mut pos)? as usize;
        if pos + 4 > block_bytes.len() {
            return Err(GbarsError::InvalidArchive(
                "truncated block stream checksum".into(),
            ));
        }
        let stream_xxh3_32 = u32::from_le_bytes(block_bytes[pos..pos + 4].try_into().unwrap());
        pos += 4;
        entries.push((sid, codec, raw_len, comp_len, stream_xxh3_32));
    }

    let mut out = HashMap::with_capacity(stream_count);
    let mut hasher = if filter.is_none() {
        Some(xxhash_rust::xxh3::Xxh3::new())
    } else {
        None
    };

    for (sid, codec, raw_len, comp_len, expected_stream_hash) in entries {
        if pos + comp_len > block_bytes.len() {
            return Err(GbarsError::InvalidArchive("truncated block payload".into()));
        }
        let slice = &block_bytes[pos..pos + comp_len];
        pos += comp_len;

        let needed = filter.map(|f| f.contains(&sid)).unwrap_or(true);
        if !needed {
            continue;
        }
        let decoded = match codec {
            StreamCodec::Raw => slice.to_vec(),
            StreamCodec::Zstd => zstd::bulk::decompress(slice, raw_len).map_err(|e| {
                GbarsError::InvalidArchive(format!(
                    "zstd decompress failed in block {block_id}: {e}"
                ))
            })?,
            StreamCodec::ZstdDict => {
                let Some(d) = dict else {
                    return Err(GbarsError::UnsupportedFeature {
                        flags: incompat_flags::ZSTD_DICT_STREAMS,
                        detail: "ZSTD_DICT_STREAMS block without ZSTD_DICT section".into(),
                    });
                };
                let mut dec = zstd::bulk::Decompressor::with_dictionary(d).map_err(|e| {
                    GbarsError::InvalidArchive(format!("zstd dict init failed: {e}"))
                })?;
                dec.decompress(slice, raw_len).map_err(|e| {
                    GbarsError::InvalidArchive(format!(
                        "zstd dict decompress failed in block {block_id}: {e}"
                    ))
                })?
            }
        };
        let actual_stream_hash = xxhash_rust::xxh3::xxh3_64(&decoded) as u32;
        if actual_stream_hash != expected_stream_hash {
            return Err(GbarsError::BlockChecksumMismatch { block_id });
        }
        if let Some(h) = hasher.as_mut() {
            h.update(&[sid as u8]);
            h.update(&decoded);
        }
        out.insert(sid, decoded);
    }

    if let Some(h) = hasher
        && h.digest() != expected_hash
    {
        return Err(GbarsError::BlockChecksumMismatch { block_id });
    }

    Ok((kind, out))
}
