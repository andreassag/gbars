pub mod block;
pub mod dict;
pub mod index;
pub mod manifest;
pub mod ops;
pub mod reader;
pub mod spatial;
pub mod storage;
pub mod writer;

use crate::codec::varint::{read_uvarint, write_uvarint};
use crate::error::{GbarsError, Result};

pub const GBP_MAGIC: &[u8; 4] = b"GBP1";
pub const GBLK_MAGIC: &[u8; 4] = b"GBLK";
pub const GBPF_MAGIC: &[u8; 4] = b"GBPF";
pub const GBP_VERSION: u16 = 1;
pub const DEFAULT_ZSTD_LEVEL: i32 = 19;
pub const SEQ_CHUNK_SIZE: usize = 1_000_000;
pub const RECORD_BATCH_TARGET_BYTES: usize = 2 * 1024 * 1024;
/// 16-byte file header: `GBP1` (4B) | `version` (u16) | `reserved` (u16) | `compat_flags` (u32) | `incompat_flags` (u32).
pub const HEADER_SIZE: usize = 16;
/// 32-byte fixed trailer: `dir_offset` (u64) | `dir_len` (u64) | `dir_xxh3_64` (u64) | `trailer_flags` (u32) | `GBPF` (4B).
pub const TRAILER_SIZE: usize = 32;

/// Compatible header/directory feature flags (safe for core OSS readers to ignore).
pub mod compat_flags {
    pub const HAS_QUERY_INDEX: u32 = 1 << 0;
    pub const HAS_SPATIAL_INDEX: u32 = 1 << 1;
    pub const HAS_EXTENSIONS: u32 = 1 << 2;

    // Official addon bits (16..=23)
    pub const HAS_SIGNATURE_PROVENANCE: u32 = 1 << 16;
    pub const HAS_KMER_SEARCH_INDEX: u32 = 1 << 17;
    pub const HAS_SYNBIO_METADATA: u32 = 1 << 18;
    pub const HAS_CATALOG_HISTORY: u32 = 1 << 19;
    pub const HAS_LAKEHOUSE_STATS: u32 = 1 << 20;
}

/// Incompatible header/directory feature flags (readers MUST abort if any unknown bit is set).
pub mod incompat_flags {
    pub const ZSTD_DICT_STREAMS: u32 = 1 << 0;
    pub const PROTEIN_5BIT_PACKING: u32 = 1 << 1;
    pub const UNIPROT_FORMAT: u32 = 1 << 2;
    pub const DNA_LZ_CODEC: u32 = 1 << 3;

    // Official addon bits (16..=23)
    pub const BLOCK_ENCRYPTION_AEAD: u32 = 1 << 16;
    pub const REF_DELTA_CODEC: u32 = 1 << 17;

    /// Bitmask of incompatible features supported by this build of `gbars-core`.
    pub const SUPPORTED_MASK: u32 =
        ZSTD_DICT_STREAMS | PROTEIN_5BIT_PACKING | UNIPROT_FORMAT | DNA_LZ_CODEC;

    pub fn describe_unknown(unknown: u32) -> String {
        let mut names = Vec::new();
        if (unknown & ZSTD_DICT_STREAMS) != 0 {
            names.push("ZSTD_DICT_STREAMS");
        }
        if (unknown & PROTEIN_5BIT_PACKING) != 0 {
            names.push("PROTEIN_5BIT_PACKING");
        }
        if (unknown & UNIPROT_FORMAT) != 0 {
            names.push("UNIPROT_FORMAT");
        }
        if (unknown & DNA_LZ_CODEC) != 0 {
            names.push("DNA_LZ_CODEC");
        }
        if (unknown & BLOCK_ENCRYPTION_AEAD) != 0 {
            names.push("BLOCK_ENCRYPTION_AEAD (requires gbars-compliance)");
        }
        if (unknown & REF_DELTA_CODEC) != 0 {
            names.push("REF_DELTA_CODEC (requires gbars-cohort)");
        }
        let known_bits = ZSTD_DICT_STREAMS
            | PROTEIN_5BIT_PACKING
            | UNIPROT_FORMAT
            | DNA_LZ_CODEC
            | BLOCK_ENCRYPTION_AEAD
            | REF_DELTA_CODEC;
        let other = unknown & !known_bits;
        if other != 0 {
            names.push("UNKNOWN_INCOMPAT_BITS");
        }
        if names.is_empty() {
            format!("0x{unknown:08x}")
        } else {
            names.join(", ")
        }
    }
}

/// TLV footer section IDs (`0x0000..=0x7FFF` core, `0x8000..=0xFFFF` extensions).
pub mod section_id {
    pub const GLOBAL_DICT: u16 = 0x0001;
    pub const MANIFEST: u16 = 0x0002;
    pub const STRUCTURAL_INDEX: u16 = 0x0003;
    pub const QUERY_INDEX: u16 = 0x0004;
    pub const SPATIAL_INDEX: u16 = 0x0005;
    pub const ZSTD_DICT: u16 = 0x0006;
    pub const DNA_REPEAT_DICT: u16 = 0x0007;

    pub const EXTENSION_START: u16 = 0x8000;
}

/// Stream IDs inside a `GBLK` block.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StreamId {
    /// Record-batch header metadata (format, header fields, features_header_lines, mid_lines, terminator, flags).
    Headers = 1,
    /// Feature keys & counts.
    FeatKeys = 2,
    /// Feature locations (columnar tags/delta-starts/lengths/literals + SameAsPrev).
    Locations = 3,
    /// Qualifier keys & flags.
    QualKeys = 4,
    /// `/translation` elision stream.
    Translations = 5,
    /// Sequential IDs (`/locus_tag`, `/old_locus_tag`, `/protein_id`).
    Ids = 6,
    /// `/db_xref` values (prefix-partitioned + trailing-integer delta + ring-16).
    QualDbXref = 7,
    /// Other qualifier values grouped per `qual_key_id` with NUL delimiter + ring-16.
    QualValues = 8,
    /// Wrapping layout overrides.
    Layouts = 9,
    /// Packed 2-bit DNA or raw byte-aligned / protein residues.
    SeqPacked = 10,
    /// Sparse non-ACGT IUPAC runs, case flips, and seq header/fallback metadata.
    SeqSide = 11,
    /// Verbatim fallback bytes for any section that failed lossless round-trip.
    Fallback = 12,
}

impl StreamId {
    pub fn from_u8(v: u8) -> Option<Self> {
        match v {
            1 => Some(Self::Headers),
            2 => Some(Self::FeatKeys),
            3 => Some(Self::Locations),
            4 => Some(Self::QualKeys),
            5 => Some(Self::Translations),
            6 => Some(Self::Ids),
            7 => Some(Self::QualDbXref),
            8 => Some(Self::QualValues),
            9 => Some(Self::Layouts),
            10 => Some(Self::SeqPacked),
            11 => Some(Self::SeqSide),
            12 => Some(Self::Fallback),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Headers => "headers",
            Self::FeatKeys => "feat_keys",
            Self::Locations => "locations",
            Self::QualKeys => "qual_keys",
            Self::Translations => "translations",
            Self::Ids => "ids",
            Self::QualDbXref => "q_db_xref",
            Self::QualValues => "q_values",
            Self::Layouts => "layouts",
            Self::SeqPacked => "seq_packed",
            Self::SeqSide => "seq_side",
            Self::Fallback => "fallback",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
#[non_exhaustive]
pub enum BlockKind {
    RecordBatch = 0,
    SeqChunk = 1,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
#[non_exhaustive]
pub enum StreamCodec {
    Raw = 0,
    Zstd = 1,
    ZstdDict = 2,
}

impl StreamCodec {
    pub fn from_u8(v: u8) -> Result<Self> {
        match v {
            0 => Ok(Self::Raw),
            1 => Ok(Self::Zstd),
            2 => Ok(Self::ZstdDict),
            other => Err(GbarsError::InvalidArchive(format!(
                "unknown stream codec {other}"
            ))),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SectionEntry {
    pub id: u16,
    pub codec: StreamCodec,
    pub flags: u8,
    pub offset: u64,
    pub comp_len: u64,
    pub raw_len: u64,
    pub raw_xxh3_64: u64,
}

#[derive(Debug, Clone, Default)]
pub struct SectionDirectory {
    pub compat_flags: u32,
    pub incompat_flags: u32,
    pub entries: Vec<SectionEntry>,
}

impl SectionDirectory {
    pub fn find(&self, id: u16) -> Option<&SectionEntry> {
        self.entries.iter().find(|e| e.id == id)
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(16 + self.entries.len() * 32);
        out.extend_from_slice(&self.compat_flags.to_le_bytes());
        out.extend_from_slice(&self.incompat_flags.to_le_bytes());
        write_uvarint(self.entries.len() as u64, &mut out);
        for e in &self.entries {
            out.extend_from_slice(&e.id.to_le_bytes());
            out.push(e.codec as u8);
            out.push(e.flags);
            write_uvarint(e.offset, &mut out);
            write_uvarint(e.comp_len, &mut out);
            write_uvarint(e.raw_len, &mut out);
            out.extend_from_slice(&e.raw_xxh3_64.to_le_bytes());
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        if data.len() < 9 {
            return Err(GbarsError::InvalidArchive(
                "truncated section directory".into(),
            ));
        }
        let compat_flags = u32::from_le_bytes(data[0..4].try_into().unwrap());
        let incompat_flags = u32::from_le_bytes(data[4..8].try_into().unwrap());
        let mut pos = 8usize;
        let count = read_uvarint(data, &mut pos)? as usize;
        let mut entries = Vec::with_capacity(count);
        for _ in 0..count {
            if pos + 4 > data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading section directory entry".into(),
                ));
            }
            let id = u16::from_le_bytes(data[pos..pos + 2].try_into().unwrap());
            let codec = StreamCodec::from_u8(data[pos + 2])?;
            let flags = data[pos + 3];
            pos += 4;
            let offset = read_uvarint(data, &mut pos)?;
            let comp_len = read_uvarint(data, &mut pos)?;
            let raw_len = read_uvarint(data, &mut pos)?;
            if pos + 8 > data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading section checksum".into(),
                ));
            }
            let raw_xxh3_64 = u64::from_le_bytes(data[pos..pos + 8].try_into().unwrap());
            pos += 8;
            entries.push(SectionEntry {
                id,
                codec,
                flags,
                offset,
                comp_len,
                raw_len,
                raw_xxh3_64,
            });
        }
        Ok(Self {
            compat_flags,
            incompat_flags,
            entries,
        })
    }
}

/// Execute `f` inside a scoped Rayon thread pool when `threads > 0`,
/// or on the default global pool when `threads == 0`.
pub(crate) fn run_with_threads<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> R {
    if threads == 0 {
        return f();
    }
    match rayon::ThreadPoolBuilder::new().num_threads(threads).build() {
        Ok(pool) => pool.install(f),
        Err(_) => f(),
    }
}
