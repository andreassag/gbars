pub mod block;
pub mod dict;
pub mod index;
pub mod manifest;
pub mod reader;
pub mod writer;

pub const GBP_MAGIC: &[u8; 4] = b"GBP1";
pub const GBLK_MAGIC: &[u8; 4] = b"GBLK";
pub const GBPF_MAGIC: &[u8; 4] = b"GBPF";
pub const GBP_VERSION: u16 = 1;
pub const DEFAULT_ZSTD_LEVEL: i32 = 19;
pub const SEQ_CHUNK_SIZE: usize = 1_000_000;
pub const RECORD_BATCH_TARGET_BYTES: usize = 2 * 1024 * 1024;
/// Fixed footer size in bytes: 8 little-endian `u64` (dict/manifest/index/qindex offset+len) + 4B magic.
pub const FOOTER_SIZE: usize = 68;

/// Stream IDs inside a `GBLK` block.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
pub enum BlockKind {
    RecordBatch = 0,
    SeqChunk = 1,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum StreamCodec {
    Raw = 0,
    Zstd = 1,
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
