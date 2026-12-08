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
pub const RECORD_BATCH_TARGET_BYTES: usize = 1_000_000;

/// Stream IDs inside a `GBLK` block.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StreamId {
    /// Record-batch header metadata (format, header fields, features_header_lines, mid_lines, terminator, flags).
    Headers = 1,
    /// Feature keys & counts.
    FeatKeys = 2,
    /// Feature locations (delta-coded).
    Locations = 3,
    /// Qualifier keys & flags.
    QualKeys = 4,
    /// `/translation` elision stream.
    Translations = 5,
    /// Sequential IDs (`/locus_tag`, `/old_locus_tag`, `/protein_id`).
    Ids = 6,
    /// `/product` values.
    QualProduct = 7,
    /// `/note` values.
    QualNote = 8,
    /// `/db_xref` values.
    QualDbXref = 9,
    /// `/inference` values.
    QualInference = 10,
    /// `/gene`, `/gene_synonym` values.
    QualGene = 11,
    /// Other qualifier values.
    QualOther = 12,
    /// Wrapping layout overrides.
    Layouts = 13,
    /// Packed 2-bit DNA or raw protein residues.
    SeqPacked = 14,
    /// Sparse non-ACGT IUPAC runs, case flips, and seq header/fallback metadata.
    SeqSide = 15,
    /// Verbatim fallback bytes for any section that failed lossless round-trip.
    Fallback = 16,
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
            7 => Some(Self::QualProduct),
            8 => Some(Self::QualNote),
            9 => Some(Self::QualDbXref),
            10 => Some(Self::QualInference),
            11 => Some(Self::QualGene),
            12 => Some(Self::QualOther),
            13 => Some(Self::Layouts),
            14 => Some(Self::SeqPacked),
            15 => Some(Self::SeqSide),
            16 => Some(Self::Fallback),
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
            Self::QualProduct => "q_product",
            Self::QualNote => "q_note",
            Self::QualDbXref => "q_db_xref",
            Self::QualInference => "q_inference",
            Self::QualGene => "q_gene",
            Self::QualOther => "q_other",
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
