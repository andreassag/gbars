use thiserror::Error;

pub type Result<T> = std::result::Result<T, GbarsError>;

#[derive(Debug, Error)]
#[non_exhaustive]
pub enum GbarsError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("format error: {0}")]
    Format(String),

    #[error("invalid location: {0}")]
    InvalidLocation(String),

    #[error("invalid archive: {0}")]
    InvalidArchive(String),

    #[error("checksum mismatch: expected {expected:032x}, got {actual:032x}")]
    ChecksumMismatch { expected: u128, actual: u128 },

    #[error("block checksum mismatch in block {block_id}")]
    BlockChecksumMismatch { block_id: usize },

    #[error("record not found: {0}")]
    NotFound(String),

    #[error("unsupported archive feature (flags=0x{flags:08x}): {detail}")]
    UnsupportedFeature { flags: u32, detail: String },
}
