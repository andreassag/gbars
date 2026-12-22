use crate::codec::varint::{
    read_bytes, read_opt_str, read_uvarint, write_bytes, write_opt_str, write_uvarint,
};
use crate::error::{GbarsError, Result};
use crate::io::FlatFileFormat;

#[derive(Debug, Clone, Default)]
pub struct FallbackCounts {
    pub feature_fallbacks: u64,
    pub sequence_fallbacks: u64,
    pub total_records: u64,
}

#[derive(Debug, Clone)]
pub struct FileEntry {
    pub filename: String,
    /// Original extension (without leading dot) for rename-safe restoration on decompress.
    /// `Some("gbk")` restores `<stem>.gbk`; `Some("")` restores `<stem>`; `None` (stdin) imputes from format.
    pub suffix: Option<String>,
    pub format: FlatFileFormat,
    pub was_gzip: bool,
    pub crlf: bool,
    pub original_size: u64,
    pub xxh3_128: u128,
    pub preamble: Vec<u8>,
    pub record_start_id: u32,
    pub record_count: u32,
    pub gap_afters: Vec<Vec<u8>>,
}

#[derive(Debug, Clone, Default)]
pub struct ArchiveManifest {
    pub files: Vec<FileEntry>,
    pub fallbacks: FallbackCounts,
    /// Per-stream `(stream_id_u8, raw_bytes, compressed_bytes)` totals across all blocks.
    pub stream_totals: Vec<(u8, u64, u64)>,
}

impl ArchiveManifest {
    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        write_uvarint(self.files.len() as u64, &mut out);
        for f in &self.files {
            write_bytes(f.filename.as_bytes(), &mut out);
            write_opt_str(f.suffix.as_deref(), &mut out);
            out.push(match f.format {
                FlatFileFormat::GenBank => 0,
                FlatFileFormat::Embl => 1,
                FlatFileFormat::UniProt => 2,
            });
            let flags = (f.was_gzip as u8) | ((f.crlf as u8) << 1);
            out.push(flags);
            write_uvarint(f.original_size, &mut out);
            out.extend_from_slice(&f.xxh3_128.to_le_bytes());
            write_bytes(&f.preamble, &mut out);
            write_uvarint(f.record_start_id as u64, &mut out);
            write_uvarint(f.record_count as u64, &mut out);
            for g in &f.gap_afters {
                write_bytes(g, &mut out);
            }
        }
        write_uvarint(self.fallbacks.feature_fallbacks, &mut out);
        write_uvarint(self.fallbacks.sequence_fallbacks, &mut out);
        write_uvarint(self.fallbacks.total_records, &mut out);

        write_uvarint(self.stream_totals.len() as u64, &mut out);
        for &(sid, raw, comp) in &self.stream_totals {
            out.push(sid);
            write_uvarint(raw, &mut out);
            write_uvarint(comp, &mut out);
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        let mut pos = 0;
        let nf = read_uvarint(data, &mut pos)? as usize;
        let mut files = Vec::with_capacity(nf);
        for _ in 0..nf {
            let filename = String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned();
            let suffix = read_opt_str(data, &mut pos)?;
            if pos + 2 > data.len() {
                return Err(GbarsError::InvalidArchive("EOF reading file entry".into()));
            }
            let format = match data[pos] {
                0 => FlatFileFormat::GenBank,
                1 => FlatFileFormat::Embl,
                2 => FlatFileFormat::UniProt,
                other => {
                    return Err(GbarsError::InvalidArchive(format!(
                        "invalid file format {other}"
                    )));
                }
            };
            let flags = data[pos + 1];
            pos += 2;
            let was_gzip = (flags & 1) != 0;
            let crlf = (flags & 2) != 0;
            let original_size = read_uvarint(data, &mut pos)?;
            if pos + 16 > data.len() {
                return Err(GbarsError::InvalidArchive("EOF reading xxh3_128".into()));
            }
            let xxh3_128 = u128::from_le_bytes(data[pos..pos + 16].try_into().unwrap());
            pos += 16;
            let preamble = read_bytes(data, &mut pos)?.to_vec();
            let record_start_id = read_uvarint(data, &mut pos)? as u32;
            let record_count = read_uvarint(data, &mut pos)? as u32;
            let mut gap_afters = Vec::with_capacity(record_count as usize);
            for _ in 0..record_count {
                gap_afters.push(read_bytes(data, &mut pos)?.to_vec());
            }
            files.push(FileEntry {
                filename,
                suffix,
                format,
                was_gzip,
                crlf,
                original_size,
                xxh3_128,
                preamble,
                record_start_id,
                record_count,
                gap_afters,
            });
        }
        let feature_fallbacks = read_uvarint(data, &mut pos)?;
        let sequence_fallbacks = read_uvarint(data, &mut pos)?;
        let total_records = read_uvarint(data, &mut pos)?;

        let ns = read_uvarint(data, &mut pos)? as usize;
        let mut stream_totals = Vec::with_capacity(ns);
        for _ in 0..ns {
            if pos >= data.len() {
                return Err(GbarsError::InvalidArchive(
                    "EOF reading stream totals".into(),
                ));
            }
            let sid = data[pos];
            pos += 1;
            let raw = read_uvarint(data, &mut pos)?;
            let comp = read_uvarint(data, &mut pos)?;
            stream_totals.push((sid, raw, comp));
        }

        Ok(Self {
            files,
            fallbacks: FallbackCounts {
                feature_fallbacks,
                sequence_fallbacks,
                total_records,
            },
            stream_totals,
        })
    }
}
