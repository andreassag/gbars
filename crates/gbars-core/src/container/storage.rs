use crate::error::{GbarsError, Result};
use std::fs::File;
use std::path::Path;

/// Pluggable random-access storage backend for `.gbp` archives.
///
/// External crates (such as `gbars-cloud` for S3/GCS/Azure/HTTP) implement this
/// trait and pass it to `Archive::from_reader`.
pub trait RandomAccessReader: Send + Sync {
    /// Total byte length of the archive.
    fn len(&self) -> u64;

    /// Returns `true` if the archive is 0 bytes.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Read `len` bytes starting at `offset`.
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>>;

    /// Coalesced multi-range read hook. Backends with high per-request latency
    /// (e.g. object storage / HTTP) can override this to batch or parallelize
    /// range requests.
    fn read_ranges(&self, ranges: &[(u64, u64)]) -> Result<Vec<Vec<u8>>> {
        ranges.iter().map(|&(o, l)| self.read_range(o, l)).collect()
    }
}

/// In-memory random-access reader.
#[derive(Debug, Clone)]
pub struct MemoryReader {
    data: Vec<u8>,
}

impl MemoryReader {
    pub fn new(data: Vec<u8>) -> Self {
        Self { data }
    }
}

impl RandomAccessReader for MemoryReader {
    fn len(&self) -> u64 {
        self.data.len() as u64
    }

    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>> {
        let start = usize::try_from(offset)
            .map_err(|_| GbarsError::InvalidArchive("archive offset overflow".into()))?;
        let count = usize::try_from(len)
            .map_err(|_| GbarsError::InvalidArchive("archive length overflow".into()))?;
        let end = start
            .checked_add(count)
            .ok_or_else(|| GbarsError::InvalidArchive("archive offset overflow".into()))?;
        if end > self.data.len() {
            return Err(GbarsError::InvalidArchive(
                "archive read out of bounds".into(),
            ));
        }
        Ok(self.data[start..end].to_vec())
    }
}

/// Lock-free local file random-access reader using `pread` (`FileExt::read_at`) on Unix
/// and `FileExt::seek_read` on Windows.
pub struct LocalFileReader {
    #[cfg(any(unix, windows))]
    file: File,
    #[cfg(not(any(unix, windows)))]
    file: std::sync::Mutex<File>,
    len: u64,
}

impl LocalFileReader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path)?;
        let len = file.metadata()?.len();
        Ok(Self {
            #[cfg(any(unix, windows))]
            file,
            #[cfg(not(any(unix, windows)))]
            file: std::sync::Mutex::new(file),
            len,
        })
    }
}

impl RandomAccessReader for LocalFileReader {
    fn len(&self) -> u64 {
        self.len
    }

    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>> {
        let end = offset
            .checked_add(len)
            .ok_or_else(|| GbarsError::InvalidArchive("archive offset overflow".into()))?;
        if end > self.len {
            return Err(GbarsError::InvalidArchive(
                "archive read out of bounds".into(),
            ));
        }
        let count = usize::try_from(len)
            .map_err(|_| GbarsError::InvalidArchive("archive length overflow".into()))?;
        let mut buf = vec![0u8; count];

        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            let mut filled = 0usize;
            while filled < count {
                let n = self
                    .file
                    .read_at(&mut buf[filled..], offset + filled as u64)?;
                if n == 0 {
                    return Err(GbarsError::InvalidArchive(
                        "unexpected EOF reading archive".into(),
                    ));
                }
                filled += n;
            }
        }

        #[cfg(windows)]
        {
            use std::os::windows::fs::FileExt;
            let mut filled = 0usize;
            while filled < count {
                let n = self
                    .file
                    .seek_read(&mut buf[filled..], offset + filled as u64)?;
                if n == 0 {
                    return Err(GbarsError::InvalidArchive(
                        "unexpected EOF reading archive".into(),
                    ));
                }
                filled += n;
            }
        }

        #[cfg(not(any(unix, windows)))]
        {
            use std::io::{Read, Seek, SeekFrom};
            let mut f = self
                .file
                .lock()
                .map_err(|_| GbarsError::InvalidArchive("file lock poisoned".into()))?;
            f.seek(SeekFrom::Start(offset))?;
            f.read_exact(&mut buf)?;
        }

        Ok(buf)
    }
}

/// Memory-mapped local file reader (enabled with the `mmap` Cargo feature).
#[cfg(feature = "mmap")]
pub struct MmapReader {
    mmap: memmap2::Mmap,
}

#[cfg(feature = "mmap")]
impl MmapReader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path)?;
        // SAFETY: The archive file is opened read-only for random-access slicing.
        let mmap = unsafe { memmap2::Mmap::map(&file)? };
        Ok(Self { mmap })
    }
}

#[cfg(feature = "mmap")]
impl RandomAccessReader for MmapReader {
    fn len(&self) -> u64 {
        self.mmap.len() as u64
    }

    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>> {
        let start = usize::try_from(offset)
            .map_err(|_| GbarsError::InvalidArchive("archive offset overflow".into()))?;
        let count = usize::try_from(len)
            .map_err(|_| GbarsError::InvalidArchive("archive length overflow".into()))?;
        let end = start
            .checked_add(count)
            .ok_or_else(|| GbarsError::InvalidArchive("archive offset overflow".into()))?;
        if end > self.mmap.len() {
            return Err(GbarsError::InvalidArchive(
                "archive read out of bounds".into(),
            ));
        }
        Ok(self.mmap[start..end].to_vec())
    }
}
