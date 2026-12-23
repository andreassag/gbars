use crate::container::incompat_flags;
use crate::container::manifest::ArchiveManifest;
use crate::container::reader::Archive;
use crate::container::writer::{ArchiveWriter, CompressOptions, temp_sibling_path};
use crate::error::{GbarsError, Result};
use crate::io::extract_insdc_suffix;
use std::fs::{self, File};
use std::io::{BufWriter, Cursor};
use std::path::Path;

/// Merge multiple `.gbp` archives into `dest` using atomic temp-file writes.
///
/// Archive 0 and any compatible subsequent archives are copied verbatim without
/// decompression or recompression.
pub fn merge_archives(
    inputs: &[&Path],
    dest: &Path,
    opts: &CompressOptions,
) -> Result<ArchiveManifest> {
    if inputs.is_empty() {
        return Err(GbarsError::InvalidArchive(
            "no input archives to merge".into(),
        ));
    }
    if inputs.len() == 1 {
        return repack_archive(inputs[0], dest, opts);
    }

    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| -> Result<ArchiveManifest> {
        let out_file = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, out_file);
        let mut writer = ArchiveWriter::from_existing_archive(inputs[0], bw, opts.clone())?;
        let base_rdict_sec = Archive::open(inputs[0])?
            .dna_repeat_dict_section()
            .map(|e| (e.raw_len, e.raw_xxh3_64));

        for path in &inputs[1..] {
            let arch = Archive::open(path)?;
            let rdict_compatible = match (
                base_rdict_sec,
                arch.dna_repeat_dict_section()
                    .map(|e| (e.raw_len, e.raw_xxh3_64)),
            ) {
                (_, None) => true,
                (Some(a), Some(b)) => a == b,
                (None, Some(_)) => false,
            };
            let dict_compatible = rdict_compatible
                && arch.dict.symbols.extra_feat_keys().is_empty()
                && arch.dict.symbols.extra_qual_keys().is_empty()
                && arch.dict.paragraphs.is_empty()
                && (arch.incompat_flags & incompat_flags::ZSTD_DICT_STREAMS) == 0;
            if dict_compatible {
                writer.copy_compatible_archive_verbatim(path, &arch)?;
            } else {
                for fid in 0..arch.manifest.files.len() {
                    let raw = arch.decompress_file(fid)?;
                    writer.add_file_reader(
                        arch.manifest.files[fid].filename.clone(),
                        arch.manifest.files[fid].suffix.clone(),
                        Cursor::new(raw),
                    )?;
                }
            }
        }

        let manifest = writer.finish()?;
        fs::rename(&tmp, dest)?;
        Ok(manifest)
    })();
    if res.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    res
}

/// Append new flat files to an existing `.gbp` archive without recompressing existing blocks,
/// writing the result atomically to `dest` (which may be the same path as `archive_path`).
pub fn append_to_archive(
    archive_path: &Path,
    new_inputs: &[(&Path, Option<String>)],
    dest: &Path,
    opts: &CompressOptions,
) -> Result<ArchiveManifest> {
    if new_inputs.is_empty() {
        return repack_archive(archive_path, dest, opts);
    }
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| -> Result<ArchiveManifest> {
        let f = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, f);
        let mut writer = ArchiveWriter::from_existing_archive(archive_path, bw, opts.clone())?;
        for &(p, ref suf) in new_inputs {
            let s = suf.clone().or_else(|| {
                p.file_name()
                    .map(|n| extract_insdc_suffix(&n.to_string_lossy()))
            });
            writer.add_file_path(p, s)?;
        }
        let manifest = writer.finish()?;
        fs::rename(&tmp, dest)?;
        Ok(manifest)
    })();
    if res.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    res
}

/// Repack an existing `.gbp` archive with new [`CompressOptions`] (e.g. `--level`, `--train-dict`, `--index-mode`).
pub fn repack_archive(src: &Path, dest: &Path, opts: &CompressOptions) -> Result<ArchiveManifest> {
    let arch = Archive::open(src)?;
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let tmp = temp_sibling_path(dest);
    let res = (|| -> Result<ArchiveManifest> {
        let f = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, f);
        let mut writer = ArchiveWriter::new(bw, opts.clone())?;
        for fid in 0..arch.manifest.files.len() {
            let raw = arch.decompress_file(fid)?;
            writer.add_file_reader(
                arch.manifest.files[fid].filename.clone(),
                arch.manifest.files[fid].suffix.clone(),
                Cursor::new(raw),
            )?;
        }
        let manifest = writer.finish()?;
        fs::rename(&tmp, dest)?;
        Ok(manifest)
    })();
    if res.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    res
}
