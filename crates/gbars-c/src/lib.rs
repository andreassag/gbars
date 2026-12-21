#![allow(clippy::missing_safety_doc)]

use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{ArchiveWriter, CompressOptions, temp_sibling_path};
use gbars_core::format::convert::ExporterRegistry;
use gbars_core::io::extract_insdc_suffix;
use std::cell::RefCell;
use std::ffi::{CStr, CString, c_char, c_int};
use std::fs::{self, File};
use std::io::BufWriter;
use std::path::Path;
use std::ptr;
use std::slice;

thread_local! {
    static LAST_ERROR: RefCell<Option<CString>> = const { RefCell::new(None) };
}

fn set_last_error(msg: impl Into<String>) {
    let s = msg.into().replace('\0', " ");
    LAST_ERROR.with(|slot| {
        *slot.borrow_mut() = CString::new(s).ok();
    });
}

fn clear_last_error() {
    LAST_ERROR.with(|slot| {
        *slot.borrow_mut() = None;
    });
}

pub struct GbarsArchive {
    inner: Archive,
}

#[repr(C)]
pub struct GbarsBuffer {
    pub data: *mut u8,
    pub len: usize,
}

#[unsafe(no_mangle)]
pub extern "C" fn gbars_version() -> *const c_char {
    static VER: &[u8] = concat!(env!("CARGO_PKG_VERSION"), "\0").as_bytes();
    VER.as_ptr().cast()
}

#[unsafe(no_mangle)]
pub extern "C" fn gbars_last_error() -> *const c_char {
    LAST_ERROR.with(|slot| match slot.borrow().as_ref() {
        Some(c) => c.as_ptr(),
        None => ptr::null(),
    })
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_open(path: *const c_char) -> *mut GbarsArchive {
    clear_last_error();
    if path.is_null() {
        set_last_error("null path pointer");
        return ptr::null_mut();
    }
    let Ok(p_str) = unsafe { CStr::from_ptr(path) }.to_str() else {
        set_last_error("invalid UTF-8 path");
        return ptr::null_mut();
    };
    match Archive::open(p_str) {
        Ok(inner) => Box::into_raw(Box::new(GbarsArchive { inner })),
        Err(e) => {
            set_last_error(e.to_string());
            ptr::null_mut()
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_from_bytes(
    data: *const u8,
    len: usize,
) -> *mut GbarsArchive {
    clear_last_error();
    if data.is_null() && len > 0 {
        set_last_error("null data pointer");
        return ptr::null_mut();
    }
    let bytes = if len == 0 {
        Vec::new()
    } else {
        unsafe { slice::from_raw_parts(data, len) }.to_vec()
    };
    match Archive::from_bytes(bytes) {
        Ok(inner) => Box::into_raw(Box::new(GbarsArchive { inner })),
        Err(e) => {
            set_last_error(e.to_string());
            ptr::null_mut()
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_close(arch: *mut GbarsArchive) {
    if !arch.is_null() {
        unsafe {
            drop(Box::from_raw(arch));
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_record_count(arch: *const GbarsArchive) -> usize {
    if arch.is_null() {
        return 0;
    }
    unsafe { &*arch }.inner.record_count()
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_file_count(arch: *const GbarsArchive) -> usize {
    if arch.is_null() {
        return 0;
    }
    unsafe { &*arch }.inner.manifest.files.len()
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_verify(arch: *const GbarsArchive, threads: usize) -> c_int {
    clear_last_error();
    if arch.is_null() {
        set_last_error("null archive pointer");
        return -1;
    }
    match unsafe { &*arch }.inner.verify(threads) {
        Ok(()) => 0,
        Err(e) => {
            set_last_error(e.to_string());
            -1
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_decompress_file(
    arch: *const GbarsArchive,
    file_id: usize,
    out_buf: *mut GbarsBuffer,
) -> c_int {
    clear_last_error();
    if arch.is_null() || out_buf.is_null() {
        set_last_error("null pointer argument");
        return -1;
    }
    match unsafe { &*arch }.inner.decompress_file(file_id) {
        Ok(mut bytes) => {
            let len = bytes.len();
            let data = if len == 0 {
                ptr::null_mut()
            } else {
                let mut boxed = bytes.into_boxed_slice();
                let p = boxed.as_mut_ptr();
                std::mem::forget(boxed);
                p
            };
            bytes = Vec::new();
            let _ = bytes;
            unsafe {
                *out_buf = GbarsBuffer { data, len };
            }
            0
        }
        Err(e) => {
            set_last_error(e.to_string());
            -1
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_fetch(
    arch: *const GbarsArchive,
    accession: *const c_char,
    start: u64,
    end: u64,
    format: *const c_char,
) -> *mut c_char {
    clear_last_error();
    if arch.is_null() || accession.is_null() {
        set_last_error("null pointer argument");
        return ptr::null_mut();
    }
    let Ok(acc) = unsafe { CStr::from_ptr(accession) }.to_str() else {
        set_last_error("invalid UTF-8 accession");
        return ptr::null_mut();
    };
    let s_opt = if start == 0 { None } else { Some(start) };
    let e_opt = if end == 0 { None } else { Some(end) };
    let rec = match unsafe { &*arch }.inner.fetch(acc, s_opt, e_opt) {
        Ok(r) => r,
        Err(e) => {
            set_last_error(e.to_string());
            return ptr::null_mut();
        }
    };
    let mut out = Vec::new();
    if !format.is_null() {
        let Ok(fmt) = unsafe { CStr::from_ptr(format) }.to_str() else {
            set_last_error("invalid UTF-8 format");
            return ptr::null_mut();
        };
        let reg = ExporterRegistry::with_defaults();
        if let Err(e) = reg.export(fmt, &rec, &mut out) {
            set_last_error(e.to_string());
            return ptr::null_mut();
        }
    } else {
        rec.write_original(&mut out);
    }
    let s = String::from_utf8_lossy(&out).replace('\0', " ");
    match CString::new(s) {
        Ok(cs) => cs.into_raw(),
        Err(e) => {
            set_last_error(e.to_string());
            ptr::null_mut()
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_archive_info_json(arch: *const GbarsArchive) -> *mut c_char {
    clear_last_error();
    if arch.is_null() {
        set_last_error("null archive pointer");
        return ptr::null_mut();
    }
    let a = &unsafe { &*arch }.inner;
    let total_raw: u64 = a.manifest.files.iter().map(|f| f.original_size).sum();
    let val = serde_json::json!({
        "archive_size": a.archive_size,
        "raw_size": total_raw,
        "file_count": a.manifest.files.len(),
        "record_count": a.record_count(),
        "block_count": a.index.blocks.len(),
    });
    match CString::new(val.to_string()) {
        Ok(cs) => cs.into_raw(),
        Err(e) => {
            set_last_error(e.to_string());
            ptr::null_mut()
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_compress_file(
    src_path: *const c_char,
    dst_path: *const c_char,
    level: c_int,
) -> c_int {
    clear_last_error();
    if src_path.is_null() || dst_path.is_null() {
        set_last_error("null path pointer");
        return -1;
    }
    let (Ok(src), Ok(dst)) = (
        unsafe { CStr::from_ptr(src_path) }.to_str(),
        unsafe { CStr::from_ptr(dst_path) }.to_str(),
    ) else {
        set_last_error("invalid UTF-8 path");
        return -1;
    };
    let dest = Path::new(dst);
    let tmp = temp_sibling_path(dest);
    let opts = CompressOptions::new().with_level(level);
    let res = (|| -> gbars_core::error::Result<()> {
        let f = File::create(&tmp)?;
        let bw = BufWriter::with_capacity(256 * 1024, f);
        let mut writer = ArchiveWriter::new(bw, opts)?;
        let suf = Path::new(src)
            .file_name()
            .map(|n| extract_insdc_suffix(&n.to_string_lossy()));
        writer.add_file_path(Path::new(src), suf)?;
        writer.finish()?;
        fs::rename(&tmp, dest)?;
        Ok(())
    })();
    match res {
        Ok(()) => 0,
        Err(e) => {
            let _ = fs::remove_file(&tmp);
            set_last_error(e.to_string());
            -1
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_buffer_free(buf: GbarsBuffer) {
    if !buf.data.is_null() && buf.len > 0 {
        unsafe {
            let _ = Box::from_raw(ptr::slice_from_raw_parts_mut(buf.data, buf.len));
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbars_string_free(s: *mut c_char) {
    if !s.is_null() {
        unsafe {
            drop(CString::from_raw(s));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn fixture_cov2() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap()
            .join("tests/fixtures/NC_045512.2.gb")
    }

    #[test]
    fn c_abi_roundtrip_and_error_paths() {
        unsafe {
            assert!(!CStr::from_ptr(gbars_version()).to_str().unwrap().is_empty());
            assert!(gbars_archive_open(ptr::null()).is_null());
            assert!(!gbars_last_error().is_null());
            assert!(gbars_archive_from_bytes(ptr::null(), 10).is_null());
            assert_eq!(gbars_archive_record_count(ptr::null()), 0);
            assert_eq!(gbars_archive_file_count(ptr::null()), 0);
            assert_eq!(gbars_archive_verify(ptr::null(), 0), -1);
            assert!(gbars_archive_info_json(ptr::null()).is_null());
            assert!(gbars_archive_fetch(ptr::null(), ptr::null(), 0, 0, ptr::null()).is_null());
            assert_eq!(gbars_compress_file(ptr::null(), ptr::null(), 3), -1);

            let dir = tempfile::tempdir().unwrap();
            let src = fixture_cov2();
            let dst = dir.path().join("cov2.gbp");
            let c_src = CString::new(src.to_str().unwrap()).unwrap();
            let c_dst = CString::new(dst.to_str().unwrap()).unwrap();
            assert_eq!(gbars_compress_file(c_src.as_ptr(), c_dst.as_ptr(), 3), 0);

            let arch = gbars_archive_open(c_dst.as_ptr());
            assert!(!arch.is_null());
            assert_eq!(gbars_archive_record_count(arch), 1);
            assert_eq!(gbars_archive_file_count(arch), 1);
            assert_eq!(gbars_archive_verify(arch, 0), 0);

            let info_ptr = gbars_archive_info_json(arch);
            assert!(!info_ptr.is_null());
            let info_str = CStr::from_ptr(info_ptr).to_str().unwrap();
            assert!(info_str.contains("\"record_count\":1"));
            gbars_string_free(info_ptr);

            let mut buf = GbarsBuffer {
                data: ptr::null_mut(),
                len: 0,
            };
            assert_eq!(gbars_archive_decompress_file(arch, 0, &mut buf), 0);
            let dec = slice::from_raw_parts(buf.data, buf.len);
            assert_eq!(dec, fs::read(&src).unwrap().as_slice());
            gbars_buffer_free(buf);

            let c_acc = CString::new("NC_045512").unwrap();
            let c_gff = CString::new("gff3").unwrap();
            let fetched = gbars_archive_fetch(arch, c_acc.as_ptr(), 1, 500, c_gff.as_ptr());
            assert!(!fetched.is_null());
            assert!(
                CStr::from_ptr(fetched)
                    .to_str()
                    .unwrap()
                    .contains("##gff-version 3")
            );
            gbars_string_free(fetched);

            gbars_archive_close(arch);

            // Also test from_bytes
            let raw_gbp = fs::read(&dst).unwrap();
            let mem_arch = gbars_archive_from_bytes(raw_gbp.as_ptr(), raw_gbp.len());
            assert!(!mem_arch.is_null());
            assert_eq!(gbars_archive_verify(mem_arch, 0), 0);
            gbars_archive_close(mem_arch);
        }
    }
}
