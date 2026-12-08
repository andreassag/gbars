#![no_main]

use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok((gbp, _)) = compress_files(
        &[("fuzz.gb".to_string(), data.to_vec())],
        &CompressOptions {
            level: 3,
            index_qualifiers: Vec::new(),
        },
    ) {
        let arch = Archive::from_bytes(gbp).expect("valid archive");
        let out = arch.decompress_file(0).expect("decompress");
        assert_eq!(out, data);
    }
});
