pub mod codec;
pub mod container;
pub mod error;
pub mod format;
pub mod io;
pub mod query;

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub fn zstd_compress_bytes(data: &[u8], level: i32) -> error::Result<Vec<u8>> {
    zstd::bulk::compress(data, level)
        .map_err(|e| error::GbarsError::InvalidArchive(format!("zstd compress: {e}")))
}

pub fn zstd_decompress_bytes(data: &[u8], raw_len: usize) -> error::Result<Vec<u8>> {
    zstd::bulk::decompress(data, raw_len)
        .map_err(|e| error::GbarsError::InvalidArchive(format!("zstd decompress: {e}")))
}

#[cfg(test)]
mod tests {
    use crate::container::StreamId;
    use crate::container::reader::Archive;
    use crate::container::writer::{CompressOptions, compress_files};
    use crate::format::Record;
    use crate::io::{prepare_input, restore_original_bytes, split_records};
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;
    use std::path::PathBuf;

    fn repo_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap()
            .to_path_buf()
    }

    fn verify_fixture_roundtrip(path: &std::path::Path) -> (usize, usize, usize) {
        let raw = std::fs::read(path).expect("read fixture");
        let prep = prepare_input(&raw).expect("prepare_input");
        let split = split_records(&prep.normalized);

        let mut rebuilt = Vec::with_capacity(prep.normalized.len());
        rebuilt.extend_from_slice(split.preamble);

        let mut feat_fallbacks = 0usize;
        let mut seq_fallbacks = 0usize;

        for sr in &split.records {
            let rec = Record::parse(sr.raw, sr.format).expect("parse record");
            if rec.features_fallback.is_some() {
                feat_fallbacks += 1;
            }
            if let Some(seq) = &rec.sequence
                && seq.body_fallback.is_some()
            {
                seq_fallbacks += 1;
            }
            rec.write_original(&mut rebuilt);
            rebuilt.extend_from_slice(sr.gap_after);
        }

        let restored = restore_original_bytes(&rebuilt, prep.crlf);
        let expected = if prep.was_gzip {
            restore_original_bytes(&prep.normalized, prep.crlf)
        } else {
            raw
        };
        assert_eq!(
            restored,
            expected,
            "byte-for-byte mismatch on {}",
            path.display()
        );
        assert_eq!(xxhash_rust::xxh3::xxh3_128(&restored), prep.xxh3_128);
        (split.records.len(), feat_fallbacks, seq_fallbacks)
    }

    #[test]
    fn phase1_roundtrip_all_fixtures() {
        let root = repo_root();
        let small = [
            "tests/fixtures/NC_045512.2.gb",
            "tests/fixtures/MN908947.3.embl",
            "tests/fixtures/NC_001133.9.gb",
            "tests/fixtures/X56734.embl",
            "tests/fixtures/edge/con_record.gb",
            "tests/fixtures/edge/crlf.gb",
            "tests/fixtures/edge/iupac_case.gb",
            "tests/fixtures/edge/multi_blank.gb",
            "tests/fixtures/edge/no_final_newline.gb",
            "tests/fixtures/edge/non_utf8.gb",
            "tests/fixtures/edge/odd_padding.gb",
            "tests/fixtures/edge/preamble.gb",
            "tests/fixtures/edge/protein.gp",
            "tests/fixtures/edge/uniprot.dat",
            "tests/fixtures/edge/NC_045512.2.gb.gz",
        ];
        for rel in small {
            let p = root.join(rel);
            let (recs, ffb, sfb) = verify_fixture_roundtrip(&p);
            eprintln!("[fixture] {rel}: records={recs}, feat_fb={ffb}, seq_fb={sfb}");
        }

        let large = [
            "tests/fixtures/large/NC_000913.3.gb",
            "tests/fixtures/large/U00096.3.embl",
            "tests/fixtures/large/GCF_062107150.1_genomic.gbff",
        ];
        for rel in large {
            let p = root.join(rel);
            if !p.exists() {
                eprintln!("[skip] {rel} not found (run scripts/fetch_fixtures.sh)");
                continue;
            }
            let (recs, ffb, sfb) = verify_fixture_roundtrip(&p);
            eprintln!("[large] {rel}: records={recs}, feat_fb={ffb}, seq_fb={sfb}");
        }
    }

    fn gzip_6_size(data: &[u8]) -> usize {
        let mut enc = GzEncoder::new(Vec::new(), Compression::new(6));
        enc.write_all(data).unwrap();
        enc.finish().unwrap().len()
    }

    #[test]
    fn phase2_container_roundtrip_and_compression_gate() {
        let root = repo_root();
        let all_small = [
            "tests/fixtures/NC_045512.2.gb",
            "tests/fixtures/MN908947.3.embl",
            "tests/fixtures/NC_001133.9.gb",
            "tests/fixtures/X56734.embl",
            "tests/fixtures/edge/con_record.gb",
            "tests/fixtures/edge/crlf.gb",
            "tests/fixtures/edge/iupac_case.gb",
            "tests/fixtures/edge/multi_blank.gb",
            "tests/fixtures/edge/no_final_newline.gb",
            "tests/fixtures/edge/non_utf8.gb",
            "tests/fixtures/edge/odd_padding.gb",
            "tests/fixtures/edge/preamble.gb",
            "tests/fixtures/edge/protein.gp",
            "tests/fixtures/edge/uniprot.dat",
            "tests/fixtures/edge/NC_045512.2.gb.gz",
        ];

        for rel in all_small {
            let p = root.join(rel);
            let raw = std::fs::read(&p).unwrap();
            let expected = prepare_input(&raw).unwrap();
            let expected_bytes = if expected.was_gzip {
                restore_original_bytes(&expected.normalized, expected.crlf)
            } else {
                raw.clone()
            };

            let (gbp, manifest) =
                compress_files(&[(rel.to_string(), raw)], &CompressOptions::default()).unwrap();
            let arch = Archive::from_bytes(gbp.clone()).unwrap();
            let dec = arch.decompress_file(0).unwrap();
            assert_eq!(dec, expected_bytes, "container roundtrip failed on {rel}");

            let gz6 = gzip_6_size(&expected_bytes);
            eprintln!(
                "[gbp] {rel}: raw={} gz6={} gbp={} ({:.2}x vs raw, {:.2}x vs gz6) fb(f={},s={})",
                expected_bytes.len(),
                gz6,
                gbp.len(),
                expected_bytes.len() as f64 / gbp.len() as f64,
                gz6 as f64 / gbp.len() as f64,
                manifest.fallbacks.feature_fallbacks,
                manifest.fallbacks.sequence_fallbacks
            );
        }

        // Multi-file archive round-trip
        let f1 = std::fs::read(root.join("tests/fixtures/NC_045512.2.gb")).unwrap();
        let f2 = std::fs::read(root.join("tests/fixtures/MN908947.3.embl")).unwrap();
        let (multi_gbp, _) = compress_files(
            &[
                ("NC_045512.2.gb".into(), f1.clone()),
                ("MN908947.3.embl".into(), f2.clone()),
            ],
            &CompressOptions::default(),
        )
        .unwrap();
        let multi_arch = Archive::from_bytes(multi_gbp).unwrap();
        assert_eq!(multi_arch.decompress_file(0).unwrap(), f1);
        assert_eq!(multi_arch.decompress_file(1).unwrap(), f2);

        // Large fixtures + hard gate
        let large_gate = [
            ("tests/fixtures/large/NC_000913.3.gb", true),
            ("tests/fixtures/large/U00096.3.embl", false),
            ("tests/fixtures/large/GCF_062107150.1_genomic.gbff", true),
        ];
        for (rel, is_gate) in large_gate {
            let p = root.join(rel);
            if !p.exists() {
                eprintln!("[skip] {rel} not found");
                continue;
            }
            let raw = std::fs::read(&p).unwrap();
            let (gbp, manifest) = compress_files(
                &[(rel.to_string(), raw.clone())],
                &CompressOptions::default(),
            )
            .unwrap();
            let arch = Archive::from_bytes(gbp.clone()).unwrap();
            let dec = arch.decompress_file(0).unwrap();
            assert_eq!(dec, raw, "container roundtrip failed on {rel}");

            let gz6 = gzip_6_size(&raw);
            eprintln!(
                "[large-gbp] {rel}: raw={} gz6={} gbp={} ({:.2}x vs raw, {:.2}x vs gz6) fb(f={},s={})",
                raw.len(),
                gz6,
                gbp.len(),
                raw.len() as f64 / gbp.len() as f64,
                gz6 as f64 / gbp.len() as f64,
                manifest.fallbacks.feature_fallbacks,
                manifest.fallbacks.sequence_fallbacks
            );
            if rel.ends_with("NC_000913.3.gb") {
                eprintln!("  [E. coli NC_000913.3.gb per-stream breakdown]");
                for &(sid, r, c) in &manifest.stream_totals {
                    let name = StreamId::from_u8(sid).map(|s| s.name()).unwrap_or("?");
                    eprintln!("    {name:14}: raw={r:>9}  comp={c:>9}");
                }
            }
            if is_gate {
                assert!(
                    gbp.len() * 2 < gz6,
                    "compression gate failed on {rel}: gbp={} >= gz6/2={}",
                    gbp.len(),
                    gz6 / 2
                );
            }
        }
    }
}
