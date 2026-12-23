use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use gbars_core::error::GbarsError;
use gbars_core::format::Record;
use gbars_core::format::slice::slice_record;
use gbars_core::format::validate::validate_bytes;
use gbars_core::io::FlatFileFormat;
use gbars_core::query::QueryFilter;
use std::path::PathBuf;

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

fn minimal_gb(seq: &str, extra_features: &str, topology: &str) -> Vec<u8> {
    let mut gb = format!(
        "LOCUS       TESTREC              {:>8} bp    DNA     {:<8} BCT 01-JAN-2026\n\
         DEFINITION  Comprehensive test record.\n\
         ACCESSION   TEST0001\n\
         VERSION     TEST0001.1\n\
         KEYWORDS    .\n\
         SOURCE      Escherichia coli\n\
         \x20 ORGANISM  Escherichia coli\n\
         \x20           Bacteria; Pseudomonadota.\n\
         FEATURES             Location/Qualifiers\n\
         \x20    source          1..{}\n\
         \x20                    /organism=\"Escherichia coli\"\n\
         \x20                    /mol_type=\"genomic DNA\"\n{}",
        seq.len(),
        topology,
        seq.len(),
        extra_features
    );
    gb.push_str("ORIGIN      \n");
    for (i, chunk) in seq.as_bytes().chunks(60).enumerate() {
        gb.push_str(&format!("{:>9}", i * 60 + 1));
        for grp in chunk.chunks(10) {
            gb.push(' ');
            gb.push_str(std::str::from_utf8(grp).unwrap());
        }
        gb.push('\n');
    }
    gb.push_str("//\n");
    gb.into_bytes()
}

#[test]
fn archive_corruption_and_tamper_detection() {
    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_045512.2.gb")).unwrap();
    let (gbp, _) = compress_files(
        &[("NC_045512.2.gb".into(), raw)],
        &CompressOptions::default(),
    )
    .unwrap();

    // 1. Truncated archive (< 60 bytes)
    assert!(matches!(
        Archive::from_bytes(gbp[..32].to_vec()),
        Err(GbarsError::InvalidArchive(_))
    ));

    // 2. Bad header magic
    let mut bad_hdr = gbp.clone();
    bad_hdr[0..4].copy_from_slice(b"XXXX");
    assert!(matches!(
        Archive::from_bytes(bad_hdr),
        Err(GbarsError::InvalidArchive(_))
    ));

    // 3. Unsupported version
    let mut bad_ver = gbp.clone();
    bad_ver[4..6].copy_from_slice(&99u16.to_le_bytes());
    assert!(matches!(
        Archive::from_bytes(bad_ver),
        Err(GbarsError::InvalidArchive(_))
    ));

    // 4. Bad footer magic
    let mut bad_ftr = gbp.clone();
    let len = bad_ftr.len();
    bad_ftr[len - 4..len].copy_from_slice(b"XXXX");
    assert!(matches!(
        Archive::from_bytes(bad_ftr),
        Err(GbarsError::InvalidArchive(_))
    ));

    // 5. Bit-flip in compressed GBLK block payload
    let mut bad_blk = gbp.clone();
    bad_blk[40] ^= 0xFF;
    let arch = Archive::from_bytes(bad_blk).unwrap();
    assert!(arch.decompress_file(0).is_err());
}

#[test]
fn circular_origin_wrap_slicing() {
    // 120 bp circular plasmid: 100..120 + 1..25 = 46 bp
    let seq = "atggctagctagctagctag".repeat(6);
    assert_eq!(seq.len(), 120);
    let extra = "     gene            100..120\n\
                 \x20                    /gene=\"wrapA\"\n\
                 \x20    gene            1..20\n\
                 \x20                    /gene=\"wrapB\"\n\
                 \x20    misc_feature    50..70\n\
                 \x20                    /note=\"outside\"\n";
    let raw = minimal_gb(&seq, extra, "circular");
    let rec = Record::parse(&raw, FlatFileFormat::GenBank).unwrap();

    let sliced = slice_record(&rec, 100, 25).unwrap();
    assert_eq!(sliced.sequence_len(), 46);
    assert_eq!(
        sliced.header.locus().unwrap().topology,
        "linear",
        "sliced circular record must become linear"
    );
    let expected_seq = format!("{}{}", &seq[99..120], &seq[0..25]);
    assert_eq!(
        std::str::from_utf8(&sliced.sequence.unwrap().residues).unwrap(),
        expected_seq
    );
    let gene_names: Vec<_> = sliced
        .features
        .iter()
        .filter(|f| f.key == "gene")
        .filter_map(|f| f.qualifiers.iter().find(|q| q.name == "gene"))
        .filter_map(|q| q.value.as_deref())
        .collect();
    assert_eq!(gene_names, vec!["wrapA", "wrapB"]);

    // Linear record must reject start > end
    let lin_raw = minimal_gb(&seq, "", "linear");
    let lin_rec = Record::parse(&lin_raw, FlatFileFormat::GenBank).unwrap();
    assert!(slice_record(&lin_rec, 100, 25).is_err());
}

#[test]
fn multi_exon_slicing_and_translation_elision_variants() {
    // Test eukaryotic yeast chr I multi-exon CDS slicing
    let yeast_raw = std::fs::read(repo_root().join("tests/fixtures/NC_001133.9.gb")).unwrap();
    let yeast = Record::parse(&yeast_raw, FlatFileFormat::GenBank).unwrap();
    let multi_exon = yeast
        .features
        .iter()
        .find(|f| f.key == "CDS" && f.location.to_string().contains("join("))
        .expect("yeast multi-exon CDS");
    let (s, e) = multi_exon.location.span().unwrap();
    // Slice across the middle of the multi-exon CDS
    let mid = s + (e - s) / 2;
    let sliced = slice_record(&yeast, mid, e).unwrap();
    assert!(sliced.features.iter().any(|f| f.key == "CDS"));

    // Test translation substitution-diff elision (<= 8 diffs) + Pyl/Sec + IUPAC GGN
    // ATG (M) + GGN (G) + TAG (with transl_except Pyl -> O) + GCT (A) + TGA (Sec -> U) + TAA (*)
    // Computed: M G O A U; stored /translation="MXOAU" (1 substitution -> tag 1)
    let seq = "atggggtaggcttgataa";
    let extra = "     CDS             1..18\n\
                 \x20                    /transl_table=11\n\
                 \x20                    /transl_except=(pos:7..9,aa:Pyl)\n\
                 \x20                    /transl_except=(pos:13..15,aa:Sec)\n\
                 \x20                    /translation=\"MXOAU\"\n";
    let raw = minimal_gb(seq, extra, "linear");
    let (gbp, manifest) = compress_files(
        &[("tr_sub.gb".into(), raw.clone())],
        &CompressOptions::default(),
    )
    .unwrap();
    assert_eq!(manifest.fallbacks.feature_fallbacks, 0);
    let arch = Archive::from_bytes(gbp).unwrap();
    assert_eq!(arch.decompress_file(0).unwrap(), raw);
}

#[test]
fn validate_exercises_all_14_rules() {
    let assert_has_rule = |name: &str, bytes: &[u8], expected_rule: &str| {
        let diags = validate_bytes(name, bytes).unwrap();
        assert!(
            diags.iter().any(|d| d.rule_id == expected_rule),
            "expected rule {expected_rule} in {diags:?}"
        );
    };

    // REC000: no records
    assert_has_rule("empty.gb", b"hello world\n", "REC000");

    // REC001: missing '//'
    assert_has_rule(
        "noterm.gb",
        b"LOCUS       A 10 bp DNA linear BCT 01-JAN-2026\nORIGIN\n        1 acgtacgtac\n",
        "REC001",
    );

    // GB002: malformed LOCUS line
    assert_has_rule("bad_locus.gb", b"LOCUS       A\n//\n", "GB002");

    // GB001 + GB003 + SEQ001 + FT001 + FT002 + FT003 + FT004 + FT005
    let bad_gb = format!(
        "LOCUS       A                     999 bp    DNA     weird    BCT 2026-01-01\n\
         DEFINITION  {}\n\
         FEATURES             Location/Qualifiers\n\
         \x20    bogus_key       1..2000\n\
         \x20                    /pseudo=\"should_not_have_value\"\n\
         \x20                    /note=unquoted_note\n\
         \x20                    /custom_qual=\"ok\"\n\
         ORIGIN      \n\
         \x20       1 acgtacgtac\n\
         //\n",
        "x".repeat(80)
    );
    let gb_diags = validate_bytes("bad.gb", bad_gb.as_bytes()).unwrap();
    for rule in [
        "GB001", "GB003", "FT001", "FT002", "FT003", "FT004", "FT005", "SEQ001",
    ] {
        assert!(
            gb_diags.iter().any(|d| d.rule_id == rule),
            "missing rule {rule} in {gb_diags:?}"
        );
    }

    // EMBL001 + EMBL002 + SEQ002
    let bad_embl = format!(
        "ID   X12345; SV 1; bogus_topo; genomic DNA; STD; PRO; 10 BP.\n\
         DE   {}\n\
         SQ   Sequence 10 BP; 99 A; 0 C; 0 G; 0 T; 0 other;\n\
         \x20    acgtacgtac                                                         10\n\
         //\n",
        "y".repeat(85)
    );
    let embl_diags = validate_bytes("bad.embl", bad_embl.as_bytes()).unwrap();
    for rule in ["EMBL001", "EMBL002", "SEQ002"] {
        assert!(
            embl_diags.iter().any(|d| d.rule_id == rule),
            "missing rule {rule} in {embl_diags:?}"
        );
    }
}

#[test]
fn custom_index_qualifier_and_unindexed_scan() {
    let seq = "atggctagctagctagctag";
    let extra = "     CDS             1..20\n\
                 \x20                    /EC_number=\"2.7.7.6\"\n\
                 \x20                    /function=\"RNA synthesis\"\n";
    let raw = minimal_gb(seq, extra, "linear");
    let opts = CompressOptions::new()
        .with_level(3)
        .with_index_qualifiers(vec!["EC_number".into()]);
    let (gbp, _) = compress_files(&[("ec.gb".into(), raw)], &opts).unwrap();
    let arch = Archive::from_bytes(gbp).unwrap();

    assert!(
        arch.index
            .indexed_qualifiers
            .contains(&"EC_number".to_string())
    );

    // Indexed custom qualifier query
    let indexed_hits = arch
        .query(&QueryFilter::new().with_qualifier("EC_number", "2.7.7.6"))
        .unwrap();
    assert_eq!(indexed_hits.len(), 1);

    // Unindexed qualifier block-scan fallback
    let scan_hits = arch
        .query(&QueryFilter::new().with_qualifier("function", "RNA synthesis"))
        .unwrap();
    assert_eq!(scan_hits.len(), 1);
}

#[test]
fn query_preserves_tag1_substitution_translation() {
    // ATG (M) + GGN (G) + TAG (Pyl -> O) + GCT (A) + TGA (Sec -> U) + TAA (*)
    // Stored /translation="MXOAU" differs at index 1 (G -> X) => tag 1 (Substitutions)
    let seq = "atggggtaggcttgataa";
    let extra = "     CDS             1..18\n\
                 \x20                    /gene=\"subT\"\n\
                 \x20                    /transl_table=11\n\
                 \x20                    /transl_except=(pos:7..9,aa:Pyl)\n\
                 \x20                    /transl_except=(pos:13..15,aa:Sec)\n\
                 \x20                    /translation=\"MXOAU\"\n";
    let raw = minimal_gb(seq, extra, "linear");
    let (gbp, _) = compress_files(
        &[("sub.gb".into(), raw)],
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    let arch = Archive::from_bytes(gbp).unwrap();
    let hits = arch
        .query(&QueryFilter::new().with_feature_key("CDS").with_gene("subT"))
        .unwrap();
    assert_eq!(hits.len(), 1);
    let tr = hits[0]
        .feature
        .qualifiers
        .iter()
        .find(|q| q.name == "translation")
        .and_then(|q| q.value.as_deref());
    assert_eq!(tr, Some("MXOAU"));
}

#[test]
fn external_seqchunk_windowed_fetch_across_boundary() {
    // 1,100,000 bp circular genome spanning 2 SeqChunk blocks (1M + 100k)
    let total = 1_100_000usize;
    let mut seq = vec![b'a'; total];
    // Place a 12 bp CDS across the 1,000,000 bp boundary: 999,997..1,000,008 -> ATG GCT TGG TAA (MW)
    let motif = b"atggcttggtaa";
    seq[999_996..1_000_008].copy_from_slice(motif);
    let seq_str = std::str::from_utf8(&seq).unwrap();
    let extra = "     CDS             999997..1000008\n\
                 \x20                    /gene=\"spanB\"\n\
                 \x20                    /transl_table=11\n\
                 \x20                    /translation=\"MAW\"\n";
    let raw = minimal_gb(seq_str, extra, "circular");
    let (gbp, manifest) = compress_files(
        &[("big.gb".into(), raw.clone())],
        &CompressOptions::new().with_level(1).with_threads(2),
    )
    .unwrap();
    assert_eq!(manifest.fallbacks.feature_fallbacks, 0);
    assert_eq!(manifest.fallbacks.sequence_fallbacks, 0);

    let arch = Archive::from_bytes(gbp).unwrap();
    assert_eq!(arch.index.records[0].seq_chunks.len(), 2);

    // Windowed fetch across the 1M chunk boundary
    let sliced = arch
        .fetch("TEST0001", Some(999_990), Some(1_000_020))
        .unwrap();
    assert_eq!(sliced.sequence_len(), 31);
    let sres = std::str::from_utf8(&sliced.sequence.as_ref().unwrap().residues).unwrap();
    assert_eq!(&sres[7..19], "atggcttggtaa");
    // source feature must be clamped to 1..31
    let src_feat = sliced.features.iter().find(|f| f.key == "source").unwrap();
    assert_eq!(src_feat.location.span(), Some((1, 31)));

    // Verify full streaming checksum verification
    arch.verify(2).unwrap();
}

#[test]
fn tlv_extension_sections_flags_and_1rtt_prefetch() {
    use gbars_core::container::storage::{MemoryReader, RandomAccessReader};
    use gbars_core::container::writer::ArchiveWriter;
    use gbars_core::container::{HEADER_SIZE, TRAILER_SIZE, compat_flags, incompat_flags};
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct CountingReader {
        inner: MemoryReader,
        single_reads: AtomicUsize,
        multi_reads: AtomicUsize,
    }
    impl RandomAccessReader for CountingReader {
        fn len(&self) -> u64 {
            self.inner.len()
        }
        fn read_range(&self, offset: u64, len: u64) -> gbars_core::error::Result<Vec<u8>> {
            self.single_reads.fetch_add(1, Ordering::Relaxed);
            self.inner.read_range(offset, len)
        }
        fn read_ranges(&self, ranges: &[(u64, u64)]) -> gbars_core::error::Result<Vec<Vec<u8>>> {
            self.multi_reads.fetch_add(1, Ordering::Relaxed);
            self.inner.read_ranges(ranges)
        }
    }

    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_045512.2.gb")).unwrap();
    let mut gbp = Vec::new();
    let mut writer = ArchiveWriter::new(&mut gbp, CompressOptions::new().with_level(3)).unwrap();
    writer
        .add_file_reader(
            "cov2.gb".into(),
            Some("gb".into()),
            std::io::Cursor::new(raw.clone()),
        )
        .unwrap();
    writer
        .add_extension_section(0x8001, b"custom-addon-payload".to_vec(), true)
        .unwrap();
    writer.finish().unwrap();

    // 1. Extension section readable & compat_flags set, core decompression unaffected
    let counter = Arc::new(CountingReader {
        inner: MemoryReader::new(gbp.clone()),
        single_reads: AtomicUsize::new(0),
        multi_reads: AtomicUsize::new(0),
    });
    let arch = Archive::from_reader(counter.clone()).unwrap();
    // <= 64 KB archive opens in exactly 1 read_range call
    assert_eq!(counter.single_reads.load(Ordering::Relaxed), 1);
    assert_ne!(arch.compat_flags & compat_flags::HAS_EXTENSIONS, 0);
    assert_eq!(arch.extension_sections().len(), 1);
    assert_eq!(
        arch.read_extension_section(0x8001).unwrap().as_deref(),
        Some(b"custom-addon-payload".as_slice())
    );
    assert_eq!(arch.decompress_file(0).unwrap(), raw);

    // 2. Unknown incompat_flags in header fails fast with UnsupportedFeature
    let mut bad_incompat = gbp.clone();
    bad_incompat[12..16].copy_from_slice(&incompat_flags::BLOCK_ENCRYPTION_AEAD.to_le_bytes());
    let err = Archive::from_bytes(bad_incompat).err().unwrap();
    assert!(matches!(err, GbarsError::UnsupportedFeature { .. }));
    assert!(err.to_string().contains("BLOCK_ENCRYPTION_AEAD"));

    // 3. Corrupting SectionDirectory fails checksum
    let mut bad_dir = gbp.clone();
    let dir_off = u64::from_le_bytes(
        bad_dir[bad_dir.len() - TRAILER_SIZE..bad_dir.len() - TRAILER_SIZE + 8]
            .try_into()
            .unwrap(),
    ) as usize;
    bad_dir[dir_off] ^= 0xFF;
    assert!(Archive::from_bytes(bad_dir).is_err());

    // 4. Verify HEADER_SIZE constant
    assert_eq!(HEADER_SIZE, 16);
}

#[test]
fn extensible_validator_and_exporter_registry() {
    use gbars_core::format::convert::ExporterRegistry;
    use gbars_core::format::validate::{Diagnostic, Severity, ValidationRule, Validator};

    struct CustomRule;
    impl ValidationRule for CustomRule {
        fn name(&self) -> &str {
            "custom-test"
        }
        fn validate_record(
            &self,
            filename: &str,
            rec_line: usize,
            _rec: &Record,
            diags: &mut Vec<Diagnostic>,
        ) {
            diags.push(Diagnostic {
                file: filename.to_string(),
                line: rec_line,
                severity: Severity::Warning,
                rule_id: "CUST01",
                message: "custom rule triggered".into(),
                spec_ref: "internal",
            });
        }
    }

    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_045512.2.gb")).unwrap();
    let mut val = Validator::with_defaults();
    val.register(Box::new(CustomRule));
    let diags = val.validate_bytes("cov2.gb", &raw).unwrap();
    assert!(diags.iter().any(|d| d.rule_id == "CUST01"));

    let rec = Record::parse(&raw, FlatFileFormat::GenBank).unwrap();
    let reg = ExporterRegistry::with_defaults();
    assert!(reg.formats().contains(&"genbank"));
    assert!(reg.formats().contains(&"embl"));
    let mut out = Vec::new();
    let _warnings = reg.export("embl", &rec, &mut out).unwrap();
    assert!(out.starts_with(b"ID   NC_045512;"));
}

#[cfg(feature = "mmap")]
#[test]
fn mmap_archive_open_and_query() {
    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_045512.2.gb")).unwrap();
    let (gbp, _) =
        compress_files(&[("cov2.gb".into(), raw.clone())], &CompressOptions::new()).unwrap();
    let tmp = tempfile::NamedTempFile::new().unwrap();
    std::fs::write(tmp.path(), &gbp).unwrap();
    let arch = Archive::open_mmap(tmp.path()).unwrap();
    assert_eq!(arch.decompress_file(0).unwrap(), raw);
    let hits = arch
        .query(&QueryFilter::new().with_feature_key("CDS").with_gene("S"))
        .unwrap();
    assert_eq!(hits.len(), 1);
}

#[test]
fn crlf_preamble_gap_and_mixed_crlf_lf_roundtrip() {
    let mut mixed = Vec::new();
    mixed.extend_from_slice(b"Preamble line\r\n\r\n");
    mixed.extend_from_slice(
        b"LOCUS       REC1                  10 bp    DNA     linear   BCT 01-JAN-2026\r\n",
    );
    mixed.extend_from_slice(b"ORIGIN      \r\n");
    mixed.extend_from_slice(b"        1 acgtacgtac\r\n");
    mixed.extend_from_slice(b"//\r\n\r\n");
    mixed.extend_from_slice(
        b"LOCUS       REC2                  10 bp    DNA     linear   BCT 01-JAN-2026\n",
    );
    mixed.extend_from_slice(b"ORIGIN      \n");
    mixed.extend_from_slice(b"        1 tgcattgcaa\n");
    mixed.extend_from_slice(b"//\n");

    let (gbp, _) = compress_files(
        &[("mixed.gb".into(), mixed.clone())],
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    let arch = Archive::from_bytes(gbp).unwrap();
    assert_eq!(arch.decompress_file(0).unwrap(), mixed);
}

#[test]
fn filtered_gblk_stream_corruption_detected_by_query() {
    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_045512.2.gb")).unwrap();
    let (mut gbp, _) = compress_files(
        &[("cov2.gb".into(), raw)],
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    // Corrupt a byte inside the first GBLK payload (well past the 16-byte header)
    gbp[60] ^= 0xFF;
    let arch = Archive::from_bytes(gbp).unwrap();
    let res = arch.query(&QueryFilter::new().with_feature_key("CDS").with_gene("S"));
    assert!(res.is_err(), "filtered query must detect stream corruption");
}

#[test]
fn large_archive_1rtt_coalesced_prefetch() {
    use gbars_core::container::storage::{MemoryReader, RandomAccessReader};
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct CountingReader {
        inner: MemoryReader,
        single_reads: AtomicUsize,
        multi_reads: AtomicUsize,
    }
    impl RandomAccessReader for CountingReader {
        fn len(&self) -> u64 {
            self.inner.len()
        }
        fn read_range(&self, offset: u64, len: u64) -> gbars_core::error::Result<Vec<u8>> {
            self.single_reads.fetch_add(1, Ordering::Relaxed);
            self.inner.read_range(offset, len)
        }
        fn read_ranges(&self, ranges: &[(u64, u64)]) -> gbars_core::error::Result<Vec<Vec<u8>>> {
            self.multi_reads.fetch_add(1, Ordering::Relaxed);
            self.inner.read_ranges(ranges)
        }
    }

    let raw = std::fs::read(repo_root().join("tests/fixtures/NC_001133.9.gb")).unwrap();
    let (gbp, _) = compress_files(
        &[("yeast_chr1.gb".into(), raw)],
        &CompressOptions::new().with_level(1),
    )
    .unwrap();
    assert!(
        gbp.len() > 65_536,
        "expected archive > 64 KB, got {}",
        gbp.len()
    );

    let counter = Arc::new(CountingReader {
        inner: MemoryReader::new(gbp),
        single_reads: AtomicUsize::new(0),
        multi_reads: AtomicUsize::new(0),
    });
    let _arch = Archive::from_reader(counter.clone()).unwrap();
    assert_eq!(counter.multi_reads.load(Ordering::Relaxed), 1);
    assert_eq!(counter.single_reads.load(Ordering::Relaxed), 0);
}

#[test]
fn m2_zstd_dict_spatial_index_and_merge_append_repack() {
    use gbars_core::container::compat_flags;
    use gbars_core::container::ops::{append_to_archive, merge_archives, repack_archive};

    let dir = tempfile::tempdir().unwrap();
    let p1 = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let p2 = repo_root().join("tests/fixtures/edge/uniprot.dat");
    let p3 = repo_root().join("tests/fixtures/MN908947.3.embl");

    let raw1 = std::fs::read(&p1).unwrap();
    let raw2 = std::fs::read(&p2).unwrap();
    let raw3 = std::fs::read(&p3).unwrap();

    // 1. train_dict + SpatialIndex
    let (gbp1, _) = compress_files(
        &[("cov2.gb".into(), raw1.clone())],
        &CompressOptions::new().with_level(3).with_train_dict(true),
    )
    .unwrap();
    let arch1 = Archive::from_bytes(gbp1.clone()).unwrap();
    assert_ne!(arch1.compat_flags & compat_flags::HAS_SPATIAL_INDEX, 0);
    assert_eq!(arch1.decompress_file(0).unwrap(), raw1);

    // Region + prefix + regex + organism query
    let hits = arch1
        .query(
            &QueryFilter::new()
                .with_region(21500, 25500)
                .with_feature_key("CDS")
                .with_organism("coronavirus")
                .with_qualifier_prefix("gene", "S")
                .with_qualifier_regex("product", "surface.*protein"),
        )
        .unwrap();
    assert_eq!(hits.len(), 1);

    // 2. merge_archives, append_to_archive, repack_archive
    let a1_path = dir.path().join("a1.gbp");
    let a2_path = dir.path().join("a2.gbp");
    let merged_path = dir.path().join("merged.gbp");
    let repacked_path = dir.path().join("repacked.gbp");
    std::fs::write(&a1_path, &gbp1).unwrap();
    let (gbp2, _) = compress_files(
        &[("uniprot.dat".into(), raw2.clone())],
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    std::fs::write(&a2_path, &gbp2).unwrap();

    merge_archives(
        &[a1_path.as_path(), a2_path.as_path()],
        &merged_path,
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    append_to_archive(
        &merged_path,
        &[(p3.as_path(), None)],
        &merged_path,
        &CompressOptions::new().with_level(3),
    )
    .unwrap();
    repack_archive(
        &merged_path,
        &repacked_path,
        &CompressOptions::new().with_level(3),
    )
    .unwrap();

    let final_arch = Archive::open(&repacked_path).unwrap();
    final_arch.verify(0).unwrap();
    assert_eq!(final_arch.manifest.files.len(), 3);
    assert_eq!(final_arch.decompress_file(0).unwrap(), raw1);
    assert_eq!(final_arch.decompress_file(1).unwrap(), raw2);
    assert_eq!(final_arch.decompress_file(2).unwrap(), raw3);
}

#[test]
fn large_assemblies_streaming_roundtrip() {
    use gbars_core::container::writer::ArchiveWriter;
    use std::io::BufWriter;

    let large_dir = repo_root().join("tests/fixtures/large");
    let candidates = [
        "GCF_000146045.2_genomic.gbff",
        "GCF_014389245.2_genomic.gbff",
        "GCA_014389245.2_genomic.gbff",
        "GCF_000001405.40_genomic.gbff.gz",
    ];
    for name in candidates {
        let p = large_dir.join(name);
        if !p.exists() {
            eprintln!("[skip] {name} not present (run scripts/fetch_fixtures.sh)");
            continue;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_gbp = dir.path().join(format!("{name}.gbp"));
        {
            let f = std::fs::File::create(&out_gbp).unwrap();
            let bw = BufWriter::with_capacity(256 * 1024, f);
            let mut writer = ArchiveWriter::new(bw, CompressOptions::new().with_level(3)).unwrap();
            writer.add_file_path(&p, None).unwrap();
            writer.finish().unwrap();
        }
        let arch = Archive::open(&out_gbp).unwrap();
        arch.verify(0).unwrap();
        let rec0 = arch.record(0).unwrap();
        if let Some(acc) = rec0.header.primary_accession() {
            let end = rec0.sequence_len().clamp(1, 1000);
            let sliced = arch.fetch(&acc, Some(1), Some(end)).unwrap();
            assert_eq!(sliced.sequence_len(), end);
        }
    }
}

#[test]
fn dna_lz_repeat_dict_merge_append_repack_and_train_dict() {
    use gbars_core::codec::dna_lz::DnaCodecMode;
    use gbars_core::container::incompat_flags;
    use gbars_core::container::ops::{append_to_archive, merge_archives, repack_archive};
    use gbars_core::container::writer::{ArchiveWriter, CompressOptions};
    use gbars_core::io::extract_insdc_suffix;

    let tmp = tempfile::tempdir().unwrap();
    // Build repetitive 2.5 Mbp DNA so DNA-LZ beats 2-bit+zstd and sets DNA_LZ_CODEC
    let mut motif = Vec::with_capacity(10_000);
    for i in 0..10_000usize {
        motif.push(b"acgt"[((i * 1103515245 + 12345) >> 16) & 3]);
    }
    let mut seq1 = Vec::with_capacity(2_500_000);
    for k in 0..250usize {
        let mut copy = motif.clone();
        copy[(k * 37) % 10_000] = b"tgca"[k & 3];
        seq1.extend_from_slice(&copy);
    }
    let mut alt_seq = seq1[100_000..300_000].to_vec();
    alt_seq[50_000] = b't';
    alt_seq[120_000] = b'g';

    let make_gb = |acc: &str, s: &[u8]| -> Vec<u8> {
        let mut out = format!(
            "LOCUS       {acc}          {} bp    DNA     linear   CON 01-JAN-2026\n\
             DEFINITION  Synthetic test.\n\
             ACCESSION   {acc}\n\
             VERSION     {acc}.1\n\
             FEATURES             Location/Qualifiers\n\
             ORIGIN      \n",
            s.len()
        )
        .into_bytes();
        for (idx, chunk) in s.chunks(60).enumerate() {
            let pos = idx * 60 + 1;
            out.extend_from_slice(format!("{pos:>9}").as_bytes());
            for sub in chunk.chunks(10) {
                out.push(b' ');
                out.extend_from_slice(sub);
            }
            out.push(b'\n');
        }
        out.extend_from_slice(b"//\n");
        out
    };

    let f1 = tmp.path().join("pri.gb");
    let f2 = tmp.path().join("alt.gb");
    std::fs::write(&f1, make_gb("NC_SYNTH1", &seq1)).unwrap();
    std::fs::write(&f2, make_gb("NT_SYNTH2", &alt_seq)).unwrap();

    let gbp = tmp.path().join("dnalz.gbp");
    let opts = CompressOptions::new()
        .with_level(19)
        .with_dna_codec(DnaCodecMode::DnaLz)
        .with_repeat_dict(false);
    {
        let file = std::fs::File::create(&gbp).unwrap();
        let bw = std::io::BufWriter::new(file);
        let mut w = ArchiveWriter::new(bw, opts.clone()).unwrap();
        w.add_file_path(&f1, Some(extract_insdc_suffix("pri.gb")))
            .unwrap();
        w.add_file_path(&f2, Some(extract_insdc_suffix("alt.gb")))
            .unwrap();
        w.finish().unwrap();
    }

    // Verify file-backed and in-memory Vec<u8> output produce byte-identical archives
    let mut mem_buf = Vec::new();
    {
        let mut w = ArchiveWriter::new(&mut mem_buf, opts.clone()).unwrap();
        w.add_file_path(&f1, Some(extract_insdc_suffix("pri.gb")))
            .unwrap();
        w.add_file_path(&f2, Some(extract_insdc_suffix("alt.gb")))
            .unwrap();
        w.finish().unwrap();
    }
    assert_eq!(std::fs::read(&gbp).unwrap(), mem_buf);

    let arch = Archive::open(&gbp).unwrap();
    assert_ne!(arch.incompat_flags & incompat_flags::DNA_LZ_CODEC, 0);
    assert_eq!(arch.incompat_flags & !incompat_flags::SUPPORTED_MASK, 0);
    arch.verify(0).unwrap();
    let sliced = arch.fetch("NT_SYNTH2", Some(10_000), Some(20_000)).unwrap();
    assert_eq!(sliced.sequence_len(), 10_001);

    // Merge, append, and repack with train_dict=true
    let extra = tmp.path().join("extra.gb");
    std::fs::write(&extra, make_gb("NT_SYNTH3", &alt_seq[..50_000])).unwrap();
    let merged = tmp.path().join("merged.gbp");
    merge_archives(&[gbp.as_path(), gbp.as_path()], &merged, &opts).unwrap();
    Archive::open(&merged).unwrap().verify(0).unwrap();

    append_to_archive(
        &merged,
        &[(extra.as_path(), Some("gb".to_string()))],
        &merged,
        &opts,
    )
    .unwrap();
    Archive::open(&merged).unwrap().verify(0).unwrap();

    let repacked = tmp.path().join("repacked.gbp");
    let td_opts = CompressOptions::new().with_level(3).with_train_dict(true);
    repack_archive(&merged, &repacked, &td_opts).unwrap();
    let r_arch = Archive::open(&repacked).unwrap();
    assert_ne!(r_arch.incompat_flags & incompat_flags::ZSTD_DICT_STREAMS, 0);
    r_arch.verify(0).unwrap();
}
