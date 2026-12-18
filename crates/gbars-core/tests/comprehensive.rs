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
    let opts = CompressOptions {
        level: 3,
        index_qualifiers: vec!["EC_number".into()],
        ..Default::default()
    };
    let (gbp, _) = compress_files(&[("ec.gb".into(), raw)], &opts).unwrap();
    let arch = Archive::from_bytes(gbp).unwrap();

    assert!(
        arch.index
            .indexed_qualifiers
            .contains(&"EC_number".to_string())
    );

    // Indexed custom qualifier query
    let indexed_hits = arch
        .query(&QueryFilter {
            qualifiers: vec![("EC_number".into(), "2.7.7.6".into())],
            ..Default::default()
        })
        .unwrap();
    assert_eq!(indexed_hits.len(), 1);

    // Unindexed qualifier block-scan fallback
    let scan_hits = arch
        .query(&QueryFilter {
            qualifiers: vec![("function".into(), "RNA synthesis".into())],
            ..Default::default()
        })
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
        &CompressOptions {
            level: 3,
            ..Default::default()
        },
    )
    .unwrap();
    let arch = Archive::from_bytes(gbp).unwrap();
    let hits = arch
        .query(&QueryFilter {
            feature_key: Some("CDS".into()),
            gene: Some("subT".into()),
            ..Default::default()
        })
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
        &CompressOptions {
            level: 1,
            threads: 2,
            ..Default::default()
        },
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
