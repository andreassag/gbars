use gbars_core::format::Record;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::io::{FlatFileFormat, split_records};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};
use tempfile::tempdir;

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_gbars")
}

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

fn run_gbars(args: &[&str]) -> Output {
    Command::new(bin()).args(args).output().unwrap()
}

fn run_gbars_with_stdin(args: &[&str], stdin_bytes: &[u8]) -> Output {
    let mut child = Command::new(bin())
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(stdin_bytes)
        .unwrap();
    child.wait_with_output().unwrap()
}

fn minimal_circular_gb(seq: &str, extra_features: &str) -> Vec<u8> {
    let mut gb = format!(
        "LOCUS       CIRC_PLASMID         {:>8} bp    DNA     circular BCT 01-JAN-2026\n\
         DEFINITION  Synthetic circular plasmid for CLI integration tests.\n\
         ACCESSION   CIRC0001\n\
         VERSION     CIRC0001.1\n\
         KEYWORDS    .\n\
         SOURCE      Escherichia coli\n\
         \x20 ORGANISM  Escherichia coli\n\
         \x20           Bacteria; Pseudomonadota.\n\
         FEATURES             Location/Qualifiers\n\
         \x20    source          1..{}\n\
         \x20                    /organism=\"Escherichia coli\"\n\
         \x20                    /mol_type=\"genomic DNA\"\n{}",
        seq.len(),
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
fn cli_roundtrip_sars_cov2_and_region_slice() {
    let dir = tempdir().unwrap();
    let src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let gbp = dir.path().join("cov2.gbp");
    let out = dir.path().join("cov2.out.gb");

    let st = Command::new(bin())
        .args([
            "compress",
            src.to_str().unwrap(),
            "-k",
            "-o",
            gbp.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success());

    let st = Command::new(bin())
        .args([
            "decompress",
            gbp.to_str().unwrap(),
            "--keep",
            "--output",
            out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success());
    assert_eq!(std::fs::read(&src).unwrap(), std::fs::read(&out).unwrap());

    // Region slice
    let view_out = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--region",
            "NC_045512:250-5000",
        ])
        .output()
        .unwrap();
    assert!(view_out.status.success());
    let sliced_rec = Record::parse(&view_out.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(sliced_rec.sequence_len(), 4751);
    let diags = validate_bytes("slice.gb", &view_out.stdout).unwrap();
    assert!(
        !diags.iter().any(|d| d.severity == Severity::Error),
        "slice validation errors: {diags:?}"
    );
}

#[test]
fn cli_genbank_to_embl_to_genbank_semantic_parity() {
    let dir = tempdir().unwrap();
    let src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let gbp = dir.path().join("cov2.gbp");

    assert!(
        Command::new(bin())
            .args([
                "compress",
                src.to_str().unwrap(),
                "-k",
                "-o",
                gbp.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );

    let embl_out = Command::new(bin())
        .args(["view", gbp.to_str().unwrap(), "--format", "embl"])
        .output()
        .unwrap();
    assert!(embl_out.status.success());

    // Compress the EMBL output and view back as GenBank
    let gbp2 = dir.path().join("cov2_embl.gbp");
    let mut child = Command::new(bin())
        .args(["compress", "-", "-o", gbp2.to_str().unwrap()])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    {
        use std::io::Write;
        child
            .stdin
            .as_mut()
            .unwrap()
            .write_all(&embl_out.stdout)
            .unwrap();
    }
    assert!(child.wait().unwrap().success());

    let gb2_out = Command::new(bin())
        .args(["view", gbp2.to_str().unwrap(), "--format", "genbank"])
        .output()
        .unwrap();
    assert!(gb2_out.status.success());

    let orig_rec = Record::parse(&std::fs::read(&src).unwrap(), FlatFileFormat::GenBank).unwrap();
    let rt_rec = Record::parse(&gb2_out.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(orig_rec.sequence_len(), rt_rec.sequence_len());
    assert_eq!(
        orig_rec.sequence.as_ref().unwrap().residues,
        rt_rec.sequence.as_ref().unwrap().residues
    );
    assert_eq!(orig_rec.features.len(), rt_rec.features.len());
    for (a, b) in orig_rec.features.iter().zip(rt_rec.features.iter()) {
        assert_eq!(a.key, b.key);
        assert_eq!(a.location, b.location);
    }
}

#[test]
fn cli_multifile_and_info_and_validate() {
    let dir = tempdir().unwrap();
    let f1 = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let f2 = repo_root().join("tests/fixtures/MN908947.3.embl");
    let gbp = dir.path().join("multi.gbp");
    let out_dir = dir.path().join("out_dir");

    assert!(
        Command::new(bin())
            .args([
                "compress",
                f1.to_str().unwrap(),
                f2.to_str().unwrap(),
                "--keep",
                "-o",
                gbp.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );

    let info_out = Command::new(bin())
        .args(["info", gbp.to_str().unwrap(), "--verbose"])
        .output()
        .unwrap();
    assert!(info_out.status.success());
    let info_str = String::from_utf8_lossy(&info_out.stdout);
    assert!(info_str.contains("Files: 2, Records: 2"));

    assert!(
        Command::new(bin())
            .args([
                "decompress",
                gbp.to_str().unwrap(),
                "-o",
                out_dir.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(
        std::fs::read(&f1).unwrap(),
        std::fs::read(out_dir.join("NC_045512.2.gb")).unwrap()
    );
    assert_eq!(
        std::fs::read(&f2).unwrap(),
        std::fs::read(out_dir.join("MN908947.3.embl")).unwrap()
    );

    // Validate valid file -> exit 0
    assert!(
        Command::new(bin())
            .args(["validate", f1.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    // Validate broken file -> exit 1
    let bad = dir.path().join("bad.gb");
    std::fs::write(&bad, b"NOT A GENBANK FILE\n").unwrap();
    assert!(
        !Command::new(bin())
            .args(["validate", bad.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
}

#[test]
fn cli_ecoli_roundtrip_and_rpob_query() {
    let ecoli = repo_root().join("tests/fixtures/large/NC_000913.3.gb");
    if !ecoli.exists() {
        eprintln!("[skip] NC_000913.3.gb not present");
        return;
    }
    let dir = tempdir().unwrap();
    let gbp = dir.path().join("ecoli.gbp");
    let dec = dir.path().join("ecoli.out.gb");

    assert!(
        Command::new(bin())
            .args([
                "compress",
                ecoli.to_str().unwrap(),
                "-k",
                "-o",
                gbp.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new(bin())
            .args([
                "decompress",
                gbp.to_str().unwrap(),
                "-k",
                "-o",
                dec.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(std::fs::read(&ecoli).unwrap(), std::fs::read(&dec).unwrap());

    // Query rpoB CDS + --fasta (nucleotide on >1Mbp external SeqChunk) & --fasta --translate
    let q_nt = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--feature",
            "CDS",
            "--gene",
            "rpoB",
            "--fasta",
        ])
        .output()
        .unwrap();
    assert!(q_nt.status.success());
    let fasta_nt = String::from_utf8_lossy(&q_nt.stdout);
    assert!(fasta_nt.starts_with(">NC_000913.3|CDS|"));
    assert!(fasta_nt.contains("atggtttact"));

    let q_out = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--feature",
            "CDS",
            "--gene",
            "rpoB",
            "--fasta",
            "--translate",
        ])
        .output()
        .unwrap();
    assert!(q_out.status.success());
    let fasta = String::from_utf8_lossy(&q_out.stdout);
    assert!(fasta.starts_with(">NC_000913.3|CDS|"));
    assert!(fasta.contains("MVYSYTEKKR"));

    // Region slice on >1Mbp chromosome (including crossing 1 Mbp SeqChunk boundary)
    let reg_out = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--region",
            "NC_000913:1000-5000",
        ])
        .output()
        .unwrap();
    assert!(reg_out.status.success());
    let sliced = Record::parse(&reg_out.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(sliced.sequence_len(), 4001);

    let cross_chunk = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--region",
            "NC_000913:999500-1000500",
        ])
        .output()
        .unwrap();
    assert!(cross_chunk.status.success());
    let cross_sliced = Record::parse(&cross_chunk.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(cross_sliced.sequence_len(), 1001);
}

#[test]
fn cli_completions_stdio_features_only_fasta_and_errors() {
    use std::io::Write;

    // 1. Shell completions
    for shell in ["bash", "zsh", "fish", "powershell"] {
        let out = Command::new(bin())
            .args(["completions", shell])
            .output()
            .unwrap();
        assert!(out.status.success(), "completions failed for {shell}");
        let s = String::from_utf8_lossy(&out.stdout);
        assert!(s.contains("gbars"), "missing gbars in {shell} completions");
    }

    // 2. Stdin-to-stdout compress -> decompress
    let src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let raw = std::fs::read(&src).unwrap();
    let mut comp = Command::new(bin())
        .args(["compress", "-", "-o", "-", "--level", "3"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    comp.stdin.as_mut().unwrap().write_all(&raw).unwrap();
    let comp_out = comp.wait_with_output().unwrap();
    assert!(comp_out.status.success());

    let mut decomp = Command::new(bin())
        .args(["decompress", "-", "-o", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    decomp
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&comp_out.stdout)
        .unwrap();
    let decomp_out = decomp.wait_with_output().unwrap();
    assert!(decomp_out.status.success());
    assert_eq!(decomp_out.stdout, raw);

    // 3. --features-only (GenBank & EMBL) and --fasta (nucleotide)
    let dir = tempdir().unwrap();
    let gbp = dir.path().join("cov2.gbp");
    std::fs::write(&gbp, &comp_out.stdout).unwrap();

    let feat_gb = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--feature",
            "CDS",
            "--gene",
            "S",
            "--features-only",
        ])
        .output()
        .unwrap();
    assert!(feat_gb.status.success());
    assert!(String::from_utf8_lossy(&feat_gb.stdout).contains("     CDS             "));

    let feat_embl = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--feature",
            "CDS",
            "--gene",
            "S",
            "--features-only",
            "--format",
            "embl",
        ])
        .output()
        .unwrap();
    assert!(feat_embl.status.success());
    assert!(String::from_utf8_lossy(&feat_embl.stdout).contains("FT   CDS             "));

    let fasta_nt = Command::new(bin())
        .args([
            "view",
            gbp.to_str().unwrap(),
            "--feature",
            "CDS",
            "--gene",
            "S",
            "--fasta",
        ])
        .output()
        .unwrap();
    assert!(fasta_nt.status.success());
    let fasta_s = String::from_utf8_lossy(&fasta_nt.stdout);
    assert!(fasta_s.starts_with(">NC_045512.2|CDS|"));
    assert!(fasta_s.contains("atgtttgttt"));

    // 4. Error exit codes
    assert!(
        !Command::new(bin())
            .args(["view", gbp.to_str().unwrap(), "--region", "BAD_SYNTAX"])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        !Command::new(bin())
            .args(["view", gbp.to_str().unwrap(), "--accession", "MISSING_ACC"])
            .status()
            .unwrap()
            .success()
    );
    let corrupt = dir.path().join("corrupt.gbp");
    std::fs::write(&corrupt, b"not a gbp archive").unwrap();
    assert!(
        !Command::new(bin())
            .args(["decompress", corrupt.to_str().unwrap(), "-o", "-"])
            .status()
            .unwrap()
            .success()
    );
    assert!(corrupt.exists());
}

#[test]
fn cli_default_output_and_keep_behavior() {
    use std::io::Write;

    let src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let raw = std::fs::read(&src).unwrap();
    let dir = tempdir().unwrap();

    // 1. Default compress without --output: creates .gbp and removes input
    let work_gb = dir.path().join("sample.gb");
    let expected_gbp = dir.path().join("sample.gbp");
    let expected_gb = dir.path().join("sample.gb");
    std::fs::copy(&src, &work_gb).unwrap();

    let st = Command::new(bin())
        .args(["compress", work_gb.to_str().unwrap()])
        .status()
        .unwrap();
    assert!(st.success());
    assert!(expected_gbp.exists(), "expected sample.gbp to be created");
    assert!(
        !work_gb.exists(),
        "expected sample.gb to be removed by default"
    );

    // 2. Default decompress without --output: restores original .gb suffix and removes .gbp
    let st = Command::new(bin())
        .args(["decompress", expected_gbp.to_str().unwrap()])
        .status()
        .unwrap();
    assert!(st.success());
    assert!(expected_gb.exists(), "expected sample.gb to be restored");
    assert!(
        !expected_gbp.exists(),
        "expected sample.gbp to be removed by default"
    );
    assert_eq!(std::fs::read(&expected_gb).unwrap(), raw);

    // 3. -k / --keep preserves inputs (both with default output and explicit -o / --output)
    let keep_gb = dir.path().join("keep_short.gb");
    let keep_gbp = dir.path().join("keep_short.gbp");
    let keep_gb_out = dir.path().join("keep_short_restored.gb");
    std::fs::copy(&src, &keep_gb).unwrap();

    assert!(
        Command::new(bin())
            .args(["compress", "-k", keep_gb.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(keep_gb.exists(), "-k should keep input file on compress");
    assert!(keep_gbp.exists());

    // Without -f, decompress refuses to overwrite existing keep_short.gb
    assert!(
        !Command::new(bin())
            .args(["decompress", "--keep", keep_gbp.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(keep_gbp.exists());

    // With -f, decompress overwrites keep_short.gb and keeps archive when --keep is set
    assert!(
        Command::new(bin())
            .args(["decompress", "--keep", "-f", keep_gbp.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        keep_gbp.exists(),
        "--keep should keep archive on decompress"
    );
    assert_eq!(std::fs::read(&keep_gb).unwrap(), raw);

    // Also test explicit -o with --keep
    assert!(
        Command::new(bin())
            .args([
                "decompress",
                "--keep",
                keep_gbp.to_str().unwrap(),
                "-o",
                keep_gb_out.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(keep_gbp.exists());
    assert_eq!(std::fs::read(&keep_gb_out).unwrap(), raw);

    // 4. Explicit --output without --keep removes input
    let custom_gb = dir.path().join("custom.gb");
    let custom_gbp = dir.path().join("custom_out.gbp");
    let custom_gbk = dir.path().join("custom_out.gbk");
    std::fs::copy(&src, &custom_gb).unwrap();

    assert!(
        Command::new(bin())
            .args([
                "compress",
                custom_gb.to_str().unwrap(),
                "--output",
                custom_gbp.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(!custom_gb.exists());
    assert!(custom_gbp.exists());

    assert!(
        Command::new(bin())
            .args([
                "decompress",
                custom_gbp.to_str().unwrap(),
                "-o",
                custom_gbk.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(!custom_gbp.exists());
    assert_eq!(std::fs::read(&custom_gbk).unwrap(), raw);

    // 5. Multi-file compress without --output compresses each independently (gzip/xz style)
    let m1 = dir.path().join("m1.gb");
    let m2 = dir.path().join("m2.gb");
    std::fs::copy(&src, &m1).unwrap();
    std::fs::copy(&src, &m2).unwrap();
    assert!(
        Command::new(bin())
            .args(["compress", "-k", m1.to_str().unwrap(), m2.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(dir.path().join("m1.gbp").exists() && dir.path().join("m2.gbp").exists());
    // Decompress both independently (with -f since m1.gb/m2.gb still exist)
    assert!(
        Command::new(bin())
            .args([
                "decompress",
                "-f",
                dir.path().join("m1.gbp").to_str().unwrap(),
                dir.path().join("m2.gbp").to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(std::fs::read(&m1).unwrap(), raw);
    assert_eq!(std::fs::read(&m2).unwrap(), raw);

    let multi_gbp = dir.path().join("multi.gbp");
    assert!(
        Command::new(bin())
            .args([
                "compress",
                m1.to_str().unwrap(),
                m2.to_str().unwrap(),
                "-o",
                multi_gbp.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(!m1.exists() && !m2.exists());
    assert!(
        !Command::new(bin())
            .args(["decompress", multi_gbp.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(multi_gbp.exists());

    // 6. Refusing same input/output path does not delete input
    let same_gbp = dir.path().join("same.gbp");
    std::fs::copy(&src, &same_gbp).unwrap();
    assert!(
        !Command::new(bin())
            .args([
                "compress",
                same_gbp.to_str().unwrap(),
                "-o",
                same_gbp.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(same_gbp.exists());

    // 7. Stdin-to-stdout without --output
    let mut comp = Command::new(bin())
        .args(["compress", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    comp.stdin.as_mut().unwrap().write_all(&raw).unwrap();
    let comp_out = comp.wait_with_output().unwrap();
    assert!(comp_out.status.success());

    let mut decomp = Command::new(bin())
        .args(["decompress", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    decomp
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&comp_out.stdout)
        .unwrap();
    let decomp_out = decomp.wait_with_output().unwrap();
    assert!(decomp_out.status.success());
    assert_eq!(decomp_out.stdout, raw);
}

#[test]
fn cli_m2_region_exports_json_merge_append_repack_and_uniprot() {
    let dir = tempdir().unwrap();
    let f1 = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let f2 = repo_root().join("tests/fixtures/edge/uniprot.dat");
    let gbp1 = dir.path().join("cov2.gbp");
    let gbp2 = dir.path().join("uniprot.gbp");

    assert!(
        Command::new(bin())
            .args([
                "compress",
                f1.to_str().unwrap(),
                "-k",
                "--train-dict",
                "-o",
                gbp1.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new(bin())
            .args([
                "compress",
                f2.to_str().unwrap(),
                "-k",
                "-o",
                gbp2.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );

    // Combined --region + --feature + --fasta + --translate
    let reg_feat = run_gbars(&[
        "view",
        gbp1.to_str().unwrap(),
        "--region",
        "NC_045512:21500-25500",
        "--feature",
        "CDS",
        "--fasta",
        "--translate",
    ]);
    assert!(reg_feat.status.success());
    assert!(String::from_utf8_lossy(&reg_feat.stdout).contains("MFVFLVLLPLVSSQ"));

    // Bio-format exports: gff3, gtf, bed, fasta, json, jsonl
    for (fmt, marker) in [
        ("gff3", "##gff-version 3"),
        ("gtf", "gene_id"),
        ("bed", "NC_045512.2\t"),
        ("fasta", ">NC_045512.2"),
        ("json", "\"accession\""),
        ("jsonl", "\"accession\""),
    ] {
        let out = run_gbars(&["view", gbp1.to_str().unwrap(), "--format", fmt]);
        assert!(out.status.success(), "export failed for {fmt}");
        assert!(
            String::from_utf8_lossy(&out.stdout).contains(marker),
            "missing {marker} in {fmt} output"
        );
    }

    // --json on info, test, validate
    assert!(
        String::from_utf8_lossy(&run_gbars(&["info", gbp1.to_str().unwrap(), "--json"]).stdout)
            .contains("\"compat_flags\"")
    );
    assert!(
        String::from_utf8_lossy(&run_gbars(&["test", gbp1.to_str().unwrap(), "--json"]).stdout)
            .contains("\"ok\": true")
    );
    assert!(
        String::from_utf8_lossy(&run_gbars(&["validate", f2.to_str().unwrap(), "--json"]).stdout)
            .starts_with('[')
    );

    // merge, append, repack
    let merged = dir.path().join("merged.gbp");
    assert!(
        Command::new(bin())
            .args([
                "merge",
                gbp1.to_str().unwrap(),
                gbp2.to_str().unwrap(),
                "-o",
                merged.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        run_gbars(&["test", merged.to_str().unwrap()])
            .status
            .success()
    );

    let repacked = dir.path().join("repacked.gbp");
    assert!(
        Command::new(bin())
            .args([
                "repack",
                merged.to_str().unwrap(),
                "-o",
                repacked.to_str().unwrap(),
                "-l",
                "3"
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        run_gbars(&["test", repacked.to_str().unwrap()])
            .status
            .success()
    );

    let f3 = repo_root().join("tests/fixtures/MN908947.3.embl");
    assert!(
        Command::new(bin())
            .args(["append", repacked.to_str().unwrap(), f3.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        run_gbars(&["test", repacked.to_str().unwrap()])
            .status
            .success()
    );
}

#[test]
fn cli_external_subcommand_plugin_dispatch() {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempdir().unwrap();
        let plugin = dir.path().join("gbars-hello");
        std::fs::write(&plugin, "#!/bin/sh\necho \"hello-plugin:$*\"\n").unwrap();
        let mut perms = std::fs::metadata(&plugin).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&plugin, perms).unwrap();

        let old_path = std::env::var("PATH").unwrap_or_default();
        let new_path = format!("{}:{old_path}", dir.path().display());
        let out = Command::new(bin())
            .args(["hello", "--arg", "123"])
            .env("PATH", new_path)
            .output()
            .unwrap();
        assert!(out.status.success());
        assert_eq!(
            String::from_utf8_lossy(&out.stdout).trim(),
            "hello-plugin:--arg 123"
        );
    }
}

#[test]
fn cli_help_version_and_arg_errors() {
    for flag in ["--help", "-h"] {
        let out = run_gbars(&[flag]);
        assert!(out.status.success(), "gbars {flag} failed");
        let stdout = String::from_utf8_lossy(&out.stdout);
        for sub in [
            "compress",
            "decompress",
            "view",
            "info",
            "validate",
            "completions",
        ] {
            assert!(stdout.contains(sub), "missing {sub} in gbars {flag}");
        }
    }

    for flag in ["--version", "-V"] {
        let out = run_gbars(&[flag]);
        assert!(out.status.success(), "gbars {flag} failed");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(stdout.contains("gbars"));
        assert!(stdout.contains(env!("CARGO_PKG_VERSION")));
    }

    for sub in [
        "compress",
        "decompress",
        "view",
        "info",
        "validate",
        "completions",
    ] {
        for help_flag in ["--help", "-h"] {
            let out = run_gbars(&[sub, help_flag]);
            assert!(out.status.success(), "{sub} {help_flag} failed");
            let stdout = String::from_utf8_lossy(&out.stdout);
            assert!(
                stdout.contains(sub),
                "missing subcommand name {sub} in {help_flag} output"
            );
        }
    }

    // Missing args, unknown flags, invalid subcommands, out-of-range levels, conflicting view flags
    let bad_invocations: &[&[&str]] = &[
        &[],
        &["bogus-subcommand"],
        &["--unknown-flag"],
        &["compress"],
        &["decompress"],
        &["view"],
        &["info"],
        &["validate"],
        &["completions"],
        &["view", "missing.gbp", "--unknown-flag"],
        &["compress", "missing.gb", "--bogus"],
        &["compress", "missing.gb", "-l", "0"],
        &["compress", "missing.gb", "--level", "23"],
        &["compress", "missing.gb", "-l", "--", "-1"],
        &[
            "view",
            "missing.gbp",
            "--region",
            "A:1-2",
            "--accession",
            "A",
        ],
        &[
            "view",
            "missing.gbp",
            "--gene",
            "S",
            "--features-only",
            "--fasta",
        ],
        &["view", "missing.gbp", "--gene", "S", "--translate"],
    ];
    for args in bad_invocations {
        let out = run_gbars(args);
        assert!(
            !out.status.success(),
            "expected failure for args {args:?}, got success"
        );
    }
}

#[test]
fn cli_compress_levels_edge_fixtures_and_gz() {
    let dir = tempdir().unwrap();
    let cov2_src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let cov2_raw = std::fs::read(&cov2_src).unwrap();
    let cov2_copy = dir.path().join("cov2_copy.gb");
    std::fs::copy(&cov2_src, &cov2_copy).unwrap();

    // 1. Compression levels: -l 1, default (19), --level 22
    let gbp_l1 = dir.path().join("l1.gbp");
    let gbp_def = dir.path().join("def.gbp");
    let gbp_l22 = dir.path().join("l22.gbp");

    assert!(
        run_gbars(&[
            "compress",
            cov2_copy.to_str().unwrap(),
            "-k",
            "-l",
            "1",
            "-o",
            gbp_l1.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(
        run_gbars(&[
            "compress",
            cov2_copy.to_str().unwrap(),
            "-k",
            "-o",
            gbp_def.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(
        run_gbars(&[
            "compress",
            cov2_copy.to_str().unwrap(),
            "--keep",
            "--level",
            "22",
            "--output",
            gbp_l22.to_str().unwrap(),
        ])
        .status
        .success()
    );

    let len_l1 = std::fs::metadata(&gbp_l1).unwrap().len();
    let len_def = std::fs::metadata(&gbp_def).unwrap().len();
    let len_l22 = std::fs::metadata(&gbp_l22).unwrap().len();
    assert!(
        len_l22 <= len_l1,
        "expected level 22 ({len_l22}) <= level 1 ({len_l1})"
    );
    assert!(
        len_def <= len_l1,
        "expected default level ({len_def}) <= level 1 ({len_l1})"
    );

    for (idx, gbp) in [&gbp_l1, &gbp_def, &gbp_l22].into_iter().enumerate() {
        let out_gb = dir.path().join(format!("dec_{idx}.gb"));
        assert!(
            run_gbars(&[
                "decompress",
                gbp.to_str().unwrap(),
                "-k",
                "-o",
                out_gb.to_str().unwrap(),
            ])
            .status
            .success()
        );
        assert_eq!(std::fs::read(&out_gb).unwrap(), cov2_raw);
    }

    // 2. Single-file decompression when -o points to an existing directory
    let single_out_dir = dir.path().join("single_dir");
    std::fs::create_dir_all(&single_out_dir).unwrap();
    assert!(
        run_gbars(&[
            "decompress",
            gbp_def.to_str().unwrap(),
            "-k",
            "-o",
            single_out_dir.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert_eq!(
        std::fs::read(single_out_dir.join("cov2_copy.gb")).unwrap(),
        cov2_raw
    );

    // 3. Edge-case fixtures in tests/fixtures/edge/ (copying into tempdir to protect fixtures)
    let edge_names = [
        "crlf.gb",
        "no_final_newline.gb",
        "non_utf8.gb",
        "odd_padding.gb",
        "con_record.gb",
        "preamble.gb",
        "iupac_case.gb",
        "multi_blank.gb",
        "protein.gp",
    ];
    for name in edge_names {
        let fixture = repo_root().join("tests/fixtures/edge").join(name);
        let expected = std::fs::read(&fixture).unwrap();
        let work_copy = dir.path().join(name);
        std::fs::copy(&fixture, &work_copy).unwrap();

        let gbp = dir.path().join(format!("{name}.gbp"));
        let dec = dir.path().join(format!("out_{name}"));

        let comp = run_gbars(&[
            "compress",
            work_copy.to_str().unwrap(),
            "-k",
            "-o",
            gbp.to_str().unwrap(),
        ]);
        assert!(
            comp.status.success(),
            "compress failed for {name}: {}",
            String::from_utf8_lossy(&comp.stderr)
        );
        assert!(fixture.exists(), "fixture {name} must never be deleted");

        let decomp = run_gbars(&[
            "decompress",
            gbp.to_str().unwrap(),
            "-k",
            "-o",
            dec.to_str().unwrap(),
        ]);
        assert!(
            decomp.status.success(),
            "decompress failed for {name}: {}",
            String::from_utf8_lossy(&decomp.stderr)
        );
        assert_eq!(
            std::fs::read(&dec).unwrap(),
            expected,
            "byte-for-byte mismatch for edge fixture {name}"
        );
    }

    // 4. Transparent .gb.gz ingestion + gzip_src=true in info + nested output parent dirs
    let gz_fixture = repo_root().join("tests/fixtures/edge/NC_045512.2.gb.gz");
    let gz_copy = dir.path().join("NC_045512.2.gb.gz");
    std::fs::copy(&gz_fixture, &gz_copy).unwrap();
    let gz_gbp = dir.path().join("from_gz.gbp");
    assert!(
        run_gbars(&[
            "compress",
            gz_copy.to_str().unwrap(),
            "-k",
            "-o",
            gz_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    let gz_info = run_gbars(&["info", gz_gbp.to_str().unwrap()]);
    assert!(gz_info.status.success());
    let gz_info_str = String::from_utf8_lossy(&gz_info.stdout);
    assert!(
        gz_info_str.contains("NC_045512.2.gb (genbank,"),
        "expected .gz suffix stripped in manifest: {gz_info_str}"
    );
    assert!(
        gz_info_str.contains("gzip_src=true"),
        "expected gzip_src=true in info: {gz_info_str}"
    );

    let nested_out = dir.path().join("nested/sub/dir/restored_from_gz.gb");
    assert!(
        run_gbars(&[
            "decompress",
            gz_gbp.to_str().unwrap(),
            "-k",
            "-o",
            nested_out.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert_eq!(std::fs::read(&nested_out).unwrap(), cov2_raw);

    // 5. Multi-file mixed GenBank + EMBL + protein archive into output directory
    let embl_src = repo_root().join("tests/fixtures/X56734.embl");
    let prot_src = repo_root().join("tests/fixtures/edge/protein.gp");
    let f1 = dir.path().join("f1_cov2.gb");
    let f2 = dir.path().join("f2_clover.embl");
    let f3 = dir.path().join("f3_prot.gp");
    std::fs::copy(&cov2_src, &f1).unwrap();
    std::fs::copy(&embl_src, &f2).unwrap();
    std::fs::copy(&prot_src, &f3).unwrap();

    let mixed_gbp = dir.path().join("mixed.gbp");
    assert!(
        run_gbars(&[
            "compress",
            f1.to_str().unwrap(),
            f2.to_str().unwrap(),
            f3.to_str().unwrap(),
            "-k",
            "-o",
            mixed_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    let mixed_info = run_gbars(&["info", mixed_gbp.to_str().unwrap()]);
    assert!(mixed_info.status.success());
    let mixed_info_s = String::from_utf8_lossy(&mixed_info.stdout);
    assert!(mixed_info_s.contains("Files: 3, Records: 3"));

    let mixed_out_dir = dir.path().join("mixed_out");
    assert!(
        run_gbars(&[
            "decompress",
            mixed_gbp.to_str().unwrap(),
            "-k",
            "-o",
            mixed_out_dir.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert_eq!(
        std::fs::read(mixed_out_dir.join("f1_cov2.gb")).unwrap(),
        cov2_raw
    );
    assert_eq!(
        std::fs::read(mixed_out_dir.join("f2_clover.embl")).unwrap(),
        std::fs::read(&embl_src).unwrap()
    );
    assert_eq!(
        std::fs::read(mixed_out_dir.join("f3_prot.gp")).unwrap(),
        std::fs::read(&prot_src).unwrap()
    );

    // 6. Multi-file decompress to stdout ('-o -') concatenates files and keeps archive even without -k
    let multi_stdout = run_gbars(&["decompress", mixed_gbp.to_str().unwrap(), "-o", "-"]);
    assert!(multi_stdout.status.success());
    let mut expected_concat = cov2_raw.clone();
    expected_concat.extend_from_slice(&std::fs::read(&embl_src).unwrap());
    expected_concat.extend_from_slice(&std::fs::read(&prot_src).unwrap());
    assert_eq!(multi_stdout.stdout, expected_concat);
    assert!(
        mixed_gbp.exists(),
        "decompress -o - must not delete input archive"
    );

    // Multi-file decompress into an existing regular file fails without deleting archive
    let existing_file = dir.path().join("already_a_file");
    std::fs::write(&existing_file, b"keep").unwrap();
    assert!(
        !run_gbars(&[
            "decompress",
            mixed_gbp.to_str().unwrap(),
            "-o",
            existing_file.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(mixed_gbp.exists());

    // 7. Default .gb.gz output path removes input unless -k; duplicate input paths deduplicated on removal
    let gz_default = dir.path().join("auto_gz.gb.gz");
    std::fs::copy(&gz_fixture, &gz_default).unwrap();
    assert!(
        run_gbars(&["compress", gz_default.to_str().unwrap()])
            .status
            .success()
    );
    assert!(!gz_default.exists());
    assert!(dir.path().join("auto_gz.gbp").exists());

    let dup_in = dir.path().join("dup_in.gb");
    let dup_gbp = dir.path().join("dup_in.gbp");
    std::fs::copy(&cov2_src, &dup_in).unwrap();
    assert!(
        run_gbars(&[
            "compress",
            dup_in.to_str().unwrap(),
            dup_in.to_str().unwrap(),
            "-o",
            dup_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(!dup_in.exists());

    // 8. Stdin compress with explicit -o stores stdin.gbk in manifest
    let stdin_gbp = dir.path().join("from_stdin.gbp");
    let comp_stdin = run_gbars_with_stdin(
        &["compress", "-", "-o", stdin_gbp.to_str().unwrap()],
        &cov2_raw,
    );
    assert!(comp_stdin.status.success());
    let stdin_out_dir = dir.path().join("stdin_dir");
    std::fs::create_dir_all(&stdin_out_dir).unwrap();
    assert!(
        run_gbars(&[
            "decompress",
            stdin_gbp.to_str().unwrap(),
            "-k",
            "-o",
            stdin_out_dir.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert_eq!(
        std::fs::read(stdin_out_dir.join("stdin.gbk")).unwrap(),
        cov2_raw
    );
}

#[test]
fn cli_info_and_custom_index_qualifiers() {
    let dir = tempdir().unwrap();
    let embl_src = repo_root().join("tests/fixtures/X56734.embl");
    let gbp = dir.path().join("custom_idx.gbp");

    let comp = run_gbars(&[
        "compress",
        embl_src.to_str().unwrap(),
        "-k",
        "--index-qualifier",
        "EC_number",
        "--index-qualifier",
        "note",
        "-o",
        gbp.to_str().unwrap(),
    ]);
    assert!(comp.status.success());

    // Non-verbose info
    let info_plain = run_gbars(&["info", gbp.to_str().unwrap()]);
    assert!(info_plain.status.success());
    let plain_s = String::from_utf8_lossy(&info_plain.stdout);
    assert!(plain_s.contains("Files: 1, Records: 1, Blocks:"));
    assert!(plain_s.contains("Fallbacks: features="));
    assert!(plain_s.contains("xxh3_128="));
    assert!(plain_s.contains("gzip_src=false"));
    assert!(!plain_s.contains("Indexed qualifiers:"));
    assert!(!plain_s.contains("Per-stream compressed breakdown:"));

    // Verbose info via --verbose and via stdin '-' with -v
    let info_verb = run_gbars(&["info", gbp.to_str().unwrap(), "--verbose"]);
    assert!(info_verb.status.success());
    let verb_s = String::from_utf8_lossy(&info_verb.stdout);
    assert!(verb_s.contains("Indexed qualifiers:"));
    assert!(verb_s.contains("EC_number"));
    assert!(verb_s.contains("note"));
    assert!(verb_s.contains("Per-stream compressed breakdown:"));
    assert!(verb_s.contains("headers"));
    assert!(verb_s.contains("seq_packed"));

    let gbp_bytes = std::fs::read(&gbp).unwrap();
    let info_stdin = run_gbars_with_stdin(&["info", "-", "-v"], &gbp_bytes);
    assert!(info_stdin.status.success());
    let stdin_s = String::from_utf8_lossy(&info_stdin.stdout);
    assert!(stdin_s.contains("Archive: -"));
    assert!(stdin_s.contains("Files: 1, Records: 1, Blocks:"));
    assert!(stdin_s.contains("Indexed qualifiers:"));
    assert!(stdin_s.contains("EC_number"));
    assert!(stdin_s.contains("Per-stream compressed breakdown:"));

    // Error cases: missing file & corrupt archive
    assert!(
        !run_gbars(&[
            "info",
            dir.path().join("does_not_exist.gbp").to_str().unwrap()
        ])
        .status
        .success()
    );
    let corrupt = dir.path().join("corrupt.gbp");
    std::fs::write(&corrupt, b"invalid archive payload").unwrap();
    assert!(
        !run_gbars(&["info", corrupt.to_str().unwrap()])
            .status
            .success()
    );

    // crlf=true, sequence fallback count, and empty 0-record archive in info
    let crlf_gbp = dir.path().join("crlf.gbp");
    assert!(
        run_gbars(&[
            "compress",
            repo_root()
                .join("tests/fixtures/edge/crlf.gb")
                .to_str()
                .unwrap(),
            "-k",
            "-o",
            crlf_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    let crlf_info = run_gbars(&["info", crlf_gbp.to_str().unwrap()]);
    assert!(crlf_info.status.success());
    assert!(String::from_utf8_lossy(&crlf_info.stdout).contains("crlf=true"));

    let odd_gbp = dir.path().join("odd.gbp");
    assert!(
        run_gbars(&[
            "compress",
            repo_root()
                .join("tests/fixtures/edge/odd_padding.gb")
                .to_str()
                .unwrap(),
            "-k",
            "-o",
            odd_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    let odd_info = run_gbars(&["info", odd_gbp.to_str().unwrap()]);
    assert!(odd_info.status.success());
    assert!(
        String::from_utf8_lossy(&odd_info.stdout)
            .contains("Fallbacks: features=0, sequence=1 (of 1 records)")
    );

    let empty_gbp = dir.path().join("empty.gbp");
    assert!(
        run_gbars_with_stdin(&["compress", "-", "-o", empty_gbp.to_str().unwrap()], b"")
            .status
            .success()
    );
    let empty_info = run_gbars(&["info", empty_gbp.to_str().unwrap()]);
    assert!(empty_info.status.success());
    assert!(
        String::from_utf8_lossy(&empty_info.stdout).contains("Files: 1, Records: 0, Blocks: 0")
    );
}

#[test]
fn cli_view_default_accession_and_region_modes() {
    let dir = tempdir().unwrap();
    let multi_src = repo_root().join("tests/fixtures/edge/multi_blank.gb");
    let multi_gbp = dir.path().join("multi.gbp");
    assert!(
        run_gbars(&[
            "compress",
            multi_src.to_str().unwrap(),
            "-k",
            "-o",
            multi_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );

    // 1. Default view (no filters) outputs all records in multi-record archive
    let view_all = run_gbars(&["view", multi_gbp.to_str().unwrap()]);
    assert!(view_all.status.success());
    let split = split_records(&view_all.stdout);
    assert_eq!(split.records.len(), 2);

    // 2. view from stdin '-'
    let multi_bytes = std::fs::read(&multi_gbp).unwrap();
    let view_stdin = run_gbars_with_stdin(&["view", "-"], &multi_bytes);
    assert!(view_stdin.status.success());
    assert_eq!(view_stdin.stdout, view_all.stdout);

    // 3. --accession by accession, accession.version, and locus name
    for query_acc in ["TEST0009B", "TEST0009B.1", "TEST_MULTI2"] {
        let out = run_gbars(&[
            "view",
            multi_gbp.to_str().unwrap(),
            "--accession",
            query_acc,
        ]);
        assert!(out.status.success(), "--accession {query_acc} failed");
        let rec = Record::parse(&out.stdout, FlatFileFormat::GenBank).unwrap();
        assert_eq!(rec.header.primary_accession().as_deref(), Some("TEST0009B"));
        assert!(!String::from_utf8_lossy(&out.stdout).contains("TEST0009A"));
    }

    let cov2_src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let cov2_gbp = dir.path().join("cov2.gbp");
    assert!(
        run_gbars(&[
            "compress",
            cov2_src.to_str().unwrap(),
            "-k",
            "-o",
            cov2_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    for query_acc in ["NC_045512", "NC_045512.2"] {
        let out = run_gbars(&["view", cov2_gbp.to_str().unwrap(), "--accession", query_acc]);
        assert!(out.status.success(), "--accession {query_acc} failed");
        let rec = Record::parse(&out.stdout, FlatFileFormat::GenBank).unwrap();
        assert_eq!(rec.sequence_len(), 29903);
    }

    // 4. --region on linear record with --format embl, and EMBL --region with --format genbank
    let reg_embl = run_gbars(&[
        "view",
        cov2_gbp.to_str().unwrap(),
        "--region",
        "NC_045512:250-5000",
        "--format",
        "embl",
    ]);
    assert!(reg_embl.status.success());
    let sliced_embl = Record::parse(&reg_embl.stdout, FlatFileFormat::Embl).unwrap();
    assert_eq!(sliced_embl.sequence_len(), 4751);
    assert_eq!(sliced_embl.header.embl_id().unwrap().topology, "linear");

    let clover_src = repo_root().join("tests/fixtures/X56734.embl");
    let clover_gbp = dir.path().join("clover.gbp");
    assert!(
        run_gbars(&[
            "compress",
            clover_src.to_str().unwrap(),
            "-k",
            "-o",
            clover_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    for acc in ["X56734", "X56734.1"] {
        let out = run_gbars(&["view", clover_gbp.to_str().unwrap(), "--accession", acc]);
        assert!(out.status.success(), "--accession {acc} failed on EMBL");
        let rec = Record::parse(&out.stdout, FlatFileFormat::Embl).unwrap();
        assert_eq!(rec.sequence_len(), 1859);
    }
    let embl_reg_gb = run_gbars(&[
        "view",
        clover_gbp.to_str().unwrap(),
        "--region",
        "X56734:14-100",
        "--format",
        "genbank",
    ]);
    assert!(embl_reg_gb.status.success());
    let sliced_gb = Record::parse(&embl_reg_gb.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(sliced_gb.sequence_len(), 87);

    // 5. Circular wrap-around --region (START > END)
    let circ_seq = "atggctagctagctagctag".repeat(6);
    assert_eq!(circ_seq.len(), 120);
    let circ_feats = "     gene            100..120\n\
                      \x20                    /gene=\"wrapA\"\n\
                      \x20    gene            1..20\n\
                      \x20                    /gene=\"wrapB\"\n\
                      \x20    misc_feature    50..70\n\
                      \x20                    /note=\"outside\"\n";
    let circ_gb = minimal_circular_gb(&circ_seq, circ_feats);
    let circ_gbp = dir.path().join("circ.gbp");
    let circ_comp = run_gbars_with_stdin(
        &["compress", "-", "-o", circ_gbp.to_str().unwrap()],
        &circ_gb,
    );
    assert!(circ_comp.status.success());

    let wrap_out = run_gbars(&[
        "view",
        circ_gbp.to_str().unwrap(),
        "--region",
        "CIRC0001:100-25",
    ]);
    assert!(wrap_out.status.success());
    let wrap_rec = Record::parse(&wrap_out.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(wrap_rec.sequence_len(), 46);
    assert_eq!(wrap_rec.header.locus().unwrap().topology, "linear");
    let wrap_text = String::from_utf8_lossy(&wrap_out.stdout);
    assert!(wrap_text.contains("wrapA"));
    assert!(wrap_text.contains("wrapB"));
    assert!(!wrap_text.contains("outside"));

    let wrap_embl = run_gbars(&[
        "view",
        circ_gbp.to_str().unwrap(),
        "--region",
        "CIRC_PLASMID:100-25",
        "--format",
        "embl",
    ]);
    assert!(wrap_embl.status.success());
    let wrap_embl_rec = Record::parse(&wrap_embl.stdout, FlatFileFormat::Embl).unwrap();
    assert_eq!(wrap_embl_rec.sequence_len(), 46);
    assert_eq!(wrap_embl_rec.header.embl_id().unwrap().topology, "linear");

    // 6. Reject START > END on linear record, out-of-bounds, 0-based, and invalid syntax
    for bad_reg in [
        "NC_045512:500-100",
        "NC_045512:1-999999",
        "NC_045512:0-10",
        "NC_045512",
        "NC_045512:100",
        "NC_045512:abc-def",
    ] {
        let out = run_gbars(&["view", cov2_gbp.to_str().unwrap(), "--region", bad_reg]);
        assert!(
            !out.status.success(),
            "expected error for --region {bad_reg}"
        );
    }
}

#[test]
fn cli_view_feature_and_qualifier_queries() {
    let dir = tempdir().unwrap();
    let cov2_src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let clover_src = repo_root().join("tests/fixtures/X56734.embl");
    let gbp = dir.path().join("combo.gbp");

    // Index custom EC_number while leaving 'note' and 'function' unindexed
    assert!(
        run_gbars(&[
            "compress",
            cov2_src.to_str().unwrap(),
            clover_src.to_str().unwrap(),
            "-k",
            "--index-qualifier",
            "EC_number",
            "-o",
            gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );

    // 1. --locus-tag
    let lt_out = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--locus-tag",
        "GU280_gp02",
        "--features-only",
    ]);
    assert!(lt_out.status.success());
    let lt_s = String::from_utf8_lossy(&lt_out.stdout);
    assert!(lt_s.contains("     gene            21563..25384"));
    assert!(lt_s.contains("     CDS             21563..25384"));

    // 2. --product (case-insensitive substring)
    let prod_out = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--product",
        "SURFACE GLYCOPROTEIN",
        "--fasta",
    ]);
    assert!(prod_out.status.success());
    let prod_s = String::from_utf8_lossy(&prod_out.stdout);
    assert!(prod_s.starts_with(">NC_045512.2|CDS|21563..25384\n"));

    // Check 70-column FASTA wrapping for both nucleotide and translated protein output
    let nt_lines: Vec<&str> = prod_s.lines().skip(1).collect();
    assert!(nt_lines.len() > 10);
    for line in &nt_lines[..nt_lines.len() - 1] {
        assert_eq!(line.len(), 70, "expected 70-col wrap, got {}", line.len());
    }
    assert!((1..=70).contains(&nt_lines.last().unwrap().len()));

    let prot_out = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--product",
        "surface glycoprotein",
        "--fasta",
        "--translate",
    ]);
    assert!(prot_out.status.success());
    let prot_s = String::from_utf8_lossy(&prot_out.stdout);
    assert!(prot_s.starts_with(">NC_045512.2|CDS|21563..25384\n"));
    let aa_lines: Vec<&str> = prot_s.lines().skip(1).collect();
    assert!(aa_lines.len() > 5);
    assert!(aa_lines[0].starts_with("MFVFLVLLPL"));
    for line in &aa_lines[..aa_lines.len() - 1] {
        assert_eq!(line.len(), 70);
    }

    // 3. Repeatable --qualifier: default indexed + custom indexed + unindexed block-scan fallback
    let idx_default_q = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--qualifier",
        "protein_id=YP_009724390.1",
        "--qualifier",
        "db_xref=GeneID:43740568",
        "--features-only",
    ]);
    assert!(idx_default_q.status.success());
    assert!(String::from_utf8_lossy(&idx_default_q.stdout).contains("/gene=\"S\""));

    let custom_idx_q = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--qualifier",
        "EC_number=3.2.1.21",
        "--fasta",
        "--translate",
    ]);
    assert!(custom_idx_q.status.success());
    let custom_s = String::from_utf8_lossy(&custom_idx_q.stdout);
    assert!(custom_s.starts_with(">X56734.1|CDS|14..1495\n"));
    assert!(custom_s.contains("MDFIVAIFAL"));

    // Unindexed qualifier ('note' on X56734 and 'function' on NC_045512) -> block scan fallback
    // Also check native EMBL --features-only (without --format) and explicit --format genbank
    let unindexed_q = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--qualifier",
        "note=non-cyanogenic",
        "--features-only",
    ]);
    assert!(unindexed_q.status.success());
    let unindexed_s = String::from_utf8_lossy(&unindexed_q.stdout);
    assert!(unindexed_s.contains("FT   CDS             14..1495"));
    assert!(unindexed_s.contains("/EC_number=\"3.2.1.21\""));

    let unindexed_q_gb = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--qualifier",
        "note=non-cyanogenic",
        "--features-only",
        "--format",
        "genbank",
    ]);
    assert!(unindexed_q_gb.status.success());
    assert!(
        String::from_utf8_lossy(&unindexed_q_gb.stdout).contains("     CDS             14..1495")
    );

    // Standalone --feature and standalone --gene filters
    let feat_only_key = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--feature",
        "stem_loop",
        "--features-only",
    ]);
    assert!(feat_only_key.status.success());
    assert!(String::from_utf8_lossy(&feat_only_key.stdout).contains("     stem_loop       "));

    let gene_only = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--gene",
        "S",
        "--features-only",
    ]);
    assert!(gene_only.status.success());
    assert!(String::from_utf8_lossy(&gene_only.stdout).contains("/gene=\"S\""));

    let unindexed_fn_q = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--accession",
        "NC_045512",
        "--feature",
        "stem_loop",
        "--qualifier",
        "function=Coronavirus frameshifting stimulation element stem-loop 1",
    ]);
    assert!(unindexed_fn_q.status.success());
    let fn_rec = Record::parse(&unindexed_fn_q.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(fn_rec.sequence_len(), 28);

    // 4. Combined filters + zero-match query
    let empty_q = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--accession",
        "X56734",
        "--gene",
        "S",
    ]);
    assert!(empty_q.status.success());
    assert!(empty_q.stdout.is_empty());

    // 5. Bidirectional --format conversion & stderr warnings
    let gb_to_embl = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--accession",
        "NC_045512",
        "--format",
        "embl",
    ]);
    assert!(gb_to_embl.status.success());
    let _ = Record::parse(&gb_to_embl.stdout, FlatFileFormat::Embl).unwrap();
    let gb_to_embl_err = String::from_utf8_lossy(&gb_to_embl.stderr);
    assert!(
        gb_to_embl_err.contains("warning:"),
        "expected conversion warning on stderr, got: {gb_to_embl_err}"
    );

    let embl_to_gb = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--accession",
        "X56734",
        "--format",
        "genbank",
    ]);
    assert!(embl_to_gb.status.success());
    let _ = Record::parse(&embl_to_gb.stdout, FlatFileFormat::GenBank).unwrap();
    let embl_to_gb_err = String::from_utf8_lossy(&embl_to_gb.stderr);
    assert!(
        embl_to_gb_err.contains("warning:") && embl_to_gb_err.contains("EMBL DR"),
        "expected EMBL DR warning on stderr, got: {embl_to_gb_err}"
    );

    // Same-format --format produces no conversion warnings
    let same_embl = run_gbars(&[
        "view",
        gbp.to_str().unwrap(),
        "--accession",
        "X56734",
        "--format",
        "embl",
    ]);
    assert!(same_embl.status.success());
    assert!(same_embl.stderr.is_empty());

    // 6. Invalid --qualifier syntax exits non-zero
    assert!(
        !run_gbars(&[
            "view",
            gbp.to_str().unwrap(),
            "--qualifier",
            "MISSING_EQUALS",
        ])
        .status
        .success()
    );

    // 7. Duplicate-accession multi-record archive slices the matched hit.record_id (not record 0)
    let dup1 = minimal_circular_gb(
        &"a".repeat(60),
        "     gene            1..20\n                     /gene=\"firstOnly\"\n",
    );
    let dup2 = minimal_circular_gb(
        &"c".repeat(60),
        "     gene            10..30\n                     /gene=\"secondOnly\"\n",
    );
    let mut dup_multi = dup1;
    dup_multi.extend_from_slice(&dup2);
    let dup_gbp = dir.path().join("dup_multi.gbp");
    assert!(
        run_gbars_with_stdin(
            &["compress", "-", "-o", dup_gbp.to_str().unwrap()],
            &dup_multi
        )
        .status
        .success()
    );
    let hit2 = run_gbars(&["view", dup_gbp.to_str().unwrap(), "--gene", "secondOnly"]);
    assert!(hit2.status.success());
    let hit2_rec = Record::parse(&hit2.stdout, FlatFileFormat::GenBank).unwrap();
    assert_eq!(hit2_rec.sequence.unwrap().residues, b"c".repeat(21));

    // 8. --fasta on a sequence-less CONTIG record exits non-zero cleanly
    let con_gbp = dir.path().join("con.gbp");
    assert!(
        run_gbars(&[
            "compress",
            repo_root()
                .join("tests/fixtures/edge/con_record.gb")
                .to_str()
                .unwrap(),
            "-k",
            "-o",
            con_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(
        !run_gbars(&[
            "view",
            con_gbp.to_str().unwrap(),
            "--feature",
            "source",
            "--fasta",
        ])
        .status
        .success()
    );
}

#[test]
fn cli_validate_formats_stdin_and_diagnostics() {
    let dir = tempdir().unwrap();
    let cov2_gb = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let cov2_embl = repo_root().join("tests/fixtures/MN908947.3.embl");
    let clover_embl = repo_root().join("tests/fixtures/X56734.embl");
    let cov2_gz = repo_root().join("tests/fixtures/edge/NC_045512.2.gb.gz");

    // 1. Single and multi-file valid GenBank, EMBL, and .gb.gz
    for path in [&cov2_gb, &cov2_embl, &clover_embl, &cov2_gz] {
        let out = run_gbars(&["validate", path.to_str().unwrap()]);
        assert!(
            out.status.success(),
            "validate failed for {}",
            path.display()
        );
    }
    let multi_valid = run_gbars(&[
        "validate",
        cov2_gb.to_str().unwrap(),
        cov2_embl.to_str().unwrap(),
        clover_embl.to_str().unwrap(),
        cov2_gz.to_str().unwrap(),
    ]);
    assert!(multi_valid.status.success());

    // 2. Validate via stdin '-' (GenBank, EMBL, and invalid)
    let gb_stdin = run_gbars_with_stdin(&["validate", "-"], &std::fs::read(&cov2_gb).unwrap());
    assert!(gb_stdin.status.success());

    let embl_stdin =
        run_gbars_with_stdin(&["validate", "-"], &std::fs::read(&clover_embl).unwrap());
    assert!(embl_stdin.status.success());

    let bad_stdin = run_gbars_with_stdin(&["validate", "-"], b"NOT A FLAT FILE\n");
    assert!(!bad_stdin.status.success());
    assert!(String::from_utf8_lossy(&bad_stdin.stdout).contains("[REC000]"));

    // 3. Malformed inputs & expected diagnostic rule IDs + mix of valid + invalid files
    let no_term = dir.path().join("no_term.gb");
    std::fs::write(
        &no_term,
        b"LOCUS       A                     10 bp    DNA     linear   BCT 01-JAN-2026\nORIGIN\n        1 acgtacgtac\n",
    )
    .unwrap();
    let no_term_out = run_gbars(&["validate", no_term.to_str().unwrap()]);
    assert!(!no_term_out.status.success());
    assert!(String::from_utf8_lossy(&no_term_out.stdout).contains("[REC001]"));

    let bad_locus = dir.path().join("bad_locus.gb");
    std::fs::write(&bad_locus, b"LOCUS       A\n//\n").unwrap();
    let bad_locus_out = run_gbars(&["validate", bad_locus.to_str().unwrap()]);
    assert!(!bad_locus_out.status.success());
    assert!(String::from_utf8_lossy(&bad_locus_out.stdout).contains("[GB002]"));

    let bad_gb = dir.path().join("bad_gb.gb");
    std::fs::write(
        &bad_gb,
        b"LOCUS       A                     999 bp    DNA     linear   BCT 2026-01-01\n\
          FEATURES             Location/Qualifiers\n\
          \x20    gene            1..2000\n\
          ORIGIN\n\
          \x20       1 acgtacgtac\n\
          //\n",
    )
    .unwrap();
    let bad_gb_out = run_gbars(&["validate", bad_gb.to_str().unwrap()]);
    assert!(!bad_gb_out.status.success());
    let bad_gb_s = String::from_utf8_lossy(&bad_gb_out.stdout);
    for rule in ["[GB003]", "[SEQ001]", "[FT005]", "[FT004]"] {
        assert!(bad_gb_s.contains(rule), "missing {rule} in {bad_gb_s}");
    }

    let bad_embl = dir.path().join("bad_embl.embl");
    std::fs::write(
        &bad_embl,
        format!(
            "ID   X12345; SV 1; bogus_topo; genomic DNA; STD; PRO; 10 BP.\n\
             DE   {}\n\
             SQ   Sequence 10 BP; 2 A; 3 C; 2 G; 3 T; 0 other;\n\
             \x20    acgtacgtac                                                         10\n\
             //\n",
            "y".repeat(85)
        ),
    )
    .unwrap();
    let bad_embl_out = run_gbars(&["validate", bad_embl.to_str().unwrap()]);
    assert!(!bad_embl_out.status.success());
    let bad_embl_s = String::from_utf8_lossy(&bad_embl_out.stdout);
    for rule in ["[EMBL001]", "[EMBL002]"] {
        assert!(bad_embl_s.contains(rule), "missing {rule} in {bad_embl_s}");
    }

    // Mix of valid + invalid exits 1 and prints diagnostics
    let mixed_val = run_gbars(&[
        "validate",
        cov2_gb.to_str().unwrap(),
        bad_embl.to_str().unwrap(),
    ]);
    assert!(!mixed_val.status.success());
    assert!(String::from_utf8_lossy(&mixed_val.stdout).contains("[EMBL002]"));

    // 4. Warnings-only file exits 0 while printing warning diagnostics
    let warn_only = dir.path().join("warn_only.gb");
    std::fs::write(
        &warn_only,
        format!(
            "LOCUS       A                     10 bp    DNA     linear   BCT 2026-01-01\n\
             DEFINITION  {}\n\
             FEATURES             Location/Qualifiers\n\
             \x20    bogus_key       1..10\n\
             \x20                    /pseudo=\"x\"\n\
             \x20                    /custom=\"ok\"\n\
             ORIGIN      \n\
             \x20       1 acgtacgtac\n\
             //\n",
            "w".repeat(80)
        ),
    )
    .unwrap();
    let warn_out = run_gbars(&["validate", warn_only.to_str().unwrap()]);
    assert!(warn_out.status.success(), "warnings-only must exit 0");
    let warn_s = String::from_utf8_lossy(&warn_out.stdout);
    for rule in [
        "[GB001]", "[GB003]", "[FT001]", "[FT002]", "[FT003]", "[FT004]",
    ] {
        assert!(warn_s.contains(rule), "missing warning {rule} in {warn_s}");
    }

    // 5. Valid edge fixtures and missing file error
    for edge in [
        "con_record.gb",
        "iupac_case.gb",
        "multi_blank.gb",
        "protein.gp",
    ] {
        let p = repo_root().join("tests/fixtures/edge").join(edge);
        assert!(
            run_gbars(&["validate", p.to_str().unwrap()])
                .status
                .success(),
            "validate failed for {edge}"
        );
    }
    assert!(
        !run_gbars(&[
            "validate",
            dir.path().join("nonexistent.gb").to_str().unwrap(),
        ])
        .status
        .success()
    );
}

#[test]
fn cli_completions_all_shells_and_errors() {
    for shell in ["bash", "zsh", "fish", "elvish", "powershell"] {
        let out = run_gbars(&["completions", shell]);
        assert!(out.status.success(), "completions failed for {shell}");
        let s = String::from_utf8_lossy(&out.stdout);
        assert!(s.contains("gbars"), "missing gbars in {shell} completions");
        assert!(!s.trim().is_empty());
    }

    let bad = run_gbars(&["completions", "nushell"]);
    assert!(!bad.status.success());
}

#[test]
fn cli_v020_suffix_rename_test_stdout_force_threads_noindex() {
    let dir = tempdir().unwrap();
    let gb_src = repo_root().join("tests/fixtures/NC_045512.2.gb");
    let embl_src = repo_root().join("tests/fixtures/MN908947.3.embl");
    let gz_src = repo_root().join("tests/fixtures/edge/NC_045512.2.gb.gz");
    let gb_raw = std::fs::read(&gb_src).unwrap();
    let embl_raw = std::fs::read(&embl_src).unwrap();

    // 1. Rename-safe suffix restoration: file1.gbk -> file1.gbp -> rename file2.gbp -> file2.gbk
    let f1 = dir.path().join("file1.gbk");
    std::fs::copy(&gb_src, &f1).unwrap();
    assert!(
        run_gbars(&["compress", f1.to_str().unwrap()])
            .status
            .success()
    );
    let f1_gbp = dir.path().join("file1.gbp");
    let f2_gbp = dir.path().join("file2.gbp");
    std::fs::rename(&f1_gbp, &f2_gbp).unwrap();
    assert!(
        run_gbars(&["decompress", f2_gbp.to_str().unwrap()])
            .status
            .success()
    );
    assert_eq!(std::fs::read(dir.path().join("file2.gbk")).unwrap(), gb_raw);

    // 2. EMBL restores .embl; numeric version dot NC_045512.2 appends .gbp and restores NC_045512.2
    let foo_embl = dir.path().join("foo.embl");
    std::fs::copy(&embl_src, &foo_embl).unwrap();
    let ver_only = dir.path().join("NC_045512.2");
    std::fs::copy(&gb_src, &ver_only).unwrap();
    let gz_copy = dir.path().join("virus.gb.gz");
    std::fs::copy(&gz_src, &gz_copy).unwrap();

    assert!(
        run_gbars(&[
            "compress",
            foo_embl.to_str().unwrap(),
            ver_only.to_str().unwrap(),
            gz_copy.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(dir.path().join("foo.gbp").exists());
    assert!(dir.path().join("NC_045512.2.gbp").exists());
    assert!(dir.path().join("virus.gbp").exists());

    assert!(
        run_gbars(&[
            "decompress",
            dir.path().join("foo.gbp").to_str().unwrap(),
            dir.path().join("NC_045512.2.gbp").to_str().unwrap(),
            dir.path().join("virus.gbp").to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert_eq!(std::fs::read(&foo_embl).unwrap(), embl_raw);
    assert_eq!(std::fs::read(&ver_only).unwrap(), gb_raw);
    assert_eq!(std::fs::read(dir.path().join("virus.gb")).unwrap(), gb_raw);

    // 3. -c/--stdout implies --keep, -T threads, and --no-index
    let c_gbp = dir.path().join("stdout_c.gbp");
    let comp_c = run_gbars(&[
        "compress",
        "-c",
        "-T",
        "2",
        "--no-index",
        foo_embl.to_str().unwrap(),
    ]);
    assert!(comp_c.status.success());
    assert!(foo_embl.exists(), "-c must imply --keep");
    std::fs::write(&c_gbp, &comp_c.stdout).unwrap();

    let info_ni = run_gbars(&["info", "-v", c_gbp.to_str().unwrap()]);
    assert!(info_ni.status.success());
    assert!(String::from_utf8_lossy(&info_ni.stdout).contains("Index mode: none"));

    let dec_c = run_gbars(&["decompress", "-c", "-T", "2", c_gbp.to_str().unwrap()]);
    assert!(dec_c.status.success());
    assert!(c_gbp.exists(), "-c on decompress must imply --keep");
    assert_eq!(dec_c.stdout, embl_raw);

    // 4. Overwrite guard + -f/--force override
    assert!(
        !run_gbars(&[
            "compress",
            foo_embl.to_str().unwrap(),
            "-o",
            c_gbp.to_str().unwrap()
        ])
        .status
        .success()
    );
    assert!(
        run_gbars(&[
            "compress",
            "-f",
            "-k",
            foo_embl.to_str().unwrap(),
            "-o",
            c_gbp.to_str().unwrap()
        ])
        .status
        .success()
    );

    // 5. `gbars test` passes on valid archive and fails on corrupted archive
    assert!(
        run_gbars(&["test", "-T", "2", c_gbp.to_str().unwrap()])
            .status
            .success()
    );
    let mut bad_bytes = std::fs::read(&c_gbp).unwrap();
    bad_bytes[24] ^= 0xFF;
    let bad_gbp = dir.path().join("corrupt_blk.gbp");
    std::fs::write(&bad_gbp, bad_bytes).unwrap();
    assert!(
        !run_gbars(&["test", bad_gbp.to_str().unwrap()])
            .status
            .success()
    );

    // DNA-LZ flags & file (-o) vs stdout (-c) byte-identical parity
    let src = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/NC_045512.2.gb");
    let lz_gbp = dir.path().join("lz.gbp");
    assert!(
        run_gbars(&[
            "compress",
            "-k",
            "-f",
            "--dna-codec",
            "lz",
            "--no-repeat-dict",
            src.to_str().unwrap(),
            "-o",
            lz_gbp.to_str().unwrap(),
        ])
        .status
        .success()
    );
    assert!(
        run_gbars(&["test", lz_gbp.to_str().unwrap()])
            .status
            .success()
    );

    let stdout_out = run_gbars(&[
        "compress",
        "-c",
        "--dna-codec",
        "lz",
        "--no-repeat-dict",
        src.to_str().unwrap(),
    ]);
    assert!(stdout_out.status.success());
    assert_eq!(std::fs::read(&lz_gbp).unwrap(), stdout_out.stdout);
}
