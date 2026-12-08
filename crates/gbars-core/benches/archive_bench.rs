use criterion::{Criterion, criterion_group, criterion_main};
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use gbars_core::query::QueryFilter;
use std::hint::black_box;
use std::path::PathBuf;

fn fixture_bytes() -> Vec<u8> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .join("tests/fixtures/NC_045512.2.gb");
    std::fs::read(p).unwrap()
}

fn bench_gbars(c: &mut Criterion) {
    let raw = fixture_bytes();
    let (gbp, _) = compress_files(
        &[("NC_045512.2.gb".into(), raw.clone())],
        &CompressOptions::default(),
    )
    .unwrap();

    c.bench_function("compress_sars_cov2_l19", |b| {
        b.iter(|| {
            compress_files(
                black_box(&[("NC_045512.2.gb".into(), raw.clone())]),
                &CompressOptions::default(),
            )
            .unwrap()
        })
    });

    c.bench_function("decompress_sars_cov2", |b| {
        b.iter(|| {
            let arch = Archive::from_bytes(black_box(gbp.clone())).unwrap();
            arch.decompress_file(0).unwrap()
        })
    });

    let arch = Archive::from_bytes(gbp).unwrap();
    c.bench_function("fetch_region_1_5000", |b| {
        b.iter(|| {
            arch.fetch(black_box("NC_045512"), Some(1), Some(5000))
                .unwrap()
        })
    });
    c.bench_function("query_gene_S", |b| {
        let q = QueryFilter {
            feature_key: Some("CDS".into()),
            gene: Some("S".into()),
            ..Default::default()
        };
        b.iter(|| arch.query(black_box(&q)).unwrap())
    });
}

criterion_group!(benches, bench_gbars);
criterion_main!(benches);
