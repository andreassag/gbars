use gbars_core::container::reader::Archive;
use gbars_core::format::convert::ExporterRegistry;
use gbars_core::format::export::export_feature_json;
use gbars_core::query::QueryFilter;
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub struct WasmArchive {
    inner: Archive,
}

#[wasm_bindgen]
impl WasmArchive {
    #[wasm_bindgen(constructor)]
    pub fn from_bytes(bytes: &[u8]) -> Result<WasmArchive, String> {
        let inner = Archive::from_bytes(bytes.to_vec()).map_err(|e| e.to_string())?;
        Ok(Self { inner })
    }

    pub fn record_count(&self) -> usize {
        self.inner.record_count()
    }

    pub fn file_count(&self) -> usize {
        self.inner.manifest.files.len()
    }

    pub fn info_json(&self) -> String {
        let total_raw: u64 = self
            .inner
            .manifest
            .files
            .iter()
            .map(|f| f.original_size)
            .sum();
        serde_json::json!({
            "archive_size": self.inner.archive_size,
            "raw_size": total_raw,
            "file_count": self.inner.manifest.files.len(),
            "record_count": self.inner.record_count(),
            "block_count": self.inner.index.blocks.len(),
        })
        .to_string()
    }

    pub fn fetch(
        &self,
        accession: &str,
        start: Option<u64>,
        end: Option<u64>,
        format: Option<String>,
    ) -> Result<String, String> {
        let rec = self
            .inner
            .fetch(accession, start, end)
            .map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        if let Some(fmt) = format {
            let reg = ExporterRegistry::with_defaults();
            reg.export(&fmt, &rec, &mut out)
                .map_err(|e| e.to_string())?;
        } else {
            rec.write_original(&mut out);
        }
        Ok(String::from_utf8_lossy(&out).into_owned())
    }

    pub fn query_json(
        &self,
        feature: Option<String>,
        gene: Option<String>,
        product: Option<String>,
    ) -> Result<String, String> {
        let mut filter = QueryFilter::new();
        filter.feature_key = feature;
        filter.gene = gene;
        filter.product = product;
        let hits = self.inner.query(&filter).map_err(|e| e.to_string())?;
        let vals: Vec<_> = hits
            .iter()
            .map(|h| {
                let acc = h
                    .accession
                    .clone()
                    .unwrap_or_else(|| format!("record_{}", h.record_id));
                export_feature_json(&acc, &h.feature)
            })
            .collect();
        Ok(serde_json::Value::Array(vals).to_string())
    }

    pub fn decompress_file(&self, file_id: usize) -> Result<Vec<u8>, String> {
        self.inner
            .decompress_file(file_id)
            .map_err(|e| e.to_string())
    }

    pub fn verify(&self) -> Result<(), String> {
        self.inner.verify(0).map_err(|e| e.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gbars_core::container::writer::{CompressOptions, compress_files};
    use std::path::PathBuf;

    #[test]
    fn wasm_archive_native_smoke_and_errors() {
        assert!(WasmArchive::from_bytes(b"bad").is_err());

        let src = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap()
            .join("tests/fixtures/NC_045512.2.gb");
        let raw = std::fs::read(&src).unwrap();
        let (gbp, _) = compress_files(
            &[("cov2.gb".into(), raw.clone())],
            &CompressOptions::new().with_level(3),
        )
        .unwrap();

        let arch = WasmArchive::from_bytes(&gbp).unwrap();
        assert_eq!(arch.record_count(), 1);
        assert_eq!(arch.file_count(), 1);
        assert!(arch.info_json().contains("\"record_count\":1"));
        arch.verify().unwrap();
        assert_eq!(arch.decompress_file(0).unwrap(), raw);
        assert!(arch.decompress_file(99).is_err());

        let gff = arch
            .fetch("NC_045512", Some(1), Some(500), Some("gff3".into()))
            .unwrap();
        assert!(gff.contains("##gff-version 3"));
        let orig = arch.fetch("NC_045512", None, None, None).unwrap();
        assert!(orig.starts_with("LOCUS"));
        assert!(arch.fetch("MISSING", None, None, None).is_err());

        let q = arch
            .query_json(Some("CDS".into()), Some("S".into()), None)
            .unwrap();
        assert!(q.contains("\"key\":\"CDS\""));
    }
}
