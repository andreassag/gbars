use gbars_core::codec::translate::{extract_spliced_dna, translate_feature};
use gbars_core::container::DEFAULT_ZSTD_LEVEL;
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use gbars_core::error::GbarsError;
use gbars_core::format::convert::convert_record;
use gbars_core::format::location::Strand;
use gbars_core::format::slice::slice_record;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::format::{Feature, Record};
use gbars_core::io::FlatFileFormat;
use gbars_core::query::QueryFilter;
use pyo3::exceptions::{PyIOError, PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

fn to_py_err(e: GbarsError) -> PyErr {
    match e {
        GbarsError::Io(ioe) => PyIOError::new_err(ioe.to_string()),
        GbarsError::NotFound(msg) => PyKeyError::new_err(msg),
        other => PyValueError::new_err(other.to_string()),
    }
}

#[pyclass(name = "Diagnostic", frozen)]
#[derive(Clone)]
struct PyDiagnostic {
    #[pyo3(get)]
    file: String,
    #[pyo3(get)]
    line: usize,
    #[pyo3(get)]
    severity: String,
    #[pyo3(get)]
    rule_id: String,
    #[pyo3(get)]
    message: String,
    #[pyo3(get)]
    spec_ref: String,
}

#[pymethods]
impl PyDiagnostic {
    fn __repr__(&self) -> String {
        format!(
            "Diagnostic(file={:?}, line={}, severity={:?}, rule_id={:?})",
            self.file, self.line, self.severity, self.rule_id
        )
    }

    fn __str__(&self) -> String {
        format!(
            "{}:{}: {} [{}] {} ({})",
            self.file, self.line, self.severity, self.rule_id, self.message, self.spec_ref
        )
    }
}

#[derive(Clone)]
enum FeatureSource {
    Record(Arc<Record>),
    Archive(Arc<Archive>, u32),
}

#[pyclass(name = "Feature")]
#[derive(Clone)]
struct PyFeature {
    inner: Feature,
    source: Option<FeatureSource>,
}

#[pymethods]
impl PyFeature {
    #[getter]
    fn key(&self) -> &str {
        &self.inner.key
    }

    #[getter]
    fn location(&self) -> String {
        self.inner.location.to_string()
    }

    #[getter]
    fn start(&self) -> Option<u64> {
        self.inner.location.span().map(|(s, _)| s)
    }

    #[getter]
    fn end(&self) -> Option<u64> {
        self.inner.location.span().map(|(_, e)| e)
    }

    #[getter]
    fn strand(&self) -> i8 {
        match self.inner.location.strand() {
            Strand::Plus => 1,
            Strand::Minus => -1,
            Strand::Mixed => 0,
        }
    }

    #[getter]
    fn qualifiers(&self) -> HashMap<String, Vec<Option<String>>> {
        let mut map: HashMap<String, Vec<Option<String>>> = HashMap::new();
        for q in &self.inner.qualifiers {
            map.entry(q.name.clone()).or_default().push(q.value.clone());
        }
        map
    }

    #[pyo3(signature = (record=None))]
    fn extract(&self, record: Option<&PyRecord>) -> PyResult<String> {
        if let Some(rec) = record {
            return extract_from_record(&self.inner, &rec.inner);
        }
        match &self.source {
            Some(FeatureSource::Record(rec)) => extract_from_record(&self.inner, rec),
            Some(FeatureSource::Archive(arch, rid)) => {
                let dna = arch
                    .extract_feature_dna(*rid, &self.inner)
                    .map_err(to_py_err)?;
                Ok(String::from_utf8_lossy(&dna).into_owned())
            }
            None => Err(PyValueError::new_err(
                "Feature has no bound Record or Archive; pass `record` explicitly",
            )),
        }
    }

    #[pyo3(signature = (record=None))]
    fn translate(&self, record: Option<&PyRecord>) -> PyResult<Option<String>> {
        if let Some(rec) = record {
            return Ok(translate_from_record(&self.inner, &rec.inner));
        }
        match &self.source {
            Some(FeatureSource::Record(rec)) => Ok(translate_from_record(&self.inner, rec)),
            Some(FeatureSource::Archive(arch, rid)) => arch
                .translate_feature_in_archive(*rid, &self.inner)
                .map_err(to_py_err),
            None => Err(PyValueError::new_err(
                "Feature has no bound Record or Archive; pass `record` explicitly",
            )),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "Feature(key={:?}, location={:?})",
            self.inner.key,
            self.inner.location.to_string()
        )
    }
}

fn extract_from_record(feat: &Feature, rec: &Record) -> PyResult<String> {
    let seq = rec
        .sequence
        .as_ref()
        .ok_or_else(|| PyValueError::new_err("record has no sequence"))?;
    let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
        let si = s as usize;
        let ei = e as usize;
        if si == 0 || ei < si || ei > seq.residues.len() {
            None
        } else {
            Some(seq.residues[si - 1..ei].to_vec())
        }
    };
    let dna = extract_spliced_dna(feat, &gs)
        .ok_or_else(|| PyValueError::new_err("cannot extract spliced DNA for feature"))?;
    Ok(String::from_utf8_lossy(&dna).into_owned())
}

fn translate_from_record(feat: &Feature, rec: &Record) -> Option<String> {
    if let Some(tr) = feat
        .qualifiers
        .iter()
        .find(|q| q.name == "translation")
        .and_then(|q| q.value.as_ref())
        .filter(|v| !v.is_empty())
    {
        return Some(tr.clone());
    }
    let seq = rec.sequence.as_ref()?;
    let gs = |s: u64, e: u64| -> Option<Vec<u8>> {
        let si = s as usize;
        let ei = e as usize;
        if si == 0 || ei < si || ei > seq.residues.len() {
            None
        } else {
            Some(seq.residues[si - 1..ei].to_vec())
        }
    };
    translate_feature(feat, &gs)
}

#[pyclass(name = "Record")]
#[derive(Clone)]
struct PyRecord {
    inner: Arc<Record>,
}

#[pymethods]
impl PyRecord {
    #[getter]
    fn accession(&self) -> Option<String> {
        self.inner.header.primary_accession()
    }

    #[getter]
    fn version(&self) -> Option<String> {
        self.inner.header.version()
    }

    #[getter]
    fn name(&self) -> Option<String> {
        self.inner
            .header
            .locus()
            .map(|l| l.name)
            .or_else(|| self.inner.header.embl_id().map(|id| id.accession))
    }

    #[getter]
    fn length(&self) -> u64 {
        self.inner.sequence_len()
    }

    #[getter]
    fn topology(&self) -> String {
        self.inner
            .header
            .locus()
            .map(|l| l.topology)
            .or_else(|| self.inner.header.embl_id().map(|id| id.topology))
            .unwrap_or_else(|| "linear".into())
    }

    #[getter]
    fn molecule_type(&self) -> String {
        self.inner
            .header
            .locus()
            .map(|l| l.mol_type)
            .or_else(|| self.inner.header.embl_id().map(|id| id.mol_type))
            .unwrap_or_default()
    }

    #[getter]
    fn definition(&self) -> Option<String> {
        self.inner.header.definition()
    }

    #[getter]
    fn organism(&self) -> Option<String> {
        self.inner.header.organism()
    }

    #[getter]
    fn taxonomy(&self) -> Vec<String> {
        self.inner.header.taxonomy()
    }

    #[getter]
    fn format(&self) -> &str {
        self.inner.format.as_str()
    }

    #[getter]
    fn sequence(&self) -> String {
        self.inner
            .sequence
            .as_ref()
            .map(|s| String::from_utf8_lossy(&s.residues).into_owned())
            .unwrap_or_default()
    }

    #[getter]
    fn features(&self) -> Vec<PyFeature> {
        self.inner
            .features
            .iter()
            .map(|f| PyFeature {
                inner: f.clone(),
                source: Some(FeatureSource::Record(Arc::clone(&self.inner))),
            })
            .collect()
    }

    fn to_genbank(&self) -> String {
        let mut buf = Vec::new();
        if self.inner.format == FlatFileFormat::GenBank {
            self.inner.write_original(&mut buf);
        } else {
            let (converted, _) = convert_record(&self.inner, FlatFileFormat::GenBank);
            converted.write_canonical(FlatFileFormat::GenBank, &mut buf);
        }
        String::from_utf8_lossy(&buf).into_owned()
    }

    fn to_embl(&self) -> String {
        let mut buf = Vec::new();
        if self.inner.format == FlatFileFormat::Embl {
            self.inner.write_original(&mut buf);
        } else {
            let (converted, _) = convert_record(&self.inner, FlatFileFormat::Embl);
            converted.write_canonical(FlatFileFormat::Embl, &mut buf);
        }
        String::from_utf8_lossy(&buf).into_owned()
    }

    fn slice(&self, start: u64, end: u64) -> PyResult<PyRecord> {
        let sliced = slice_record(&self.inner, start, end).map_err(to_py_err)?;
        Ok(PyRecord {
            inner: Arc::new(sliced),
        })
    }

    fn to_biopython(slf: PyRef<'_, Self>, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let helper = py.import("gbars._biopython")?;
        let obj = helper.call_method1("to_seqrecord", (slf,))?;
        Ok(obj.unbind())
    }

    fn __repr__(&self) -> String {
        format!(
            "Record(accession={:?}, length={}, features={})",
            self.accession(),
            self.length(),
            self.inner.features.len()
        )
    }
}

#[pyclass(name = "RecordIter")]
struct PyRecordIter {
    archive: Arc<Archive>,
    next_id: u32,
}

#[pymethods]
impl PyRecordIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(mut slf: PyRefMut<'_, Self>, py: Python<'_>) -> PyResult<Option<PyRecord>> {
        if (slf.next_id as usize) >= slf.archive.record_count() {
            return Ok(None);
        }
        let id = slf.next_id;
        slf.next_id += 1;
        let arch = Arc::clone(&slf.archive);
        let rec = py.detach(move || arch.record(id)).map_err(to_py_err)?;
        Ok(Some(PyRecord {
            inner: Arc::new(rec),
        }))
    }
}

#[pyclass(name = "_Archive")]
struct PyArchive {
    inner: Mutex<Option<Arc<Archive>>>,
}

impl PyArchive {
    fn get_archive(&self) -> PyResult<Arc<Archive>> {
        let guard = self
            .inner
            .lock()
            .map_err(|_| PyValueError::new_err("archive lock poisoned"))?;
        guard
            .as_ref()
            .cloned()
            .ok_or_else(|| PyValueError::new_err("Archive is closed"))
    }
}

#[pymethods]
impl PyArchive {
    #[new]
    fn open(path: &str) -> PyResult<Self> {
        let arch = Archive::open(path).map_err(to_py_err)?;
        Ok(Self {
            inner: Mutex::new(Some(Arc::new(arch))),
        })
    }

    fn close(&self) -> PyResult<()> {
        let mut guard = self
            .inner
            .lock()
            .map_err(|_| PyValueError::new_err("archive lock poisoned"))?;
        *guard = None;
        Ok(())
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    #[pyo3(signature = (_exc_type=None, _exc_val=None, _exc_tb=None))]
    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        self.close()?;
        Ok(false)
    }

    fn __len__(&self) -> PyResult<usize> {
        Ok(self.get_archive()?.record_count())
    }

    fn records(&self) -> PyResult<PyRecordIter> {
        Ok(PyRecordIter {
            archive: self.get_archive()?,
            next_id: 0,
        })
    }

    #[pyo3(signature = (accession, start=None, end=None))]
    fn fetch(
        &self,
        py: Python<'_>,
        accession: &str,
        start: Option<u64>,
        end: Option<u64>,
    ) -> PyResult<PyRecord> {
        let arch = self.get_archive()?;
        let acc = accession.to_string();
        let rec = py
            .detach(move || arch.fetch(&acc, start, end))
            .map_err(to_py_err)?;
        Ok(PyRecord {
            inner: Arc::new(rec),
        })
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (accession=None, feature=None, gene=None, locus_tag=None, product=None, qualifiers=None))]
    fn query_features(
        &self,
        py: Python<'_>,
        accession: Option<String>,
        feature: Option<String>,
        gene: Option<String>,
        locus_tag: Option<String>,
        product: Option<String>,
        qualifiers: Option<Vec<(String, String)>>,
    ) -> PyResult<Vec<PyFeature>> {
        let arch = self.get_archive()?;
        let filter = QueryFilter {
            accession,
            feature_key: feature,
            gene,
            locus_tag,
            product,
            qualifiers: qualifiers.unwrap_or_default(),
        };
        let arch_clone = Arc::clone(&arch);
        let hits = py
            .detach(move || arch_clone.query(&filter))
            .map_err(to_py_err)?;
        Ok(hits
            .into_iter()
            .map(|h| PyFeature {
                inner: h.feature,
                source: Some(FeatureSource::Archive(Arc::clone(&arch), h.record_id)),
            })
            .collect())
    }

    fn info<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let arch = self.get_archive()?;
        let total_raw: u64 = arch.manifest.files.iter().map(|f| f.original_size).sum();
        let ratio = if arch.archive_size > 0 {
            total_raw as f64 / arch.archive_size as f64
        } else {
            0.0
        };
        let d = PyDict::new(py);
        d.set_item("archive_size", arch.archive_size)?;
        d.set_item("raw_size", total_raw)?;
        d.set_item("ratio", ratio)?;
        d.set_item("file_count", arch.manifest.files.len())?;
        d.set_item("record_count", arch.record_count())?;
        d.set_item("block_count", arch.index.blocks.len())?;
        d.set_item("indexed_qualifiers", arch.index.indexed_qualifiers.clone())?;
        let fb = PyDict::new(py);
        fb.set_item("header", arch.manifest.fallbacks.header_fallbacks)?;
        fb.set_item("features", arch.manifest.fallbacks.feature_fallbacks)?;
        fb.set_item("sequence", arch.manifest.fallbacks.sequence_fallbacks)?;
        d.set_item("fallbacks", fb)?;
        Ok(d)
    }
}

#[pyfunction]
#[pyo3(signature = (inputs, dst, level=DEFAULT_ZSTD_LEVEL, index_qualifiers=None))]
fn compress_archive(
    py: Python<'_>,
    inputs: Vec<String>,
    dst: String,
    level: i32,
    index_qualifiers: Option<Vec<String>>,
) -> PyResult<()> {
    py.detach(move || {
        let mut pairs = Vec::with_capacity(inputs.len());
        for p in &inputs {
            let data = fs::read(p)?;
            let name = Path::new(p)
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| p.clone());
            pairs.push((name, data));
        }
        let opts = CompressOptions {
            level,
            index_qualifiers: index_qualifiers.unwrap_or_default(),
        };
        let (bytes, _) = compress_files(&pairs, &opts).map_err(to_py_err)?;
        fs::write(&dst, &bytes)?;
        Ok(())
    })
}

#[pyfunction]
fn decompress_archive(py: Python<'_>, src: String, dst: String) -> PyResult<()> {
    py.detach(move || {
        let arch = Archive::open(&src).map_err(to_py_err)?;
        let nfiles = arch.manifest.files.len();
        if nfiles == 1 && !Path::new(&dst).is_dir() {
            let data = arch.decompress_file(0).map_err(to_py_err)?;
            if let Some(parent) = Path::new(&dst).parent()
                && !parent.as_os_str().is_empty()
            {
                fs::create_dir_all(parent)?;
            }
            fs::write(&dst, &data)?;
        } else {
            let out_dir = PathBuf::from(&dst);
            fs::create_dir_all(&out_dir)?;
            for (fid, f) in arch.manifest.files.iter().enumerate() {
                let data = arch.decompress_file(fid).map_err(to_py_err)?;
                let safe_name = Path::new(&f.filename)
                    .file_name()
                    .unwrap_or_else(|| std::ffi::OsStr::new("record.gbk"));
                fs::write(out_dir.join(safe_name), &data)?;
            }
        }
        Ok(())
    })
}

#[pyfunction]
fn validate_file(path: &str) -> PyResult<Vec<PyDiagnostic>> {
    let raw = fs::read(path)?;
    let diags = validate_bytes(path, &raw).map_err(to_py_err)?;
    Ok(diags
        .into_iter()
        .map(|d| PyDiagnostic {
            file: d.file,
            line: d.line,
            severity: match d.severity {
                Severity::Error => "error".into(),
                Severity::Warning => "warning".into(),
            },
            rule_id: d.rule_id.to_string(),
            message: d.message,
            spec_ref: d.spec_ref.to_string(),
        })
        .collect())
}

#[pyfunction]
fn _zstd_compress(data: &[u8], level: i32) -> PyResult<Vec<u8>> {
    gbars_core::zstd_compress_bytes(data, level).map_err(to_py_err)
}

#[pyfunction]
fn _zstd_decompress(data: &[u8], raw_len: usize) -> PyResult<Vec<u8>> {
    gbars_core::zstd_decompress_bytes(data, raw_len).map_err(to_py_err)
}

#[pymodule]
fn _gbars(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", gbars_core::VERSION)?;
    m.add_class::<PyArchive>()?;
    m.add_class::<PyRecord>()?;
    m.add_class::<PyFeature>()?;
    m.add_class::<PyRecordIter>()?;
    m.add_class::<PyDiagnostic>()?;
    m.add_function(wrap_pyfunction!(compress_archive, m)?)?;
    m.add_function(wrap_pyfunction!(decompress_archive, m)?)?;
    m.add_function(wrap_pyfunction!(validate_file, m)?)?;
    m.add_function(wrap_pyfunction!(_zstd_compress, m)?)?;
    m.add_function(wrap_pyfunction!(_zstd_decompress, m)?)?;
    Ok(())
}
