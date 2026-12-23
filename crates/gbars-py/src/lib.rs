use gbars_core::codec::dna_lz::DnaCodecMode;
use gbars_core::container::DEFAULT_ZSTD_LEVEL;
use gbars_core::container::index::IndexMode;
use gbars_core::container::ops::{append_to_archive, merge_archives, repack_archive};
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{ArchiveWriter, CompressOptions, temp_sibling_path};
use gbars_core::error::GbarsError;
use gbars_core::format::convert::{ExporterRegistry, convert_record};
use gbars_core::format::export::{export_bed, export_fasta, export_gff3, export_gtf, export_json};
use gbars_core::format::location::{Location, Strand};
use gbars_core::format::slice::slice_record;
use gbars_core::format::validate::{Severity, validate_bytes};
use gbars_core::format::{Feature, Record};
use gbars_core::io::FlatFileFormat;
use gbars_core::query::{QualifierMatch, QueryFilter};
use pyo3::exceptions::{PyIOError, PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};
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
    fn parts(&self) -> Vec<(u64, u64, i8, bool, bool)> {
        self.inner
            .location
            .coding_parts()
            .unwrap_or_default()
            .into_iter()
            .map(|(s, e, minus, sf, ef)| (s, e, if minus { -1 } else { 1 }, sf, ef))
            .collect()
    }

    #[getter]
    fn location_operator(&self) -> &str {
        fn has_order(loc: &Location) -> bool {
            match loc {
                Location::Order(_) => true,
                Location::Complement(inner) => has_order(inner),
                Location::Join(parts) => parts.iter().any(has_order),
                _ => false,
            }
        }
        fn has_join(loc: &Location) -> bool {
            match loc {
                Location::Join(_) => true,
                Location::Complement(inner) => has_join(inner),
                Location::Order(parts) => parts.iter().any(has_join),
                _ => false,
            }
        }
        if has_order(&self.inner.location) {
            "order"
        } else if has_join(&self.inner.location) {
            "join"
        } else {
            "simple"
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
            let dna = rec
                .inner
                .extract_feature_dna(&self.inner)
                .map_err(to_py_err)?;
            return Ok(String::from_utf8_lossy(&dna).into_owned());
        }
        match &self.source {
            Some(FeatureSource::Record(rec)) => {
                let dna = rec.extract_feature_dna(&self.inner).map_err(to_py_err)?;
                Ok(String::from_utf8_lossy(&dna).into_owned())
            }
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
            return Ok(rec.inner.translate_feature(&self.inner));
        }
        match &self.source {
            Some(FeatureSource::Record(rec)) => Ok(rec.translate_feature(&self.inner)),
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
        self.inner.header.topology()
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
    fn sequence_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let bytes = self
            .inner
            .sequence
            .as_ref()
            .map(|s| s.residues.as_slice())
            .unwrap_or(&[]);
        PyBytes::new(py, bytes)
    }

    fn header_annotations<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        d.set_item("molecule_type", self.molecule_type())?;
        d.set_item("topology", self.topology())?;
        if let Some(l) = self.inner.header.locus() {
            if !l.date.is_empty() {
                d.set_item("date", l.date)?;
            }
            if !l.division.is_empty() {
                d.set_item("data_file_division", l.division)?;
            }
        } else if let Some(id) = self.inner.header.embl_id()
            && !id.division.is_empty()
        {
            d.set_item("data_file_division", id.division)?;
        }
        let accs = self.inner.header.accessions();
        if !accs.is_empty() {
            d.set_item("accessions", accs)?;
        }
        if let Some(v) = self.inner.header.version()
            && let Some((_, sv)) = v.split_once('.')
            && let Ok(num) = sv.parse::<u64>()
        {
            d.set_item("sequence_version", num)?;
        }
        if let Some(org) = self.inner.header.organism() {
            d.set_item("organism", org)?;
        }
        let tax = self.inner.header.taxonomy();
        if !tax.is_empty() {
            d.set_item("taxonomy", tax)?;
        }
        Ok(d)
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

    fn to_gff3(&self) -> String {
        export_gff3(&self.inner)
    }

    fn to_gtf(&self) -> String {
        export_gtf(&self.inner)
    }

    fn to_bed(&self) -> String {
        export_bed(&self.inner)
    }

    fn to_fasta(&self) -> String {
        export_fasta(&self.inner)
    }

    #[pyo3(signature = (pretty=false))]
    fn to_json(&self, pretty: bool) -> String {
        export_json(&self.inner, pretty)
    }

    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let json_mod = py.import("json")?;
        let s = export_json(&self.inner, false);
        let obj = json_mod.call_method1("loads", (s,))?;
        Ok(obj.unbind())
    }

    fn export_format(&self, fmt: &str) -> PyResult<String> {
        let reg = ExporterRegistry::with_defaults();
        let mut out = Vec::new();
        reg.export(fmt, &self.inner, &mut out).map_err(to_py_err)?;
        Ok(String::from_utf8_lossy(&out).into_owned())
    }

    fn export(slf: PyRef<'_, Self>, py: Python<'_>, fmt: &str) -> PyResult<String> {
        let reg = ExporterRegistry::with_defaults();
        let mut out = Vec::new();
        match reg.export(fmt, &slf.inner, &mut out) {
            Ok(_) => Ok(String::from_utf8_lossy(&out).into_owned()),
            Err(_) => {
                let plugins = py.import("gbars._plugins")?;
                let res = plugins.call_method1("export_record", (slf, fmt))?;
                res.extract()
            }
        }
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
    #[pyo3(signature = (accession=None, feature=None, gene=None, locus_tag=None, product=None, qualifiers=None, region=None, organism=None, taxonomy=None, qualifier_prefixes=None, qualifier_regexes=None))]
    fn query_features(
        &self,
        py: Python<'_>,
        accession: Option<String>,
        feature: Option<String>,
        gene: Option<String>,
        locus_tag: Option<String>,
        product: Option<String>,
        qualifiers: Option<Vec<(String, String)>>,
        region: Option<(u64, u64)>,
        organism: Option<String>,
        taxonomy: Option<String>,
        qualifier_prefixes: Option<Vec<(String, String)>>,
        qualifier_regexes: Option<Vec<(String, String)>>,
    ) -> PyResult<Vec<PyFeature>> {
        let arch = self.get_archive()?;
        let mut filter = QueryFilter::new();
        filter.accession = accession;
        filter.feature_key = feature;
        filter.gene = gene;
        filter.locus_tag = locus_tag;
        filter.product = product;
        filter.qualifiers = qualifiers.unwrap_or_default();
        filter.region = region;
        filter.organism = organism;
        filter.taxonomy = taxonomy;
        if let Some(prefs) = qualifier_prefixes {
            for (k, v) in prefs {
                filter
                    .qualifier_patterns
                    .push((k, QualifierMatch::Prefix(v)));
            }
        }
        if let Some(rexs) = qualifier_regexes {
            for (k, v) in rexs {
                filter
                    .qualifier_patterns
                    .push((k, QualifierMatch::Regex(v)));
            }
        }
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
        d.set_item("index_mode", arch.index.index_mode.as_str())?;
        d.set_item("indexed_qualifiers", arch.index.indexed_qualifiers.clone())?;
        d.set_item("compat_flags", arch.compat_flags)?;
        d.set_item("incompat_flags", arch.incompat_flags)?;
        let ext_ids: Vec<u16> = arch.extension_sections().iter().map(|e| e.id).collect();
        d.set_item("extension_section_ids", ext_ids)?;
        let fb = PyDict::new(py);
        fb.set_item("features", arch.manifest.fallbacks.feature_fallbacks)?;
        fb.set_item("sequence", arch.manifest.fallbacks.sequence_fallbacks)?;
        d.set_item("fallbacks", fb)?;
        Ok(d)
    }

    #[pyo3(signature = (threads=0))]
    fn verify(&self, py: Python<'_>, threads: usize) -> PyResult<()> {
        let arch = self.get_archive()?;
        py.detach(move || arch.verify(threads)).map_err(to_py_err)
    }

    fn extension_sections<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let arch = self.get_archive()?;
        let mut out = Vec::new();
        for e in arch.extension_sections() {
            let d = PyDict::new(py);
            d.set_item("id", e.id)?;
            d.set_item("comp_len", e.comp_len)?;
            d.set_item("raw_len", e.raw_len)?;
            d.set_item("flags", e.flags)?;
            out.push(d);
        }
        Ok(out)
    }

    fn read_extension_section(&self, py: Python<'_>, section_id: u16) -> PyResult<Option<Vec<u8>>> {
        let arch = self.get_archive()?;
        py.detach(move || arch.read_extension_section(section_id))
            .map_err(to_py_err)
    }
}

fn parse_index_mode(mode: &str) -> PyResult<IndexMode> {
    match mode {
        "compact" => Ok(IndexMode::Compact),
        "none" => Ok(IndexMode::None),
        other => Err(PyValueError::new_err(format!(
            "invalid index_mode '{other}', expected 'compact' or 'none'"
        ))),
    }
}

fn parse_dna_codec(codec: &str) -> PyResult<DnaCodecMode> {
    match codec {
        "auto" => Ok(DnaCodecMode::Auto),
        "2bit" => Ok(DnaCodecMode::TwoBit),
        "lz" => Ok(DnaCodecMode::DnaLz),
        other => Err(PyValueError::new_err(format!(
            "invalid dna_codec '{other}', expected 'auto', '2bit', or 'lz'"
        ))),
    }
}

#[pyfunction]
#[pyo3(signature = (inputs, dst, level=DEFAULT_ZSTD_LEVEL, threads=0, index_mode="compact", index_qualifiers=None, train_dict=false, dna_codec="auto", repeat_dict=None))]
#[allow(clippy::too_many_arguments)]
fn compress_archive(
    py: Python<'_>,
    inputs: Vec<String>,
    dst: String,
    level: i32,
    threads: usize,
    index_mode: &str,
    index_qualifiers: Option<Vec<String>>,
    train_dict: bool,
    dna_codec: &str,
    repeat_dict: Option<bool>,
) -> PyResult<()> {
    let mode = parse_index_mode(index_mode)?;
    let dcodec = parse_dna_codec(dna_codec)?;
    py.detach(move || {
        let mut opts = CompressOptions::new()
            .with_level(level)
            .with_threads(threads)
            .with_index_mode(mode)
            .with_index_qualifiers(index_qualifiers.unwrap_or_default())
            .with_train_dict(train_dict)
            .with_dna_codec(dcodec);
        if let Some(rd) = repeat_dict {
            opts = opts.with_repeat_dict(rd);
        }
        let dest = Path::new(&dst);
        if let Some(parent) = dest.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        let tmp = temp_sibling_path(dest);
        let res = (|| -> gbars_core::error::Result<()> {
            let file = fs::File::create(&tmp)?;
            let bw = std::io::BufWriter::with_capacity(256 * 1024, file);
            let mut writer = ArchiveWriter::new(bw, opts)?;
            for p in &inputs {
                let inp_path = Path::new(p);
                let name = inp_path
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_else(|| p.clone());
                let suf = gbars_core::io::extract_insdc_suffix(&name);
                writer.add_file_path(inp_path, Some(suf))?;
            }
            writer.finish()?;
            fs::rename(&tmp, dest)?;
            Ok(())
        })();
        if res.is_err() {
            let _ = fs::remove_file(&tmp);
        }
        res.map_err(to_py_err)
    })
}

#[pyfunction]
#[pyo3(signature = (src, dst, threads=0))]
fn decompress_archive(py: Python<'_>, src: String, dst: String, threads: usize) -> PyResult<()> {
    py.detach(move || {
        let arch = Archive::open(&src).map_err(to_py_err)?;
        arch.extract_to_path(&PathBuf::from(&dst), threads)
            .map_err(to_py_err)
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
                _ => "unknown".into(),
            },
            rule_id: d.rule_id.to_string(),
            message: d.message,
            spec_ref: d.spec_ref.to_string(),
        })
        .collect())
}

#[pyfunction]
#[pyo3(signature = (srcs, dst, level=DEFAULT_ZSTD_LEVEL, threads=0, index_mode="compact"))]
fn merge_archive_py(
    py: Python<'_>,
    srcs: Vec<String>,
    dst: String,
    level: i32,
    threads: usize,
    index_mode: &str,
) -> PyResult<()> {
    let mode = parse_index_mode(index_mode)?;
    py.detach(move || {
        let opts = CompressOptions::new()
            .with_level(level)
            .with_threads(threads)
            .with_index_mode(mode);
        let paths: Vec<PathBuf> = srcs.iter().map(PathBuf::from).collect();
        let refs: Vec<&Path> = paths.iter().map(|p| p.as_path()).collect();
        merge_archives(&refs, Path::new(&dst), &opts)
            .map(|_| ())
            .map_err(to_py_err)
    })
}

#[pyfunction]
#[pyo3(signature = (archive, new_inputs, dst=None, level=DEFAULT_ZSTD_LEVEL, threads=0))]
fn append_archive_py(
    py: Python<'_>,
    archive: String,
    new_inputs: Vec<String>,
    dst: Option<String>,
    level: i32,
    threads: usize,
) -> PyResult<()> {
    py.detach(move || {
        let opts = CompressOptions::new()
            .with_level(level)
            .with_threads(threads);
        let arch_path = PathBuf::from(&archive);
        let out_path = dst.map(PathBuf::from).unwrap_or_else(|| arch_path.clone());
        let paths: Vec<PathBuf> = new_inputs.iter().map(PathBuf::from).collect();
        let pairs: Vec<(&Path, Option<String>)> =
            paths.iter().map(|p| (p.as_path(), None)).collect();
        append_to_archive(&arch_path, &pairs, &out_path, &opts)
            .map(|_| ())
            .map_err(to_py_err)
    })
}

#[pyfunction]
#[pyo3(signature = (src, dst=None, level=DEFAULT_ZSTD_LEVEL, threads=0, index_mode="compact", train_dict=false, dna_codec="auto", repeat_dict=None))]
#[allow(clippy::too_many_arguments)]
fn repack_archive_py(
    py: Python<'_>,
    src: String,
    dst: Option<String>,
    level: i32,
    threads: usize,
    index_mode: &str,
    train_dict: bool,
    dna_codec: &str,
    repeat_dict: Option<bool>,
) -> PyResult<()> {
    let mode = parse_index_mode(index_mode)?;
    let dcodec = parse_dna_codec(dna_codec)?;
    py.detach(move || {
        let mut opts = CompressOptions::new()
            .with_level(level)
            .with_threads(threads)
            .with_index_mode(mode)
            .with_train_dict(train_dict)
            .with_dna_codec(dcodec);
        if let Some(rd) = repeat_dict {
            opts = opts.with_repeat_dict(rd);
        }
        let src_path = PathBuf::from(&src);
        let out_path = dst.map(PathBuf::from).unwrap_or_else(|| src_path.clone());
        repack_archive(&src_path, &out_path, &opts)
            .map(|_| ())
            .map_err(to_py_err)
    })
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
    m.add_function(wrap_pyfunction!(merge_archive_py, m)?)?;
    m.add_function(wrap_pyfunction!(append_archive_py, m)?)?;
    m.add_function(wrap_pyfunction!(repack_archive_py, m)?)?;
    Ok(())
}
