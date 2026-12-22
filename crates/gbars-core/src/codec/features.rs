use crate::codec::ids::{IdDecoder, IdEncoder};
use crate::codec::layout::{
    decode_location_layout, decode_qualifier_layout, encode_location_layout,
    encode_qualifier_layout,
};
use crate::codec::translate::{
    DecodedTranslation, decode_translation_deferred, encode_translation,
    translate_location_and_qualifiers,
};
use crate::codec::varint::{read_svarint, read_uvarint, write_bytes, write_svarint, write_uvarint};
use crate::error::{GbarsError, Result};
use crate::format::Feature;
use crate::format::location::Location;
use crate::format::qualifier::{
    INSDC_FEATURE_KEYS, INSDC_QUALIFIERS, Qualifier, is_no_space_qualifier,
};
use memchr::memchr2;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};

/// Global or block-level dictionary for feature keys and qualifier names,
/// pre-seeded with INSDC Feature Table Definition v11.4 (§7.2, §7.3).
#[derive(Debug, Clone)]
pub struct SymbolDict {
    pub feat_keys: Vec<String>,
    feat_map: HashMap<String, usize>,
    pub base_feat_count: usize,

    pub qual_keys: Vec<String>,
    qual_map: HashMap<String, usize>,
    pub base_qual_count: usize,
}

impl Default for SymbolDict {
    fn default() -> Self {
        Self::new()
    }
}

impl SymbolDict {
    pub fn new() -> Self {
        let mut feat_keys = Vec::with_capacity(INSDC_FEATURE_KEYS.len() + 8);
        let mut feat_map = HashMap::new();
        for &k in INSDC_FEATURE_KEYS {
            let id = feat_keys.len();
            feat_keys.push(k.to_string());
            feat_map.insert(k.to_string(), id);
        }
        let base_feat_count = feat_keys.len();

        let mut qual_keys = Vec::with_capacity(INSDC_QUALIFIERS.len() + 16);
        let mut qual_map = HashMap::new();
        for &(k, _) in INSDC_QUALIFIERS {
            let id = qual_keys.len();
            qual_keys.push(k.to_string());
            qual_map.insert(k.to_string(), id);
        }
        let base_qual_count = qual_keys.len();

        Self {
            feat_keys,
            feat_map,
            base_feat_count,
            qual_keys,
            qual_map,
            base_qual_count,
        }
    }

    pub fn intern_feat_key(&mut self, key: &str) -> usize {
        if let Some(&id) = self.feat_map.get(key) {
            return id;
        }
        let id = self.feat_keys.len();
        self.feat_keys.push(key.to_string());
        self.feat_map.insert(key.to_string(), id);
        id
    }

    pub fn intern_qual_key(&mut self, key: &str) -> usize {
        if let Some(&id) = self.qual_map.get(key) {
            return id;
        }
        let id = self.qual_keys.len();
        self.qual_keys.push(key.to_string());
        self.qual_map.insert(key.to_string(), id);
        id
    }

    pub fn get_feat_key(&self, id: usize) -> Result<&str> {
        self.feat_keys
            .get(id)
            .map(|s| s.as_str())
            .ok_or_else(|| GbarsError::InvalidArchive(format!("unknown feat_key id {id}")))
    }

    pub fn get_qual_key(&self, id: usize) -> Result<&str> {
        self.qual_keys
            .get(id)
            .map(|s| s.as_str())
            .ok_or_else(|| GbarsError::InvalidArchive(format!("unknown qual_key id {id}")))
    }

    pub fn extra_feat_keys(&self) -> &[String] {
        &self.feat_keys[self.base_feat_count..]
    }

    pub fn extra_qual_keys(&self) -> &[String] {
        &self.qual_keys[self.base_qual_count..]
    }

    pub fn extend_from_extra(&mut self, extra_feats: Vec<String>, extra_quals: Vec<String>) {
        for k in extra_feats {
            self.intern_feat_key(&k);
        }
        for q in extra_quals {
            self.intern_qual_key(&q);
        }
    }
}

/// Deferred `/translation` metadata produced when decoding features without a full sequence window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PendingTranslation {
    Exact,
    Substitutions(Vec<(usize, u8)>),
}

pub type PendingTranslationList = Vec<(usize, usize, PendingTranslation)>;

#[derive(Default)]
pub struct FeatureStreams {
    pub feat_keys: Vec<u8>,
    pub locations: Vec<u8>,
    pub qual_keys: Vec<u8>,
    pub translations: Vec<u8>,
    pub ids: Vec<u8>,
    pub q_db_xref: Vec<u8>,
    pub q_values: Vec<u8>,
    pub layouts: Vec<u8>,
}

/// Per-record or per-batch columnar location + qualifier accumulator prior to final serialization.
#[derive(Default)]
pub struct FeatureBatchBuilder {
    pub feat_keys: Vec<u8>,
    pub loc_tags: Vec<u8>,
    pub loc_dstarts: Vec<u8>,
    pub loc_lens: Vec<u8>,
    pub loc_lits: Vec<u8>,
    pub qual_keys: Vec<u8>,
    pub translations: Vec<u8>,
    pub ids: Vec<u8>,
    pub db_xrefs: Vec<String>,
    pub q_values_by_qid: BTreeMap<usize, Vec<String>>,
    pub layouts: Vec<u8>,
}

impl FeatureBatchBuilder {
    pub fn approx_bytes(&self) -> usize {
        self.feat_keys.len()
            + self.loc_tags.len()
            + self.loc_dstarts.len()
            + self.loc_lens.len()
            + self.loc_lits.len()
            + self.qual_keys.len()
            + self.translations.len()
            + self.ids.len()
            + self.db_xrefs.iter().map(|s| s.len() + 1).sum::<usize>()
            + self
                .q_values_by_qid
                .values()
                .map(|v| v.iter().map(|s| s.len() + 1).sum::<usize>())
                .sum::<usize>()
            + self.layouts.len()
    }

    pub fn append(&mut self, src: FeatureBatchBuilder) {
        self.feat_keys.extend_from_slice(&src.feat_keys);
        self.loc_tags.extend_from_slice(&src.loc_tags);
        self.loc_dstarts.extend_from_slice(&src.loc_dstarts);
        self.loc_lens.extend_from_slice(&src.loc_lens);
        self.loc_lits.extend_from_slice(&src.loc_lits);
        self.qual_keys.extend_from_slice(&src.qual_keys);
        self.translations.extend_from_slice(&src.translations);
        self.ids.extend_from_slice(&src.ids);
        self.db_xrefs.extend(src.db_xrefs);
        for (qid, vals) in src.q_values_by_qid {
            self.q_values_by_qid.entry(qid).or_default().extend(vals);
        }
        self.layouts.extend_from_slice(&src.layouts);
    }

    pub fn finish(self) -> FeatureStreams {
        let mut locations = Vec::with_capacity(
            self.loc_tags.len()
                + self.loc_dstarts.len()
                + self.loc_lens.len()
                + self.loc_lits.len()
                + 16,
        );
        write_bytes(&self.loc_tags, &mut locations);
        write_bytes(&self.loc_dstarts, &mut locations);
        write_bytes(&self.loc_lens, &mut locations);
        write_bytes(&self.loc_lits, &mut locations);

        let mut q_db_xref = Vec::new();
        if !self.db_xrefs.is_empty() {
            encode_db_xrefs(&self.db_xrefs, &mut q_db_xref);
        }

        let mut q_values = Vec::new();
        if !self.q_values_by_qid.is_empty() {
            write_uvarint(self.q_values_by_qid.len() as u64, &mut q_values);
            for (qid, vals) in &self.q_values_by_qid {
                write_uvarint(*qid as u64, &mut q_values);
                let mut gbuf = Vec::new();
                encode_ring16_strings(vals, &mut gbuf);
                write_bytes(&gbuf, &mut q_values);
            }
        }

        FeatureStreams {
            feat_keys: self.feat_keys,
            locations,
            qual_keys: self.qual_keys,
            translations: self.translations,
            ids: self.ids,
            q_db_xref,
            q_values,
            layouts: self.layouts,
        }
    }
}

#[derive(Clone, PartialEq, Eq)]
enum PrevLocation {
    Range { tag: u8, start: u64, len: u64 },
    Literal(String),
}

pub fn encode_features<'a, F>(
    features: &[Feature],
    dict: &mut SymbolDict,
    get_slice: Option<&F>,
    out: &mut FeatureBatchBuilder,
) where
    F: Fn(u64, u64) -> Option<Cow<'a, [u8]>>,
{
    write_uvarint(features.len() as u64, &mut out.feat_keys);
    let mut prev_start: i64 = 0;
    let mut prev_loc: Option<PrevLocation> = None;
    let mut id_enc = IdEncoder::default();

    for feat in features {
        let fkid = dict.intern_feat_key(&feat.key);
        write_uvarint(fkid as u64, &mut out.feat_keys);
        write_uvarint(feat.qualifiers.len() as u64, &mut out.feat_keys);

        let loc_str = feat.location.to_string();
        encode_location_columnar(
            &feat.location,
            &loc_str,
            &mut prev_start,
            &mut prev_loc,
            &mut out.loc_tags,
            &mut out.loc_dstarts,
            &mut out.loc_lens,
            &mut out.loc_lits,
        );
        encode_location_layout(&loc_str, &feat.location_raw, &mut out.layouts);

        for q in &feat.qualifiers {
            let qid = dict.intern_qual_key(&q.name);
            write_uvarint(qid as u64, &mut out.qual_keys);
            let flags = (q.value.is_some() as u8) | ((q.quoted as u8) << 1);
            out.qual_keys.push(flags);

            if let Some(val) = &q.value {
                match q.name.as_str() {
                    "translation" => {
                        let computed = get_slice.and_then(|gs| {
                            translate_location_and_qualifiers(&feat.location, &feat.qualifiers, gs)
                        });
                        encode_translation(computed.as_deref(), val, &mut out.translations);
                    }
                    "locus_tag" | "old_locus_tag" | "protein_id" => {
                        id_enc.encode(&q.name, val, &mut out.ids);
                    }
                    "db_xref" => {
                        out.db_xrefs.push(val.clone());
                    }
                    _ => {
                        out.q_values_by_qid
                            .entry(qid)
                            .or_default()
                            .push(val.clone());
                    }
                }
            }
            encode_qualifier_layout(q, &mut out.layouts);
        }
    }
}

pub struct FeatureBatchDecoder<'a> {
    feat_keys: &'a [u8],
    fk_pos: usize,
    loc_tags: &'a [u8],
    loc_dstarts: &'a [u8],
    loc_lens: &'a [u8],
    loc_lits: &'a [u8],
    lt_pos: usize,
    ld_pos: usize,
    ll_pos: usize,
    llit_pos: usize,
    qual_keys: &'a [u8],
    qk_pos: usize,
    translations: &'a [u8],
    tr_pos: usize,
    ids: &'a [u8],
    id_pos: usize,
    db_xrefs: Vec<String>,
    dbx_pos: usize,
    q_values: HashMap<usize, (Vec<String>, usize)>,
    layouts: &'a [u8],
    lay_pos: usize,
}

impl<'a> FeatureBatchDecoder<'a> {
    pub fn new(
        streams: &'a FeatureStreams,
        skip_layouts: bool,
        skip_db_xref: bool,
        skip_q_values: bool,
    ) -> Result<Self> {
        let (loc_tags, loc_dstarts, loc_lens, loc_lits) = if streams.locations.is_empty() {
            (&[][..], &[][..], &[][..], &[][..])
        } else {
            let mut p = 0usize;
            let t = crate::codec::varint::read_bytes(&streams.locations, &mut p)?;
            let d = crate::codec::varint::read_bytes(&streams.locations, &mut p)?;
            let l = crate::codec::varint::read_bytes(&streams.locations, &mut p)?;
            let lit = crate::codec::varint::read_bytes(&streams.locations, &mut p)?;
            (t, d, l, lit)
        };

        let db_xrefs = if skip_db_xref || streams.q_db_xref.is_empty() {
            Vec::new()
        } else {
            decode_db_xrefs(&streams.q_db_xref)?
        };

        let mut q_values = HashMap::new();
        if !skip_q_values && !streams.q_values.is_empty() {
            let mut p = 0usize;
            let ng = read_uvarint(&streams.q_values, &mut p)? as usize;
            q_values.reserve(ng);
            for _ in 0..ng {
                let qid = read_uvarint(&streams.q_values, &mut p)? as usize;
                let gbytes = crate::codec::varint::read_bytes(&streams.q_values, &mut p)?;
                let vals = decode_ring16_strings(gbytes)?;
                q_values.insert(qid, (vals, 0));
            }
        }

        let layouts = if skip_layouts {
            &[][..]
        } else {
            &streams.layouts
        };

        Ok(Self {
            feat_keys: &streams.feat_keys,
            fk_pos: 0,
            loc_tags,
            loc_dstarts,
            loc_lens,
            loc_lits,
            lt_pos: 0,
            ld_pos: 0,
            ll_pos: 0,
            llit_pos: 0,
            qual_keys: &streams.qual_keys,
            qk_pos: 0,
            translations: &streams.translations,
            tr_pos: 0,
            ids: &streams.ids,
            id_pos: 0,
            db_xrefs,
            dbx_pos: 0,
            q_values,
            layouts,
            lay_pos: 0,
        })
    }

    pub fn decode_next_record<'s, F>(
        &mut self,
        dict: &SymbolDict,
        get_slice: Option<&F>,
        window_filter: Option<(u64, u64)>,
        skip_layouts: bool,
    ) -> Result<(Vec<Feature>, PendingTranslationList)>
    where
        F: Fn(u64, u64) -> Option<Cow<'s, [u8]>>,
    {
        let count = read_uvarint(self.feat_keys, &mut self.fk_pos)? as usize;
        let mut features = Vec::with_capacity(count);
        let mut pending = Vec::new();
        let mut prev_start: i64 = 0;
        let mut prev_loc: Option<Location> = None;
        let mut id_dec = IdDecoder::default();

        for fidx in 0..count {
            let fkid = read_uvarint(self.feat_keys, &mut self.fk_pos)? as usize;
            let key = dict.get_feat_key(fkid)?.to_string();
            let qcount = read_uvarint(self.feat_keys, &mut self.fk_pos)? as usize;

            let location = self.decode_location(&mut prev_start, &mut prev_loc)?;
            let location_raw = if skip_layouts {
                let loc_str = location.to_string();
                crate::format::wrap::WrappedSegments {
                    segments: crate::format::wrap::wrap_location(&loc_str, 58)
                        .into_iter()
                        .map(|s| s.into_bytes())
                        .collect(),
                    join_with_space: false,
                }
            } else {
                let loc_str = location.to_string();
                decode_location_layout(&loc_str, self.layouts, &mut self.lay_pos)?
            };

            let mut qualifiers = Vec::with_capacity(qcount);
            for qidx in 0..qcount {
                let qid = read_uvarint(self.qual_keys, &mut self.qk_pos)? as usize;
                let qname = dict.get_qual_key(qid)?.to_string();
                if self.qk_pos >= self.qual_keys.len() {
                    return Err(GbarsError::InvalidArchive("EOF reading qual flags".into()));
                }
                let flags = self.qual_keys[self.qk_pos];
                self.qk_pos += 1;
                let has_val = (flags & 1) != 0;
                let quoted = (flags & 2) != 0;

                let value = if has_val {
                    let v = match qname.as_str() {
                        "translation" => {
                            let in_window = match (window_filter, location.span()) {
                                (Some((ws, we)), Some((fs, fe))) => {
                                    if ws <= we {
                                        fe >= ws && fs <= we
                                    } else {
                                        fe >= ws || fs <= we
                                    }
                                }
                                (Some(_), None) => false,
                                (None, _) => true,
                            };
                            let computed = if in_window {
                                get_slice.and_then(|gs| {
                                    translate_location_and_qualifiers(&location, &qualifiers, gs)
                                })
                            } else {
                                None
                            };
                            match decode_translation_deferred(
                                computed.as_deref(),
                                self.translations,
                                &mut self.tr_pos,
                            )? {
                                DecodedTranslation::Resolved(s) => s,
                                DecodedTranslation::PendingExact => {
                                    pending.push((fidx, qidx, PendingTranslation::Exact));
                                    String::new()
                                }
                                DecodedTranslation::PendingSubstitutions(diffs) => {
                                    pending.push((
                                        fidx,
                                        qidx,
                                        PendingTranslation::Substitutions(diffs),
                                    ));
                                    String::new()
                                }
                            }
                        }
                        "locus_tag" | "old_locus_tag" | "protein_id" => {
                            id_dec.decode(&qname, self.ids, &mut self.id_pos)?
                        }
                        "db_xref" => {
                            if self.dbx_pos >= self.db_xrefs.len() {
                                return Err(GbarsError::InvalidArchive(
                                    "EOF reading db_xref value".into(),
                                ));
                            }
                            let val = std::mem::take(&mut self.db_xrefs[self.dbx_pos]);
                            self.dbx_pos += 1;
                            val
                        }
                        _ => {
                            let entry = self.q_values.get_mut(&qid).ok_or_else(|| {
                                GbarsError::InvalidArchive(format!(
                                    "missing q_values group for qid {qid}"
                                ))
                            })?;
                            if entry.1 >= entry.0.len() {
                                return Err(GbarsError::InvalidArchive(format!(
                                    "EOF reading q_values for qid {qid}"
                                )));
                            }
                            let val = std::mem::take(&mut entry.0[entry.1]);
                            entry.1 += 1;
                            val
                        }
                    };
                    Some(v)
                } else {
                    None
                };

                let mut qual = Qualifier {
                    name: qname.clone(),
                    value,
                    quoted,
                    raw_segments: None,
                };
                if !skip_layouts {
                    let join_with_space = !is_no_space_qualifier(&qname);
                    let raw_segs = decode_qualifier_layout(
                        &qual,
                        join_with_space,
                        self.layouts,
                        &mut self.lay_pos,
                    )?;
                    qual.raw_segments = Some(raw_segs);
                }
                qualifiers.push(qual);
            }

            features.push(Feature {
                key,
                location,
                location_raw,
                qualifiers,
            });
        }

        Ok((features, pending))
    }

    fn decode_location(
        &mut self,
        prev_start: &mut i64,
        prev_loc: &mut Option<Location>,
    ) -> Result<Location> {
        if self.lt_pos >= self.loc_tags.len() {
            return Err(GbarsError::InvalidArchive(
                "EOF reading location tag".into(),
            ));
        }
        let tag = self.loc_tags[self.lt_pos];
        self.lt_pos += 1;
        let loc = match tag {
            0 => {
                let ds = read_svarint(self.loc_dstarts, &mut self.ld_pos)?;
                let len = read_uvarint(self.loc_lens, &mut self.ll_pos)?;
                let start = (*prev_start + ds) as u64;
                let end = start + len;
                *prev_start = start as i64;
                Location::Range {
                    start,
                    end,
                    start_fuzzy: false,
                    end_fuzzy: false,
                }
            }
            1 => {
                let ds = read_svarint(self.loc_dstarts, &mut self.ld_pos)?;
                let len = read_uvarint(self.loc_lens, &mut self.ll_pos)?;
                let start = (*prev_start + ds) as u64;
                let end = start + len;
                *prev_start = start as i64;
                Location::Complement(Box::new(Location::Range {
                    start,
                    end,
                    start_fuzzy: false,
                    end_fuzzy: false,
                }))
            }
            2 => {
                let ds = read_svarint(self.loc_dstarts, &mut self.ld_pos)?;
                let p = (*prev_start + ds) as u64;
                *prev_start = p as i64;
                Location::Single {
                    pos: p,
                    fuzzy: None,
                }
            }
            3 => {
                let ds = read_svarint(self.loc_dstarts, &mut self.ld_pos)?;
                let p = (*prev_start + ds) as u64;
                *prev_start = p as i64;
                Location::Complement(Box::new(Location::Single {
                    pos: p,
                    fuzzy: None,
                }))
            }
            4 => {
                let s = crate::codec::varint::read_str(self.loc_lits, &mut self.llit_pos)?;
                let loc = Location::parse(&s)?;
                if let Some((st, _)) = loc.span() {
                    *prev_start = st as i64;
                }
                loc
            }
            5 | 6 => prev_loc.clone().ok_or_else(|| {
                GbarsError::InvalidArchive("SameAsPrev location with none".into())
            })?,
            _ => return Err(GbarsError::InvalidArchive("invalid location tag".into())),
        };
        *prev_loc = Some(loc.clone());
        Ok(loc)
    }
}

#[allow(clippy::too_many_arguments)]
fn encode_location_columnar(
    loc: &Location,
    loc_str: &str,
    prev_start: &mut i64,
    prev_loc: &mut Option<PrevLocation>,
    tags: &mut Vec<u8>,
    dstarts: &mut Vec<u8>,
    lens: &mut Vec<u8>,
    lits: &mut Vec<u8>,
) {
    match loc {
        Location::Range {
            start,
            end,
            start_fuzzy: false,
            end_fuzzy: false,
        } if *end >= *start => {
            let len = *end - *start;
            let cur = PrevLocation::Range {
                tag: 0,
                start: *start,
                len,
            };
            if prev_loc.as_ref() == Some(&cur) {
                tags.push(5);
            } else {
                tags.push(0);
                write_svarint(*start as i64 - *prev_start, dstarts);
                write_uvarint(len, lens);
                *prev_start = *start as i64;
            }
            *prev_loc = Some(cur);
        }
        Location::Complement(inner) => match inner.as_ref() {
            Location::Range {
                start,
                end,
                start_fuzzy: false,
                end_fuzzy: false,
            } if *end >= *start => {
                let len = *end - *start;
                let cur = PrevLocation::Range {
                    tag: 1,
                    start: *start,
                    len,
                };
                if prev_loc.as_ref() == Some(&cur) {
                    tags.push(5);
                } else {
                    tags.push(1);
                    write_svarint(*start as i64 - *prev_start, dstarts);
                    write_uvarint(len, lens);
                    *prev_start = *start as i64;
                }
                *prev_loc = Some(cur);
            }
            Location::Single { pos, fuzzy: None } => {
                tags.push(3);
                write_svarint(*pos as i64 - *prev_start, dstarts);
                *prev_start = *pos as i64;
                *prev_loc = None;
            }
            _ => {
                encode_literal_location(loc, loc_str, prev_start, prev_loc, tags, lits);
            }
        },
        Location::Single { pos, fuzzy: None } => {
            tags.push(2);
            write_svarint(*pos as i64 - *prev_start, dstarts);
            *prev_start = *pos as i64;
            *prev_loc = None;
        }
        _ => {
            encode_literal_location(loc, loc_str, prev_start, prev_loc, tags, lits);
        }
    }
}

fn encode_literal_location(
    loc: &Location,
    loc_str: &str,
    prev_start: &mut i64,
    prev_loc: &mut Option<PrevLocation>,
    tags: &mut Vec<u8>,
    lits: &mut Vec<u8>,
) {
    if let Some(PrevLocation::Literal(prev_s)) = prev_loc.as_ref()
        && prev_s == loc_str
    {
        tags.push(6);
        return;
    }
    tags.push(4);
    write_bytes(loc_str.as_bytes(), lits);
    if let Some((s, _)) = loc.span() {
        *prev_start = s as i64;
    }
    *prev_loc = Some(PrevLocation::Literal(loc_str.to_string()));
}

#[inline]
fn write_escaped_nul(bytes: &[u8], out: &mut Vec<u8>) {
    let mut start = 0usize;
    for (i, &b) in bytes.iter().enumerate() {
        if b <= 0x1F {
            out.extend_from_slice(&bytes[start..i]);
            out.push(0x1F);
            out.push(b);
            start = i + 1;
        }
    }
    out.extend_from_slice(&bytes[start..]);
    out.push(0x00);
}

fn read_escaped_nul(data: &[u8], pos: &mut usize) -> Result<Vec<u8>> {
    let start = *pos;
    let first = memchr2(0x00, 0x1F, &data[start..])
        .ok_or_else(|| GbarsError::InvalidArchive("unterminated NUL string".into()))?;
    if data[start + first] == 0x00 {
        let out = data[start..start + first].to_vec();
        *pos = start + first + 1;
        return Ok(out);
    }
    let mut out = Vec::with_capacity(first + 16);
    out.extend_from_slice(&data[start..start + first]);
    let mut i = start + first;
    while i < data.len() {
        let b = data[i];
        if b == 0x00 {
            *pos = i + 1;
            return Ok(out);
        }
        if b == 0x1F {
            i += 1;
            if i >= data.len() {
                return Err(GbarsError::InvalidArchive("truncated escape byte".into()));
            }
            out.push(data[i]);
        } else {
            out.push(b);
        }
        i += 1;
    }
    Err(GbarsError::InvalidArchive("unterminated NUL string".into()))
}

fn encode_ring16_strings(vals: &[String], out: &mut Vec<u8>) {
    let mut ring: Vec<&str> = Vec::with_capacity(16);
    for v in vals {
        let s = v.as_str();
        if let Some(idx) = ring.iter().position(|&r| r == s) {
            out.push(1 + idx as u8);
            let hit = ring.remove(idx);
            ring.insert(0, hit);
        } else {
            write_escaped_nul(s.as_bytes(), out);
            if ring.len() == 16 {
                ring.pop();
            }
            ring.insert(0, s);
        }
    }
}

fn decode_ring16_strings(data: &[u8]) -> Result<Vec<String>> {
    let mut pos = 0usize;
    let mut ring: Vec<String> = Vec::with_capacity(16);
    let mut out = Vec::new();
    while pos < data.len() {
        let b = data[pos];
        if (1..=16).contains(&b) {
            pos += 1;
            let idx = (b - 1) as usize;
            if idx >= ring.len() {
                return Err(GbarsError::InvalidArchive(
                    "ring16 index out of bounds".into(),
                ));
            }
            let val = ring.remove(idx);
            out.push(val.clone());
            ring.insert(0, val);
        } else {
            let raw = read_escaped_nul(data, &mut pos)?;
            let s = String::from_utf8_lossy(&raw).into_owned();
            if ring.len() == 16 {
                ring.pop();
            }
            ring.insert(0, s.clone());
            out.push(s);
        }
    }
    Ok(out)
}

fn split_trailing_digits(s: &str) -> Option<(&str, usize, i64)> {
    let bytes = s.as_bytes();
    let mut dstart = bytes.len();
    while dstart > 0 && bytes[dstart - 1].is_ascii_digit() {
        dstart -= 1;
    }
    let width = bytes.len() - dstart;
    if width == 0 || width > 12 {
        return None;
    }
    let num = s[dstart..].parse::<i64>().ok()?;
    Some((&s[..dstart], width, num))
}

fn encode_db_xrefs(vals: &[String], out: &mut Vec<u8>) {
    let mut ring: Vec<&str> = Vec::with_capacity(16);
    let mut tags = Vec::with_capacity(vals.len());
    let mut db_names: Vec<&str> = Vec::new();
    let mut db_map: HashMap<&str, usize> = HashMap::new();
    let mut db_bufs: Vec<Vec<u8>> = Vec::new();
    let mut prev_num: Vec<Option<(&str, usize, i64)>> = Vec::new();
    let mut overflow_ids: Vec<u8> = Vec::new();

    for v in vals {
        let s = v.as_str();
        if let Some(idx) = ring.iter().position(|&r| r == s) {
            tags.push(1 + idx as u8);
            let hit = ring.remove(idx);
            ring.insert(0, hit);
            continue;
        }
        if ring.len() == 16 {
            ring.pop();
        }
        ring.insert(0, s);

        let (db, rest) = match s.split_once(':') {
            Some((d, r)) if !d.is_empty() => (d, r),
            _ => ("", s),
        };
        let db_idx = if let Some(&id) = db_map.get(db) {
            id
        } else {
            let id = db_names.len();
            db_names.push(db);
            db_map.insert(db, id);
            db_bufs.push(Vec::new());
            prev_num.push(None);
            id
        };
        if db_idx < 238 {
            tags.push(17 + db_idx as u8);
        } else {
            tags.push(0);
            write_uvarint(db_idx as u64, &mut overflow_ids);
        }

        let buf = &mut db_bufs[db_idx];
        if let Some((stem, width, num)) = split_trailing_digits(rest) {
            if let Some((ps, pw, pn)) = prev_num[db_idx]
                && ps == stem
                && pw == width
            {
                buf.push(1);
                write_svarint(num - pn, buf);
                prev_num[db_idx] = Some((stem, width, num));
            } else {
                buf.push(2);
                write_escaped_nul(stem.as_bytes(), buf);
                write_uvarint(width as u64, buf);
                write_svarint(num, buf);
                prev_num[db_idx] = Some((stem, width, num));
            }
        } else {
            buf.push(3);
            write_escaped_nul(rest.as_bytes(), buf);
        }
    }

    write_bytes(&tags, out);
    write_bytes(&overflow_ids, out);
    write_uvarint(db_names.len() as u64, out);
    for (db, buf) in db_names.iter().zip(db_bufs.iter()) {
        write_escaped_nul(db.as_bytes(), out);
        write_bytes(buf, out);
    }
}

fn decode_db_xrefs(data: &[u8]) -> Result<Vec<String>> {
    let mut pos = 0usize;
    let tags = crate::codec::varint::read_bytes(data, &mut pos)?;
    let overflow_ids = crate::codec::varint::read_bytes(data, &mut pos)?;
    let mut ov_pos = 0usize;
    let ndb = read_uvarint(data, &mut pos)? as usize;

    let mut db_names = Vec::with_capacity(ndb);
    let mut db_bufs: Vec<&[u8]> = Vec::with_capacity(ndb);
    let mut db_pos = vec![0usize; ndb];
    let mut prev_state: Vec<Option<(String, usize, i64)>> = vec![None; ndb];

    for _ in 0..ndb {
        let name = String::from_utf8_lossy(&read_escaped_nul(data, &mut pos)?).into_owned();
        let buf = crate::codec::varint::read_bytes(data, &mut pos)?;
        db_names.push(name);
        db_bufs.push(buf);
    }

    let mut ring: Vec<String> = Vec::with_capacity(16);
    let mut out = Vec::with_capacity(tags.len());

    for &t in tags {
        if (1..=16).contains(&t) {
            let idx = (t - 1) as usize;
            if idx >= ring.len() {
                return Err(GbarsError::InvalidArchive(
                    "db_xref ring index out of bounds".into(),
                ));
            }
            let val = ring.remove(idx);
            out.push(val.clone());
            ring.insert(0, val);
            continue;
        }
        let db_idx = if t == 0 {
            read_uvarint(overflow_ids, &mut ov_pos)? as usize
        } else {
            (t - 17) as usize
        };
        if db_idx >= ndb {
            return Err(GbarsError::InvalidArchive("db_xref db index OOB".into()));
        }
        let buf = db_bufs[db_idx];
        let bp = &mut db_pos[db_idx];
        if *bp >= buf.len() {
            return Err(GbarsError::InvalidArchive("EOF reading db_xref op".into()));
        }
        let op = buf[*bp];
        *bp += 1;
        let rest = match op {
            1 => {
                let delta = read_svarint(buf, bp)?;
                let (stem, width, num) = prev_state[db_idx].as_mut().ok_or_else(|| {
                    GbarsError::InvalidArchive("db_xref delta without stem".into())
                })?;
                *num += delta;
                format!("{stem}{:0width$}", *num, width = *width)
            }
            2 => {
                let stem = String::from_utf8_lossy(&read_escaped_nul(buf, bp)?).into_owned();
                let width = read_uvarint(buf, bp)? as usize;
                let num = read_svarint(buf, bp)?;
                let formatted = format!("{stem}{num:0width$}");
                prev_state[db_idx] = Some((stem, width, num));
                formatted
            }
            3 => String::from_utf8_lossy(&read_escaped_nul(buf, bp)?).into_owned(),
            _ => return Err(GbarsError::InvalidArchive("invalid db_xref op".into())),
        };
        let db = &db_names[db_idx];
        let full = if db.is_empty() {
            rest
        } else {
            format!("{db}:{rest}")
        };
        if ring.len() == 16 {
            ring.pop();
        }
        ring.insert(0, full.clone());
        out.push(full);
    }

    Ok(out)
}
