use crate::codec::ids::{IdDecoder, IdEncoder};
use crate::codec::layout::{
    decode_location_layout, decode_qualifier_layout, encode_location_layout,
    encode_qualifier_layout,
};
use crate::codec::translate::{decode_translation, encode_translation, translate_feature};
use crate::codec::varint::{
    read_str, read_svarint, read_uvarint, write_str, write_svarint, write_uvarint,
};
use crate::error::{GbarsError, Result};
use crate::format::Feature;
use crate::format::location::Location;
use crate::format::qualifier::{
    INSDC_FEATURE_KEYS, INSDC_QUALIFIERS, Qualifier, is_no_space_qualifier,
};
use std::collections::HashMap;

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

#[derive(Default)]
pub struct FeatureStreams {
    pub feat_keys: Vec<u8>,
    pub locations: Vec<u8>,
    pub qual_keys: Vec<u8>,
    pub translations: Vec<u8>,
    pub ids: Vec<u8>,
    pub q_product: Vec<u8>,
    pub q_note: Vec<u8>,
    pub q_db_xref: Vec<u8>,
    pub q_inference: Vec<u8>,
    pub q_gene: Vec<u8>,
    pub q_other: Vec<u8>,
    pub layouts: Vec<u8>,
}

pub fn encode_features<F>(
    features: &[Feature],
    dict: &mut SymbolDict,
    get_slice: Option<&F>,
    streams: &mut FeatureStreams,
) where
    F: Fn(u64, u64) -> Option<Vec<u8>>,
{
    write_uvarint(features.len() as u64, &mut streams.feat_keys);
    let mut prev_start: i64 = 0;
    let mut id_enc = IdEncoder::default();

    for feat in features {
        let fkid = dict.intern_feat_key(&feat.key);
        write_uvarint(fkid as u64, &mut streams.feat_keys);
        write_uvarint(feat.qualifiers.len() as u64, &mut streams.feat_keys);

        let loc_str = feat.location.to_string();
        encode_location(
            &feat.location,
            &loc_str,
            &mut prev_start,
            &mut streams.locations,
        );
        encode_location_layout(&loc_str, &feat.location_raw, &mut streams.layouts);

        for q in &feat.qualifiers {
            let qid = dict.intern_qual_key(&q.name);
            write_uvarint(qid as u64, &mut streams.qual_keys);
            let flags = (q.value.is_some() as u8) | ((q.quoted as u8) << 1);
            streams.qual_keys.push(flags);

            if let Some(val) = &q.value {
                match q.name.as_str() {
                    "translation" => {
                        let computed = get_slice.and_then(|gs| translate_feature(feat, gs));
                        encode_translation(computed.as_deref(), val, &mut streams.translations);
                    }
                    "locus_tag" | "old_locus_tag" | "protein_id" => {
                        id_enc.encode(&q.name, val, &mut streams.ids);
                    }
                    "product" => write_str(val, &mut streams.q_product),
                    "note" => write_str(val, &mut streams.q_note),
                    "db_xref" => write_str(val, &mut streams.q_db_xref),
                    "inference" => write_str(val, &mut streams.q_inference),
                    "gene" | "gene_synonym" => write_str(val, &mut streams.q_gene),
                    _ => write_str(val, &mut streams.q_other),
                }
            }
            encode_qualifier_layout(q, &mut streams.layouts);
        }
    }
}

pub fn decode_features<F>(
    dict: &SymbolDict,
    get_slice: Option<&F>,
    window_filter: Option<(u64, u64)>,
    streams: &FeatureStreams,
    cursors: &mut FeatureCursors,
) -> Result<Vec<Feature>>
where
    F: Fn(u64, u64) -> Option<Vec<u8>>,
{
    let count = read_uvarint(&streams.feat_keys, &mut cursors.feat_keys)? as usize;
    let mut features = Vec::with_capacity(count);
    let mut prev_start: i64 = 0;
    let mut id_dec = IdDecoder::default();

    for _ in 0..count {
        let fkid = read_uvarint(&streams.feat_keys, &mut cursors.feat_keys)? as usize;
        let key = dict.get_feat_key(fkid)?.to_string();
        let qcount = read_uvarint(&streams.feat_keys, &mut cursors.feat_keys)? as usize;

        let location =
            decode_location(&streams.locations, &mut cursors.locations, &mut prev_start)?;
        let loc_str = location.to_string();
        let location_raw =
            decode_location_layout(&loc_str, &streams.layouts, &mut cursors.layouts)?;

        let mut qualifiers = Vec::with_capacity(qcount);
        // Temporary placeholder for feature so translate_feature can inspect earlier qualifiers
        // (e.g. /codon_start, /transl_table, /transl_except come before /translation in INSDC!)
        for _ in 0..qcount {
            let qid = read_uvarint(&streams.qual_keys, &mut cursors.qual_keys)? as usize;
            let qname = dict.get_qual_key(qid)?.to_string();
            if cursors.qual_keys >= streams.qual_keys.len() {
                return Err(GbarsError::InvalidArchive("EOF reading qual flags".into()));
            }
            let flags = streams.qual_keys[cursors.qual_keys];
            cursors.qual_keys += 1;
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
                            let tmp_feat = Feature {
                                key: key.clone(),
                                location: location.clone(),
                                location_raw: location_raw.clone(),
                                qualifiers: qualifiers.clone(),
                                raw_fallback: None,
                            };
                            get_slice.and_then(|gs| translate_feature(&tmp_feat, gs))
                        } else {
                            None
                        };
                        decode_translation(
                            computed.as_deref(),
                            &streams.translations,
                            &mut cursors.translations,
                        )?
                    }
                    "locus_tag" | "old_locus_tag" | "protein_id" => {
                        id_dec.decode(&qname, &streams.ids, &mut cursors.ids)?
                    }
                    "product" => read_str(&streams.q_product, &mut cursors.q_product)?,
                    "note" => read_str(&streams.q_note, &mut cursors.q_note)?,
                    "db_xref" => read_str(&streams.q_db_xref, &mut cursors.q_db_xref)?,
                    "inference" => read_str(&streams.q_inference, &mut cursors.q_inference)?,
                    "gene" | "gene_synonym" => read_str(&streams.q_gene, &mut cursors.q_gene)?,
                    _ => read_str(&streams.q_other, &mut cursors.q_other)?,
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
            let join_with_space = !is_no_space_qualifier(&qname);
            let raw_segs = decode_qualifier_layout(
                &qual,
                join_with_space,
                &streams.layouts,
                &mut cursors.layouts,
            )?;
            qual.raw_segments = Some(raw_segs);
            qualifiers.push(qual);
        }

        features.push(Feature {
            key,
            location,
            location_raw,
            qualifiers,
            raw_fallback: None,
        });
    }

    Ok(features)
}

#[derive(Default)]
pub struct FeatureCursors {
    pub feat_keys: usize,
    pub locations: usize,
    pub qual_keys: usize,
    pub translations: usize,
    pub ids: usize,
    pub q_product: usize,
    pub q_note: usize,
    pub q_db_xref: usize,
    pub q_inference: usize,
    pub q_gene: usize,
    pub q_other: usize,
    pub layouts: usize,
}

fn encode_location(loc: &Location, loc_str: &str, prev_start: &mut i64, out: &mut Vec<u8>) {
    match loc {
        Location::Range {
            start,
            end,
            start_fuzzy: false,
            end_fuzzy: false,
        } if *end >= *start => {
            out.push(0);
            write_svarint(*start as i64 - *prev_start, out);
            write_uvarint(*end - *start, out);
            *prev_start = *start as i64;
        }
        Location::Complement(inner) => match inner.as_ref() {
            Location::Range {
                start,
                end,
                start_fuzzy: false,
                end_fuzzy: false,
            } if *end >= *start => {
                out.push(1);
                write_svarint(*start as i64 - *prev_start, out);
                write_uvarint(*end - *start, out);
                *prev_start = *start as i64;
            }
            Location::Single { pos, fuzzy: None } => {
                out.push(3);
                write_svarint(*pos as i64 - *prev_start, out);
                *prev_start = *pos as i64;
            }
            _ => {
                out.push(4);
                write_str(loc_str, out);
                if let Some((s, _)) = loc.span() {
                    *prev_start = s as i64;
                }
            }
        },
        Location::Single { pos, fuzzy: None } => {
            out.push(2);
            write_svarint(*pos as i64 - *prev_start, out);
            *prev_start = *pos as i64;
        }
        _ => {
            out.push(4);
            write_str(loc_str, out);
            if let Some((s, _)) = loc.span() {
                *prev_start = s as i64;
            }
        }
    }
}

fn decode_location(data: &[u8], pos: &mut usize, prev_start: &mut i64) -> Result<Location> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading location tag".into(),
        ));
    }
    let tag = data[*pos];
    *pos += 1;
    match tag {
        0 => {
            let ds = read_svarint(data, pos)?;
            let len = read_uvarint(data, pos)?;
            let start = (*prev_start + ds) as u64;
            let end = start + len;
            *prev_start = start as i64;
            Ok(Location::Range {
                start,
                end,
                start_fuzzy: false,
                end_fuzzy: false,
            })
        }
        1 => {
            let ds = read_svarint(data, pos)?;
            let len = read_uvarint(data, pos)?;
            let start = (*prev_start + ds) as u64;
            let end = start + len;
            *prev_start = start as i64;
            Ok(Location::Complement(Box::new(Location::Range {
                start,
                end,
                start_fuzzy: false,
                end_fuzzy: false,
            })))
        }
        2 => {
            let ds = read_svarint(data, pos)?;
            let p = (*prev_start + ds) as u64;
            *prev_start = p as i64;
            Ok(Location::Single {
                pos: p,
                fuzzy: None,
            })
        }
        3 => {
            let ds = read_svarint(data, pos)?;
            let p = (*prev_start + ds) as u64;
            *prev_start = p as i64;
            Ok(Location::Complement(Box::new(Location::Single {
                pos: p,
                fuzzy: None,
            })))
        }
        4 => {
            let s = read_str(data, pos)?;
            let loc = Location::parse(&s)?;
            if let Some((st, _)) = loc.span() {
                *prev_start = st as i64;
            }
            Ok(loc)
        }
        _ => Err(GbarsError::InvalidArchive("invalid location tag".into())),
    }
}
