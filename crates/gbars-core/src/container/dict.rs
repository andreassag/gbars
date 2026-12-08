use crate::codec::features::SymbolDict;
use crate::codec::varint::{read_bytes, read_uvarint, write_bytes, write_uvarint};
use crate::error::{GbarsError, Result};
use std::collections::HashMap;

#[derive(Debug, Clone, Default)]
pub struct GlobalDict {
    pub symbols: SymbolDict,
    pub paragraphs: Vec<Vec<u8>>,
    para_map: HashMap<Vec<u8>, u32>,
}

impl GlobalDict {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn intern_paragraph(&mut self, bytes: &[u8]) -> u32 {
        if let Some(&id) = self.para_map.get(bytes) {
            return id;
        }
        let id = self.paragraphs.len() as u32;
        let v = bytes.to_vec();
        self.paragraphs.push(v.clone());
        self.para_map.insert(v, id);
        id
    }

    pub fn get_paragraph(&self, id: u32) -> Result<&[u8]> {
        self.paragraphs
            .get(id as usize)
            .map(|v| v.as_slice())
            .ok_or_else(|| GbarsError::InvalidArchive(format!("unknown dict paragraph id {id}")))
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        let extra_feats = self.symbols.extra_feat_keys();
        write_uvarint(extra_feats.len() as u64, &mut out);
        for k in extra_feats {
            write_bytes(k.as_bytes(), &mut out);
        }
        let extra_quals = self.symbols.extra_qual_keys();
        write_uvarint(extra_quals.len() as u64, &mut out);
        for q in extra_quals {
            write_bytes(q.as_bytes(), &mut out);
        }
        write_uvarint(self.paragraphs.len() as u64, &mut out);
        for p in &self.paragraphs {
            write_bytes(p, &mut out);
        }
        out
    }

    pub fn deserialize(data: &[u8]) -> Result<Self> {
        let mut pos = 0;
        let nf = read_uvarint(data, &mut pos)? as usize;
        let mut extra_feats = Vec::with_capacity(nf);
        for _ in 0..nf {
            extra_feats.push(String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned());
        }
        let nq = read_uvarint(data, &mut pos)? as usize;
        let mut extra_quals = Vec::with_capacity(nq);
        for _ in 0..nq {
            extra_quals.push(String::from_utf8_lossy(read_bytes(data, &mut pos)?).into_owned());
        }
        let np = read_uvarint(data, &mut pos)? as usize;
        let mut paragraphs = Vec::with_capacity(np);
        let mut para_map = HashMap::with_capacity(np);
        for i in 0..np {
            let p = read_bytes(data, &mut pos)?.to_vec();
            para_map.insert(p.clone(), i as u32);
            paragraphs.push(p);
        }
        let mut symbols = SymbolDict::new();
        symbols.extend_from_extra(extra_feats, extra_quals);
        Ok(Self {
            symbols,
            paragraphs,
            para_map,
        })
    }
}
