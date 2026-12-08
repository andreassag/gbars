use crate::codec::varint::{
    read_bytes, read_svarint, read_uvarint, write_bytes, write_svarint, write_uvarint,
};
use crate::error::{GbarsError, Result};
use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq, Eq)]
struct IdPattern {
    prefix: String,
    width: usize,
    number: i64,
    suffix: String,
}

fn split_id_pattern(s: &str) -> Option<IdPattern> {
    // Support optional `.version` suffix (e.g. `NP_414542.1`)
    let (stem, suffix) = match s.rfind('.') {
        Some(dot) if dot + 1 < s.len() && s[dot + 1..].bytes().all(|b| b.is_ascii_digit()) => {
            (&s[..dot], &s[dot..])
        }
        _ => (s, ""),
    };
    let bytes = stem.as_bytes();
    let mut digit_start = bytes.len();
    while digit_start > 0 && bytes[digit_start - 1].is_ascii_digit() {
        digit_start -= 1;
    }
    let width = bytes.len() - digit_start;
    if width == 0 || width > 15 {
        return None;
    }
    let num = stem[digit_start..].parse::<i64>().ok()?;
    Some(IdPattern {
        prefix: stem[..digit_start].to_string(),
        width,
        number: num,
        suffix: suffix.to_string(),
    })
}

#[derive(Default)]
pub struct IdEncoder {
    prev: HashMap<String, IdPattern>,
}

impl IdEncoder {
    pub fn encode(&mut self, qual_name: &str, value: &str, out: &mut Vec<u8>) {
        if let Some(pat) = split_id_pattern(value) {
            if let Some(prev) = self.prev.get(qual_name)
                && prev.prefix == pat.prefix
                && prev.width == pat.width
                && prev.suffix == pat.suffix
            {
                out.push(0); // SamePattern
                write_svarint(pat.number - prev.number, out);
                self.prev.insert(qual_name.to_string(), pat);
                return;
            }
            out.push(1); // NewPattern
            write_bytes(pat.prefix.as_bytes(), out);
            write_uvarint(pat.width as u64, out);
            write_svarint(pat.number, out);
            write_bytes(pat.suffix.as_bytes(), out);
            self.prev.insert(qual_name.to_string(), pat);
        } else {
            out.push(2); // Literal
            write_bytes(value.as_bytes(), out);
        }
    }
}

#[derive(Default)]
pub struct IdDecoder {
    prev: HashMap<String, IdPattern>,
}

impl IdDecoder {
    pub fn decode(&mut self, qual_name: &str, data: &[u8], pos: &mut usize) -> Result<String> {
        if *pos >= data.len() {
            return Err(GbarsError::InvalidArchive("EOF reading id tag".into()));
        }
        let tag = data[*pos];
        *pos += 1;
        match tag {
            0 => {
                let delta = read_svarint(data, pos)?;
                let prev = self.prev.get_mut(qual_name).ok_or_else(|| {
                    GbarsError::InvalidArchive("id delta without previous pattern".into())
                })?;
                prev.number += delta;
                Ok(format!(
                    "{}{:0width$}{}",
                    prev.prefix,
                    prev.number,
                    prev.suffix,
                    width = prev.width
                ))
            }
            1 => {
                let prefix = String::from_utf8_lossy(read_bytes(data, pos)?).into_owned();
                let width = read_uvarint(data, pos)? as usize;
                let number = read_svarint(data, pos)?;
                let suffix = String::from_utf8_lossy(read_bytes(data, pos)?).into_owned();
                let out = format!("{prefix}{number:0width$}{suffix}");
                self.prev.insert(
                    qual_name.to_string(),
                    IdPattern {
                        prefix,
                        width,
                        number,
                        suffix,
                    },
                );
                Ok(out)
            }
            2 => {
                let b = read_bytes(data, pos)?;
                Ok(String::from_utf8_lossy(b).into_owned())
            }
            _ => Err(GbarsError::InvalidArchive("invalid id tag".into())),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn id_delta_roundtrip() {
        let vals = [
            "b0001",
            "b0002",
            "b0005",
            "NP_414542.1",
            "NP_414543.1",
            "weird",
        ];
        let mut enc = IdEncoder::default();
        let mut buf = Vec::new();
        for &v in &vals {
            let k = if v.starts_with("NP_") {
                "protein_id"
            } else {
                "locus_tag"
            };
            enc.encode(k, v, &mut buf);
        }
        let mut dec = IdDecoder::default();
        let mut pos = 0;
        for &v in &vals {
            let k = if v.starts_with("NP_") {
                "protein_id"
            } else {
                "locus_tag"
            };
            assert_eq!(dec.decode(k, &buf, &mut pos).unwrap(), v);
        }
        assert_eq!(pos, buf.len());
    }
}
