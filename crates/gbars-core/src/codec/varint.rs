use crate::error::{GbarsError, Result};

pub fn write_uvarint(mut v: u64, out: &mut Vec<u8>) {
    loop {
        let mut byte = (v & 0x7f) as u8;
        v >>= 7;
        if v != 0 {
            byte |= 0x80;
        }
        out.push(byte);
        if v == 0 {
            break;
        }
    }
}

pub fn read_uvarint(data: &[u8], pos: &mut usize) -> Result<u64> {
    let mut result = 0u64;
    let mut shift = 0u32;
    loop {
        if *pos >= data.len() {
            return Err(GbarsError::InvalidArchive(
                "unexpected EOF reading uvarint".into(),
            ));
        }
        let b = data[*pos];
        *pos += 1;
        if shift >= 64 {
            return Err(GbarsError::InvalidArchive("uvarint overflow".into()));
        }
        result |= ((b & 0x7f) as u64) << shift;
        if (b & 0x80) == 0 {
            return Ok(result);
        }
        shift += 7;
    }
}

#[inline]
pub fn zigzag_encode(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}

#[inline]
pub fn zigzag_decode(v: u64) -> i64 {
    ((v >> 1) as i64) ^ (-((v & 1) as i64))
}

pub fn write_svarint(v: i64, out: &mut Vec<u8>) {
    write_uvarint(zigzag_encode(v), out);
}

pub fn read_svarint(data: &[u8], pos: &mut usize) -> Result<i64> {
    let u = read_uvarint(data, pos)?;
    Ok(zigzag_decode(u))
}

pub fn write_bytes(bytes: &[u8], out: &mut Vec<u8>) {
    write_uvarint(bytes.len() as u64, out);
    out.extend_from_slice(bytes);
}

pub fn read_bytes<'a>(data: &'a [u8], pos: &mut usize) -> Result<&'a [u8]> {
    let len = read_uvarint(data, pos)? as usize;
    if *pos + len > data.len() {
        return Err(GbarsError::InvalidArchive(
            "unexpected EOF reading bytes".into(),
        ));
    }
    let slice = &data[*pos..*pos + len];
    *pos += len;
    Ok(slice)
}

pub fn write_str(s: &str, out: &mut Vec<u8>) {
    write_bytes(s.as_bytes(), out);
}

pub fn read_str(data: &[u8], pos: &mut usize) -> Result<String> {
    let b = read_bytes(data, pos)?;
    Ok(String::from_utf8_lossy(b).into_owned())
}

pub fn write_opt_str(s: Option<&str>, out: &mut Vec<u8>) {
    match s {
        Some(v) => {
            out.push(1);
            write_bytes(v.as_bytes(), out);
        }
        None => out.push(0),
    }
}

pub fn read_opt_str(data: &[u8], pos: &mut usize) -> Result<Option<String>> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive("EOF reading opt str".into()));
    }
    let tag = data[*pos];
    *pos += 1;
    if tag == 0 {
        Ok(None)
    } else {
        Ok(Some(read_str(data, pos)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uvarint_and_svarint_roundtrip() {
        let mut buf = Vec::new();
        let uvals = [0u64, 1, 127, 128, 16383, 16384, u32::MAX as u64, u64::MAX];
        for &v in &uvals {
            write_uvarint(v, &mut buf);
        }
        let svals = [
            0i64,
            1,
            -1,
            63,
            -64,
            64,
            -65,
            1_000_000,
            -1_000_000,
            i64::MAX,
            i64::MIN,
        ];
        for &v in &svals {
            write_svarint(v, &mut buf);
        }
        let mut pos = 0;
        for &v in &uvals {
            assert_eq!(read_uvarint(&buf, &mut pos).unwrap(), v);
        }
        for &v in &svals {
            assert_eq!(read_svarint(&buf, &mut pos).unwrap(), v);
        }
        assert_eq!(pos, buf.len());
    }
}
