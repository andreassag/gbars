use crate::codec::varint::{read_uvarint, write_uvarint};
use crate::error::{GbarsError, Result};
use std::collections::HashMap;

pub const LZ_FLAG_REPEAT_DICT: u8 = 1 << 0;

const LZ_K: usize = 13;
const LZ_K_MASK: u64 = (1u64 << (2 * LZ_K)) - 1;
const LZ_MIN_MATCH: usize = 18;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DnaCodecMode {
    #[default]
    Auto,
    TwoBit,
    DnaLz,
}

impl DnaCodecMode {
    pub fn as_str(self) -> &'static str {
        match self {
            DnaCodecMode::Auto => "auto",
            DnaCodecMode::TwoBit => "2bit",
            DnaCodecMode::DnaLz => "lz",
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DnaLzConfig {
    pub ht_bits: usize,
    pub ways: usize,
    pub stride: usize,
    pub probe_step: usize,
    pub backward_ext: bool,
    pub meta_zstd_level: i32,
    pub lit_zstd_level: i32,
}

impl DnaLzConfig {
    pub fn balanced(level: i32) -> Self {
        Self {
            ht_bits: 18,
            ways: 4,
            stride: 2,
            probe_step: 2,
            backward_ext: true,
            meta_zstd_level: level.min(9),
            lit_zstd_level: level.min(6),
        }
    }

    pub fn fast() -> Self {
        Self {
            ht_bits: 17,
            ways: 2,
            stride: 2,
            probe_step: 4,
            backward_ext: true,
            meta_zstd_level: 3,
            lit_zstd_level: 3,
        }
    }
}

#[inline(always)]
fn hash_kmer(kmer: u64) -> usize {
    let mut x = kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x as usize
}

fn pack_2bit_acgt(acgt: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; acgt.len().div_ceil(4)];
    for (i, &c) in acgt.iter().enumerate() {
        out[i >> 2] |= (c & 3) << ((i & 3) * 2);
    }
    out
}

fn unpack_2bit_acgt(packed: &[u8], len: usize) -> Result<Vec<u8>> {
    let needed = len.div_ceil(4);
    if packed.len() < needed {
        return Err(GbarsError::InvalidArchive(
            "truncated 2-bit ACGT stream in DNA-LZ".into(),
        ));
    }
    let mut out = Vec::with_capacity(len);
    let full = len >> 2;
    for &b in &packed[..full] {
        out.push(b & 3);
        out.push((b >> 2) & 3);
        out.push((b >> 4) & 3);
        out.push((b >> 6) & 3);
    }
    let rem = len & 3;
    if rem > 0 {
        let last = packed[full];
        for k in 0..rem {
            out.push((last >> (k * 2)) & 3);
        }
    }
    Ok(out)
}

fn write_substream(data: &[u8], level: i32, out: &mut Vec<u8>) -> Result<()> {
    if data.is_empty() {
        out.push(0);
        write_uvarint(0, out);
        write_uvarint(0, out);
        return Ok(());
    }
    let comp = zstd::bulk::compress(data, level)
        .map_err(|e| GbarsError::InvalidArchive(format!("DNA-LZ zstd compress: {e}")))?;
    if comp.len() < data.len() {
        out.push(1);
        write_uvarint(data.len() as u64, out);
        write_uvarint(comp.len() as u64, out);
        out.extend_from_slice(&comp);
    } else {
        out.push(0);
        write_uvarint(data.len() as u64, out);
        write_uvarint(data.len() as u64, out);
        out.extend_from_slice(data);
    }
    Ok(())
}

fn read_substream(data: &[u8], pos: &mut usize) -> Result<Vec<u8>> {
    if *pos >= data.len() {
        return Err(GbarsError::InvalidArchive(
            "EOF reading DNA-LZ substream codec".into(),
        ));
    }
    let codec = data[*pos];
    *pos += 1;
    let raw_len = read_uvarint(data, pos)? as usize;
    let comp_len = read_uvarint(data, pos)? as usize;
    if *pos + comp_len > data.len() {
        return Err(GbarsError::InvalidArchive(
            "truncated DNA-LZ substream payload".into(),
        ));
    }
    let slice = &data[*pos..*pos + comp_len];
    *pos += comp_len;
    match codec {
        0 => {
            if comp_len != raw_len {
                return Err(GbarsError::InvalidArchive(
                    "DNA-LZ raw substream length mismatch".into(),
                ));
            }
            Ok(slice.to_vec())
        }
        1 => zstd::bulk::decompress(slice, raw_len)
            .map_err(|e| GbarsError::InvalidArchive(format!("DNA-LZ zstd decompress: {e}"))),
        other => Err(GbarsError::InvalidArchive(format!(
            "unknown DNA-LZ substream codec {other}"
        ))),
    }
}

/// Shared 2 Mbp repeat-enriched dictionary built from the first ~40 `SeqChunk`s.
#[derive(Debug, Clone)]
pub struct RepeatDict {
    pub seq: Vec<u8>,
    ht: Vec<[u32; 4]>,
    ht_mask: usize,
}

impl RepeatDict {
    pub fn extract_from_chunks(chunks: &[Vec<u8>], target_bp: usize) -> Vec<u8> {
        const SK: usize = 15;
        const SMASK: u64 = (1u64 << (2 * SK)) - 1;
        let mut counts: HashMap<u64, u16> = HashMap::with_capacity(1_000_000);
        for ch in chunks {
            if ch.len() < SK {
                continue;
            }
            let mut fk = 0u64;
            let mut rk = 0u64;
            for (i, &b) in ch.iter().enumerate().take(SK) {
                fk = (fk << 2) | (b as u64);
                rk |= ((b ^ 3) as u64) << (2 * i);
            }
            for p in 0..=ch.len() - SK {
                if (p & 3) == 0 {
                    let e = counts.entry(fk.min(rk)).or_insert(0);
                    *e = e.saturating_add(1);
                }
                if p + SK < ch.len() {
                    let nb = ch[p + SK];
                    fk = ((fk << 2) | (nb as u64)) & SMASK;
                    rk = (rk >> 2) | (((nb ^ 3) as u64) << (2 * (SK - 1)));
                }
            }
        }

        const WIN: usize = 384;
        let mut dict = Vec::with_capacity(target_bp);
        let mut seen: HashMap<u64, ()> = HashMap::with_capacity(target_bp / 2);
        for &min_freq in &[5u16, 2u16] {
            for ch in chunks {
                let mut p = 0usize;
                while p + WIN <= ch.len() && dict.len() + WIN <= target_bp {
                    let slice = &ch[p..p + WIN];
                    let mut novel = 0usize;
                    let mut fk = 0u64;
                    let mut rk = 0u64;
                    for (i, &b) in slice.iter().enumerate().take(SK) {
                        fk = (fk << 2) | (b as u64);
                        rk |= ((b ^ 3) as u64) << (2 * i);
                    }
                    for q in 0..=WIN - SK {
                        if (q & 3) == 0 {
                            let can = fk.min(rk);
                            if counts.get(&can).copied().unwrap_or(0) >= min_freq
                                && !seen.contains_key(&can)
                            {
                                novel += 1;
                            }
                        }
                        if q + SK < WIN {
                            let nb = slice[q + SK];
                            fk = ((fk << 2) | (nb as u64)) & SMASK;
                            rk = (rk >> 2) | (((nb ^ 3) as u64) << (2 * (SK - 1)));
                        }
                    }
                    if novel >= 5 {
                        dict.extend_from_slice(slice);
                        let mut fk2 = 0u64;
                        let mut rk2 = 0u64;
                        for (i, &b) in slice.iter().enumerate().take(SK) {
                            fk2 = (fk2 << 2) | (b as u64);
                            rk2 |= ((b ^ 3) as u64) << (2 * i);
                        }
                        for q in 0..=WIN - SK {
                            if (q & 3) == 0 {
                                seen.insert(fk2.min(rk2), ());
                            }
                            if q + SK < WIN {
                                let nb = slice[q + SK];
                                fk2 = ((fk2 << 2) | (nb as u64)) & SMASK;
                                rk2 = (rk2 >> 2) | (((nb ^ 3) as u64) << (2 * (SK - 1)));
                            }
                        }
                        p += WIN;
                    } else {
                        p += WIN / 2;
                    }
                }
                if dict.len() + WIN > target_bp {
                    break;
                }
            }
        }
        dict
    }

    pub fn build(seq: Vec<u8>) -> Self {
        let ht_bits = 20usize;
        let ht_mask = (1usize << ht_bits) - 1;
        let mut ht = vec![[0u32; 4]; 1 << ht_bits];
        if seq.len() >= LZ_K {
            let mut fk = 0u64;
            let mut rk = 0u64;
            for (i, &b) in seq.iter().enumerate().take(LZ_K) {
                fk = (fk << 2) | (b as u64);
                rk |= ((b ^ 3) as u64) << (2 * i);
            }
            for p in 0..=seq.len() - LZ_K {
                if (p & 1) == 0 {
                    let hf = hash_kmer(fk) & ht_mask;
                    let vf = ((p as u32) + 1) << 1;
                    let b = &mut ht[hf];
                    b[3] = b[2];
                    b[2] = b[1];
                    b[1] = b[0];
                    b[0] = vf;

                    let hr = hash_kmer(rk) & ht_mask;
                    let vr = (((p as u32) + 1) << 1) | 1;
                    let br = &mut ht[hr];
                    br[3] = br[2];
                    br[2] = br[1];
                    br[1] = br[0];
                    br[0] = vr;
                }
                if p + LZ_K < seq.len() {
                    let nb = seq[p + LZ_K];
                    fk = ((fk << 2) | (nb as u64)) & LZ_K_MASK;
                    rk = (rk >> 2) | (((nb ^ 3) as u64) << (2 * (LZ_K - 1)));
                }
            }
        }
        Self { seq, ht, ht_mask }
    }
}

pub fn serialize_repeat_dict(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(8 + seq.len().div_ceil(4));
    write_uvarint(seq.len() as u64, &mut out);
    out.extend_from_slice(&pack_2bit_acgt(seq));
    out
}

pub fn deserialize_repeat_dict(data: &[u8]) -> Result<Vec<u8>> {
    let mut pos = 0usize;
    let len = read_uvarint(data, &mut pos)? as usize;
    unpack_2bit_acgt(&data[pos..], len)
}

#[inline(always)]
fn ref_at(buf: &[u8], anchor: usize, off: isize, is_rc: bool) -> u8 {
    if !is_rc {
        buf[(anchor as isize + off) as usize]
    } else {
        buf[(anchor as isize - 1 - off) as usize] ^ 3
    }
}

#[allow(clippy::too_many_arguments)]
fn extend_both_ways_snp(
    tgt: &[u8],
    t_seed: usize,
    lit_start: usize,
    ref_buf: &[u8],
    ref_seed_anchor: usize,
    is_rc: bool,
    in_dict: bool,
    backward_ext: bool,
) -> (usize, usize, usize, Vec<(usize, u8)>, isize) {
    let mut best_back = 0usize;
    let mut back_edits: Vec<(usize, u8)> = Vec::new();
    let mut best_back_nedits = 0usize;
    let mut best_back_score = 0isize;

    if backward_ext && t_seed > lit_start {
        let max_back_t = t_seed - lit_start;
        let max_back_r = if !is_rc {
            ref_seed_anchor
        } else if in_dict {
            ref_buf.len() - ref_seed_anchor
        } else {
            (t_seed - ref_seed_anchor) / 2
        };
        let allow_back_edits = in_dict || is_rc || (t_seed - ref_seed_anchor) > 300;
        let max_back = max_back_t.min(max_back_r).min(256);
        let mut bi = 0usize;
        let mut cur_s = 0isize;
        while bi < max_back {
            let b_step = bi + 1;
            let tb = tgt[t_seed - b_step];
            let rb = ref_at(ref_buf, ref_seed_anchor, -(b_step as isize), is_rc);
            if tb == rb {
                cur_s += 185;
                bi += 1;
                if cur_s > best_back_score {
                    best_back_score = cur_s;
                    best_back = bi;
                    best_back_nedits = back_edits.len();
                }
            } else if allow_back_edits && back_edits.len() < 32 && cur_s > best_back_score - 1600 {
                back_edits.push((b_step, tb ^ rb));
                cur_s -= 680;
                bi += 1;
            } else {
                break;
            }
        }
        back_edits.truncate(best_back_nedits);
    }

    let new_t_start = t_seed - best_back;
    let new_ref_anchor = if !is_rc {
        ref_seed_anchor - best_back
    } else {
        ref_seed_anchor + best_back
    };

    let max_t = tgt.len() - t_seed;
    let max_r = if !is_rc {
        ref_buf.len() - ref_seed_anchor
    } else {
        ref_seed_anchor
    };
    let max_no_ov = if !in_dict && !is_rc {
        new_t_start - new_ref_anchor
    } else {
        usize::MAX
    };

    let mut fi = LZ_K;
    let mut fwd_edits: Vec<(usize, u8)> = Vec::new();
    let mut best_fi = LZ_K;
    let mut best_fwd_nedits = 0usize;
    let mut best_fwd_score = (LZ_K as isize) * 185;
    let mut cur_s = best_fwd_score;

    while fi < max_t && fi < max_r {
        if !in_dict
            && !is_rc
            && (!back_edits.is_empty() || !fwd_edits.is_empty())
            && best_back + fi >= max_no_ov
        {
            break;
        }
        let tb = tgt[t_seed + fi];
        let rb = ref_at(ref_buf, ref_seed_anchor, fi as isize, is_rc);
        if tb == rb {
            fi += 1;
            cur_s += 185;
            if cur_s >= best_fwd_score {
                best_fwd_score = cur_s;
                best_fi = fi;
                best_fwd_nedits = fwd_edits.len();
            }
        } else if (back_edits.len() + fwd_edits.len()) < 160
            && cur_s > best_fwd_score - 2200
            && (in_dict || is_rc || best_back + fi < max_no_ov)
        {
            fwd_edits.push((fi, tb ^ rb));
            fi += 1;
            cur_s -= 680;
        } else {
            break;
        }
    }
    fwd_edits.truncate(best_fwd_nedits);

    let mut all_edits = Vec::with_capacity(back_edits.len() + fwd_edits.len());
    for &(b_step, xv) in back_edits.iter().rev() {
        all_edits.push((best_back - b_step, xv));
    }
    for &(f_off, xv) in &fwd_edits {
        all_edits.push((best_back + f_off, xv));
    }

    let total_mlen = best_back + best_fi;
    let total_score = best_back_score + best_fwd_score;
    (
        best_back,
        total_mlen,
        new_ref_anchor,
        all_edits,
        total_score,
    )
}

pub fn encode_dna_lz(acgt: &[u8], rdict: Option<&RepeatDict>, cfg: DnaLzConfig) -> Result<Vec<u8>> {
    let ht_mask = (1usize << cfg.ht_bits) - 1;
    let mut ht = vec![[0u32; 4]; 1 << cfg.ht_bits];

    let mut tags = Vec::new();
    let mut lit_lens = Vec::new();
    let mut match_lens = Vec::new();
    let mut match_offs = Vec::new();
    let mut edit_counts = Vec::new();
    let mut edit_skips = Vec::new();
    let mut edit_syms = Vec::new();
    let mut lits = Vec::new();
    let mut used_dict = false;

    if acgt.len() >= LZ_K {
        let mut cur_fk = 0u64;
        let mut cur_rk = 0u64;
        for &b in &acgt[..LZ_K] {
            cur_fk = (cur_fk << 2) | (b as u64);
        }
        for (i, &b) in acgt[..LZ_K].iter().enumerate() {
            cur_rk |= ((b ^ 3) as u64) << (2 * i);
        }
        let mut cur_p = 0usize;
        let mut pos = 0usize;
        let mut lit_start = 0usize;

        while pos + LZ_K <= acgt.len() {
            while cur_p < pos && cur_p + LZ_K < acgt.len() {
                if cfg.stride <= 1 || cur_p.is_multiple_of(cfg.stride) {
                    let hf = hash_kmer(cur_fk) & ht_mask;
                    let vf = ((cur_p as u32) + 1) << 1;
                    let b = &mut ht[hf];
                    if cfg.ways == 4 {
                        b[3] = b[2];
                        b[2] = b[1];
                    }
                    b[1] = b[0];
                    b[0] = vf;

                    let hr = hash_kmer(cur_rk) & ht_mask;
                    let vr = (((cur_p as u32) + 1) << 1) | 1;
                    let br = &mut ht[hr];
                    if cfg.ways == 4 {
                        br[3] = br[2];
                        br[2] = br[1];
                    }
                    br[1] = br[0];
                    br[0] = vr;
                }
                let nb = acgt[cur_p + LZ_K];
                cur_fk = ((cur_fk << 2) | (nb as u64)) & LZ_K_MASK;
                cur_rk = (cur_rk >> 2) | (((nb ^ 3) as u64) << (2 * (LZ_K - 1)));
                cur_p += 1;
            }

            let mut best_back = 0usize;
            let mut best_len = 0usize;
            let mut best_off = 0usize;
            let mut best_rc = false;
            let mut best_in_dict = false;
            let mut best_edits: Vec<(usize, u8)> = Vec::new();
            let mut best_net = 800isize;

            let hf = hash_kmer(cur_fk) & ht_mask;
            let cands = ht[hf];
            for &cand in &cands[..cfg.ways] {
                if cand == 0 {
                    continue;
                }
                let is_rc = (cand & 1) != 0;
                let rs = ((cand >> 1) - 1) as usize;
                let seed_anchor = if !is_rc {
                    if rs >= pos || acgt[rs..rs + LZ_K] != acgt[pos..pos + LZ_K] {
                        continue;
                    }
                    rs
                } else {
                    let re = rs + LZ_K;
                    if re > pos {
                        continue;
                    }
                    let mut ok = true;
                    for i in 0..LZ_K {
                        if (acgt[re - 1 - i] ^ 3) != acgt[pos + i] {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    re
                };
                let (back, mlen, new_anchor, edits, score) = extend_both_ways_snp(
                    acgt,
                    pos,
                    lit_start,
                    acgt,
                    seed_anchor,
                    is_rc,
                    false,
                    cfg.backward_ext,
                );
                let new_pos = pos - back;
                let off = new_pos - new_anchor;
                let off_bits = (64 - (off as u64).leading_zeros()) as isize;
                let net = score - (1550 + off_bits * 105);
                if mlen >= LZ_MIN_MATCH && net > best_net {
                    best_net = net;
                    best_back = back;
                    best_len = mlen;
                    best_off = off;
                    best_rc = is_rc;
                    best_in_dict = false;
                    best_edits = edits;
                }
            }

            if let Some(rd) = rdict {
                let hd = hash_kmer(cur_fk) & rd.ht_mask;
                let dcands = rd.ht[hd];
                for &cand in &dcands[..cfg.ways] {
                    if cand == 0 {
                        continue;
                    }
                    let is_rc = (cand & 1) != 0;
                    let rs = ((cand >> 1) - 1) as usize;
                    let seed_anchor = if !is_rc {
                        if rs + LZ_K > rd.seq.len()
                            || rd.seq[rs..rs + LZ_K] != acgt[pos..pos + LZ_K]
                        {
                            continue;
                        }
                        rs
                    } else {
                        let re = rs + LZ_K;
                        if re > rd.seq.len() {
                            continue;
                        }
                        let mut ok = true;
                        for i in 0..LZ_K {
                            if (rd.seq[re - 1 - i] ^ 3) != acgt[pos + i] {
                                ok = false;
                                break;
                            }
                        }
                        if !ok {
                            continue;
                        }
                        re
                    };
                    let (back, mlen, new_anchor, edits, score) = extend_both_ways_snp(
                        acgt,
                        pos,
                        lit_start,
                        &rd.seq,
                        seed_anchor,
                        is_rc,
                        true,
                        cfg.backward_ext,
                    );
                    let off_bits = (64 - (new_anchor as u64).leading_zeros()) as isize;
                    let net = score - (1650 + off_bits * 105);
                    if mlen >= LZ_MIN_MATCH && net > best_net {
                        best_net = net;
                        best_back = back;
                        best_len = mlen;
                        best_off = new_anchor;
                        best_rc = is_rc;
                        best_in_dict = true;
                        best_edits = edits;
                    }
                }
            }

            if best_len >= LZ_MIN_MATCH {
                let match_start = pos - best_back;
                let lrun = match_start - lit_start;
                lits.extend_from_slice(&acgt[lit_start..match_start]);
                write_uvarint(lrun as u64, &mut lit_lens);
                let tag = (best_rc as u8)
                    | (((!best_edits.is_empty()) as u8) << 1)
                    | ((best_in_dict as u8) << 2);
                if best_in_dict {
                    used_dict = true;
                }
                tags.push(tag);
                write_uvarint((best_len - LZ_MIN_MATCH) as u64, &mut match_lens);
                write_uvarint(best_off as u64, &mut match_offs);
                if !best_edits.is_empty() {
                    write_uvarint(best_edits.len() as u64, &mut edit_counts);
                    let mut pe = 0usize;
                    for (ep, xv) in best_edits {
                        write_uvarint((ep - pe) as u64, &mut edit_skips);
                        edit_syms.push(xv);
                        pe = ep;
                    }
                }
                pos = match_start + best_len;
                lit_start = pos;
            } else {
                pos += cfg.probe_step;
            }
        }
        if lit_start < acgt.len() {
            lits.extend_from_slice(&acgt[lit_start..]);
        }
    } else {
        lits.extend_from_slice(acgt);
    }

    let lz_flags = if used_dict { LZ_FLAG_REPEAT_DICT } else { 0 };
    let mut out = Vec::new();
    out.push(lz_flags);
    write_uvarint(acgt.len() as u64, &mut out);
    write_uvarint(lits.len() as u64, &mut out);
    write_uvarint(edit_syms.len() as u64, &mut out);

    let syms_2b = pack_2bit_acgt(&edit_syms);
    let lits_2b = pack_2bit_acgt(&lits);
    write_substream(&tags, cfg.meta_zstd_level, &mut out)?;
    write_substream(&lit_lens, cfg.meta_zstd_level, &mut out)?;
    write_substream(&match_lens, cfg.meta_zstd_level, &mut out)?;
    write_substream(&match_offs, cfg.meta_zstd_level, &mut out)?;
    write_substream(&edit_counts, cfg.meta_zstd_level, &mut out)?;
    write_substream(&edit_skips, cfg.meta_zstd_level, &mut out)?;
    write_substream(&syms_2b, cfg.meta_zstd_level, &mut out)?;
    write_substream(&lits_2b, cfg.lit_zstd_level, &mut out)?;
    Ok(out)
}

#[derive(Debug, Clone)]
pub struct DnaLzHeader {
    pub lz_flags: u8,
}

pub fn peek_dna_lz_header(payload: &[u8]) -> Result<DnaLzHeader> {
    if payload.is_empty() {
        return Err(GbarsError::InvalidArchive("empty DNA-LZ payload".into()));
    }
    let lz_flags = payload[0];
    if (lz_flags & !LZ_FLAG_REPEAT_DICT) != 0 {
        return Err(GbarsError::InvalidArchive(format!(
            "unsupported DNA-LZ flags 0x{lz_flags:02x}"
        )));
    }
    Ok(DnaLzHeader { lz_flags })
}

pub fn decode_dna_lz(
    payload: &[u8],
    expected_acgt: usize,
    repeat_dict: Option<&[u8]>,
) -> Result<Vec<u8>> {
    if payload.is_empty() {
        return Err(GbarsError::InvalidArchive("empty DNA-LZ payload".into()));
    }
    let lz_flags = payload[0];
    if (lz_flags & !LZ_FLAG_REPEAT_DICT) != 0 {
        return Err(GbarsError::InvalidArchive(format!(
            "unsupported DNA-LZ flags 0x{lz_flags:02x}"
        )));
    }
    let uses_dict = (lz_flags & LZ_FLAG_REPEAT_DICT) != 0;
    let mut pos = 1usize;

    let n_acgt = read_uvarint(payload, &mut pos)? as usize;
    if n_acgt != expected_acgt {
        return Err(GbarsError::InvalidArchive(format!(
            "DNA-LZ ACGT length mismatch: expected {expected_acgt}, got {n_acgt}"
        )));
    }
    let n_lits = read_uvarint(payload, &mut pos)? as usize;
    let n_syms = read_uvarint(payload, &mut pos)? as usize;

    let tags = read_substream(payload, &mut pos)?;
    let lit_lens = read_substream(payload, &mut pos)?;
    let match_lens = read_substream(payload, &mut pos)?;
    let match_offs = read_substream(payload, &mut pos)?;
    let edit_counts = read_substream(payload, &mut pos)?;
    let edit_skips = read_substream(payload, &mut pos)?;
    let syms_2b = read_substream(payload, &mut pos)?;
    let lits_2b = read_substream(payload, &mut pos)?;

    let edit_syms = unpack_2bit_acgt(&syms_2b, n_syms)?;
    let lits = unpack_2bit_acgt(&lits_2b, n_lits)?;

    let dict = if uses_dict {
        repeat_dict.ok_or_else(|| {
            GbarsError::InvalidArchive("DNA-LZ block requires missing DNA_REPEAT_DICT".into())
        })?
    } else {
        &[]
    };

    let min_match = LZ_MIN_MATCH;

    let mut out = Vec::with_capacity(n_acgt);
    let mut lp = 0usize;
    let mut llp = 0usize;
    let mut mlp = 0usize;
    let mut mop = 0usize;
    let mut ecp = 0usize;
    let mut esp = 0usize;
    let mut esymp = 0usize;

    for &tag in &tags {
        let lrun = read_uvarint(&lit_lens, &mut llp)? as usize;
        if lp + lrun > lits.len() {
            return Err(GbarsError::InvalidArchive("DNA-LZ literal overflow".into()));
        }
        out.extend_from_slice(&lits[lp..lp + lrun]);
        lp += lrun;

        let mlen = read_uvarint(&match_lens, &mut mlp)? as usize + min_match;
        let moff_raw = read_uvarint(&match_offs, &mut mop)?;
        let is_rc = (tag & 1) != 0;
        let has_edits = (tag & 2) != 0;
        let in_dict = (tag & 4) != 0;

        let start_out = out.len();
        {
            let moff = moff_raw as usize;
            if in_dict {
                if !is_rc {
                    if moff + mlen > dict.len() {
                        return Err(GbarsError::InvalidArchive("DNA-LZ dict OOB".into()));
                    }
                    out.extend_from_slice(&dict[moff..moff + mlen]);
                } else {
                    if moff < mlen || moff > dict.len() {
                        return Err(GbarsError::InvalidArchive("DNA-LZ dict RC OOB".into()));
                    }
                    for i in 0..mlen {
                        out.push(dict[moff - 1 - i] ^ 3);
                    }
                }
            } else if !is_rc {
                if moff == 0 || moff > start_out {
                    return Err(GbarsError::InvalidArchive("DNA-LZ fwd offset OOB".into()));
                }
                let src = start_out - moff;
                for i in 0..mlen {
                    let b = out[src + i];
                    out.push(b);
                }
            } else {
                if moff > start_out || start_out - moff < mlen {
                    return Err(GbarsError::InvalidArchive("DNA-LZ RC offset OOB".into()));
                }
                let ref_end = start_out - moff;
                for i in 0..mlen {
                    let b = out[ref_end - 1 - i] ^ 3;
                    out.push(b);
                }
            }
            if has_edits {
                let ne = read_uvarint(&edit_counts, &mut ecp)? as usize;
                let mut ep = 0usize;
                for _ in 0..ne {
                    ep += read_uvarint(&edit_skips, &mut esp)? as usize;
                    if ep >= mlen || esymp >= edit_syms.len() {
                        return Err(GbarsError::InvalidArchive("DNA-LZ edit OOB".into()));
                    }
                    out[start_out + ep] ^= edit_syms[esymp];
                    esymp += 1;
                }
            }
        }
    }

    if lp < lits.len() {
        out.extend_from_slice(&lits[lp..]);
    }
    if out.len() != n_acgt {
        return Err(GbarsError::InvalidArchive(format!(
            "DNA-LZ decoded {} bases, expected {n_acgt}",
            out.len()
        )));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dna_lz_roundtrip_fwd_rc_snp_and_telomere() {
        // Build a synthetic sequence with Fwd repeat, RC repeat, SNPs, and telomere tandem repeat
        let mut seq = Vec::new();
        for i in 0..200 {
            seq.push((i % 4) as u8);
        }
        // Fwd copy with 2 SNPs
        let mut fwd = seq[20..120].to_vec();
        fwd[15] ^= 1;
        fwd[55] ^= 2;
        seq.extend_from_slice(&fwd);
        // RC copy with 1 SNP
        let mut rc: Vec<u8> = seq[10..110].iter().rev().map(|&b| b ^ 3).collect();
        rc[30] ^= 3;
        seq.extend_from_slice(&rc);
        // Telomere tandem repeat (TAACCC) x 80
        for _ in 0..80 {
            seq.extend_from_slice(&[3, 0, 0, 1, 1, 1]);
        }

        for cfg in [DnaLzConfig::fast(), DnaLzConfig::balanced(19)] {
            let enc = encode_dna_lz(&seq, None, cfg).unwrap();
            let dec = decode_dna_lz(&enc, seq.len(), None).unwrap();
            assert_eq!(dec, seq);
        }
    }

    #[test]
    fn repeat_dict_roundtrip() {
        let mut ref_seq = Vec::new();
        for i in 0..2000 {
            ref_seq.push(((i * 7 + 3) % 4) as u8);
        }
        let dict_raw = RepeatDict::extract_from_chunks(&[ref_seq.clone(), ref_seq.clone()], 1024);
        let rdict = RepeatDict::build(dict_raw.clone());
        let ser_d = serialize_repeat_dict(&rdict.seq);
        let deser_d = deserialize_repeat_dict(&ser_d).unwrap();
        assert_eq!(deser_d, rdict.seq);

        let enc_lz = encode_dna_lz(&ref_seq, Some(&rdict), DnaLzConfig::balanced(19)).unwrap();
        let hdr = peek_dna_lz_header(&enc_lz).unwrap();
        assert_eq!(hdr.lz_flags & !LZ_FLAG_REPEAT_DICT, 0);
        let dec_lz = decode_dna_lz(&enc_lz, ref_seq.len(), Some(&rdict.seq)).unwrap();
        assert_eq!(dec_lz, ref_seq);
    }

    #[test]
    fn malformed_dna_lz_payload_returns_err_no_panic() {
        assert!(decode_dna_lz(&[], 10, None).is_err());
        assert!(decode_dna_lz(&[1 << 1, 0], 10, None).is_err());
        assert!(decode_dna_lz(&[1 << 2, 5, 1], 10, None).is_err());
        assert!(peek_dna_lz_header(&[1 << 2, 5, 1]).is_err());
    }
}
