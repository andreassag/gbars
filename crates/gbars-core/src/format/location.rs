use crate::error::{GbarsError, Result};
use std::fmt;

pub type CodingPart = (u64, u64, bool, bool, bool);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Plus,
    Minus,
    Mixed,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Location {
    Single {
        pos: u64,
        fuzzy: Option<Fuzzy>,
    },
    Range {
        start: u64,
        end: u64,
        start_fuzzy: bool, // `<`
        end_fuzzy: bool,   // `>`
    },
    Between {
        left: u64,
        right: u64,
    },
    OneOf {
        start: u64,
        end: u64,
    },
    Remote {
        accession: String,
        location: Box<Location>,
    },
    Complement(Box<Location>),
    Join(Vec<Location>),
    Order(Vec<Location>),
    Gap {
        length: Option<u64>,
        unknown: bool,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fuzzy {
    Before, // `<`
    After,  // `>`
}

impl Location {
    pub fn parse(input: &str) -> Result<Self> {
        let trimmed = input.trim();
        if trimmed.is_empty() {
            return Err(GbarsError::InvalidLocation("empty location".into()));
        }
        let mut p = LocParser { s: trimmed, pos: 0 };
        let loc = p.parse_expr()?;
        p.skip_ws();
        if p.pos != p.s.len() {
            return Err(GbarsError::InvalidLocation(format!(
                "trailing characters at {}: {:?}",
                p.pos,
                &p.s[p.pos..]
            )));
        }
        Ok(loc)
    }

    /// 1-based inclusive bounding span `(min_start, max_end)` on the local sequence,
    /// ignoring remote accessions and gaps.
    pub fn span(&self) -> Option<(u64, u64)> {
        match self {
            Location::Single { pos, .. } => Some((*pos, *pos)),
            Location::Range { start, end, .. } => Some((*start, *end)),
            Location::Between { left, right } => Some((*left, *right)),
            Location::OneOf { start, end } => Some((*start, *end)),
            Location::Remote { .. } | Location::Gap { .. } => None,
            Location::Complement(inner) => inner.span(),
            Location::Join(parts) | Location::Order(parts) => {
                let mut min_s = u64::MAX;
                let mut max_e = 0u64;
                let mut any = false;
                for part in parts {
                    if let Some((s, e)) = part.span() {
                        min_s = min_s.min(s);
                        max_e = max_e.max(e);
                        any = true;
                    }
                }
                if any { Some((min_s, max_e)) } else { None }
            }
        }
    }

    /// Strand of this location.
    pub fn strand(&self) -> Strand {
        match self {
            Location::Complement(inner) => match inner.strand() {
                Strand::Plus => Strand::Minus,
                Strand::Minus => Strand::Plus,
                Strand::Mixed => Strand::Mixed,
            },
            Location::Join(parts) | Location::Order(parts) => {
                let mut has_plus = false;
                let mut has_minus = false;
                for p in parts {
                    match p.strand() {
                        Strand::Plus => has_plus = true,
                        Strand::Minus => has_minus = true,
                        Strand::Mixed => {
                            has_plus = true;
                            has_minus = true;
                        }
                    }
                }
                match (has_plus, has_minus) {
                    (true, true) => Strand::Mixed,
                    (false, true) => Strand::Minus,
                    _ => Strand::Plus,
                }
            }
            _ => Strand::Plus,
        }
    }

    /// Flatten into ordered local exon/interval parts `(start, end, is_minus_strand, is_5prime_partial, is_3prime_partial)`
    /// for sequence extraction and translation.
    /// Returns `None` if the location contains `Remote` or `Order` or `Gap`.
    pub fn coding_parts(&self) -> Option<Vec<CodingPart>> {
        let mut out = Vec::new();
        self.collect_coding_parts(false, &mut out)?;
        Some(out)
    }

    fn collect_coding_parts(&self, complemented: bool, out: &mut Vec<CodingPart>) -> Option<()> {
        match self {
            Location::Single { pos, fuzzy } => {
                let p5 = if complemented {
                    *fuzzy == Some(Fuzzy::After)
                } else {
                    *fuzzy == Some(Fuzzy::Before)
                };
                let p3 = if complemented {
                    *fuzzy == Some(Fuzzy::Before)
                } else {
                    *fuzzy == Some(Fuzzy::After)
                };
                out.push((*pos, *pos, complemented, p5, p3));
                Some(())
            }
            Location::Range {
                start,
                end,
                start_fuzzy,
                end_fuzzy,
            } => {
                let (p5, p3) = if complemented {
                    (*end_fuzzy, *start_fuzzy)
                } else {
                    (*start_fuzzy, *end_fuzzy)
                };
                out.push((*start, *end, complemented, p5, p3));
                Some(())
            }
            Location::Complement(inner) => {
                let mut sub = Vec::new();
                inner.collect_coding_parts(!complemented, &mut sub)?;
                // Complement reverses the 5'->3' order of joined parts
                sub.reverse();
                out.extend(sub);
                Some(())
            }
            Location::Join(parts) => {
                for p in parts {
                    p.collect_coding_parts(complemented, out)?;
                }
                Some(())
            }
            Location::Order(_)
            | Location::Remote { .. }
            | Location::Gap { .. }
            | Location::Between { .. }
            | Location::OneOf { .. } => None,
        }
    }

    pub fn is_5prime_partial(&self) -> bool {
        if let Some(parts) = self.coding_parts() {
            parts.first().map(|p| p.3).unwrap_or(false)
        } else {
            false
        }
    }
}

impl fmt::Display for Location {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Location::Single { pos, fuzzy } => match fuzzy {
                Some(Fuzzy::Before) => write!(f, "<{pos}"),
                Some(Fuzzy::After) => write!(f, ">{pos}"),
                None => write!(f, "{pos}"),
            },
            Location::Range {
                start,
                end,
                start_fuzzy,
                end_fuzzy,
            } => {
                if *start_fuzzy {
                    write!(f, "<")?;
                }
                write!(f, "{start}..")?;
                if *end_fuzzy {
                    write!(f, ">")?;
                }
                write!(f, "{end}")
            }
            Location::Between { left, right } => write!(f, "{left}^{right}"),
            Location::OneOf { start, end } => write!(f, "{start}.{end}"),
            Location::Remote {
                accession,
                location,
            } => write!(f, "{accession}:{location}"),
            Location::Complement(inner) => write!(f, "complement({inner})"),
            Location::Join(parts) => {
                write!(f, "join(")?;
                for (i, p) in parts.iter().enumerate() {
                    if i > 0 {
                        write!(f, ",")?;
                    }
                    write!(f, "{p}")?;
                }
                write!(f, ")")
            }
            Location::Order(parts) => {
                write!(f, "order(")?;
                for (i, p) in parts.iter().enumerate() {
                    if i > 0 {
                        write!(f, ",")?;
                    }
                    write!(f, "{p}")?;
                }
                write!(f, ")")
            }
            Location::Gap { length, unknown } => match (length, unknown) {
                (Some(n), true) => write!(f, "gap(unk{n})"),
                (Some(n), false) => write!(f, "gap({n})"),
                (None, _) => write!(f, "gap()"),
            },
        }
    }
}

struct LocParser<'a> {
    s: &'a str,
    pos: usize,
}

impl<'a> LocParser<'a> {
    fn skip_ws(&mut self) {
        while let Some(b) = self.s.as_bytes().get(self.pos) {
            if b.is_ascii_whitespace() {
                self.pos += 1;
            } else {
                break;
            }
        }
    }

    fn peek(&self) -> Option<u8> {
        self.s.as_bytes().get(self.pos).copied()
    }

    fn rest(&self) -> &'a str {
        &self.s[self.pos..]
    }

    fn expect(&mut self, ch: u8) -> Result<()> {
        self.skip_ws();
        if self.peek() == Some(ch) {
            self.pos += 1;
            Ok(())
        } else {
            Err(GbarsError::InvalidLocation(format!(
                "expected '{}' at {} in {:?}",
                ch as char, self.pos, self.s
            )))
        }
    }

    fn parse_expr(&mut self) -> Result<Location> {
        self.skip_ws();
        let r = self.rest();
        if r.starts_with("complement(") {
            self.pos += "complement(".len();
            let inner = self.parse_expr()?;
            self.expect(b')')?;
            return Ok(Location::Complement(Box::new(inner)));
        }
        if r.starts_with("join(") {
            self.pos += "join(".len();
            let args = self.parse_arg_list()?;
            return Ok(Location::Join(args));
        }
        if r.starts_with("order(") {
            self.pos += "order(".len();
            let args = self.parse_arg_list()?;
            return Ok(Location::Order(args));
        }
        if r.starts_with("gap(") {
            self.pos += "gap(".len();
            self.skip_ws();
            if self.peek() == Some(b')') {
                self.pos += 1;
                return Ok(Location::Gap {
                    length: None,
                    unknown: true,
                });
            }
            let unknown = if self.rest().starts_with("unk") {
                self.pos += 3;
                true
            } else {
                false
            };
            let len = self.parse_u64()?;
            self.expect(b')')?;
            return Ok(Location::Gap {
                length: Some(len),
                unknown,
            });
        }

        // Check for remote accession: `ACCESSION:loc`
        if let Some(colon_rel) = self.find_remote_colon() {
            let acc = self.s[self.pos..self.pos + colon_rel].to_string();
            self.pos += colon_rel + 1;
            let inner = self.parse_expr()?;
            return Ok(Location::Remote {
                accession: acc,
                location: Box::new(inner),
            });
        }

        self.parse_simple()
    }

    fn find_remote_colon(&self) -> Option<usize> {
        let bytes = self.s.as_bytes();
        let mut i = self.pos;
        while i < bytes.len() {
            let b = bytes[i];
            if b == b':' {
                if i > self.pos {
                    return Some(i - self.pos);
                }
                return None;
            }
            if b.is_ascii_alphanumeric() || b == b'_' || b == b'.' {
                i += 1;
            } else {
                return None;
            }
        }
        None
    }

    fn parse_arg_list(&mut self) -> Result<Vec<Location>> {
        let mut items = Vec::new();
        loop {
            items.push(self.parse_expr()?);
            self.skip_ws();
            match self.peek() {
                Some(b',') => {
                    self.pos += 1;
                }
                Some(b')') => {
                    self.pos += 1;
                    break;
                }
                _ => {
                    return Err(GbarsError::InvalidLocation(format!(
                        "expected ',' or ')' at {} in {:?}",
                        self.pos, self.s
                    )));
                }
            }
        }
        Ok(items)
    }

    fn parse_simple(&mut self) -> Result<Location> {
        self.skip_ws();
        let start_fuzzy = match self.peek() {
            Some(b'<') => {
                self.pos += 1;
                Some(Fuzzy::Before)
            }
            Some(b'>') => {
                self.pos += 1;
                Some(Fuzzy::After)
            }
            _ => None,
        };
        let first = self.parse_u64()?;
        self.skip_ws();
        if self.rest().starts_with("..") {
            self.pos += 2;
            self.skip_ws();
            let end_fuzzy = if self.peek() == Some(b'>') {
                self.pos += 1;
                true
            } else {
                false
            };
            let second = self.parse_u64()?;
            Ok(Location::Range {
                start: first,
                end: second,
                start_fuzzy: start_fuzzy == Some(Fuzzy::Before),
                end_fuzzy,
            })
        } else if self.peek() == Some(b'^') {
            self.pos += 1;
            let second = self.parse_u64()?;
            Ok(Location::Between {
                left: first,
                right: second,
            })
        } else if self.peek() == Some(b'.') {
            self.pos += 1;
            let second = self.parse_u64()?;
            Ok(Location::OneOf {
                start: first,
                end: second,
            })
        } else {
            Ok(Location::Single {
                pos: first,
                fuzzy: start_fuzzy,
            })
        }
    }

    fn parse_u64(&mut self) -> Result<u64> {
        self.skip_ws();
        let start = self.pos;
        while let Some(b) = self.peek() {
            if b.is_ascii_digit() {
                self.pos += 1;
            } else {
                break;
            }
        }
        if self.pos == start {
            return Err(GbarsError::InvalidLocation(format!(
                "expected integer at {} in {:?}",
                self.pos, self.s
            )));
        }
        self.s[start..self.pos]
            .parse::<u64>()
            .map_err(|e| GbarsError::InvalidLocation(format!("invalid integer at {}: {e}", start)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_locations() {
        let cases = [
            "1..100",
            "<1..>500",
            "42",
            "123^124",
            "102.110",
            "complement(10..200)",
            "join(1..100,200..300)",
            "complement(join(1..100,200..300))",
            "order(1..10,20..30)",
            "join(complement(69611..69724),139856..140087)",
            "NC_000913.3:100..200",
            "join(AAAA01000001.1:1..5000,gap(100),gap(unk50))",
        ];
        for c in cases {
            let loc = Location::parse(c).unwrap();
            assert_eq!(loc.to_string(), c);
        }
    }

    #[test]
    fn coding_parts_complement_join() {
        let loc = Location::parse("complement(join(1..10,20..30))").unwrap();
        let parts = loc.coding_parts().unwrap();
        assert_eq!(
            parts,
            vec![(20, 30, true, false, false), (1, 10, true, false, false),]
        );
        assert_eq!(loc.strand(), Strand::Minus);
        assert_eq!(loc.span(), Some((1, 30)));
    }
}
