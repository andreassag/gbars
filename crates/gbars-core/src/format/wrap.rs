/// Lossless representation of a multi-line wrapped field or qualifier.
///
/// Each element in `segments` is the raw line content after the fixed column prefix
/// (and without the trailing `\n`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WrappedSegments {
    pub segments: Vec<Vec<u8>>,
    /// True if line breaks consume a space (e.g. prose/text qualifiers),
    /// false if segments are concatenated directly (e.g. `/translation`, locations).
    pub join_with_space: bool,
}

impl WrappedSegments {
    pub fn from_single(seg: Vec<u8>, join_with_space: bool) -> Self {
        Self {
            segments: vec![seg],
            join_with_space,
        }
    }

    /// Reconstruct the semantic byte string from the raw segments.
    pub fn semantic_bytes(&self) -> Vec<u8> {
        if self.segments.is_empty() {
            return Vec::new();
        }
        if self.segments.len() == 1 {
            return self.segments[0].clone();
        }
        let total: usize = self.segments.iter().map(|s| s.len()).sum();
        let mut out = Vec::with_capacity(
            total
                + if self.join_with_space {
                    self.segments.len()
                } else {
                    0
                },
        );
        for (i, seg) in self.segments.iter().enumerate() {
            if i > 0 && self.join_with_space {
                out.push(b' ');
            }
            out.extend_from_slice(seg);
        }
        out
    }

    pub fn semantic_string_lossy(&self) -> String {
        String::from_utf8_lossy(&self.semantic_bytes()).into_owned()
    }
}

/// Canonical GenBank / EMBL text wrapper: breaks at the last ASCII space fitting within `max_width`
/// (consuming the space). If no space fits, hard-breaks at `max_width`.
pub fn wrap_text(text: &str, max_width: usize) -> Vec<String> {
    if text.is_empty() {
        return vec![String::new()];
    }
    let bytes = text.as_bytes();
    let mut lines = Vec::new();
    let mut start = 0;
    while start < bytes.len() {
        if bytes.len() - start <= max_width {
            lines.push(text[start..].to_string());
            break;
        }
        // Look for last space at or before start + max_width
        let window_end = start + max_width;
        let mut split_at = None;
        for i in (start..=window_end).rev() {
            if i < bytes.len() && bytes[i] == b' ' {
                split_at = Some(i);
                break;
            }
        }
        if let Some(sp) = split_at
            && sp > start
        {
            lines.push(text[start..sp].to_string());
            start = sp + 1; // consume the space
            continue;
        }
        // Hard wrap at max_width (respecting UTF-8 char boundaries)
        let mut cut = (start + max_width).min(bytes.len());
        while cut > start && !text.is_char_boundary(cut) {
            cut -= 1;
        }
        if cut == start {
            cut = (start + 1).min(bytes.len());
            while cut < bytes.len() && !text.is_char_boundary(cut) {
                cut += 1;
            }
        }
        lines.push(text[start..cut].to_string());
        start = cut;
    }
    lines
}

/// Hard-wrap every `max_width` bytes without consuming spaces (used for `/translation`, etc.).
pub fn wrap_no_space(text: &str, max_width: usize) -> Vec<String> {
    if text.is_empty() {
        return vec![String::new()];
    }
    let mut lines = Vec::new();
    let mut start = 0;
    while start < text.len() {
        let mut cut = (start + max_width).min(text.len());
        while cut > start && !text.is_char_boundary(cut) {
            cut -= 1;
        }
        if cut == start {
            cut = text.len();
        }
        lines.push(text[start..cut].to_string());
        start = cut;
    }
    lines
}

/// Wrap an INSDC location string, breaking after `,` when possible.
pub fn wrap_location(loc: &str, max_width: usize) -> Vec<String> {
    if loc.len() <= max_width {
        return vec![loc.to_string()];
    }
    let bytes = loc.as_bytes();
    let mut lines = Vec::new();
    let mut start = 0;
    while start < bytes.len() {
        if bytes.len() - start <= max_width {
            lines.push(loc[start..].to_string());
            break;
        }
        let window_end = start + max_width;
        let mut split_at = None;
        for i in (start..window_end).rev() {
            if bytes[i] == b',' {
                split_at = Some(i + 1); // keep comma on current line
                break;
            }
        }
        let cut = split_at.unwrap_or_else(|| {
            let mut c = window_end;
            while c > start && !loc.is_char_boundary(c) {
                c -= 1;
            }
            if c == start { window_end } else { c }
        });
        lines.push(loc[start..cut].to_string());
        start = cut;
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wrap_text_consumes_space() {
        let s = "Severe acute respiratory syndrome coronavirus 2 isolate Wuhan-Hu-1";
        let lines = wrap_text(s, 30);
        assert_eq!(
            lines,
            vec![
                "Severe acute respiratory",
                "syndrome coronavirus 2 isolate",
                "Wuhan-Hu-1",
            ]
        );
        let segs = WrappedSegments {
            segments: lines.into_iter().map(|l| l.into_bytes()).collect(),
            join_with_space: true,
        };
        assert_eq!(segs.semantic_string_lossy(), s);
    }

    #[test]
    fn wrap_no_space_roundtrip() {
        let s = "MKVLWAALLVTFLAGCQAKVEQAVETEPEPELRQQTEWQSGQRWELALGRFWDYLRWVQTLSEQVQEELLSSQVTQELRALMDETMKELKAYKSELEEQLTPVAEETRARLSKELQAAQARLGADMEDVCGRLVQYRGEVQAMLGQSTEELRVRLASHLRKLRKRLLRDADDLQKRLAVYQAGAREGAERGLSAIRERLGPLVEQGRVRAATVGSLAGQPLQERAQAWGERLRARMEEMGSRTRDRLDEVKEQVAEVRAKLEEQAQQIRLQAEAFQARLKSWFEPLVEDMQRQWAGLVEKVQAAVGTSAAPVPSDNH";
        let lines = wrap_no_space(s, 58);
        assert_eq!(lines.concat(), s);
    }
}
