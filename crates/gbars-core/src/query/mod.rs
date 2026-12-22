use crate::container::spatial::ranges_overlap;
use crate::error::{GbarsError, Result};
use crate::format::{Feature, Record};

#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum QualifierMatch {
    Exact(String),
    Prefix(String),
    Regex(String),
}

#[derive(Debug, Clone, Default)]
#[non_exhaustive]
pub struct QueryFilter {
    pub accession: Option<String>,
    pub feature_key: Option<String>,
    pub gene: Option<String>,
    pub locus_tag: Option<String>,
    /// Case-insensitive substring (or exact) match on `/product`.
    pub product: Option<String>,
    /// Arbitrary `(qualifier_name, value)` exact filters.
    pub qualifiers: Vec<(String, String)>,
    /// 1-based inclusive genomic region filter `(start, end)`.
    pub region: Option<(u64, u64)>,
    /// Case-insensitive substring match on record organism.
    pub organism: Option<String>,
    /// Case-insensitive substring match on record taxonomy lineage.
    pub taxonomy: Option<String>,
    /// Qualifier pattern filters (`Exact`, `Prefix`, `Regex`).
    pub qualifier_patterns: Vec<(String, QualifierMatch)>,
}

impl QueryFilter {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_accession(mut self, accession: impl Into<String>) -> Self {
        self.accession = Some(accession.into());
        self
    }

    pub fn with_feature_key(mut self, feature_key: impl Into<String>) -> Self {
        self.feature_key = Some(feature_key.into());
        self
    }

    pub fn with_gene(mut self, gene: impl Into<String>) -> Self {
        self.gene = Some(gene.into());
        self
    }

    pub fn with_locus_tag(mut self, locus_tag: impl Into<String>) -> Self {
        self.locus_tag = Some(locus_tag.into());
        self
    }

    pub fn with_product(mut self, product: impl Into<String>) -> Self {
        self.product = Some(product.into());
        self
    }

    pub fn with_qualifier(mut self, name: impl Into<String>, value: impl Into<String>) -> Self {
        self.qualifiers.push((name.into(), value.into()));
        self
    }

    pub fn with_region(mut self, start: u64, end: u64) -> Self {
        self.region = Some((start, end));
        self
    }

    pub fn with_organism(mut self, organism: impl Into<String>) -> Self {
        self.organism = Some(organism.into());
        self
    }

    pub fn with_taxonomy(mut self, taxonomy: impl Into<String>) -> Self {
        self.taxonomy = Some(taxonomy.into());
        self
    }

    pub fn with_qualifier_prefix(
        mut self,
        name: impl Into<String>,
        prefix: impl Into<String>,
    ) -> Self {
        self.qualifier_patterns
            .push((name.into(), QualifierMatch::Prefix(prefix.into())));
        self
    }

    pub fn with_qualifier_regex(
        mut self,
        name: impl Into<String>,
        pattern: impl Into<String>,
    ) -> Self {
        self.qualifier_patterns
            .push((name.into(), QualifierMatch::Regex(pattern.into())));
        self
    }

    pub fn is_empty(&self) -> bool {
        self.accession.is_none() && !self.has_feature_predicates()
    }

    pub fn has_feature_predicates(&self) -> bool {
        self.feature_key.is_some()
            || self.gene.is_some()
            || self.locus_tag.is_some()
            || self.product.is_some()
            || !self.qualifiers.is_empty()
            || self.region.is_some()
            || self.organism.is_some()
            || self.taxonomy.is_some()
            || !self.qualifier_patterns.is_empty()
    }

    pub fn compile_regexes(&self) -> Result<Vec<(String, regex::Regex)>> {
        let mut out = Vec::new();
        for (qn, m) in &self.qualifier_patterns {
            if let QualifierMatch::Regex(pat) = m {
                let re = regex::Regex::new(pat)
                    .map_err(|e| GbarsError::Format(format!("invalid regex '{pat}': {e}")))?;
                out.push((qn.clone(), re));
            }
        }
        Ok(out)
    }
}

#[derive(Debug, Clone)]
pub struct QueryHit {
    pub record_id: u32,
    pub feat_idx: u32,
    pub feature: Feature,
    pub accession: Option<String>,
}

pub fn record_header_matches(rec: &Record, filter: &QueryFilter) -> bool {
    if let Some(org) = &filter.organism {
        let org_lower = org.to_ascii_lowercase();
        let matched = rec
            .header
            .organism()
            .map(|o| o.to_ascii_lowercase().contains(&org_lower))
            .unwrap_or(false);
        if !matched {
            return false;
        }
    }
    if let Some(tax) = &filter.taxonomy {
        let tax_lower = tax.to_ascii_lowercase();
        let matched = rec
            .header
            .taxonomy()
            .iter()
            .any(|t| t.to_ascii_lowercase().contains(&tax_lower));
        if !matched {
            return false;
        }
    }
    true
}

pub fn feature_overlaps_region(feat: &Feature, start: u64, end: u64, is_circular: bool) -> bool {
    let Some((fs, fe)) = feat.location.span() else {
        return false;
    };
    ranges_overlap(fs, fe, start, end, is_circular)
}

/// Helper to check if a `Feature` satisfies all predicates in `QueryFilter`.
pub fn feature_matches(feat: &Feature, filter: &QueryFilter) -> bool {
    let compiled = filter.compile_regexes().unwrap_or_default();
    feature_matches_with_regexes(feat, filter, &compiled, false)
}

pub fn feature_matches_with_regexes(
    feat: &Feature,
    filter: &QueryFilter,
    compiled_regexes: &[(String, regex::Regex)],
    is_circular: bool,
) -> bool {
    if let Some((rs, re)) = filter.region
        && !feature_overlaps_region(feat, rs, re, is_circular)
    {
        return false;
    }
    if let Some(fk) = &filter.feature_key
        && feat.key != *fk
    {
        return false;
    }
    if let Some(g) = &filter.gene
        && !feat
            .qualifiers
            .iter()
            .any(|q| q.name == "gene" && q.value.as_deref() == Some(g.as_str()))
    {
        return false;
    }
    if let Some(lt) = &filter.locus_tag
        && !feat
            .qualifiers
            .iter()
            .any(|q| q.name == "locus_tag" && q.value.as_deref() == Some(lt.as_str()))
    {
        return false;
    }
    if let Some(prod) = &filter.product {
        let prod_lower = prod.to_ascii_lowercase();
        if !feat.qualifiers.iter().any(|q| {
            q.name == "product"
                && q.value
                    .as_deref()
                    .map(|v| v.to_ascii_lowercase().contains(&prod_lower))
                    .unwrap_or(false)
        }) {
            return false;
        }
    }
    for (qn, qv) in &filter.qualifiers {
        if !feat
            .qualifiers
            .iter()
            .any(|q| q.name == *qn && q.value.as_deref() == Some(qv.as_str()))
        {
            return false;
        }
    }
    let mut re_idx = 0usize;
    for (qn, pat) in &filter.qualifier_patterns {
        match pat {
            QualifierMatch::Exact(v) => {
                if !feat
                    .qualifiers
                    .iter()
                    .any(|q| q.name == *qn && q.value.as_deref() == Some(v.as_str()))
                {
                    return false;
                }
            }
            QualifierMatch::Prefix(pref) => {
                if !feat.qualifiers.iter().any(|q| {
                    q.name == *qn
                        && q.value
                            .as_deref()
                            .map(|v| v.starts_with(pref.as_str()))
                            .unwrap_or(false)
                }) {
                    return false;
                }
            }
            QualifierMatch::Regex(_) => {
                if let Some((_, re)) = compiled_regexes.get(re_idx) {
                    re_idx += 1;
                    if !feat.qualifiers.iter().any(|q| {
                        q.name == *qn && q.value.as_deref().map(|v| re.is_match(v)).unwrap_or(false)
                    }) {
                        return false;
                    }
                }
            }
        }
    }
    true
}
