use crate::format::Feature;

#[derive(Debug, Clone, Default)]
pub struct QueryFilter {
    pub accession: Option<String>,
    pub feature_key: Option<String>,
    pub gene: Option<String>,
    pub locus_tag: Option<String>,
    /// Case-insensitive substring (or exact) match on `/product`.
    pub product: Option<String>,
    /// Arbitrary `(qualifier_name, value)` exact filters.
    pub qualifiers: Vec<(String, String)>,
}

impl QueryFilter {
    pub fn is_empty(&self) -> bool {
        self.accession.is_none() && !self.has_feature_predicates()
    }

    pub fn has_feature_predicates(&self) -> bool {
        self.feature_key.is_some()
            || self.gene.is_some()
            || self.locus_tag.is_some()
            || self.product.is_some()
            || !self.qualifiers.is_empty()
    }
}

#[derive(Debug, Clone)]
pub struct QueryHit {
    pub record_id: u32,
    pub feat_idx: u32,
    pub feature: Feature,
    pub accession: Option<String>,
}

/// Helper to check if a `Feature` satisfies all predicates in `QueryFilter`.
pub fn feature_matches(feat: &Feature, filter: &QueryFilter) -> bool {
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
    true
}
