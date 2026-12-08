#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SMALL_DIR="$ROOT_DIR/tests/fixtures"
LARGE_DIR="$ROOT_DIR/tests/fixtures/large"

mkdir -p "$SMALL_DIR" "$LARGE_DIR"

fetch_gb() {
    local acc="$1"
    local out="$2"
    if [[ -f "$out" ]]; then
        echo "Already present: $out"
        return
    fi
    echo "Fetching GenBank $acc -> $out"
    curl -fsSL --retry 3 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=gbwithparts&retmode=text" -o "$out"
}

fetch_embl() {
    local acc="$1"
    local out="$2"
    if [[ -f "$out" ]]; then
        echo "Already present: $out"
        return
    fi
    echo "Fetching EMBL $acc -> $out"
    curl -fsSL --retry 3 "https://www.ebi.ac.uk/ena/browser/api/embl/${acc}?download=true" -o "$out"
}

# Small committed fixtures
fetch_gb "NC_045512.2" "$SMALL_DIR/NC_045512.2.gb"
fetch_embl "MN908947.3" "$SMALL_DIR/MN908947.3.embl"
fetch_gb "NC_001133.9" "$SMALL_DIR/NC_001133.9.gb"
fetch_embl "X56734.1" "$SMALL_DIR/X56734.embl"

# Large git-ignored fixtures
fetch_gb "NC_000913.3" "$LARGE_DIR/NC_000913.3.gb"
fetch_embl "U00096.3" "$LARGE_DIR/U00096.3.embl"

# Multi-contig draft bacterial assembly (38 contigs, RefSeq Scaffold-level)
WGS_OUT="$LARGE_DIR/GCF_062107150.1_genomic.gbff"
if [[ ! -f "$WGS_OUT" ]]; then
    echo "Fetching RefSeq WGS assembly GCF_062107150.1 -> $WGS_OUT"
    curl -fsSL --retry 3 \
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/062/107/150/GCF_062107150.1_ASM62107150v1/GCF_062107150.1_ASM62107150v1_genomic.gbff.gz" \
        | gzip -dc > "$WGS_OUT"
else
    echo "Already present: $WGS_OUT"
fi

echo "All fixtures ready."
