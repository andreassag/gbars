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

download_resumable() {
    local url="$1"
    local tmp="$2"
    local max_attempts=10
    local attempt=1
    while true; do
        local rc=0
        curl -fSL --http1.1 -C - --speed-limit 10240 --speed-time 30 "$url" -o "$tmp" || rc=$?
        if (( rc == 0 )); then
            return 0
        fi
        if (( attempt >= max_attempts )); then
            echo "Failed to download $url after $max_attempts attempts (exit $rc)" >&2
            return "$rc"
        fi
        if (( rc == 33 )) && [[ -f "$tmp" ]]; then
            echo "Server rejected byte-range resume (exit 33); restarting download..." >&2
            rm -f "$tmp"
        else
            echo "Download interrupted (exit $rc); resuming attempt $((attempt + 1))/$max_attempts..." >&2
        fi
        sleep 3
        attempt=$((attempt + 1))
    done
}

fetch_ncbi_assembly() {
    local acc="$1"
    local out="$2"
    local keep_gz="$3"
    if [[ -f "$out" ]]; then
        echo "Already present: $out"
        return
    fi
    local prefix="${acc:0:3}"
    local digits="${acc:4:9}"
    local d1="${digits:0:3}"
    local d2="${digits:3:3}"
    local d3="${digits:6:3}"
    local base_url="https://ftp.ncbi.nlm.nih.gov/genomes/all/${prefix}/${d1}/${d2}/${d3}/"
    local subdir
    subdir="$(curl -fsSL --retry 3 --retry-all-errors "$base_url" | grep -oE "${acc}_[^\"/]+/" | head -n 1)"
    if [[ -z "$subdir" ]]; then
        echo "Failed to resolve NCBI FTP directory for $acc at $base_url" >&2
        return 1
    fi
    local asm_name="${subdir%/}"
    local gbff_url="${base_url}${subdir}${asm_name}_genomic.gbff.gz"
    echo "Fetching $acc -> $out"
    local gz_tmp
    if [[ "$keep_gz" == "true" ]]; then
        gz_tmp="${out}.tmp"
    else
        gz_tmp="${out}.gz.tmp"
    fi
    if ! ([[ -f "$gz_tmp" ]] && gzip -t "$gz_tmp" 2>/dev/null); then
        download_resumable "$gbff_url" "$gz_tmp"
    fi
    if ! gzip -t "$gz_tmp"; then
        echo "Downloaded file failed gzip integrity check; removing $gz_tmp so next run starts fresh" >&2
        rm -f "$gz_tmp"
        return 1
    fi
    if [[ "$keep_gz" == "true" ]]; then
        mv "$gz_tmp" "$out"
    else
        gzip -dc "$gz_tmp" > "${out}.tmp"
        mv "${out}.tmp" "$out"
        rm -f "$gz_tmp"
    fi
}

# Expanded large-genome fixtures
fetch_ncbi_assembly "GCF_000146045.2" "$LARGE_DIR/GCF_000146045.2_genomic.gbff" "false"
fetch_ncbi_assembly "GCF_014389245.2" "$LARGE_DIR/GCF_014389245.2_genomic.gbff" "false"
fetch_ncbi_assembly "GCA_014389245.2" "$LARGE_DIR/GCA_014389245.2_genomic.gbff" "false"
# Human GRCh38.p14 kept gzipped on disk (~1.5 GB) to save ~8 GB and exercise streaming .gz
fetch_ncbi_assembly "GCF_000001405.40" "$LARGE_DIR/GCF_000001405.40_genomic.gbff.gz" "true"

echo "All fixtures ready."
