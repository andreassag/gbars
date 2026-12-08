#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SPECS_DIR="$ROOT_DIR/docs/specs"
DATA_DIR="$ROOT_DIR/crates/gbars-core/data"

mkdir -p "$SPECS_DIR" "$DATA_DIR"

echo "Downloading NCBI GenBank release notes (gbrel.txt)..."
curl -fsSL --retry 3 "https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt" -o "$SPECS_DIR/gbrel.txt"

echo "Downloading EMBL-EBI User Manual (usrman.txt)..."
curl -fsSL --retry 3 "https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt" -o "$SPECS_DIR/usrman.txt"

echo "Downloading INSDC Feature Table Definition..."
curl -fsSL --retry 3 "https://www.insdc.org/submitting-standards/feature-table/" -o "$SPECS_DIR/feature-table.html"

echo "Downloading NCBI genetic codes (gc.prt)..."
curl -fsSL --retry 3 "https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt" -o "$SPECS_DIR/gc.prt"
cp "$SPECS_DIR/gc.prt" "$DATA_DIR/gc.prt"

echo "Done. Specs saved to $SPECS_DIR; gc.prt copied to $DATA_DIR/gc.prt."
