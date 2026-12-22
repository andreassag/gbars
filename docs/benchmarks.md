# Benchmarks

Measured on Linux (`x86_64`) with release builds of `gbars` v0.2.0-rc.1 comparing the default level (**L19**) and fast level (**L3**) against `gzip -6` and `xz -9`.

## How to Read These Numbers

- **`gbars (L19)`** is the default setting and favors the smallest archive size.
- **`gbars (L3)`** is a faster setting suited for temporary storage or quick pipeline steps.
- **Ratio vs Raw** shows how many times smaller the compressed file is than the original text (higher is better).
- **vs `gzip -6`** shows how many times smaller the file is than `gzip -6`.
- Every tested dataset achieved **0 feature fallbacks**, **0 sequence fallbacks**, and an **exact byte-for-byte restore** verified by checksums.

---

## Compression Ratio & Speed

| Dataset | Tool | Raw (B) | Compressed (B) | Ratio vs Raw | vs `gzip -6` | Comp Speed | Decomp Speed |
|---|---|---:|---:|---:|---:|---:|---:|
| `NC_000913.3.gb` (*E. coli* K-12) | **gbars (L19)** | 11,450,917 | **1,278,428** | **8.96x** | **2.54x** | 19.9 MB/s | 87.5 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | gbars (L3) | 11,450,917 | 1,318,183 | 8.69x | 2.46x | 33.9 MB/s | 98.6 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | gzip -6 | 11,450,917 | 3,246,220 | 3.53x | 1.00x | 9.4 MB/s | 297.1 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | xz -9 | 11,450,917 | 2,547,408 | 4.50x | 1.27x | 1.6 MB/s | 79.9 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | **gbars (L19)** | 10,980,605 | **1,260,342** | **8.71x** | **2.55x** | 16.2 MB/s | 73.8 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | gbars (L3) | 10,980,605 | 1,302,209 | 8.43x | 2.46x | 35.0 MB/s | 75.1 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | gzip -6 | 10,980,605 | 3,208,145 | 3.42x | 1.00x | 8.9 MB/s | 291.2 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | xz -9 | 10,980,605 | 2,559,960 | 4.29x | 1.25x | 1.5 MB/s | 81.0 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | **gbars (L19)** | 7,022,574 | **804,705** | **8.73x** | **2.56x** | 11.8 MB/s | 96.3 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | gbars (L3) | 7,022,574 | 829,841 | 8.46x | 2.49x | 44.0 MB/s | 99.1 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | gzip -6 | 7,022,574 | 2,063,221 | 3.40x | 1.00x | 10.2 MB/s | 282.0 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | xz -9 | 7,022,574 | 1,535,272 | 4.57x | 1.34x | 1.9 MB/s | 76.9 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | **gbars (L19)** | 78,517 | **11,740** | **6.69x** | **2.07x** | 9.9 MB/s | 37.0 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | gbars (L3) | 78,517 | 11,901 | 6.60x | 2.04x | 21.2 MB/s | 39.6 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | gzip -6 | 78,517 | 24,265 | 3.24x | 1.00x | 9.2 MB/s | 69.4 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | xz -9 | 78,517 | 20,000 | 3.93x | 1.21x | 0.9 MB/s | 28.2 MB/s |
| `sarscov2_200.gb` (200x SARS-CoV-2) | **gbars (L19)** | 10,738,353 | **63,891** | **168.07x** | **57.11x** | 14.3 MB/s | 160.4 MB/s |
| `sarscov2_200.gb` (200x SARS-CoV-2) | gbars (L3) | 10,738,353 | 84,501 | 127.08x | 43.18x | 65.6 MB/s | 158.1 MB/s |
| `sarscov2_200.gb` (200x SARS-CoV-2) | gzip -6 | 10,738,353 | 3,648,938 | 2.94x | 1.00x | 8.2 MB/s | 251.4 MB/s |
| `sarscov2_200.gb` (200x SARS-CoV-2) | xz -9 | 10,738,353 | 127,348 | 84.32x | 28.65x | 5.2 MB/s | 656.3 MB/s |
| `S_cerevisiae_R64.gbff` (17-chr yeast, 33 MB) | **gbars (L19)** | 33,027,759 | **4,226,205** | **7.81x** | **2.21x** | 10.7 MB/s | 132.4 MB/s |
| `S_cerevisiae_R64.gbff` (17-chr yeast, 33 MB) | gbars (L3) | 33,027,759 | 4,490,983 | 7.35x | 2.08x | 47.1 MB/s | 128.1 MB/s |
| `S_cerevisiae_R64.gbff` (17-chr yeast, 33 MB) | gzip -6 | 33,027,759 | 9,345,150 | 3.53x | 1.00x | 9.9 MB/s | 294.6 MB/s |
| `S_cerevisiae_R64.gbff` (17-chr yeast, 33 MB) | xz -9 | 33,027,759 | 6,764,324 | 4.88x | 1.38x | 1.3 MB/s | 79.6 MB/s |

Closely related cohorts like `sarscov2_200.gb` compress dramatically smaller because `gbars` groups shared annotations and aligns similar sequences across records.

---

## Random-Access Query & Slice Speed

| Dataset | Operation | Time |
|---|---|---:|
| `NC_000913.3.gb` (11.45 MB) | `gbars view --region NC_000913:1000-5000` | **47.6 ms** |
| `NC_000913.3.gb` (11.45 MB) | `gbars view --feature CDS --gene rpoB --fasta --translate` | **25.1 ms** |
| `S_cerevisiae_R64.gbff` (33.03 MB, 17 chromosomes) | `gbars view --region NC_001133:10000-15000` | **16.8 ms** |
| `S_cerevisiae_R64.gbff` (33.03 MB, 17 chromosomes) | `gbars view --feature CDS --gene ACT1 --fasta --translate` | **23.5 ms** |

---

## Run Benchmarks Yourself

From a clone of the repository:

```bash
# Download public benchmark fixtures
./scripts/fetch_fixtures.sh

# Build the release binary and Python package, then run the benchmark script
make build
uv run python scripts/benchmark.py
```

The benchmark script compares `gbars` against `gzip -6`, `xz -9`, and (if the optional `zstandard` package is installed) `zstd -19`.
