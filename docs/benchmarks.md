# Benchmarks

Measured on Linux (`x86_64`) via `uv run python scripts/benchmark.py` (comparing `gbars` level 19 default and level 3 against `gzip -6`, `zstd -19`, and `xz -9`):

## Compression Ratio & Throughput

| Dataset | Tool | Raw (B) | Compressed (B) | Ratio vs Raw | vs gzip -6 | Comp Speed | Decomp Speed |
|---|---|---:|---:|---:|---:|---:|---:|
| `NC_000913.3.gb` (*E. coli* K-12) | **gbars (L19)** | 11,450,917 | **1,508,450** | **7.59x** | **2.15x** | 12.3 MB/s | 56.9 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | gbars (L3) | 11,450,917 | 1,605,631 | 7.13x | 2.02x | 31.2 MB/s | 47.0 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | gzip -6 | 11,450,917 | 3,239,492 | 3.53x | 1.00x | 8.9 MB/s | 208.3 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | zstd -19 | 11,450,917 | 2,751,844 | 4.16x | 1.18x | 1.1 MB/s | 512.7 MB/s |
| `NC_000913.3.gb` (*E. coli* K-12) | xz -9 | 11,450,917 | 2,547,408 | 4.50x | 1.27x | 1.2 MB/s | 68.6 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | **gbars (L19)** | 10,980,605 | **1,425,516** | **7.70x** | **2.25x** | 13.4 MB/s | 56.5 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | gbars (L3) | 10,980,605 | 1,495,977 | 7.34x | 2.14x | 33.3 MB/s | 52.4 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | gzip -6 | 10,980,605 | 3,200,900 | 3.43x | 1.00x | 8.2 MB/s | 182.2 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | zstd -19 | 10,980,605 | 2,727,418 | 4.03x | 1.17x | 1.1 MB/s | 528.9 MB/s |
| `U00096.3.embl` (*E. coli* EMBL) | xz -9 | 10,980,605 | 2,559,960 | 4.29x | 1.25x | 1.2 MB/s | 67.8 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | **gbars (L19)** | 7,022,574 | **828,363** | **8.48x** | **2.47x** | 9.3 MB/s | 69.3 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | gbars (L3) | 7,022,574 | 869,098 | 8.08x | 2.36x | 36.5 MB/s | 68.9 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | gzip -6 | 7,022,574 | 2,049,131 | 3.43x | 1.00x | 9.8 MB/s | 309.5 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | zstd -19 | 7,022,574 | 1,683,859 | 4.17x | 1.22x | 1.6 MB/s | 791.8 MB/s |
| `GCF_062107150.1.gbff` (38-contig WGS) | xz -9 | 7,022,574 | 1,535,272 | 4.57x | 1.33x | 1.5 MB/s | 84.0 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | **gbars (L19)** | 78,517 | **13,005** | **6.04x** | **1.95x** | 11.9 MB/s | 41.9 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | gbars (L3) | 78,517 | 13,213 | 5.94x | 1.92x | 27.8 MB/s | 47.2 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | gzip -6 | 78,517 | 25,316 | 3.10x | 1.00x | 10.9 MB/s | 226.1 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | zstd -19 | 78,517 | 22,696 | 3.46x | 1.12x | 2.5 MB/s | 525.8 MB/s |
| `NC_045512.2.gb` (SARS-CoV-2) | xz -9 | 78,517 | 20,000 | 3.93x | 1.27x | 1.2 MB/s | 61.7 MB/s |

## Random-Access Query Latency (`NC_000913.3.gb`, 11.45 MB)

- `gbars.open` + `fetch("NC_000913", 1000, 5000)`: **82.28 ms**
- `gbars.open` + `query(feature="CDS", gene="rpoB")`: **62.60 ms**
- `gzip.decompress` + `Bio.SeqIO.read` + feature scan: **677.24 ms**
