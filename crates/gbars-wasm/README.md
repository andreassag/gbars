# `gbars-wasm`

WebAssembly reader bindings for `.gbp` archives, built with `wasm-bindgen` so you can inspect, query, verify, and extract archives in the browser or other WebAssembly runtimes.

## Prerequisites

- [`wasm-pack`](https://rustwasm.github.io/wasm-pack/)
- `clang` (LLVM) on your `PATH` (required to compile `zstd-sys` for `wasm32-unknown-unknown`)

## Build

```bash
wasm-pack build crates/gbars-wasm --target web
```

## Main API (`WasmArchive`)

- `new WasmArchive(bytes)` — Open a `.gbp` archive from a `Uint8Array`.
- `record_count()` / `file_count()` — Return record and file counts.
- `info_json()` — Return archive size, raw size, file count, record count, and block count as JSON.
- `fetch(accession, start?, end?, format?)` — Slice a record (1-based inclusive) and optionally export to another format (e.g., `"gff3"`, `"fasta"`, `"embl"`).
- `query_json(feature?, gene?, product?)` — Query features and return matches as JSON.
- `decompress_file(file_id)` — Restore the exact original bytes for a file inside the archive.
- `verify()` — Verify archive checksums.
