# Python API Reference

The `gbars` Python package wraps the Rust `gbars-core` engine via `PyO3` (`abi3-py310`), exposing zero-copy proxy objects (`Record`, `Feature`) without ASCII serialization overhead.

## Usage Patterns

```python
import gbars

# Compress multiple files with thread control and index an extra qualifier
gbars.compress(
    ["NC_045512.2.gb", "MN908947.3.embl"],
    "bundle.gbp",
    level=19,
    threads=0,
    index_mode="compact",
    index_qualifiers=["EC_number"],
)

with gbars.open("bundle.gbp") as arch:
    # Verify block and full-file XXH3 checksums without writing files
    arch.verify()

    # Iterate all records
    for rec in arch.records():
        print(rec.accession, rec.length, rec.organism)

    # Fetch 1-based inclusive region
    spike_region = arch.fetch("NC_045512", 21563, 25384)
    bio_rec = spike_region.to_biopython()

    # Query features directly
    for feat in arch.query(feature="CDS", product="surface glycoprotein"):
        print(feat.location, len(feat.extract()), feat.translate()[:20])
```

## API Reference

::: gbars
    options:
      members:
        - compress
        - decompress
        - open
        - validate
        - Archive
        - Record
        - Feature
        - Diagnostic
