# Workflows & Integrations

This page provides copy-paste templates for running `gbars` in **Nextflow**, **Snakemake**, and **shell pipelines**, as well as quick pointers for **Python plugins**, **C**, and **WebAssembly**.

!!! note "Template versions"
    In the container examples below, replace `<VERSION>` with the `gbars` release tag or container image tag you are using.

---

## Nextflow (DSL2)

Always pass `-k` (`--keep`) when compressing or decompressing in Nextflow processes so staged input files stay intact for work-directory caching, and pass `-T ${task.cpus}` so `gbars` matches the allocated CPUs.

=== "Compress (`gbars/compress`)"

    ```groovy
    process GBARS_COMPRESS {
        tag "$meta.id"
        label 'process_medium'

        container "${ workflow.containerEngine == 'singularity' ? 'oras://ghcr.io/andreassag/gbars:<VERSION>' : 'ghcr.io/andreassag/gbars:<VERSION>' }"

        input:
        tuple val(meta), path(flatfile)

        output:
        tuple val(meta), path("*.gbp"), emit: archive
        path "versions.yml"           , emit: versions

        script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${meta.id}"
        """
        gbars compress \\
            -k \\
            -T ${task.cpus} \\
            ${args} \\
            ${flatfile} \\
            -o ${prefix}.gbp

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gbars: \$(gbars --version | sed 's/gbars //')
        END_VERSIONS
        """
    }
    ```

=== "Decompress (`gbars/decompress`)"

    ```groovy
    process GBARS_DECOMPRESS {
        tag "$meta.id"
        label 'process_low'

        container "${ workflow.containerEngine == 'singularity' ? 'oras://ghcr.io/andreassag/gbars:<VERSION>' : 'ghcr.io/andreassag/gbars:<VERSION>' }"

        input:
        tuple val(meta), path(archive)

        output:
        tuple val(meta), path("*.gbk"), emit: flatfile
        path "versions.yml"           , emit: versions

        script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${meta.id}"
        """
        gbars decompress \\
            -k \\
            -T ${task.cpus} \\
            ${args} \\
            ${archive} \\
            -o ${prefix}.gbk

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gbars: \$(gbars --version | sed 's/gbars //')
        END_VERSIONS
        """
    }
    ```

=== "View / query (`gbars/view`)"

    ```groovy
    process GBARS_VIEW {
        tag "$meta.id"
        label 'process_low'

        container "${ workflow.containerEngine == 'singularity' ? 'oras://ghcr.io/andreassag/gbars:<VERSION>' : 'ghcr.io/andreassag/gbars:<VERSION>' }"

        input:
        tuple val(meta), path(archive)

        output:
        tuple val(meta), path("*.out"), emit: output
        path "versions.yml"           , emit: versions

        script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${meta.id}"
        """
        gbars view ${args} ${archive} > ${prefix}.out

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gbars: \$(gbars --version | sed 's/gbars //')
        END_VERSIONS
        """
    }
    ```

!!! tip "Configuring `gbars view` in Nextflow"
    Pass query or export flags through `ext.args` in your Nextflow config — for example:

    - `ext.args = '--feature CDS --gene rpoB --fasta --translate'`
    - `ext.args = '--region NC_000913:1000-5000 --format gff3'`

---

## Snakemake

A single reusable script can cover `compress`, `decompress`, and `view`, forwarding `snakemake.threads` and any extra flags from `params.extra`.

=== "`scripts/gbars_wrapper.py`"

    ```python
    """Snakemake wrapper for gbars compress, decompress, and view."""

    from snakemake.shell import shell

    extra = snakemake.params.get("extra", "")
    mode = snakemake.params.get("mode", "compress")
    threads = snakemake.threads

    if mode == "compress":
        shell("gbars compress -k -T {threads} {extra} {snakemake.input} -o {snakemake.output}")
    elif mode == "decompress":
        shell("gbars decompress -k -T {threads} {extra} {snakemake.input} -o {snakemake.output}")
    elif mode == "view":
        shell("gbars view {extra} {snakemake.input} > {snakemake.output}")
    else:
        raise ValueError(f"Unsupported gbars wrapper mode: {mode}")
    ```

=== "Example `Snakefile` rules"

    ```python
    rule gbars_compress:
        input:
            "genomes/{sample}.gbff",
        output:
            "archives/{sample}.gbp",
        params:
            mode="compress",
            extra="--level 19",
        threads: 4
        script:
            "scripts/gbars_wrapper.py"

    rule gbars_extract_cds:
        input:
            "archives/{sample}.gbp",
        output:
            "exports/{sample}.cds.faa",
        params:
            mode="view",
            extra="--feature CDS --fasta --translate",
        script:
            "scripts/gbars_wrapper.py"
    ```

---

## Shell Pipelines (`stdin` / `stdout`)

Use `-` for stdin/stdout and `-c` (`--stdout`) to chain `gbars` with other Unix tools without writing temporary files:

```bash
# Compress directly from a download or gzipped stream
gzip -dc large_genome.gbff.gz | gbars compress - -o large_genome.gbp

# Stream a decompressed file into another tool without modifying the archive
gbars decompress -c ecoli.gbp | grep "^LOCUS"

# Check archive integrity and parse the JSON result with jq
gbars test --json ecoli.gbp | jq '.[0].ok'
```

---

## Python Plugins

`gbars` discovers optional plugins through Python's standard `gbars.plugins` entry-point group:

- **Custom storage locations:** Register `open.<scheme>` (for example `open.s3`) so `gbars.open("s3://...")` opens remote archives.
- **Custom export formats:** Register `export.<format>` so `record.export("<format>")` works alongside the built-in exporters.
- **Inspect installed plugins:** Call `gbars.list_plugins()`.

On the command line, any executable named `gbars-<name>` on your `PATH` is automatically available as `gbars <name>`.

---

## C and WebAssembly

If you need to read `.gbp` archives from outside Rust or Python, the repository includes two additional bindings:

=== "C library (`gbars-c`)"

    Exposes a C99 header ([`crates/gbars-c/include/gbars.h`](https://github.com/andreassag/gbars/blob/main/crates/gbars-c/include/gbars.h)) for opening archives, checking integrity, reading archive metadata as JSON, fetching/exporting slices, compressing files, and decompressing files.

    ```bash
    cargo build --release -p gbars-c
    ```

=== "WebAssembly (`gbars-wasm`)"

    Browser/WebAssembly reader bindings built with `wasm-bindgen` (see [`crates/gbars-wasm/README.md`](https://github.com/andreassag/gbars/blob/main/crates/gbars-wasm/README.md)). Requires `wasm-pack` and `clang` (LLVM) on `PATH`.

    ```bash
    wasm-pack build crates/gbars-wasm --target web
    ```
