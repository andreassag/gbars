from __future__ import annotations

import ast
import gzip
import sys
from pathlib import Path

import gbars
import pytest
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures"


def test_roundtrip_genbank_and_embl(tmp_path: Path) -> None:
    for rel in ["NC_045512.2.gb", "MN908947.3.embl", "edge/crlf.gb"]:
        src = FIXTURES / rel
        gbp = tmp_path / f"{src.name}.gbp"
        out = tmp_path / f"{src.name}.out"
        gbars.compress(src, gbp)
        gbars.decompress(gbp, out)
        assert src.read_bytes() == out.read_bytes()


def test_roundtrip_gzip_and_multifile(tmp_path: Path) -> None:
    gz_src = FIXTURES / "edge" / "NC_045512.2.gb.gz"
    gbp = tmp_path / "gz.gbp"
    out = tmp_path / "out.gb"
    gbars.compress(gz_src, gbp)
    gbars.decompress(gbp, out)
    assert out.read_bytes() == gzip.decompress(gz_src.read_bytes())

    multi_gbp = tmp_path / "multi.gbp"
    out_dir = tmp_path / "multi_out"
    gbars.compress(
        [FIXTURES / "NC_045512.2.gb", FIXTURES / "MN908947.3.embl"],
        multi_gbp,
    )
    gbars.decompress(multi_gbp, out_dir)
    assert (out_dir / "NC_045512.2.gb").read_bytes() == (FIXTURES / "NC_045512.2.gb").read_bytes()
    assert (out_dir / "MN908947.3.embl").read_bytes() == (FIXTURES / "MN908947.3.embl").read_bytes()


def test_open_fetch_query_and_feature_methods(tmp_path: Path) -> None:
    src = FIXTURES / "NC_045512.2.gb"
    gbp = tmp_path / "cov2.gbp"
    gbars.compress(src, gbp)

    with gbars.open(gbp) as arch:
        assert len(arch) == 1
        info = arch.info()
        assert info["record_count"] == 1
        assert info["fallbacks"] == {"features": 0, "sequence": 0}

        recs = list(arch.records())
        assert len(recs) == 1
        rec = recs[0]
        assert rec.accession == "NC_045512"
        assert rec.version == "NC_045512.2"
        assert rec.length == 29903
        assert rec.topology == "linear"
        assert len(rec.sequence) == 29903

        sliced = arch.fetch("NC_045512", 250, 5000)
        assert sliced.length == 4751
        assert sliced.sequence == rec.sequence[249:5000]

        hits = arch.query(feature="CDS", gene="S")
        assert len(hits) == 1
        spike = hits[0]
        assert spike.key == "CDS"
        assert spike.qualifiers["gene"] == ["S"]
        dna = spike.extract()
        assert len(dna) == 3822
        pep = spike.translate()
        assert pep is not None
        assert pep.startswith("MFVFLVLLPLVSSQ")
        assert spike.qualifiers["translation"] == [pep]

        # Substring query on /product
        prod_hits = arch.query(feature="CDS", product="surface glycoprotein")
        assert len(prod_hits) == 1


def test_biopython_parity(tmp_path: Path) -> None:
    src = FIXTURES / "NC_045512.2.gb"
    gbp = tmp_path / "cov2.gbp"
    gbars.compress(src, gbp)

    bio_orig = SeqIO.read(src, "genbank")  # type: ignore[no-untyped-call]
    with gbars.open(gbp) as arch:
        rec = arch.fetch("NC_045512")
        bio_gbars = rec.to_biopython()
        assert str(bio_gbars.seq) == str(bio_orig.seq)
        assert bio_gbars.id == bio_orig.id
        assert len(bio_gbars.features) == len(bio_orig.features)
        assert [f.type for f in bio_gbars.features] == [f.type for f in bio_orig.features]

    # EMBL record -> to_biopython() (via GenBank conversion)
    embl_src = FIXTURES / "MN908947.3.embl"
    embl_gbp = tmp_path / "embl.gbp"
    gbars.compress(embl_src, embl_gbp)
    with gbars.open(embl_gbp) as arch:
        rec = arch.fetch("MN908947")
        bio_embl = rec.to_biopython()
        assert len(bio_embl.seq) == 29903


def test_ecoli_random_access(tmp_path: Path) -> None:
    ecoli = FIXTURES / "large" / "NC_000913.3.gb"
    if not ecoli.exists():
        pytest.skip("NC_000913.3.gb not present")
    gbp = tmp_path / "ecoli.gbp"
    gbars.compress(ecoli, gbp)
    with gbars.open(gbp) as arch:
        hits = arch.query(feature="CDS", gene="rpoB")
        assert len(hits) == 1
        rpob = hits[0]
        pep = rpob.translate()
        assert pep is not None and pep.startswith("MVYSYTEKKR")
        tr = rpob.qualifiers["translation"][0]
        assert tr is not None and tr.startswith("MVYSYTEKKR")


def test_stubs_and_py_typed() -> None:
    pkg_dir = ROOT / "python" / "gbars"
    assert (pkg_dir / "py.typed").is_file()
    pyi = (pkg_dir / "__init__.pyi").read_text()
    ast.parse(pyi)


def test_validate_and_custom_index_and_errors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # 1. validate() on valid & invalid files
    diags = gbars.validate(FIXTURES / "NC_045512.2.gb")
    assert all(d.severity != "error" for d in diags)

    bad = tmp_path / "bad.gb"
    bad.write_text("NOT A RECORD\n")
    bad_diags = gbars.validate(bad)
    assert len(bad_diags) == 1
    assert bad_diags[0].rule_id == "REC000"
    assert bad_diags[0].severity == "error"
    assert "REC000" in str(bad_diags[0])

    # 2. Custom index_qualifiers + arbitrary kwarg query + slice + cross-format
    gbp = tmp_path / "custom.gbp"
    gbars.compress(
        FIXTURES / "NC_045512.2.gb",
        gbp,
        level=3,
        index_qualifiers=["db_xref"],
    )
    with gbars.open(gbp) as arch:
        info = arch.info()
        assert "db_xref" in info["indexed_qualifiers"]
        hits = arch.query(feature="CDS", db_xref="GeneID:43740568")
        assert len(hits) == 1
        assert hits[0].strand == 1

        rec = arch.fetch("NC_045512")
        sub = rec.slice(1, 500)
        assert sub.length == 500
        assert "ID   NC_045512;" in sub.to_embl()

        with pytest.raises(KeyError):
            arch.fetch("NONEXISTENT_ACCESSION")

    # Closed archive raises ValueError
    with pytest.raises(ValueError, match="closed"):
        arch.fetch("NC_045512")

    # Missing Biopython gives helpful ImportError
    monkeypatch.setitem(sys.modules, "Bio", None)
    with gbars.open(gbp) as arch2:
        rec2 = arch2.fetch("NC_045512")
        with pytest.raises(ImportError, match="gbars\\[biopython\\]"):
            rec2.to_biopython()


def test_m1_plugins_extensions_and_no_internal_zstd(tmp_path: Path) -> None:
    from gbars import _gbars  # type: ignore[attr-defined]

    assert not hasattr(_gbars, "_zstd_compress")
    assert not hasattr(_gbars, "_zstd_decompress")
    assert isinstance(gbars.list_plugins(), list)

    with pytest.raises(ValueError, match="No gbars plugin installed for URI scheme 's3://'"):
        gbars.open("s3://bucket/nonexistent.gbp")

    gbp = tmp_path / "cov2.gbp"
    gbars.compress(FIXTURES / "NC_045512.2.gb", gbp)
    with gbars.open(gbp) as arch:
        info = arch.info()
        assert "compat_flags" in info
        assert "incompat_flags" in info
        assert info["extension_section_ids"] == []
        assert arch.extension_sections() == []
        assert arch.read_extension_section(0x8001) is None


def test_m2_exports_queries_and_merge_append_repack(tmp_path: Path) -> None:
    gbp1 = tmp_path / "cov2.gbp"
    gbp2 = tmp_path / "embl.gbp"
    merged = tmp_path / "merged.gbp"
    repacked = tmp_path / "repacked.gbp"

    gbars.compress(FIXTURES / "NC_045512.2.gb", gbp1, level=3, train_dict=True)
    gbars.compress(FIXTURES / "MN908947.3.embl", gbp2, level=3)

    with gbars.open(gbp1) as arch:
        rec = arch.fetch("NC_045512")
        assert "##gff-version 3" in rec.to_gff3()
        assert "gene_id" in rec.to_gtf()
        assert "NC_045512.2\t" in rec.to_bed()
        assert rec.to_fasta().startswith(">NC_045512.2")
        assert '"accession"' in rec.to_json()
        assert rec.to_dict()["accession"] == "NC_045512"
        assert "##gff-version 3" in rec.export_format("gff3")
        assert "##gff-version 3" in rec.export("gff3")

        hits = arch.query(
            feature="CDS",
            region=(21500, 25500),
            organism="coronavirus",
            qualifier_prefixes={"gene": "S"},
            qualifier_regexes={"product": "surface.*protein"},
        )
        assert len(hits) == 1

    gbars.merge([gbp1, gbp2], merged, level=3)
    gbars.append(merged, FIXTURES / "edge" / "uniprot.dat", level=3)
    gbars.repack(merged, repacked, level=3)

    with gbars.open(repacked) as arch_final:
        arch_final.verify()
        assert arch_final.info()["file_count"] == 3

    lz_gbp = tmp_path / "lz_opts.gbp"
    lz_repacked = tmp_path / "lz_repacked.gbp"
    gbars.compress(
        FIXTURES / "NC_045512.2.gb",
        lz_gbp,
        level=19,
        dna_codec="lz",
        repeat_dict=False,
    )
    gbars.repack(lz_gbp, lz_repacked, level=3, dna_codec="2bit")
    with gbars.open(lz_repacked) as arch_lz:
        arch_lz.verify()
