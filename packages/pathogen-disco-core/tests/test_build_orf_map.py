"""Comprehensive unit tests for pathogen_disco.consensus.orf_map (build-orf-map)."""

from __future__ import annotations

import csv
from pathlib import Path

import polars as pl
import pytest

from pathogen_disco.consensus.orf_map import ORF_MAP_FULL_COLS, run_build_orf_map
from pathogen_disco.schemas.evidence import (
    ORF_MAP_COLS,
    SchemaValidationError,
    read_orf_map,
)


def _write_gff3(
    path: Path,
    rows: list[tuple[str, str, str, int, int, float | str, str, int | str, str]],
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write("##gff-version 3\n")
        for seqid, source, ftype, start, end, score, strand, phase, attrs in rows:
            fh.write(
                f"{seqid}\t{source}\t{ftype}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attrs}\n"
            )
    return path


def _write_fasta(path: Path, seqs: list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for sid, seq in seqs:
            fh.write(f">{sid}\n{seq}\n")
    return path


def _write_faa(path: Path, records: list[tuple[str, str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for hid, comment, seq in records:
            hdr = f">{hid} {comment}".strip() if comment else f">{hid}"
            fh.write(f"{hdr}\n{seq}\n")
    return path


def test_build_orf_map_schema_30aa_boundary_and_tsv_roundtrip(tmp_path: Path) -> None:
    gff = _write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_1", "Pyrodigal_gv", "CDS", 1, 90, 30.0, "+", 0, "ID=1_1"),
            ("k141_1", "Pyrodigal_gv", "CDS", 100, 186, 25.0, "+", 0, "ID=1_2"),
            ("k141_2", "Pyrodigal_gv", "CDS", 10, 460, 80.5, "-", 0, "ID=2_1"),
        ],
    )
    out_pq = tmp_path / "orf_map.parquet"
    out_tsv = tmp_path / "orf_map.tsv"
    df = run_build_orf_map(
        sample_id="S1",
        pyrodigal_gff=gff,
        out_parquet=out_pq,
        out_tsv=out_tsv,
    )

    assert df.columns == ORF_MAP_FULL_COLS
    assert df.columns[:10] == ORF_MAP_COLS
    assert df.height == 3
    assert df.filter(pl.col("start") == 1)["aa_length_est"].to_list() == [30]
    assert df.filter(pl.col("start") == 1)["retained_for_diamond"].to_list() == [True]
    assert df.filter(pl.col("start") == 100)["aa_length_est"].to_list() == [29]
    assert df.filter(pl.col("start") == 100)["retained_for_diamond"].to_list() == [False]

    with out_tsv.open("r", encoding="utf-8") as fh:
        tsv_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["retained_for_diamond"] for r in tsv_rows] == ["yes", "no", "yes"]

    # Both Parquet and TSV round-trip through M1 schema validator
    pq_loaded = read_orf_map(out_pq)
    tsv_loaded = read_orf_map(out_tsv)
    assert pq_loaded.equals(tsv_loaded)


def test_multi_caller_dedup_priority_and_overlap_boundaries(tmp_path: Path) -> None:
    # TransDecoder must beat Pyrodigal even when Pyrodigal has higher score (120 > 60)
    pyro = _write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_ov", "Pyrodigal_gv", "CDS", 100, 1000, 120.0, "+", 0, "ID=p_1"),
            ("k141_ov", "Pyrodigal_gv", "CDS", 1020, 1180, 25.0, "+", 0, "ID=p_2"),
            # Exact 50.0% boundary: [100..299] (200 bp) vs [200..599] (400 bp) -> overlap 100/200 = 0.50
            ("k141_50", "Pyrodigal_gv", "CDS", 100, 299, 40.0, "+", 0, "ID=p_50"),
            # Exact 49.5% boundary: [100..299] (200 bp) vs [201..600] (400 bp) -> overlap 99/200 = 0.495
            ("k141_495", "Pyrodigal_gv", "CDS", 100, 299, 40.0, "+", 0, "ID=p_495"),
        ],
    )
    td = _write_gff3(
        tmp_path / "td.gff3",
        [
            ("k141_ov", "TransDecoder", "CDS", 103, 1000, 60.0, "+", 0, "ID=td_1;Parent=m.1"),
            ("k141_50", "TransDecoder", "CDS", 200, 599, 60.0, "+", 0, "ID=td_50"),
            ("k141_495", "TransDecoder", "CDS", 201, 600, 60.0, "+", 0, "ID=td_495"),
        ],
    )
    df = run_build_orf_map(
        sample_id="S_DEDUP",
        pyrodigal_gff=pyro,
        transdecoder_gff=td,
    )
    assert df.filter(pl.col("parent_contig") == "k141_ov")["start"].to_list() == [103, 1020]
    assert df.filter(pl.col("parent_contig") == "k141_ov")["caller"].to_list() == [
        "transdecoder",
        "pyrodigal",
    ]
    assert df.filter(pl.col("parent_contig") == "k141_50").height == 1
    assert df.filter(pl.col("parent_contig") == "k141_495").height == 2


def test_opposite_strand_and_multi_exon_spliced_parent_grouping(tmp_path: Path) -> None:
    pyro = _write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_anti", "Pyrodigal_gv", "CDS", 100, 700, 50.0, "+", 0, "ID=1_1"),
            ("k141_anti", "Pyrodigal_gv", "CDS", 100, 700, 48.0, "-", 0, "ID=1_2"),
            # Fragmented prokaryotic call overlapping spliced MetaEuk exon 1
            ("k141_spliced", "Pyrodigal_gv", "CDS", 100, 400, 90.0, "+", 0, "ID=p_frag"),
        ],
    )
    metaeuk = _write_gff3(
        tmp_path / "metaeuk.gff3",
        [
            # Two CDS exons sharing Parent=gene1: [100..399] (300 bp) + [600..899] (300 bp) = 600 nt
            ("k141_spliced", "MetaEuk", "CDS", 100, 399, 75.0, "+", 0, "ID=me_e1;Parent=gene1"),
            ("k141_spliced", "MetaEuk", "CDS", 600, 899, 82.0, "+", 0, "ID=me_e2;Parent=gene1"),
        ],
    )
    df = run_build_orf_map(
        sample_id="S_SPLICE",
        pyrodigal_gff=pyro,
        metaeuk_gff=metaeuk,
    )
    anti = df.filter(pl.col("parent_contig") == "k141_anti")
    assert anti.height == 2
    assert set(anti["strand"].to_list()) == {"+", "-"}

    spliced = df.filter(pl.col("parent_contig") == "k141_spliced")
    assert spliced.height == 1
    assert spliced["caller"].to_list() == ["metaeuk"]
    assert spliced["start"].to_list() == [100]
    assert spliced["end"].to_list() == [899]
    assert spliced["nt_length"].to_list() == [600]
    assert spliced["aa_length_est"].to_list() == [200]


def test_prodigal_faa_internal_stop_counting_and_faa_only_mode(tmp_path: Path) -> None:
    gff = _write_gff3(
        tmp_path / "orfs.gff3",
        [
            ("k141_1", "Prodigal", "CDS", 1, 90, 35.0, "+", 0, "ID=1_1"),
            ("k141_1", "Prodigal", "CDS", 100, 189, 40.0, "-", 0, "ID=1_2"),
        ],
    )
    faa = _write_faa(
        tmp_path / "orfs.faa",
        [
            # 2 internal stops + 1 terminal stop (terminal '*' must NOT be counted)
            ("k141_1_1", "# 1 # 90 # 1 # ID=1_1", "M" * 10 + "*" + "A" * 8 + "*" + "L" * 10 + "*"),
            # 0 internal stops + 1 terminal stop
            ("k141_1_2", "# 100 # 189 # -1 # ID=1_2", "M" * 29 + "*"),
        ],
    )
    df = run_build_orf_map(sample_id="S_FAA", prodigal_gff=gff, prodigal_faa=faa)
    assert df["has_internal_stop"].to_list() == [True, False]
    assert df["internal_stop_count"].to_list() == [2, 0]

    # FAA-only invocation builds ORFs directly from Prodigal header comments
    df_faa_only = run_build_orf_map(sample_id="S_FAA_ONLY", prodigal_faa=faa)
    assert df_faa_only.height == 2
    assert df_faa_only["parent_contig"].to_list() == ["k141_1", "k141_1"]
    assert df_faa_only["strand"].to_list() == ["+", "-"]
    assert df_faa_only["internal_stop_count"].to_list() == [2, 0]


def test_empty_inputs_and_validation_failures(tmp_path: Path) -> None:
    empty_fa = _write_fasta(tmp_path / "empty.fa", [])
    empty_gff = _write_gff3(tmp_path / "empty.gff3", [])
    out_pq = tmp_path / "empty.parquet"
    out_tsv = tmp_path / "empty.tsv"
    df_empty = run_build_orf_map(
        sample_id="S_EMPTY",
        contigs=empty_fa,
        pyrodigal_gff=empty_gff,
        out_parquet=out_pq,
        out_tsv=out_tsv,
    )
    assert df_empty.height == 0
    assert df_empty.columns == ORF_MAP_FULL_COLS
    assert read_orf_map(out_pq).height == 0
    assert read_orf_map(out_tsv).height == 0

    # Malformed GFF3 coordinates and strand
    bad_coords = _write_gff3(
        tmp_path / "bad_coords.gff3",
        [("k141_1", "Pyrodigal_gv", "CDS", 500, 100, 40.0, "+", 0, "ID=1_1")],
    )
    with pytest.raises(SchemaValidationError, match="coordinate invariant"):
        run_build_orf_map(sample_id="S_BAD", pyrodigal_gff=bad_coords)

    bad_strand = _write_gff3(
        tmp_path / "bad_strand.gff3",
        [("k141_1", "Pyrodigal_gv", "CDS", 1, 90, 40.0, ".", 0, "ID=1_1")],
    )
    with pytest.raises(SchemaValidationError, match="strand"):
        run_build_orf_map(sample_id="S_BAD2", pyrodigal_gff=bad_strand)

    # Contig bounds overflow
    short_fa = _write_fasta(tmp_path / "short.fa", [("k141_short", "A" * 500)])
    oob_gff = _write_gff3(
        tmp_path / "oob.gff3",
        [("k141_short", "Pyrodigal_gv", "CDS", 1, 900, 50.0, "+", 0, "ID=1_1")],
    )
    with pytest.raises(SchemaValidationError, match="exceeds contig"):
        run_build_orf_map(sample_id="S_OOB", contigs=short_fa, pyrodigal_gff=oob_gff)

    # Missing contig in FASTA
    other_gff = _write_gff3(
        tmp_path / "other.gff3",
        [("k141_missing", "Pyrodigal_gv", "CDS", 1, 90, 50.0, "+", 0, "ID=1_1")],
    )
    with pytest.raises(SchemaValidationError, match="not found in contigs FASTA"):
        run_build_orf_map(sample_id="S_MISS", contigs=short_fa, pyrodigal_gff=other_gff)

    # Invalid parameters & missing file
    with pytest.raises(SchemaValidationError, match="min_aa_len"):
        run_build_orf_map(sample_id="S_P1", min_aa_len=0)
    with pytest.raises(SchemaValidationError, match="overlap_dedup_frac"):
        run_build_orf_map(sample_id="S_P2", overlap_dedup_frac=1.5)
    with pytest.raises(FileNotFoundError):
        run_build_orf_map(sample_id="S_NF", pyrodigal_gff=tmp_path / "nonexistent.gff3")


def test_short_cds_fragments_dropped_and_multiparent_parsed(tmp_path: Path) -> None:
    gff_short = _write_gff3(
        tmp_path / "short_cds.gff3",
        [
            # 1 nt and 2 nt fragments must be dropped so aa_length_est == 0 never breaks read_orf_map()
            ("k141_1", "Pyrodigal_gv", "CDS", 1, 1, 5.0, "+", 0, "ID=frag_1"),
            ("k141_1", "Pyrodigal_gv", "CDS", 5, 6, 5.0, "+", 0, "ID=frag_2"),
            # Valid >= 3 nt CDS is retained
            ("k141_1", "Pyrodigal_gv", "CDS", 10, 99, 45.0, "+", 0, "ID=valid_1"),
        ],
    )
    out_pq = tmp_path / "short_cds.parquet"
    out_tsv = tmp_path / "short_cds.tsv"
    df = run_build_orf_map(
        sample_id="S_SHORT",
        pyrodigal_gff=gff_short,
        out_parquet=out_pq,
        out_tsv=out_tsv,
    )
    assert df.height == 1
    assert df["prodigal_id"].to_list() == ["valid_1"]
    assert df["aa_length_est"].to_list() == [30]
    assert read_orf_map(out_pq).height == 1
    assert read_orf_map(out_tsv).height == 1

    # Comma-separated multi-parent + tiny 2nt exon combined into valid >= 3 nt spliced ORF
    gff_multi = _write_gff3(
        tmp_path / "multiparent.gff3",
        [
            ("k141_mp", "TransDecoder", "CDS", 1, 2, 10.0, "+", 0, "ID=cds1;Parent=mRNA1,mRNA2"),
            ("k141_mp", "TransDecoder", "CDS", 50, 347, 55.0, "+", 0, "ID=cds2;Parent=mRNA1,mRNA2"),
        ],
    )
    df_mp = run_build_orf_map(sample_id="S_MP", transdecoder_gff=gff_multi)
    assert df_mp.height == 1
    assert df_mp["prodigal_id"].to_list() == ["mRNA1"]
    assert df_mp["nt_length"].to_list() == [300]
    assert df_mp["aa_length_est"].to_list() == [100]


def test_nonfinite_gff3_score_raises_schema_validation_error(tmp_path: Path) -> None:
    for bad_score in ("NaN", "inf", "-inf"):
        gff_bad = _write_gff3(
            tmp_path / f"bad_{bad_score}.gff3",
            [
                ("k141_1", "Pyrodigal", "CDS", 1, 90, bad_score, "+", 0, "ID=f_bad"),
                ("k141_1", "Pyrodigal", "CDS", 10, 99, 50.0, "+", 0, "ID=f_ok"),
            ],
        )
        with pytest.raises(SchemaValidationError, match="Non-finite GFF3 score"):
            run_build_orf_map(sample_id="S_BAD_SCORE", pyrodigal_gff=gff_bad)
