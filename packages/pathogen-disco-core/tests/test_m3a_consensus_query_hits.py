"""M3a unit & CLI tests for consensus Parquet/FASTA emissions, orf_map zstd-6, and query-hits."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import polars as pl
from tests.e2e.conftest import (
    write_abundance_tsv,
    write_blastn_tsv,
    write_cdd_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_gff3,
    write_per_base_coverage_tsv,
)
from typer.testing import CliRunner

from pathogen_disco.cli import app
from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.consensus.orf_map import run_build_orf_map
from pathogen_disco.consensus.query_hits import query_hits
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import BLAST_SCHEMA, CDD_SCHEMA, DIAMOND_SCHEMA
from pathogen_disco.schemas.reports import EMPTY_RUN_STATUS


def _assert_zstd_parquet(path: Path) -> None:
    raw = path.read_bytes()
    assert raw[:4] == b"PAR1"
    assert raw[-4:] == b"PAR1"
    assert b"\x28\xb5\x2f\xfd" in raw


def test_consensus_emits_zstd_parquets_tsv_gz_and_viral_pathogen_fasta(tmp_path: Path) -> None:
    """run_consensus emits zstd-6 evidence/calls Parquet, deterministic contig_calls.tsv.gz, and viral_and_pathogen_contigs.fa."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    contigs_fa = tmp_path / "contigs.fa"
    virus_seq = "ATGC" * 300
    commensal_seq = "GGCC" * 250
    phix_seq = "TTAA" * 150
    contigs_fa.write_text(
        f">ctg_virus\n{virus_seq}\n>ctg_commensal\n{commensal_seq}\n>ctg_phix\n{phix_seq}\n",
        encoding="utf-8",
    )

    blast_tsv = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "ctg_virus",
                1200,
                "NC_JEV",
                "Japanese encephalitis virus polyprotein",
                98.5,
                1150,
                1,
                1150,
                1,
                1150,
                0.0,
                2000.0,
                "11072",
                "Viruses",
            ],
            [
                "ctg_commensal",
                1000,
                "NC_SAL",
                "Streptococcus salivarius strain 1",
                99.0,
                950,
                1,
                950,
                1,
                950,
                0.0,
                1700.0,
                "1304",
                "Bacteria",
            ],
            [
                "ctg_phix",
                600,
                "NC_PHIX",
                "Enterobacteria phage phiX174",
                99.8,
                600,
                1,
                600,
                1,
                600,
                0.0,
                1100.0,
                "10847",
                "Viruses",
            ],
        ],
    )
    blastp_tsv = write_diamond_tsv(
        tmp_path / "sample.blastp.tsv",
        [
            [
                "ctg_virus_1",
                380,
                "YP_JEV",
                "NS5 [Japanese encephalitis virus]",
                97.5,
                360,
                1,
                360,
                1,
                360,
                1e-180,
                720.0,
                "11072",
            ]
        ],
    )
    blastx_tsv = write_diamond_tsv(
        tmp_path / "sample.blastx.tsv",
        [
            [
                "ctg_commensal_0",
                330,
                "WP_SAL",
                "hypothetical [Streptococcus salivarius]",
                96.0,
                300,
                1,
                300,
                1,
                300,
                1e-120,
                550.0,
                "1304",
            ]
        ],
    )
    cdd_tsv = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [
            [
                "ctg_virus_1",
                10,
                220,
                "gnl|CDD|214652",
                "pfam00972, RdRp_3, Viral RNA-dependent RNA polymerase",
                1e-40,
                150.0,
                65.0,
            ]
        ],
    )
    abund_tsv = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {
                "contig_id": "ctg_virus",
                "contig_len_bp": 1200,
                "mapped_reads": 80,
                "rpm_total_reads": 400.0,
                "tpm_nonhost": 200.0,
                "mean_depth": 12.0,
                "coverage_breadth_pct": 95.0,
            },
            {
                "contig_id": "ctg_commensal",
                "contig_len_bp": 1000,
                "mapped_reads": 60,
                "rpm_total_reads": 300.0,
                "tpm_nonhost": 150.0,
                "mean_depth": 10.0,
                "coverage_breadth_pct": 90.0,
            },
            {
                "contig_id": "ctg_phix",
                "contig_len_bp": 600,
                "mapped_reads": 500,
                "rpm_total_reads": 2500.0,
                "tpm_nonhost": 1000.0,
                "mean_depth": 50.0,
                "coverage_breadth_pct": 100.0,
            },
        ],
    )
    orf_pq = tmp_path / "orf_map.parquet"
    gff = write_gff3(
        tmp_path / "orfs.gff3",
        [
            ("ctg_virus", "Pyrodigal_gv", "CDS", 1, 1140, 95.0, "+", 0, "ID=1_1"),
            ("ctg_commensal", "Pyrodigal_gv", "CDS", 1, 990, 90.0, "+", 0, "ID=2_1"),
        ],
    )
    orf_df = run_build_orf_map(
        sample_id="S_WILD",
        pyrodigal_gff=gff,
        out_parquet=orf_pq,
    )
    assert orf_df.height == 2
    _assert_zstd_parquet(orf_pq)

    out_dir = tmp_path / "cons_out"
    records, _calls, status = run_consensus(
        sample_id="S_WILD",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=taxdump,
        blast_paths=[blast_tsv],
        diamond_blastp_paths=[blastp_tsv],
        diamond_blastx_paths=[blastx_tsv],
        orf_map_path=orf_pq,
        cdd_paths=[cdd_tsv],
        abundance_path=abund_tsv,
        contigs_path=contigs_fa,
        raw_read_pairs=100_000,
        nonhost_read_pairs=50_000,
        out_dir=out_dir,
    )
    assert status == "COMPLETED"
    assert len(records) == 3

    # Verify zstd-6 Parquet evidence + decision outputs
    for fname, expected_schema, expected_rows in (
        ("blastn_core_nt.parquet", BLAST_SCHEMA, 3),
        ("diamond_blastp.parquet", DIAMOND_SCHEMA, 1),
        ("diamond_blastx.parquet", DIAMOND_SCHEMA, 1),
        ("rpsblast_cdd.parquet", CDD_SCHEMA, 1),
    ):
        p = out_dir / fname
        assert p.is_file()
        _assert_zstd_parquet(p)
        df = pl.read_parquet(p)
        assert df.height == expected_rows
        assert df.schema == expected_schema

    for dec_pq in (out_dir / "contig_calls.parquet", out_dir / "taxon_summary.parquet"):
        assert dec_pq.is_file()
        _assert_zstd_parquet(dec_pq)

    tsv_gz = out_dir / "contig_calls.tsv.gz"
    assert tsv_gz.is_file()
    assert gzip.decompress(tsv_gz.read_bytes()) == (out_dir / "contig_calls.tsv").read_bytes()

    # Verify viral_and_pathogen_contigs.fa includes ONLY CLEAN viral/pathogen contigs (not commensal, not phiX)
    fa_lines = (out_dir / "viral_and_pathogen_contigs.fa").read_text(encoding="utf-8").splitlines()
    headers = [ln for ln in fa_lines if ln.startswith(">")]
    assert len(headers) == 1
    assert (
        headers[0]
        == ">ctg_virus|Japanese_encephalitis_virus|11072|1200|80|CONFIRMED_VIRAL_DETECTION"
    )
    extracted_seq = "".join(ln for ln in fa_lines if not ln.startswith(">"))
    assert extracted_seq == virus_seq


def test_consensus_chimeric_split_fasta_slicing_and_diamond_zero_suffix_autosplit(
    tmp_path: Path,
) -> None:
    """Split daughter contigs slice exact 1-based [start-1:end] coords, and --diamond splits ctg_0_1 (blastp) vs ctg_0_0 (blastx)."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    # Build 1600-bp chimera: [1..750] Homo sapiens (A/C), [751..1600] Influenza A virus (G/T)
    host_part = "AC" * 375
    flu_part = "GT" * 425
    assert len(host_part) == 750
    assert len(flu_part) == 850
    contigs_fa = tmp_path / "contigs.fa"
    contigs_fa.write_text(f">ctg_0\n{host_part}{flu_part}\n", encoding="utf-8")

    gff = write_gff3(
        tmp_path / "orfs.gff3",
        [
            ("ctg_0", "Pyrodigal_gv", "CDS", 1, 750, 90.0, "+", 0, "ID=1_1"),
            ("ctg_0", "Pyrodigal_gv", "CDS", 751, 1590, 95.0, "+", 0, "ID=1_2"),
        ],
    )
    orf_pq = tmp_path / "orf_map.parquet"
    run_build_orf_map(sample_id="S_SPLIT", pyrodigal_gff=gff, out_parquet=orf_pq)

    blast_tsv = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "ctg_0",
                1600,
                "NC_FLU",
                "Influenza A virus segment 1 PB2",
                99.1,
                850,
                751,
                1600,
                1,
                850,
                0.0,
                1550.0,
                "11320",
                "Viruses",
            ],
            [
                "ctg_0",
                1600,
                "NC_HS4",
                "Homo sapiens chromosome 4 sequence",
                98.8,
                750,
                1,
                750,
                100,
                849,
                0.0,
                1350.0,
                "9606",
                "Eukaryota",
            ],
        ],
    )
    # Generic filename "diamond.tsv" mixes ctg_0_1 / ctg_0_2 (blastp) with ctg_0_0 (normalized blastx)
    diamond_generic = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "ctg_0_1",
                250,
                "NP_HS",
                "LINE-1 [Homo sapiens]",
                96.0,
                245,
                1,
                245,
                1,
                245,
                1e-130,
                480.0,
                "9606",
            ],
            [
                "ctg_0_2",
                280,
                "YP_FLU",
                "PB2 [Influenza A virus]",
                99.0,
                278,
                1,
                278,
                1,
                278,
                1e-160,
                560.0,
                "11320",
            ],
            [
                "ctg_0_0",
                533,
                "YP_FLU_X",
                "PB2 blastx [Influenza A virus]",
                98.5,
                270,
                751,
                1560,
                1,
                270,
                1e-150,
                540.0,
                "11320",
            ],
        ],
    )
    cov_tsv = write_per_base_coverage_tsv(
        tmp_path / "cov.tsv",
        [
            {
                "contig_id": "ctg_0",
                "start": 1,
                "end": 750,
                "median_depth": 120.0,
                "spanning_pairs": 0,
            },
            {
                "contig_id": "ctg_0",
                "start": 751,
                "end": 1600,
                "median_depth": 4.0,
                "spanning_pairs": 0,
            },
        ],
    )
    abund_tsv = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {
                "contig_id": "ctg_0",
                "contig_len_bp": 1600,
                "mapped_reads": 100,
                "rpm_total_reads": 500.0,
                "tpm_nonhost": 200.0,
                "mean_depth": 50.0,
                "coverage_breadth_pct": 100.0,
            }
        ],
    )

    out_dir = tmp_path / "split_out"
    records, _calls, _status = run_consensus(
        sample_id="S_SPLIT",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=taxdump,
        blast_paths=[blast_tsv],
        diamond_paths=[diamond_generic],
        orf_map_path=orf_pq,
        abundance_path=abund_tsv,
        per_base_coverage_path=cov_tsv,
        contigs_path=contigs_fa,
        config=RunConfig(
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            enable_chimera_split_rescue=True,
        ),
        out_dir=out_dir,
    )

    bp_df = pl.read_parquet(out_dir / "diamond_blastp.parquet")
    bx_df = pl.read_parquet(out_dir / "diamond_blastx.parquet")
    assert sorted(bp_df["qseqid"].to_list()) == ["ctg_0_1", "ctg_0_2"]
    assert bx_df["qseqid"].to_list() == ["ctg_0_0"]

    viral_daughters = [
        r for r in records if r.split_parent_contig_id == "ctg_0" and r.final_taxid == 11320
    ]
    assert len(viral_daughters) == 1
    fa_text = (out_dir / "viral_and_pathogen_contigs.fa").read_text(encoding="utf-8")
    assert f">{viral_daughters[0].contig_id}|Influenza_A_virus|11320|" in fa_text
    # Quarantined parent ctg_0 must NOT appear in viral_and_pathogen_contigs.fa
    assert ">ctg_0|" not in fa_text
    seq_only = "".join(ln for ln in fa_text.splitlines() if not ln.startswith(">"))
    assert seq_only == flu_part


def test_consensus_empty_no_contigs_and_cli_options(tmp_path: Path) -> None:
    """COMPLETED_NO_CONTIGS emits typed 0-row zstd-6 parquets + 0-byte FASTA; CLI accepts --contigs/--diamond-blastp/--diamond-blastx."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    empty_blast = tmp_path / "empty_blast.tsv"
    empty_blast.write_text("", encoding="utf-8")
    empty_bp = tmp_path / "empty_bp.tsv"
    empty_bp.write_text("", encoding="utf-8")
    empty_bx = tmp_path / "empty_bx.tsv"
    empty_bx.write_text("", encoding="utf-8")
    empty_fa = tmp_path / "empty.fa"
    empty_fa.write_text("", encoding="utf-8")

    out_dir = tmp_path / "empty_cli_out"
    runner = CliRunner()
    res = runner.invoke(
        app,
        [
            "consensus",
            "--sample-id",
            "S_ZERO",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(empty_blast),
            "--diamond-blastp",
            str(empty_bp),
            "--diamond-blastx",
            str(empty_bx),
            "--contigs",
            str(empty_fa),
            "--out-dir",
            str(out_dir),
        ],
    )
    assert res.exit_code == 0, res.output
    tax_json = json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    assert tax_json["status"] == EMPTY_RUN_STATUS

    for fname, schema in (
        ("blastn_core_nt.parquet", BLAST_SCHEMA),
        ("diamond_blastp.parquet", DIAMOND_SCHEMA),
        ("diamond_blastx.parquet", DIAMOND_SCHEMA),
        ("rpsblast_cdd.parquet", CDD_SCHEMA),
    ):
        p = out_dir / fname
        assert p.is_file()
        df = pl.read_parquet(p)
        assert df.height == 0
        assert df.schema == schema
        assert all(dt != pl.Null for dt in df.schema.values())

    assert (out_dir / "viral_and_pathogen_contigs.fa").read_bytes() == b""
    gz_text = gzip.decompress((out_dir / "contig_calls.tsv.gz").read_bytes()).decode("utf-8")
    assert gz_text.startswith("sample_id\tcontig_id\t")


def _build_query_hits_fixture(root: Path, *, layout: str = "outdir") -> dict[str, Path]:
    ev_dir = root / "evidence" if layout == "outdir" else root
    cons_dir = root / "consensus" if layout == "outdir" else root
    seq_dir = root / "sequences" if layout == "outdir" else root
    for d in (ev_dir, cons_dir, seq_dir):
        d.mkdir(parents=True, exist_ok=True)

    blast_df = pl.DataFrame(
        [
            {
                "qseqid": "S1__contig_1",
                "qlen": 1200,
                "sseqid": "NC_SARS2",
                "stitle": "Severe acute respiratory syndrome coronavirus 2 isolate",
                "pident": 99.2,
                "length": 1150,
                "qstart": 1,
                "qend": 1150,
                "sstart": 1,
                "send": 1150,
                "evalue": 0.0,
                "bitscore": 2100.0,
                "staxids": "2697049",
                "sskingdoms": "Viruses",
                "qcov": 0.958,
            },
            {
                "qseqid": "S1__contig_10",
                "qlen": 900,
                "sseqid": "NC_ECOLI",
                "stitle": "Escherichia coli genome",
                "pident": 98.0,
                "length": 880,
                "qstart": 1,
                "qend": 880,
                "sstart": 1,
                "send": 880,
                "evalue": 1e-100,
                "bitscore": 1400.0,
                "staxids": "562",
                "sskingdoms": "Bacteria",
                "qcov": 0.978,
            },
        ],
        schema=BLAST_SCHEMA,
    )
    blast_pq = ev_dir / "S1.blastn_core_nt.parquet"
    blast_df.write_parquet(blast_pq, compression="zstd", compression_level=6)

    blastp_df = pl.DataFrame(
        [
            {
                "qseqid": "S1__contig_1_1",
                "qlen_aa": 350,
                "sseqid": "YP_SARS2_ORF1",
                "stitle": "orf1ab polyprotein [SARS-CoV-2]",
                "pident": 99.5,
                "length": 340,
                "qstart": 1,
                "qend": 340,
                "sstart": 1,
                "send": 340,
                "evalue": 1e-180,
                "bitscore": 680.0,
                "staxids": "2697049;694009",
                "qcov": 0.97,
            }
        ],
        schema=DIAMOND_SCHEMA,
    )
    blastp_pq = ev_dir / "S1.diamond_blastp.parquet"
    blastp_df.write_parquet(blastp_pq, compression="zstd", compression_level=6)

    blastx_df = pl.DataFrame(
        [
            {
                "qseqid": "S1__contig_1_0",
                "qlen_aa": 400,
                "sseqid": "YP_SARS2_X",
                "stitle": "nsp12 [SARS-CoV-2]",
                "pident": 97.0,
                "length": 300,
                "qstart": 100,
                "qend": 1000,
                "sstart": 1,
                "send": 300,
                "evalue": 1e-120,
                "bitscore": 520.0,
                "staxids": "2697049",
                "qcov": 0.75,
            }
        ],
        schema=DIAMOND_SCHEMA,
    )
    blastx_pq = ev_dir / "S1.diamond_blastx.parquet"
    blastx_df.write_parquet(blastx_pq, compression="zstd", compression_level=6)

    cdd_df = pl.DataFrame(
        [
            {
                "qseqid": "S1__contig_1_1",
                "qstart": 20,
                "qend": 220,
                "sseqid": "gnl|CDD|214652",
                "stitle": "pfam00972, RdRp_3, Viral RNA-dependent RNA polymerase",
                "evalue": 1e-40,
                "bitscore": 160.0,
                "pident": 68.0,
            }
        ],
        schema=CDD_SCHEMA,
    )
    cdd_pq = ev_dir / "S1.rpsblast_cdd.parquet"
    cdd_df.write_parquet(cdd_pq, compression="zstd", compression_level=6)

    cc_pq = cons_dir / "S1.contig_calls.parquet"
    pl.DataFrame(
        [
            {
                "contig_id": "S1__contig_1__split_1_1200",
                "split_parent_contig_id": "S1__contig_1",
                "final_taxid": 2697049,
                "final_name": "Severe acute respiratory syndrome-related coronavirus",
                "ictv_binomial": "Betacoronavirus pandemicum",
                "subgenus": "Sarbecovirus",
            },
            {
                "contig_id": "S1__contig_10",
                "split_parent_contig_id": None,
                "final_taxid": 562,
                "final_name": "Escherichia coli",
                "ictv_binomial": None,
                "subgenus": None,
            },
        ]
    ).write_parquet(cc_pq, compression="zstd", compression_level=6)

    orf_pq = seq_dir / "S1.orf_map.parquet"
    pl.DataFrame(
        [
            {
                "orf_id": "S1__contig_1_1",
                "prodigal_id": "1_1",
                "parent_contig": "S1__contig_1",
                "orf_number": 1,
                "start": 1,
                "end": 1050,
                "strand": "+",
                "nt_length": 1050,
                "aa_length_est": 350,
                "retained_for_diamond": True,
            }
        ]
    ).write_parquet(orf_pq, compression="zstd", compression_level=6)

    return {
        "blastn": blast_pq,
        "blastp": blastp_pq,
        "blastx": blastx_pq,
        "cdd": cdd_pq,
        "contig_calls": cc_pq,
        "orf_map": orf_pq,
    }


def test_query_hits_contig_taxon_taxid_formats_and_isolation(tmp_path: Path) -> None:
    """query-hits resolves split daughters, isolates contig_1 vs contig_10, filters by taxon/taxid, enriches CDD, and renders table/json/tsv."""
    outdir_root = tmp_path / "outdir"
    _build_query_hits_fixture(outdir_root, layout="outdir")

    # 1. --contig with prefix isolation & split daughter resolution via --evidence-dir
    rows, table_out = query_hits(
        contigs=["S1__contig_1__split_1_1200"],
        evidence_dir=outdir_root,
        output_format="table",
    )
    assert [r["db"] for r in rows] == ["blastn", "blastp", "blastx", "cdd"]
    assert all(r["contig_id"] == "S1__contig_1" for r in rows)
    assert "S1__contig_10" not in table_out
    cdd_row = next(r for r in rows if r["db"] == "cdd")
    assert cdd_row["stitle"].startswith("pfam00972|RdRp_3:")

    # 2. --taxon matches ictv_binomial and subgenus
    for term in ("Betacoronavirus pandemicum", "sarbecovirus"):
        t_rows, _ = query_hits(taxon=term, evidence_dir=outdir_root)
        assert len(t_rows) == 4
        assert all(r["contig_id"] == "S1__contig_1" for r in t_rows)

    # 3. --taxid fallback without contig_calls matches staxids token + pass-2 CDD
    flat_dir = tmp_path / "flat_no_cc"
    paths_flat = _build_query_hits_fixture(flat_dir, layout="flat")
    paths_flat["contig_calls"].unlink()
    tx_rows, json_out = query_hits(
        taxid=2697049,
        blastn_paths=[paths_flat["blastn"]],
        blastp_paths=[paths_flat["blastp"]],
        blastx_paths=[paths_flat["blastx"]],
        cdd_paths=[paths_flat["cdd"]],
        orf_map_path=paths_flat["orf_map"],
        output_format="json",
    )
    assert len(tx_rows) == 4
    parsed = json.loads(json_out)
    assert len(parsed) == 4

    # 4. --db comma-separated + --limit + --format tsv via CLI
    runner = CliRunner()
    res = runner.invoke(
        app,
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_root),
            "--contig",
            "S1__contig_1",
            "--db",
            "blastn,cdd",
            "--limit",
            "1",
            "--format",
            "tsv",
        ],
    )
    assert res.exit_code == 0, res.output
    tsv_lines = res.output.strip().splitlines()
    assert len(tsv_lines) == 2
    assert tsv_lines[1].startswith("blastn\tS1__contig_1\t")


def test_query_hits_gz_inputs_priority_and_fail_loud(tmp_path: Path) -> None:
    """query-hits supports .tsv.gz evidence/contig_calls/orf_map, prefers parquet over tsv.gz/tsv, and fails loud on invalid inputs."""
    ev_dir = tmp_path / "gz_ev"
    ev_dir.mkdir(parents=True, exist_ok=True)
    blast_tsv_gz = ev_dir / "S2.blastn_core_nt.tsv.gz"
    blast_txt = (
        "qseqid\tqlen\tsseqid\tstitle\tpident\tlength\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids\tsskingdoms\n"
        "ctg_A\t500\tNC_1\tVirus A\t99.0\t500\t1\t500\t1\t500\t1e-100\t900.0\t11072\tViruses\n"
    )
    blast_tsv_gz.write_bytes(gzip.compress(blast_txt.encode("utf-8"), mtime=0))

    cc_tsv_gz = ev_dir / "S2.contig_calls.tsv.gz"
    cc_txt = (
        "contig_id\tsplit_parent_contig_id\tfinal_taxid\tfinal_name\tictv_binomial\tsubgenus\n"
        "ctg_A\t\t11072\tJapanese encephalitis virus\tOrthoflavivirus japonicum\t\n"
    )
    cc_tsv_gz.write_bytes(gzip.compress(cc_txt.encode("utf-8"), mtime=0))

    runner = CliRunner()
    ok = runner.invoke(
        app,
        [
            "query-hits",
            "--evidence-dir",
            str(ev_dir),
            "--taxon",
            "Orthoflavivirus",
            "--format",
            "json",
            "--limit",
            "0",
        ],
    )
    assert ok.exit_code == 0, ok.output
    rows = json.loads(ok.output)
    assert len(rows) == 1
    assert rows[0]["contig_id"] == "ctg_A"

    # Error boundary checks
    for args in (
        ["query-hits", "--evidence-dir", str(ev_dir)],  # no filter
        [
            "query-hits",
            "--blastn",
            str(blast_tsv_gz),
            "--taxon",
            "Virus",
        ],  # --taxon without contig_calls
        ["query-hits", "--contig", "ctg_A", "--blastn", str(tmp_path / "missing.parquet")],
        ["query-hits", "--contig", "ctg_A", "--blastn", str(blast_tsv_gz), "--db", "bad_db"],
        ["query-hits", "--contig", "ctg_A", "--blastn", str(blast_tsv_gz), "--format", "xml"],
        ["query-hits", "--contig", "ctg_A", "--blastn", str(blast_tsv_gz), "--limit", "-1"],
    ):
        bad = runner.invoke(app, args)
        assert bad.exit_code == 1, (
            f"Expected exit_code=1 for {args}, got {bad.exit_code}: {bad.output}"
        )


def test_query_hits_isolates_numeric_suffix_contig_from_prefix(tmp_path: Path) -> None:
    """Contig literally named ctg_1_0 must not leak contig-level blastp/cdd hits into --contig ctg_1 while preserving blastx _0 semantics."""
    ev_dir = tmp_path / "hostile_ev"
    ev_dir.mkdir(parents=True, exist_ok=True)

    # contig_calls declares both ctg_1 and ctg_1_0 (ctg_1_0 has NO ORFs in orf_map)
    pl.DataFrame(
        [
            {
                "contig_id": "ctg_1",
                "split_parent_contig_id": None,
                "final_taxid": 11320,
                "final_name": "Influenza A virus",
                "ictv_binomial": None,
                "subgenus": None,
            },
            {
                "contig_id": "ctg_1_0",
                "split_parent_contig_id": None,
                "final_taxid": 9606,
                "final_name": "Homo sapiens",
                "ictv_binomial": None,
                "subgenus": None,
            },
        ],
        schema={
            "contig_id": pl.Utf8(),
            "split_parent_contig_id": pl.Utf8(),
            "final_taxid": pl.Int64(),
            "final_name": pl.Utf8(),
            "ictv_binomial": pl.Utf8(),
            "subgenus": pl.Utf8(),
        },
    ).write_parquet(ev_dir / "contig_calls.parquet", compression="zstd", compression_level=6)

    pl.DataFrame(
        [
            {
                "orf_id": "ctg_1_1",
                "prodigal_id": "1_1",
                "parent_contig": "ctg_1",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            }
        ]
    ).write_parquet(ev_dir / "orf_map.parquet", compression="zstd", compression_level=6)

    # blastp and cdd have ORF hit ctg_1_1 (belongs to ctg_1) AND contig-level hit ctg_1_0 (belongs to ctg_1_0)
    pl.DataFrame(
        [
            {
                "qseqid": "ctg_1_1",
                "qlen_aa": 300,
                "sseqid": "YP_FLU",
                "stitle": "PB2 [Influenza A virus]",
                "pident": 99.0,
                "length": 295,
                "qstart": 1,
                "qend": 295,
                "sstart": 1,
                "send": 295,
                "evalue": 1e-160,
                "bitscore": 600.0,
                "staxids": "11320;77777",
                "qcov": 0.98,
            },
            {
                "qseqid": "ctg_1_0",
                "qlen_aa": 200,
                "sseqid": "NP_HUMAN",
                "stitle": "GPCR [Homo sapiens]",
                "pident": 85.0,
                "length": 180,
                "qstart": 1,
                "qend": 180,
                "sstart": 1,
                "send": 180,
                "evalue": 1e-50,
                "bitscore": 250.0,
                "staxids": "9606",
                "qcov": 0.90,
            },
        ],
        schema=DIAMOND_SCHEMA,
    ).write_parquet(ev_dir / "diamond_blastp.parquet", compression="zstd", compression_level=6)

    pl.DataFrame(
        [
            {
                "qseqid": "ctg_1_1",
                "qstart": 1,
                "qend": 250,
                "sseqid": "gnl|CDD|12345",
                "stitle": "pfam00602, Flu_PB2, Influenza PB2",
                "evalue": 1e-40,
                "bitscore": 180.0,
                "pident": 82.0,
            },
            {
                "qseqid": "ctg_1_0",
                "qstart": 1,
                "qend": 90,
                "sseqid": "gnl|CDD|99999",
                "stitle": "pfam00001, 7tm_1, Human GPCR",
                "evalue": 1e-25,
                "bitscore": 150.0,
                "pident": 75.0,
            },
        ],
        schema=CDD_SCHEMA,
    ).write_parquet(ev_dir / "rpsblast_cdd.parquet", compression="zstd", compression_level=6)

    # blastx IS _0-normalized: ctg_1 -> ctg_1_0, ctg_1_0 -> ctg_1_0_0
    pl.DataFrame(
        [
            {
                "qseqid": "ctg_1_0",
                "qlen_aa": 300,
                "sseqid": "YP_FLU_X",
                "stitle": "PB2 blastx [Influenza A virus]",
                "pident": 98.0,
                "length": 290,
                "qstart": 1,
                "qend": 870,
                "sstart": 1,
                "send": 290,
                "evalue": 1e-140,
                "bitscore": 520.0,
                "staxids": "11320",
                "qcov": 0.97,
            },
            {
                "qseqid": "ctg_1_0_0",
                "qlen_aa": 200,
                "sseqid": "NP_HUMAN_X",
                "stitle": "GPCR blastx [Homo sapiens]",
                "pident": 84.0,
                "length": 175,
                "qstart": 1,
                "qend": 525,
                "sstart": 1,
                "send": 175,
                "evalue": 1e-45,
                "bitscore": 210.0,
                "staxids": "9606",
                "qcov": 0.88,
            },
        ],
        schema=DIAMOND_SCHEMA,
    ).write_parquet(ev_dir / "diamond_blastx.parquet", compression="zstd", compression_level=6)

    runner = CliRunner()
    res_1 = runner.invoke(
        app,
        [
            "query-hits",
            "--evidence-dir",
            str(ev_dir),
            "--contig",
            "ctg_1",
            "--format",
            "json",
        ],
    )
    assert res_1.exit_code == 0, res_1.output
    hits_1 = json.loads(res_1.output)
    assert {(h["db"], h["contig_id"], h["sseqid"]) for h in hits_1} == {
        ("blastp", "ctg_1", "YP_FLU"),
        ("blastx", "ctg_1", "YP_FLU_X"),
        ("cdd", "ctg_1", "gnl|CDD|12345"),
    }

    res_1_0 = runner.invoke(
        app,
        [
            "query-hits",
            "--evidence-dir",
            str(ev_dir),
            "--contig",
            "ctg_1_0",
            "--format",
            "json",
        ],
    )
    assert res_1_0.exit_code == 0, res_1_0.output
    hits_1_0 = json.loads(res_1_0.output)
    assert {(h["db"], h["contig_id"], h["qseqid"], h["sseqid"]) for h in hits_1_0} == {
        ("blastp", "ctg_1_0", "ctg_1_0", "NP_HUMAN"),
        ("blastx", "ctg_1_0", "ctg_1_0_0", "NP_HUMAN_X"),
        ("cdd", "ctg_1_0", "ctg_1_0", "gnl|CDD|99999"),
    }

    # --taxid fallback pass 1 -> pass 2 CDD must not leak ctg_1_0 CDD hit into ctg_1
    tx_rows, _ = query_hits(taxid=77777, evidence_dir=ev_dir)
    assert {(h["db"], h["contig_id"], h["sseqid"]) for h in tx_rows} == {
        ("blastp", "ctg_1", "YP_FLU"),
        ("cdd", "ctg_1", "gnl|CDD|12345"),
    }

    # Verify the non-Parquet (.tsv.gz) path preserves identical isolation
    tsv_dir = tmp_path / "hostile_tsv_gz"
    tsv_dir.mkdir(parents=True, exist_ok=True)
    cc_gz = tsv_dir / "contig_calls.tsv.gz"
    cc_gz.write_bytes(
        gzip.compress(
            b"contig_id\tsplit_parent_contig_id\tfinal_taxid\tfinal_name\tictv_binomial\tsubgenus\n"
            b"ctg_1\t\t11320\tInfluenza A virus\t\t\n"
            b"ctg_1_0\t\t9606\tHomo sapiens\t\t\n",
            mtime=0,
        )
    )
    cdd_gz = tsv_dir / "rpsblast_cdd.tsv.gz"
    cdd_gz.write_bytes(
        gzip.compress(
            b"qseqid\tqstart\tqend\tsseqid\tstitle\tevalue\tbitscore\tpident\n"
            b"ctg_1_1\t1\t250\tgnl|CDD|12345\tpfam00602, Flu_PB2, Influenza PB2\t1e-40\t180.0\t82.0\n"
            b"ctg_1_0\t1\t90\tgnl|CDD|99999\tpfam00001, 7tm_1, Human GPCR\t1e-25\t150.0\t75.0\n",
            mtime=0,
        )
    )
    rows_tsv_1, _ = query_hits(contigs=["ctg_1"], evidence_dir=tsv_dir)
    assert [(r["contig_id"], r["sseqid"]) for r in rows_tsv_1] == [("ctg_1", "gnl|CDD|12345")]
    rows_tsv_1_0, _ = query_hits(contigs=["ctg_1_0"], evidence_dir=tsv_dir)
    assert [(r["contig_id"], r["sseqid"]) for r in rows_tsv_1_0] == [("ctg_1_0", "gnl|CDD|99999")]
