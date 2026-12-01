"""M3b Phase 1b E2E tests for --publish_mode, Table B3 publishDir completeness, and query-hits CLI."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import polars as pl
import pytest
import yaml
from conftest import (
    _core_src_on_sys_path,
    find_stub_manifest,
    find_stub_samplesheet,
    run_cli,
    run_nextflow_config_json,
    run_nextflow_stub,
)

CLINICAL_RNA_SAMPLES: tuple[str, ...] = (
    "CLIN_RNA_POS_S1",
    "CLIN_RNA_ZERO_CONTIG",
    "CLIN_RNA_NTC",
)
WILDLIFE_RNA_SAMPLES: tuple[str, ...] = (
    "WILD_RNA_BAT_S1",
    "WILD_RNA_NTC",
)


def _read_gz_text(path: Path) -> str:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return fh.read()


def test_m3b_publish_mode_default_and_invalid_fails_loudly(tmp_path: Path) -> None:
    """nextflow.config defaults publish_mode to 'standard' and invalid --publish_mode fails loudly."""
    cfg = run_nextflow_config_json(profile=None, tmp_path=tmp_path / "cfg")
    assert cfg["params"]["publish_mode"] == "standard"

    bad_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "invalid_mode",
        extra_args=("--publish_mode", "bogus_tier"),
    )
    assert bad_res.returncode != 0, (
        "Expected invalid --publish_mode 'bogus_tier' to fail at startup"
    )
    combined_out = bad_res.stdout + "\n" + bad_res.stderr
    assert "Invalid --publish_mode" in combined_out or "publish_mode" in combined_out


@pytest.mark.parametrize(
    ("spec_name", "extra_args", "effective_tier"),
    [
        ("default", (), "standard"),
        ("minimal", ("--publish_mode", "minimal"), "minimal"),
        ("minimal_kebab", ("--publish-mode", "minimal"), "minimal"),
        ("standard", ("--publish_mode", "standard"), "standard"),
        ("full", ("--publish_mode", "full"), "full"),
    ],
)
def test_m3b_publish_mode_matrix_minimal_standard_full_clinical_rna(
    tmp_path: Path,
    spec_name: str,
    extra_args: tuple[str, ...],
    effective_tier: str,
) -> None:
    """Table B3 publishDir completeness across minimal, kebab minimal, default/standard, and full modes."""
    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / spec_name,
        extra_args=extra_args,
    )
    assert res.returncode == 0, (
        f"-stub-run failed for publish_mode spec {spec_name!r}:\n{res.stdout}\n{res.stderr}"
    )
    assert "Access to undefined parameter 'publishMode'" not in (res.stdout + res.stderr)

    outdir = res.outdir

    # Common minimal+ invariants across all modes
    assert (outdir / "preflight_report.json").is_file()
    assert (outdir / "provenance.json").is_file()
    assert len(res.find_outputs("provenance.json")) == 1

    batch_qc_dir = outdir / "batch_qc"
    assert batch_qc_dir.is_dir()
    assert [p.name for p in sorted(batch_qc_dir.iterdir())] == ["batch_qc_summary.json"]

    report_dir = outdir / "report"
    assert report_dir.is_dir()
    assert (report_dir / "cohort_report.html").is_file()
    assert (report_dir / "cohort_summary.tsv").is_file()
    assert (report_dir / "organism_summary.tsv").is_file()
    assert not (report_dir / "provenance.json").exists()
    assert not (report_dir / "sample_report.json").exists()
    assert not (report_dir / "sample_report.html").exists()

    qc_dir = outdir / "qc"
    consensus_dir = outdir / "consensus"
    assert qc_dir.is_dir()
    assert consensus_dir.is_dir()

    for sid in CLINICAL_RNA_SAMPLES:
        assert (report_dir / f"{sid}.sample_report.html").is_file()
        rep_json_path = report_dir / f"{sid}.sample_report.json"
        assert rep_json_path.is_file()
        rep_payload = json.loads(rep_json_path.read_text(encoding="utf-8"))
        assert rep_payload["contig_calls_parquet"] == f"consensus/{sid}.contig_calls.parquet"
        assert rep_payload["contig_decisions_mode"] == "featured"

        assert (qc_dir / f"{sid}.host_qc.json").is_file()
        assert (qc_dir / f"{sid}.metacoxi_summary.tsv").is_file()
        assert (qc_dir / f"{sid}.sex_check.tsv").is_file()
        assert (qc_dir / f"{sid}.sample_context.json").is_file()

        assert (consensus_dir / f"{sid}.taxon_summary.json").is_file()
        tax_pq = consensus_dir / f"{sid}.taxon_summary.parquet"
        ctg_pq = consensus_dir / f"{sid}.contig_calls.parquet"
        assert tax_pq.is_file()
        assert ctg_pq.is_file()
        assert "sample_id" in pl.read_parquet(tax_pq).columns
        assert "contig_id" in pl.read_parquet(ctg_pq).columns

    if effective_tier == "minimal":
        assert not (outdir / "reads").exists()
        assert not (outdir / "sequences").exists()
        assert not (outdir / "alignments").exists()
        assert not (outdir / "evidence").exists()
        assert list(qc_dir.glob("*_fastp.json")) == []
        assert list(qc_dir.glob("*_rrna_stats.json")) == []
        assert list(qc_dir.glob("*_metacoxi.pileup.tsv")) == []
        assert list(consensus_dir.glob("*.contig_calls.tsv*")) == []
        return

    # standard and full modes
    reads_dir = outdir / "reads"
    seq_dir = outdir / "sequences"
    ev_dir = outdir / "evidence"
    assert reads_dir.is_dir()
    assert seq_dir.is_dir()
    assert ev_dir.is_dir()

    assert list(reads_dir.glob("*_qc_R*")) == []
    assert list(reads_dir.glob("*_hostdep_R*")) == []
    assert list(reads_dir.glob("*_nospike_R*")) == []
    assert list(reads_dir.glob("*_counts.json")) == []
    assert list(reads_dir.glob("*_handler_rpm.json")) == []
    assert list(consensus_dir.glob("*.contig_calls.tsv")) == []
    assert list(seq_dir.glob("*.per_base_coverage.tsv")) == []

    for sid in CLINICAL_RNA_SAMPLES:
        assert (qc_dir / f"{sid}_fastp.json").is_file()
        assert (qc_dir / f"{sid}_rrna_stats.json").is_file()

        assert (reads_dir / f"{sid}_nonhost_R1.fastq.gz").is_file()
        assert (reads_dir / f"{sid}_nonhost_R2.fastq.gz").is_file()

        ctg_tsv_gz = consensus_dir / f"{sid}.contig_calls.tsv.gz"
        assert ctg_tsv_gz.is_file()
        assert "contig_id\t" in _read_gz_text(ctg_tsv_gz)

        assert (seq_dir / f"{sid}.contigs.fa").is_file()
        assert (seq_dir / f"{sid}.abundance.tsv").is_file()
        cov_gz = seq_dir / f"{sid}.per_base_coverage.tsv.gz"
        assert cov_gz.is_file()
        assert "contig_id" in _read_gz_text(cov_gz)

        vp_fa = seq_dir / f"{sid}.viral_and_pathogen_contigs.fa"
        assert vp_fa.is_file()
        if sid == "CLIN_RNA_POS_S1":
            vp_text = vp_fa.read_text(encoding="utf-8")
            assert vp_text.startswith(">CLIN_RNA_POS_S1__contig_1|")
        else:
            assert vp_fa.stat().st_size == 0

        assert (ev_dir / f"{sid}.unassembled_evidence.tsv").is_file()
        for stem in (
            "blastn_core_nt",
            "diamond_blastp",
            "diamond_blastx",
            "rpsblast_cdd",
        ):
            pq_path = ev_dir / f"{sid}.{stem}.parquet"
            assert pq_path.is_file()
            df = pl.read_parquet(pq_path)
            assert "qseqid" in df.columns

    # Contig-bearing sample only outputs
    orf_pq = seq_dir / "CLIN_RNA_POS_S1.orf_map.parquet"
    orf_tsv_gz = seq_dir / "CLIN_RNA_POS_S1.orf_map.tsv.gz"
    orfs_aa_gz = seq_dir / "CLIN_RNA_POS_S1.orfs_aa.faa.gz"
    orfs_nt_gz = seq_dir / "CLIN_RNA_POS_S1.orfs_nt.fna.gz"
    assert orf_pq.is_file() and pl.read_parquet(orf_pq).height > 0
    assert orf_tsv_gz.is_file() and "orf_id\t" in _read_gz_text(orf_tsv_gz)
    assert orfs_aa_gz.is_file() and _read_gz_text(orfs_aa_gz).startswith(">")
    assert orfs_nt_gz.is_file() and _read_gz_text(orfs_nt_gz).startswith(">")

    for ev_ext in ("rdna_tags.tsv", "amrfinder.tsv", "univec.tsv", "repeat_screen.tsv"):
        assert (ev_dir / f"CLIN_RNA_POS_S1.{ev_ext}").is_file()
        assert not (ev_dir / f"CLIN_RNA_ZERO_CONTIG.{ev_ext}").exists()
        assert not (ev_dir / f"CLIN_RNA_NTC.{ev_ext}").exists()

    for zero_sid in ("CLIN_RNA_ZERO_CONTIG", "CLIN_RNA_NTC"):
        for seq_ext in (
            "orf_map.parquet",
            "orf_map.tsv.gz",
            "orfs_aa.faa.gz",
            "orfs_nt.fna.gz",
            "pyrodigal.gff.gz",
            "low_coding_contigs.fa.gz",
        ):
            assert not (seq_dir / f"{zero_sid}.{seq_ext}").exists()

    if effective_tier == "standard":
        assert not (outdir / "alignments").exists()
        assert list(qc_dir.glob("*_metacoxi.pileup.tsv")) == []
        assert list(reads_dir.glob("*_unasm_R*.fastq.gz")) == []
        assert list(seq_dir.glob("*.pyrodigal.gff.gz")) == []
        assert list(seq_dir.glob("*.low_coding_contigs.fa.gz")) == []
    else:
        # full mode
        aln_dir = outdir / "alignments"
        assert aln_dir.is_dir()
        for sid in CLINICAL_RNA_SAMPLES:
            assert (aln_dir / f"{sid}.contigs.bam").is_file()
            assert (aln_dir / f"{sid}.contigs.bam.bai").is_file()
            assert (qc_dir / f"{sid}_metacoxi.pileup.tsv").is_file()
            assert (reads_dir / f"{sid}_unasm_R1.fastq.gz").is_file()
            assert (reads_dir / f"{sid}_unasm_R2.fastq.gz").is_file()
        assert list(reads_dir.glob("*_unasm_singletons.fastq.gz")) == []

        gff_gz = seq_dir / "CLIN_RNA_POS_S1.pyrodigal.gff.gz"
        low_gz = seq_dir / "CLIN_RNA_POS_S1.low_coding_contigs.fa.gz"
        assert gff_gz.is_file() and "##gff-version 3" in _read_gz_text(gff_gz)
        assert low_gz.is_file() and ">CLIN_RNA_POS_S1__contig_3" in _read_gz_text(low_gz)


def test_m3b_wildlife_reads_and_optional_db_skip_publishing(tmp_path: Path) -> None:
    """Wildlife handler reads publish without HPRC_DEPLETE, and skipped optional DBs omit skipped files."""
    manifest = find_stub_manifest()

    # Subcase A: wildlife RNA publishes nonhost reads via WILDLIFE_HANDLER_CHECK
    wild_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="wildlife", input_type="rna"),
        manifest=manifest,
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path / "wildlife_std",
        extra_args=("--publish_mode", "standard"),
    )
    assert wild_res.returncode == 0, (
        f"Wildlife -stub-run failed:\n{wild_res.stdout}\n{wild_res.stderr}"
    )
    trace_names = [r.get("name", "") for r in wild_res.trace_rows]
    assert not any("HPRC_DEPLETE" in n for n in trace_names)
    assert any("WILDLIFE_HANDLER_CHECK" in n for n in trace_names)

    wild_reads = wild_res.outdir / "reads"
    assert wild_reads.is_dir()
    for sid in WILDLIFE_RNA_SAMPLES:
        assert (wild_reads / f"{sid}_nonhost_R1.fastq.gz").is_file()
        assert (wild_reads / f"{sid}_nonhost_R2.fastq.gz").is_file()
    assert list(wild_reads.glob("*_handler_rpm.json")) == []
    assert list(wild_reads.glob("*_nonhost_final_counts.json")) == []

    # Subcase B: optional DBs nulled via --db_override in standard mode
    override_yaml = tmp_path / "no_optional_dbs.yaml"
    override_yaml.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Verify optional DB short-circuiting with publish_mode=standard",
                "databases": {
                    "phix174_ercc92": None,
                    "kraken2_silva": None,
                    "amrfinder": None,
                    "univec": None,
                    "dfam_repeats": None,
                },
            }
        ),
        encoding="utf-8",
    )
    skip_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "opt_db_skip",
        extra_args=("--db_override", str(override_yaml), "--publish_mode", "standard"),
    )
    assert skip_res.returncode == 0, (
        f"Optional DB skip -stub-run failed:\n{skip_res.stdout}\n{skip_res.stderr}"
    )

    skip_out = skip_res.outdir
    assert list((skip_out / "qc").glob("*_rrna_stats.json")) == []
    assert list((skip_out / "evidence").glob("*.amrfinder.tsv")) == []
    assert list((skip_out / "evidence").glob("*.univec.tsv")) == []
    assert list((skip_out / "evidence").glob("*.repeat_screen.tsv")) == []

    assert (skip_out / "qc" / "CLIN_RNA_POS_S1_fastp.json").is_file()
    assert (skip_out / "evidence" / "CLIN_RNA_POS_S1.rdna_tags.tsv").is_file()
    assert (skip_out / "evidence" / "CLIN_RNA_POS_S1.unassembled_evidence.tsv").is_file()
    assert (skip_out / "evidence" / "CLIN_RNA_POS_S1.blastn_core_nt.parquet").is_file()


def test_m3b_query_hits_end_to_end_against_published_stub_outdir(
    tmp_path: Path,
) -> None:
    """pathogen-disco query-hits queries published Nextflow stub outdir .parquet files end-to-end."""
    _core_src_on_sys_path()
    from pathogen_disco.consensus.query_hits import QUERY_HITS_COLS

    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    manifest = find_stub_manifest()

    res_std = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "std_run",
        extra_args=("--publish_mode", "standard"),
    )
    assert res_std.returncode == 0, (
        f"Standard -stub-run failed:\n{res_std.stdout}\n{res_std.stderr}"
    )

    res_min = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "min_run",
        extra_args=("--publish_mode", "minimal"),
    )
    assert res_min.returncode == 0, f"Minimal -stub-run failed:\n{res_min.stdout}\n{res_min.stderr}"

    outdir_std = res_std.outdir
    outdir_min = res_min.outdir

    # 1. Contig 1 via outdir root -> blastn + blastp + enriched CDD (RdRP_1)
    q1 = run_cli(
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_std),
            "--contig",
            "CLIN_RNA_POS_S1__contig_1",
            "--format",
            "json",
        ]
    )
    assert q1.returncode == 0, f"query-hits contig_1 failed:\n{q1.stdout}\n{q1.stderr}"
    rows1 = json.loads(q1.stdout)
    dbs1 = {r["db"] for r in rows1}
    assert {"blastn", "blastp", "cdd"}.issubset(dbs1), rows1
    cdd_rows1 = [r for r in rows1 if r["db"] == "cdd"]
    assert any("RdRP_1" in str(r.get("stitle", "")) for r in cdd_rows1), cdd_rows1

    # 2. Contig 3 via evidence/ subdir -> blastx (_0 normalized qseqid)
    q2 = run_cli(
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_std / "evidence"),
            "--contig",
            "CLIN_RNA_POS_S1__contig_3",
            "--format",
            "json",
        ]
    )
    assert q2.returncode == 0, f"query-hits contig_3 failed:\n{q2.stdout}\n{q2.stderr}"
    rows2 = json.loads(q2.stdout)
    assert any(r["db"] == "blastx" for r in rows2), rows2

    # 3. Taxon query -> TSV with canonical header
    q3 = run_cli(
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_std),
            "--taxon",
            "coronavirus",
            "--format",
            "tsv",
        ]
    )
    assert q3.returncode == 0, f"query-hits taxon failed:\n{q3.stdout}\n{q3.stderr}"
    tsv_lines = [ln for ln in q3.stdout.splitlines() if ln.strip()]
    assert len(tsv_lines) >= 2
    assert tuple(tsv_lines[0].split("\t")) == QUERY_HITS_COLS

    # 4. TaxID query -> table format containing blastn and blastx rows
    q4 = run_cli(
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_std),
            "--taxid",
            "2697049",
            "--format",
            "table",
        ]
    )
    assert q4.returncode == 0, f"query-hits taxid failed:\n{q4.stdout}\n{q4.stderr}"
    assert "blastn" in q4.stdout
    assert "blastx" in q4.stdout

    # 5. Minimal outdir (no evidence/) fails loudly
    q5 = run_cli(
        [
            "query-hits",
            "--evidence-dir",
            str(outdir_min),
            "--taxid",
            "2697049",
        ]
    )
    assert q5.returncode != 0, (
        "Expected query-hits on minimal outdir without evidence/ to fail loudly"
    )


@pytest.mark.parametrize(
    ("cfg_key", "cfg_val", "as_json"),
    [
        ("publish_mode", "minimal", False),
        ("publish_mode", "full", False),
        ("publish-mode", "minimal", False),
        ("publish_mode", "minimal", True),
        ("publish_mode", "invalid", False),
    ],
)
def test_m3b_run_config_publish_mode_fails_loudly(
    tmp_path: Path,
    cfg_key: str,
    cfg_val: str,
    as_json: bool,
) -> None:
    """--run_config setting publish_mode / publish-mode must fail loudly at startup, never silently publish standard."""
    cfg_path = tmp_path / ("run_cfg.json" if as_json else "run_cfg.yaml")
    if as_json:
        cfg_path.write_text(json.dumps({cfg_key: cfg_val}), encoding="utf-8")
    else:
        cfg_path.write_text(yaml.safe_dump({cfg_key: cfg_val}), encoding="utf-8")

    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / f"rc_{cfg_key}_{cfg_val}_{'json' if as_json else 'yaml'}",
        extra_args=("--run_config", str(cfg_path)),
    )
    assert res.returncode != 0, (
        f"Expected --run_config {cfg_key}={cfg_val!r} to fail loudly at startup, "
        f"but exited 0 with outdir={[p.name for p in res.outdir.iterdir()] if res.outdir.exists() else []}"
    )
    combined = res.stdout + "\n" + res.stderr
    assert "--run_config" in combined and "publish_mode" in combined, combined
    assert not (res.outdir / "consensus").exists()
    assert not (res.outdir / "evidence").exists()


def test_m3b_cli_publish_mode_overrides_params_file(tmp_path: Path) -> None:
    """Explicit CLI --publish_mode / --publish-mode overrides -params-file publish-mode / publish_mode."""
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    manifest = find_stub_manifest()

    pf_kebab_min = tmp_path / "pf_kebab_min.json"
    pf_kebab_min.write_text(json.dumps({"publish-mode": "minimal"}), encoding="utf-8")

    pf_kebab_full = tmp_path / "pf_kebab_full.json"
    pf_kebab_full.write_text(json.dumps({"publish-mode": "full"}), encoding="utf-8")

    pf_snake_min = tmp_path / "pf_snake_min.json"
    pf_snake_min.write_text(json.dumps({"publish_mode": "minimal"}), encoding="utf-8")

    # Baseline: -params-file {"publish-mode": "minimal"} alone publishes minimal only
    res_pf_min = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "pf_min_only",
        extra_args=("-params-file", str(pf_kebab_min)),
    )
    assert res_pf_min.returncode == 0, f"{res_pf_min.stdout}\n{res_pf_min.stderr}"
    assert not (res_pf_min.outdir / "reads").exists()
    assert not (res_pf_min.outdir / "sequences").exists()
    assert not (res_pf_min.outdir / "evidence").exists()
    assert not (res_pf_min.outdir / "alignments").exists()

    # Override 1: -params-file {"publish-mode": "minimal"} + CLI --publish_mode standard -> standard
    res_ovr1 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "ovr_kebab_min_to_std",
        extra_args=("-params-file", str(pf_kebab_min), "--publish_mode", "standard"),
    )
    assert res_ovr1.returncode == 0, f"{res_ovr1.stdout}\n{res_ovr1.stderr}"
    assert "Access to undefined parameter 'publishMode'" not in (res_ovr1.stdout + res_ovr1.stderr)
    assert (res_ovr1.outdir / "reads" / "CLIN_RNA_POS_S1_nonhost_R1.fastq.gz").is_file()
    assert (res_ovr1.outdir / "sequences" / "CLIN_RNA_POS_S1.contigs.fa").is_file()
    assert (res_ovr1.outdir / "evidence" / "CLIN_RNA_POS_S1.blastn_core_nt.parquet").is_file()
    assert (res_ovr1.outdir / "qc" / "CLIN_RNA_POS_S1_fastp.json").is_file()
    assert (res_ovr1.outdir / "consensus" / "CLIN_RNA_POS_S1.contig_calls.tsv.gz").is_file()
    assert not (res_ovr1.outdir / "alignments").exists()

    # Override 2: -params-file {"publish-mode": "full"} + CLI --publish_mode standard -> standard (no full-only dirs)
    res_ovr2 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "ovr_kebab_full_to_std",
        extra_args=("-params-file", str(pf_kebab_full), "--publish_mode", "standard"),
    )
    assert res_ovr2.returncode == 0, f"{res_ovr2.stdout}\n{res_ovr2.stderr}"
    assert (res_ovr2.outdir / "evidence" / "CLIN_RNA_POS_S1.blastn_core_nt.parquet").is_file()
    assert not (res_ovr2.outdir / "alignments").exists()
    assert list((res_ovr2.outdir / "qc").glob("*_metacoxi.pileup.tsv")) == []
    assert list((res_ovr2.outdir / "reads").glob("*_unasm_R*.fastq.gz")) == []
    assert list((res_ovr2.outdir / "sequences").glob("*.pyrodigal.gff.gz")) == []

    # Override 3: -params-file {"publish_mode": "minimal"} + CLI --publish-mode standard -> standard
    res_ovr3 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "ovr_snake_min_to_std",
        extra_args=("-params-file", str(pf_snake_min), "--publish-mode", "standard"),
    )
    assert res_ovr3.returncode == 0, f"{res_ovr3.stdout}\n{res_ovr3.stderr}"
    assert (res_ovr3.outdir / "reads" / "CLIN_RNA_POS_S1_nonhost_R1.fastq.gz").is_file()
    assert (res_ovr3.outdir / "evidence" / "CLIN_RNA_POS_S1.blastn_core_nt.parquet").is_file()
    assert not (res_ovr3.outdir / "alignments").exists()
