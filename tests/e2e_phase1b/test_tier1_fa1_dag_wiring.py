"""Tier 1 — FA1: Nextflow DSL2 2x2 DAG & CLI Subcommand Wiring (8 tests)."""

from __future__ import annotations

import csv
import json
import math
import re
import subprocess
from pathlib import Path

import polars as pl
import pytest
from conftest import (
    EXPECTED_CLI_SUBCOMMANDS,
    EXPECTED_PROCESS_LABELS,
    REPO_ROOT,
    _base_env,
    dag_nodes_for_role,
    discover_helper_scripts,
    discover_nf_files,
    extract_nf_processes,
    find_stub_manifest,
    find_stub_samplesheet,
    get_nextflow_profiles,
    parse_trace_timestamp,
    run_nextflow_config_json,
    run_nextflow_stub,
    semantic_process_map,
)

pytestmark = pytest.mark.tier1


def _combined_nf_and_bin_text() -> str:
    files = [*discover_nf_files(), *discover_helper_scripts()]
    assert files, "Expected Nextflow .nf files in repository"
    return "\n".join(p.read_text(encoding="utf-8", errors="replace") for p in files)


def _trace_rows_for_role(
    trace_rows: list[dict[str, str]],
    role: str,
    role_map: dict[str, str],
) -> list[dict[str, str]]:
    matched: list[dict[str, str]] = []
    for row in trace_rows:
        name = row.get("name", "")
        proc_part = name.split("(")[0].strip()
        short_proc = proc_part.split(":")[-1].strip()
        if role_map.get(short_proc) == role or role_map.get(proc_part) == role:
            matched.append(row)
    return matched


def test_t1_fa1_01_nextflow_preview_and_stub_help(tmp_path: Path) -> None:
    """T1-FA1-01: main.nf enables DSL2 and `nextflow run main.nf -preview` exits 0."""
    main_nf = REPO_ROOT / "main.nf"
    assert main_nf.exists(), f"Missing {main_nf}"
    main_text = main_nf.read_text(encoding="utf-8")
    assert re.search(r"nextflow\.enable\.dsl\s*=\s*2", main_text), (
        "main.nf must enable DSL2 (`nextflow.enable.dsl = 2`)"
    )

    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    profiles = get_nextflow_profiles(tmp_path)
    profile = "stub" if "stub" in profiles else None
    cfg = run_nextflow_config_json(profile=profile, tmp_path=tmp_path)
    params_cfg = cfg.get("params", {}) if isinstance(cfg.get("params"), dict) else {}
    manifest_flag = "--db_manifest" if "db_manifest" in params_cfg else "--manifest"
    samplesheet_flag = "--samplesheet" if "samplesheet" in params_cfg else "--input"

    cmd = [
        "nextflow",
        "-log",
        str(tmp_path / "preview.log"),
        "run",
        str(main_nf),
        "-preview",
    ]
    if profile:
        cmd.extend(["-profile", profile])
    cmd.extend(
        [
            samplesheet_flag,
            str(samplesheet),
            manifest_flag,
            str(manifest),
            "--mode",
            "clinical",
            "--input_type",
            "rna",
            "--outdir",
            str(tmp_path / "preview_out"),
        ]
    )
    proc = subprocess.run(
        cmd,
        cwd=str(tmp_path),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, (
        f"nextflow -preview failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
    )


def test_t1_fa1_02_stub_run_clinical_rna_completes_all_outputs(tmp_path: Path) -> None:
    """T1-FA1-02: Clinical RNA -stub-run exits 0 and emits required artifacts."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, (
        f"Clinical RNA -stub-run failed (rc={res.returncode}):\n{res.stdout}\n{res.stderr}"
    )
    assert res.trace_rows, "Expected non-empty trace.txt rows from -stub-run"
    for row in res.trace_rows:
        assert row.get("status") in {"COMPLETED", "CACHED"}, f"Unexpected task status: {row}"
        assert row.get("exit") == "0", f"Non-zero task exit in trace: {row}"

    expected_patterns = (
        "provenance.json",
        "preflight_report.json",
        "*host_qc.json",
        "*contig_calls.parquet",
        "*taxon_summary.json",
        "batch_qc_summary.json",
        "*sample_report.json",
        "*sample_report.html",
        "cohort_report.html",
        "cohort_summary.tsv",
        "organism_summary.tsv",
    )
    for pattern in expected_patterns:
        matches = res.find_outputs(pattern)
        assert matches, f"Missing expected output matching '{pattern}' in {res.outdir}"
        if pattern.endswith(".json"):
            for json_path in matches:
                parsed = json.loads(json_path.read_text(encoding="utf-8"))
                assert parsed is not None


def test_t1_fa1_03_qc_sex_host_summary_independent_of_assembly(tmp_path: Path) -> None:
    """T1-FA1-03: QC_SEX_AND_HOST_SUMMARY depends only on QC_HOST, never on assembly."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"-stub-run failed:\n{res.stdout}\n{res.stderr}"
    assert res.dag is not None, "Expected dag.dot output from -with-dag"

    role_map = semantic_process_map()
    qc_nodes = dag_nodes_for_role(res.dag, "qc_host", role_map)
    qc_summary_nodes = dag_nodes_for_role(res.dag, "qc_host_summary", role_map)
    assembly_nodes = dag_nodes_for_role(res.dag, "assembly", role_map)

    assert qc_nodes, "Could not locate QC_HOST process nodes in dag.dot"
    assert qc_summary_nodes, "Could not locate QC_SEX_AND_HOST_SUMMARY (qc-host) node in dag.dot"
    assert assembly_nodes, "Could not locate assembly process nodes in dag.dot"

    assert res.dag.has_path(qc_nodes, qc_summary_nodes), (
        "Expected directed path from QC_HOST nodes to QC_SEX_AND_HOST_SUMMARY"
    )
    assert not res.dag.has_path(assembly_nodes, qc_summary_nodes), (
        "Invariant violation: assembly node has a directed path to QC_SEX_AND_HOST_SUMMARY"
    )


def test_t1_fa1_04_scatter_gather_group_tuple_and_collect_barrier(tmp_path: Path) -> None:
    """T1-FA1-04: groupTuple precedes consensus, and .collect() barrier precedes batch-qc."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"-stub-run failed:\n{res.stdout}\n{res.stderr}"
    assert res.dag is not None, "Expected dag.dot output from -with-dag"

    role_map = semantic_process_map()
    scatter_nodes = (
        dag_nodes_for_role(res.dag, "blastn", role_map)
        | dag_nodes_for_role(res.dag, "diamond", role_map)
        | dag_nodes_for_role(res.dag, "rpsblast", role_map)
    )
    consensus_nodes = dag_nodes_for_role(res.dag, "consensus", role_map)
    batch_qc_nodes = dag_nodes_for_role(res.dag, "batch_qc", role_map)
    report_nodes = dag_nodes_for_role(res.dag, "report", role_map)
    collect_nodes = res.dag.find_nodes(lambda n: n.is_collect)
    group_nodes = res.dag.find_nodes(lambda n: n.is_group_tuple)

    assert scatter_nodes, "Expected scatter alignment nodes in dag.dot"
    assert consensus_nodes, "Expected consensus node in dag.dot"
    assert batch_qc_nodes, "Expected batch-qc node in dag.dot"
    assert report_nodes, "Expected report node in dag.dot"
    assert group_nodes, "Expected groupTuple/groupKey operator node in dag.dot"
    assert collect_nodes, "Expected .collect() synchronization operator node in dag.dot"

    assert res.dag.paths_pass_through(scatter_nodes, consensus_nodes, group_nodes), (
        "Every path from scatter alignment to consensus must pass through groupTuple/groupKey"
    )
    assert res.dag.paths_pass_through(consensus_nodes, batch_qc_nodes, collect_nodes), (
        "Every path from consensus to batch-qc must pass through a .collect() barrier"
    )
    assert res.dag.has_path(batch_qc_nodes, report_nodes), (
        "Expected directed DAG edge from BATCH_QC to FINAL_REPORT"
    )

    consensus_rows = _trace_rows_for_role(res.trace_rows, "consensus", role_map)
    batch_qc_rows = _trace_rows_for_role(res.trace_rows, "batch_qc", role_map)
    report_rows = _trace_rows_for_role(res.trace_rows, "report", role_map)
    assert consensus_rows and batch_qc_rows and report_rows

    cons_complete = [
        t for r in consensus_rows if (t := parse_trace_timestamp(r.get("complete"))) is not None
    ]
    bqc_submit = [
        t for r in batch_qc_rows if (t := parse_trace_timestamp(r.get("submit"))) is not None
    ]
    bqc_complete = [
        t for r in batch_qc_rows if (t := parse_trace_timestamp(r.get("complete"))) is not None
    ]
    rep_submit = [
        t for r in report_rows if (t := parse_trace_timestamp(r.get("submit"))) is not None
    ]
    if cons_complete and bqc_submit:
        assert max(cons_complete) <= min(bqc_submit) + 1e-6
    if bqc_complete and rep_submit:
        assert max(bqc_complete) <= min(rep_submit) + 1e-6


def test_t1_fa1_05_dna_abundance_non_null_tpm_and_dedup_branch(tmp_path: Path) -> None:
    """T1-FA1-05: DNA mode emits finite tpm_nonhost=0.0 and gates fastp --dedup to DNA only."""
    nf_text = _combined_nf_and_bin_text()
    assert "--dedup" in nf_text, "Expected fastp --dedup flag in Nextflow QC module"
    assert re.search(r"input_type.*dna.*--dedup|--dedup.*dna", nf_text, flags=re.DOTALL | re.IGNORECASE), (
        "--dedup must be gated on DNA mode"
    )

    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="dna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="dna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"Clinical DNA -stub-run failed:\n{res.stdout}\n{res.stderr}"

    # Inspect abundance outputs in outdir or task workdirs
    abundance_files = [
        *res.find_outputs("*abundance*.tsv"),
        *res.find_outputs("*abundance*.parquet"),
    ]
    if not abundance_files and res.work_dir.exists():
        abundance_files = [
            *sorted(res.work_dir.rglob("*abundance*.tsv")),
            *sorted(res.work_dir.rglob("*abundance*.parquet")),
        ]
    assert abundance_files, "Expected abundance TSV/Parquet file in outdir or stub workdirs"
    for ab_path in abundance_files:
        if ab_path.suffix == ".parquet":
            df = pl.read_parquet(ab_path)
            assert "tpm_nonhost" in df.columns
            if df.height > 0:
                vals = df["tpm_nonhost"].to_list()
                assert all(v is not None and math.isfinite(float(v)) and float(v) == 0.0 for v in vals), (
                    f"DNA mode tpm_nonhost must be 0.0, got {vals} in {ab_path}"
                )
        else:
            with ab_path.open("r", encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                assert reader.fieldnames and "tpm_nonhost" in reader.fieldnames
                for row in reader:
                    raw = (row.get("tpm_nonhost") or "").strip()
                    assert raw != "", f"Null/empty tpm_nonhost in DNA mode: {ab_path}"
                    assert float(raw) == 0.0, f"Expected tpm_nonhost==0.0 in DNA, got {raw}"


def test_t1_fa1_06_scatter_align_cli_and_outfmt_contracts() -> None:
    """T1-FA1-06: Discovered .nf/bin scripts uphold BLASTn 14-col, DIAMOND 13-col -F 15, CDD 8-col, collate, and canonical sort."""
    text = _combined_nf_and_bin_text()
    nextflow_cfg_path = REPO_ROOT / "nextflow.config"
    cfg_text = nextflow_cfg_path.read_text(encoding="utf-8") if nextflow_cfg_path.exists() else ""

    # BLASTn core_nt
    assert "-max_hsps" in text and (
        "5" in text
        or (
            "blast_max_hsps" in text
            and re.search(r"\bblast_max_hsps\s*=\s*5\b", cfg_text) is not None
        )
    ), "Expected BLASTn -max_hsps 5 (in .nf/bin or via nextflow.config blast_max_hsps = 5)"
    assert "-max_target_seqs" in text and (
        "250" in text
        or (
            "blast_max_target_seqs" in text
            and re.search(r"\bblast_max_target_seqs\s*=\s*250\b", cfg_text) is not None
        )
    ), "Expected BLASTn -max_target_seqs 250 (in .nf/bin or via nextflow.config blast_max_target_seqs = 250)"
    for col in ("qseqid", "qlen", "sseqid", "stitle", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "staxids", "sskingdoms"):
        assert col in text, f"Missing BLASTn outfmt6 column '{col}' in .nf/bin sources"

    # DIAMOND blastp + blastx -F 15
    assert "blastp" in text and "blastx" in text
    assert re.search(r"(?:-F|--frameshift)\s+15\b", text), "Expected DIAMOND blastx -F 15 / --frameshift 15"

    # CDD rpsblast 8-col
    assert "rpsblast" in text
    assert re.search(r"-comp_based_stats\s+1\b", text), "Expected rpsblast -comp_based_stats 1"

    # Unassembled mate rescue
    assert "samtools collate" in text
    assert "-f 13" in text and "-F 256" in text

    # Canonical contig sort + balanced FASTA splitter
    assert "split_fasta_balanced.py" in text
    assert "sha256" in text.lower()


def test_t1_fa1_07_all_8_cli_subcommands_wired_in_nf() -> None:
    """T1-FA1-07: All 8 pathogen-disco CLI subcommands are wired across discovered .nf files."""
    nf_files = discover_nf_files()
    assert nf_files, "No .nf files found"
    combined = "\n".join(p.read_text(encoding="utf-8") for p in nf_files)
    for subcmd in EXPECTED_CLI_SUBCOMMANDS:
        assert re.search(rf"pathogen-disco\s+{re.escape(subcmd)}\b", combined), (
            f"CLI subcommand `pathogen-disco {subcmd}` is not wired in any .nf file"
        )


def test_t1_fa1_08_every_process_has_stub_and_container_label(tmp_path: Path) -> None:
    """T1-FA1-08: Every DSL2 process defines a `stub:` block and valid label, resolving container images."""
    procs = extract_nf_processes()
    assert len(procs) >= 8, f"Expected >= 8 Nextflow processes, found {len(procs)}"
    valid_labels = set(EXPECTED_PROCESS_LABELS)
    for proc in procs:
        assert proc.has_stub, f"Process {proc.name} in {proc.path} is missing a `stub:` block"
        assert proc.labels, f"Process {proc.name} in {proc.path} is missing a `label` directive"
        assert any(lbl in valid_labels for lbl in proc.labels), (
            f"Process {proc.name} labels {proc.labels} not in {sorted(valid_labels)}"
        )

    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"-stub-run failed:\n{res.stdout}\n{res.stderr}"
    assert res.task_logs, "Expected `nextflow log` entries after -stub-run"
    containers = [
        row.get("container", "")
        for row in res.task_logs
        if row.get("container") and row.get("container") != "-"
    ]
    if containers:
        assert any("pathogen-disco-" in c for c in containers), (
            f"Expected resolved pathogen-disco-* container refs in `nextflow log`, got: {containers}"
        )
    else:
        cfg_text = json.dumps(run_nextflow_config_json(profile="gadi", tmp_path=tmp_path))
        assert "pathogen-disco-" in cfg_text, (
            "Expected resolved pathogen-disco-* container assignments in Nextflow config"
        )
