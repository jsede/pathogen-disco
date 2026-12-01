"""Tier 4 — Real-World End-to-End Application Workflows (5 tests)."""

from __future__ import annotations

import csv
import json
import re
import subprocess
from pathlib import Path

import polars as pl
import pytest
from conftest import (
    GADI_PULL_SCRIPT,
    REPO_ROOT,
    dag_nodes_for_role,
    find_stub_manifest,
    find_stub_samplesheet,
    mock_singularity_env,
    run_cli,
    run_nextflow_stub,
    semantic_process_map,
)

pytestmark = pytest.mark.tier4


def _trace_roles(trace_rows: list[dict[str, str]], role_map: dict[str, str]) -> set[str]:
    roles: set[str] = set()
    for row in trace_rows:
        proc_part = row.get("name", "").split("(")[0].strip()
        short_proc = proc_part.split(":")[-1].strip()
        role = role_map.get(short_proc) or role_map.get(proc_part)
        if role:
            roles.add(role)
    return roles


def test_t4_01_clinical_rna_cohort_with_ntc_and_zero_contig_csf(tmp_path: Path) -> None:
    """T4-01: Clinical RNA cohort (patient_csf + ntc_blank + 0-contig) runs full DAG end-to-end."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(
        mode="clinical",
        input_type="rna",
        require_ntc=True,
        zero_contig_hint=True,
    )
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"T4-01 failed:\n{res.stdout}\n{res.stderr}"
    assert res.dag is not None

    role_map = semantic_process_map()
    roles = _trace_roles(res.trace_rows, role_map)
    assert "rrna_deplete" in roles
    assert "hprc_deplete" in roles

    # QC_SEX_AND_HOST_SUMMARY strictly independent of assembly
    qc_nodes = dag_nodes_for_role(res.dag, "qc_host", role_map)
    qc_sum_nodes = dag_nodes_for_role(res.dag, "qc_host_summary", role_map)
    asm_nodes = dag_nodes_for_role(res.dag, "assembly", role_map)
    assert qc_nodes and qc_sum_nodes and asm_nodes
    assert res.dag.has_path(qc_nodes, qc_sum_nodes)
    assert not res.dag.has_path(asm_nodes, qc_sum_nodes)

    # .collect() barrier before BATCH_QC
    collect_nodes = res.dag.find_nodes(lambda n: n.is_collect)
    assert res.dag.paths_pass_through(
        dag_nodes_for_role(res.dag, "consensus", role_map),
        dag_nodes_for_role(res.dag, "batch_qc", role_map),
        collect_nodes,
    )

    pf_files = res.find_outputs("preflight_report.json")
    assert pf_files and json.loads(pf_files[0].read_text(encoding="utf-8"))["status"] == "PASS"

    assert res.find_outputs("*sample_report.html")
    assert res.find_outputs("*sample_report.json")
    assert res.find_outputs("cohort_report.html")
    assert res.find_outputs("cohort_summary.tsv")
    assert res.find_outputs("organism_summary.tsv")
    prov_files = res.find_outputs("provenance.json")
    assert prov_files
    prov = json.loads(prov_files[0].read_text(encoding="utf-8"))
    assert re.match(r"^[0-9a-f]{64}$", prov["manifest_sha256"])


def test_t4_02_clinical_dna_cohort_with_dedup_and_non_null_tpm(tmp_path: Path) -> None:
    """T4-02: Clinical DNA cohort bypasses rRNA depletion, applies DNA mode, and emits tpm_nonhost=0.0."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="dna", require_ntc=True)
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="dna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"T4-02 failed:\n{res.stdout}\n{res.stderr}"

    role_map = semantic_process_map()
    roles = _trace_roles(res.trace_rows, role_map)
    assert "rrna_deplete" not in roles, "DNA cohort must bypass rRNA depletion"
    assert "hprc_deplete" in roles, "Clinical cohort must wire HPRC depletion"

    assert res.find_outputs("batch_qc_summary.json")
    assert res.find_outputs("*sample_report.json")
    assert res.find_outputs("cohort_report.html")

    ab_files = [
        *res.find_outputs("*abundance*.tsv"),
        *res.find_outputs("*abundance*.parquet"),
        *(sorted(res.work_dir.rglob("*abundance*.tsv")) if res.work_dir.exists() else []),
        *(sorted(res.work_dir.rglob("*abundance*.parquet")) if res.work_dir.exists() else []),
    ]
    assert ab_files, "Expected abundance output in DNA workflow"
    for ab_path in ab_files:
        if ab_path.suffix == ".parquet":
            df = pl.read_parquet(ab_path)
            if df.height > 0:
                assert all(float(v) == 0.0 for v in df["tpm_nonhost"].to_list())
        else:
            with ab_path.open("r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    assert float(row["tpm_nonhost"]) == 0.0


def test_t4_03_wildlife_rna_pteropus_alecto_no_hprc_depletion(tmp_path: Path) -> None:
    """T4-03: Wildlife RNA (Pteropus_alecto) skips HPRC depletion and keeps unsupported sex safe."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(
        mode="wildlife",
        input_type="rna",
        host_substring="Pteropus_alecto",
    )
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"T4-03 failed:\n{res.stdout}\n{res.stderr}"

    role_map = semantic_process_map()
    roles = _trace_roles(res.trace_rows, role_map)
    assert "rrna_deplete" in roles
    assert "hprc_deplete" not in roles

    for qc_path in res.find_outputs("*host_qc.json"):
        qc_data = json.loads(qc_path.read_text(encoding="utf-8"))
        sex_call = str(qc_data.get("genetic_sex_call", "INDETERMINATE"))
        assert sex_call not in {"M", "F", "Male", "Female"}, (
            f"Unsupported sex_check host Pteropus_alecto emitted sex call {sex_call!r}"
        )

    assert res.find_outputs("batch_qc_summary.json")
    assert res.find_outputs("*sample_report.json")
    assert res.find_outputs("cohort_report.html")


def test_t4_04_wildlife_dna_anser_anser_zw_safe_and_rrna_bypass(tmp_path: Path) -> None:
    """T4-04: Wildlife DNA (Anser_anser, ZW, sex_check_supported=false) passes preflight and DAG cleanly."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(
        mode="wildlife",
        input_type="dna",
        host_substring="Anser_anser",
    )
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="wildlife",
        input_type="dna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"T4-04 failed:\n{res.stdout}\n{res.stderr}"

    role_map = semantic_process_map()
    roles = _trace_roles(res.trace_rows, role_map)
    assert "rrna_deplete" not in roles
    assert "hprc_deplete" not in roles
    assert res.find_outputs("batch_qc_summary.json")
    assert res.find_outputs("*sample_report.json")
    assert res.find_outputs("cohort_report.html")


def test_t4_05_gadi_offline_provisioning_preflight_accounting_shadow_audit(tmp_path: Path) -> None:
    """T4-05: End-to-end Gadi operational dry-run: pull -> preflight --check-containers -> stub-run -> accounting -> shadow-audit."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path / "sandbox")

    # 1. Offline .sif provisioning
    pull_proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert pull_proc.returncode == 0, f"Step 1 pull failed:\n{pull_proc.stdout}\n{pull_proc.stderr}"

    # 2. Preflight --check-containers against populated cache
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    pf_out = tmp_path / "preflight_report.json"
    prov_out = tmp_path / "provenance.json"
    pf_proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--check-containers",
            "--singularity-cache-dir",
            str(sandbox.cache_dir),
            "--out",
            str(pf_out),
            "--provenance-out",
            str(prov_out),
        ],
        cwd=REPO_ROOT,
    )
    assert pf_proc.returncode == 0, f"Step 2 preflight failed:\n{pf_proc.stdout}\n{pf_proc.stderr}"

    # 3. Nextflow -stub-run producing trace.txt & sample_report.json
    nf_res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "nf_run",
    )
    assert nf_res.returncode == 0, f"Step 3 stub-run failed:\n{nf_res.stdout}\n{nf_res.stderr}"
    reports = nf_res.find_outputs("*sample_report.json")
    assert reports, "Expected sample_report.json from -stub-run"
    sample_report = reports[0]
    report_payload = json.loads(sample_report.read_text(encoding="utf-8"))
    sid = str(report_payload.get("sample_id") or "SAMPLE_1")

    # 4. SU accounting on live stub trace.txt
    acc_dir = tmp_path / "accounting_out"
    acc_proc = run_cli(
        [
            "accounting",
            "--trace",
            str(nf_res.trace_path),
            "--gadi-project",
            "on47",
            "--out-dir",
            str(acc_dir),
        ],
        cwd=REPO_ROOT,
    )
    assert acc_proc.returncode == 0, f"Step 4 accounting failed:\n{acc_proc.stdout}\n{acc_proc.stderr}"
    assert (acc_dir / "su_accounting_report.json").exists()
    assert (acc_dir / "su_accounting_report.tsv").exists()

    # 5. Shadow-audit comparing synthetic v1.3.1 TSV vs v2.0 sample_report.json
    v1_tsv = tmp_path / f"{sid}.pipeline-summary.tsv"
    v1_tsv.write_text(
        (
            "contig_id\tlength\thit_source\thit_sseqid\thit_stitle\thit_staxid\thit_bitscore\thit_evalue\thit_s\ttpm_tpm\n"
            "contig_1\t500\tnt\tNC_045512.2\tSARS-CoV-2\t2697049\t650.0\t1e-120\tSevere acute respiratory syndrome coronavirus 2\t120.0\n"
        ),
        encoding="utf-8",
    )
    sa_dir = tmp_path / "shadow_audit_out"
    sa_proc = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_tsv),
            "--v2-report",
            str(sample_report),
            "--sample-id",
            sid,
            "--out-dir",
            str(sa_dir),
        ],
        cwd=REPO_ROOT,
    )
    assert sa_proc.returncode == 0, f"Step 5 shadow-audit failed:\n{sa_proc.stdout}\n{sa_proc.stderr}"
    assert (sa_dir / "shadow_delta_report.json").exists()
    assert (sa_dir / "shadow_delta_report.tsv").exists()
