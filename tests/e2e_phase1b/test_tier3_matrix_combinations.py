"""Tier 3 — Cross-Feature & 2x2 Matrix Combination Tests (7 tests / 10 matrix items)."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

import pytest
import yaml
from conftest import (
    CONTAINERS_DIR,
    EXPECTED_CONTAINER_ROLES,
    GADI_PULL_SCRIPT,
    GHCR_WORKFLOW_PATH,
    REPO_ROOT,
    _core_src_on_sys_path,
    dag_nodes_for_role,
    find_stub_manifest,
    find_stub_samplesheet,
    parse_yaml_file,
    run_cli,
    run_nextflow_config_json,
    run_nextflow_stub,
    semantic_process_map,
    write_valid_fastq_gz,
)

pytestmark = pytest.mark.tier3


def _trace_roles(trace_rows: list[dict[str, str]], role_map: dict[str, str]) -> set[str]:
    roles: set[str] = set()
    for row in trace_rows:
        proc_part = row.get("name", "").split("(")[0].strip()
        short_proc = proc_part.split(":")[-1].strip()
        role = role_map.get(short_proc) or role_map.get(proc_part)
        if role:
            roles.add(role)
    return roles


def _absolutize_manifest_paths(data: Any, base_dir: Path) -> Any:
    if isinstance(data, dict):
        out: dict[str, Any] = {}
        for k, v in data.items():
            if (
                k in {
                    "path",
                    "db_prefix",
                    "bowtie2_prefix",
                    "fasta_prefix",
                    "taxonomy_tsv",
                    "bracken_kmer_distrib",
                    "pfam_hmm",
                    "viral_hallmark_hmm",
                    "fcs_blocklist_tsv",
                    "dfam_host_repeats_fasta",
                    "host_class_proteins_dmnd",
                    "clinical_commensals_tsv",
                    "hostile_masked_bowtie2_prefix",
                    "site_root",
                }
                and isinstance(v, str)
                and v
                and not v.startswith(("/", "$"))
            ):
                out[k] = str((base_dir / v).resolve())
            else:
                out[k] = _absolutize_manifest_paths(v, base_dir)
        return out
    if isinstance(data, list):
        return [_absolutize_manifest_paths(x, base_dir) for x in data]
    return data


@pytest.mark.parametrize(
    ("mode", "input_type"),
    [
        ("clinical", "rna"),
        ("clinical", "dna"),
        ("wildlife", "rna"),
        ("wildlife", "dna"),
    ],
)
def test_t3_01_full_2x2_matrix_stub_runs(
    mode: str,
    input_type: str,
    tmp_path: Path,
) -> None:
    """T3-01: Full 2x2 matrix (clinical|wildlife x rna|dna) passes -stub-run with branch invariants."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode=mode, input_type=input_type)
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode=mode,
        input_type=input_type,
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, (
        f"Matrix {mode}/{input_type} failed (rc={res.returncode}):\n{res.stdout}\n{res.stderr}"
    )
    role_map = semantic_process_map()
    roles = _trace_roles(res.trace_rows, role_map)
    if input_type == "rna":
        assert "rrna_deplete" in roles
    else:
        assert "rrna_deplete" not in roles

    if mode == "clinical":
        assert "hprc_deplete" in roles
    else:
        assert "hprc_deplete" not in roles

    assert res.find_outputs("batch_qc_summary.json")
    assert res.find_outputs("*sample_report.json")
    assert res.find_outputs("preflight_report.json")


def test_t3_02_manifest_sha256_invalidates_lenient_cache_on_resume(tmp_path: Path) -> None:
    """T3-02: Mutating manifest metadata changes manifest_sha256 and invalidates cache on -resume."""
    raw = parse_yaml_file(find_stub_manifest())
    abs_manifest = _absolutize_manifest_paths(raw, REPO_ROOT)
    m_path = tmp_path / "manifest.yaml"
    m_path.write_text(yaml.safe_dump(abs_manifest, sort_keys=False), encoding="utf-8")

    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    work_dir = tmp_path / "shared_work"

    run1 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=m_path,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        cwd=tmp_path,
        artifact_dir=tmp_path / "run1",
        work_dir=work_dir,
    )
    assert run1.returncode == 0, f"Initial run failed:\n{run1.stdout}\n{run1.stderr}"
    prov1_files = run1.find_outputs("provenance.json")
    assert prov1_files
    sha1 = json.loads(prov1_files[0].read_text(encoding="utf-8"))["manifest_sha256"]
    hashes1 = {r.get("name", ""): r.get("hash", "") for r in run1.trace_rows}

    # Mutate metadata version string without touching any DB files on disk
    abs_manifest["databases"]["diamond_nr"]["version"] = "mutated_version_for_cache_invalidation"
    m_path.write_text(yaml.safe_dump(abs_manifest, sort_keys=False), encoding="utf-8")

    run2 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=m_path,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        cwd=tmp_path,
        artifact_dir=tmp_path / "run2",
        work_dir=work_dir,
        resume=True,
    )
    assert run2.returncode == 0, f"Resumed run failed:\n{run2.stdout}\n{run2.stderr}"
    combined_out = run2.stdout + "\n" + run2.stderr
    assert not re.search(r"Option\s+'?-resume'?\s+is\s+ignored", combined_out), (
        f"Nextflow ignored -resume (shared cwd cache missing):\n{combined_out}"
    )

    prov2_files = run2.find_outputs("provenance.json")
    assert prov2_files
    sha2 = json.loads(prov2_files[0].read_text(encoding="utf-8"))["manifest_sha256"]
    assert sha1 != sha2, "Manifest mutation must produce a different manifest_sha256"

    role_map = semantic_process_map()
    db_reading_reexecuted = False
    non_db_roles = {"assembly", "build_orf_map"}
    non_db_rows: list[dict[str, str]] = []
    for row in run2.trace_rows:
        name = row.get("name", "")
        short_proc = name.split("(")[0].strip().split(":")[-1].strip()
        role = role_map.get(short_proc)
        if (
            role in {"blastn", "diamond", "rpsblast", "consensus", "qc_host_summary", "rrna_deplete"}
            and row.get("status") == "COMPLETED"
            and row.get("hash") != hashes1.get(name)
        ):
            db_reading_reexecuted = True
        if role in non_db_roles or "fastp" in short_proc.lower():
            non_db_rows.append(row)
    assert db_reading_reexecuted, (
        "Expected DB-reading tasks to re-execute with new hashes when manifest_sha256 changed"
    )
    if non_db_rows:
        assert any(r.get("status") == "CACHED" for r in non_db_rows), (
            f"Expected unchanged non-DB tasks to remain CACHED on -resume, got: {non_db_rows}"
        )


def test_t3_03_resume_with_unchanged_manifest_caches_all_tasks(tmp_path: Path) -> None:
    """T3-03: Re-running -stub-run -resume with identical inputs/manifest reuses cached tasks."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    work_dir = tmp_path / "shared_work"

    run1 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        cwd=tmp_path,
        artifact_dir=tmp_path / "run1",
        work_dir=work_dir,
    )
    assert run1.returncode == 0, f"Initial run failed:\n{run1.stdout}\n{run1.stderr}"

    run2 = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        cwd=tmp_path,
        artifact_dir=tmp_path / "run2",
        work_dir=work_dir,
        resume=True,
    )
    assert run2.returncode == 0, f"Resumed run failed:\n{run2.stdout}\n{run2.stderr}"
    combined_out = run2.stdout + "\n" + run2.stderr
    assert not re.search(r"Option\s+'?-resume'?\s+is\s+ignored", combined_out), (
        f"Nextflow ignored -resume (shared cwd cache missing):\n{combined_out}"
    )
    cached_in_trace = any(r.get("status") == "CACHED" for r in run2.trace_rows)
    cached_in_logs = any(r.get("status") == "CACHED" for r in run2.task_logs)
    assert cached_in_trace or cached_in_logs, (
        f"Expected -resume with unchanged inputs to reuse cached tasks.\nTRACE: {run2.trace_rows}\nLOGS: {run2.task_logs}"
    )


def test_t3_04_multi_sample_scatter_gather_group_tuple_and_collect_sync(tmp_path: Path) -> None:
    """T3-04: Multi-sample cohort (>=3 samples) gathers per-sample via groupTuple and syncs once at BATCH_QC."""
    manifest = find_stub_manifest()
    fq1_a = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2_a = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    fq1_b = write_valid_fastq_gz(tmp_path / "s2_R1.fastq.gz", "s2")
    fq2_b = write_valid_fastq_gz(tmp_path / "s2_R2.fastq.gz", "s2")
    fq1_ntc = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    fq2_ntc = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    sheet = tmp_path / "cohort3.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,is_negative_control",
                f"PATIENT_1,{fq1_a},{fq2_a},L001,ATCACG,TAGATC,Homo_sapiens,9606,false",
                f"PATIENT_2,{fq1_b},{fq2_b},L001,CGATGT,CTCTCT,Homo_sapiens,9606,false",
                f"NTC_1,{fq1_ntc},{fq2_ntc},L001,TTAGGC,TATCCT,Homo_sapiens,9606,true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"3-sample cohort failed:\n{res.stdout}\n{res.stderr}"
    assert res.dag is not None

    role_map = semantic_process_map()
    consensus_rows = [
        r
        for r in res.trace_rows
        if role_map.get(r.get("name", "").split("(")[0].strip().split(":")[-1].strip()) == "consensus"
    ]
    batch_qc_rows = [
        r
        for r in res.trace_rows
        if role_map.get(r.get("name", "").split("(")[0].strip().split(":")[-1].strip()) == "batch_qc"
    ]
    assert len(consensus_rows) == 3, f"Expected 3 per-sample consensus tasks, got {len(consensus_rows)}"
    assert len(batch_qc_rows) == 1, f"Expected exactly 1 synchronized BATCH_QC task, got {len(batch_qc_rows)}"

    collect_nodes = res.dag.find_nodes(lambda n: n.is_collect)
    group_nodes = res.dag.find_nodes(lambda n: n.is_group_tuple)
    assert group_nodes and collect_nodes
    assert res.dag.paths_pass_through(
        dag_nodes_for_role(res.dag, "consensus", role_map),
        dag_nodes_for_role(res.dag, "batch_qc", role_map),
        collect_nodes,
    )


def test_t3_05_gadi_config_plus_db_manifest_container_alignment(tmp_path: Path) -> None:
    """T3-05: 6-way container bijection across gadi.config, db_manifest, mini_manifest, Dockerfiles, CI, and pull script."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.manifest import load_manifest

    gadi_cfg_text = json.dumps(run_nextflow_config_json(profile="gadi", tmp_path=tmp_path))
    base_cfg_text = (REPO_ROOT / "conf" / "base.config").read_text(encoding="utf-8")
    db_manifest, _ = load_manifest(REPO_ROOT / "db_manifest.yaml")
    mini_manifest, _ = load_manifest(find_stub_manifest())
    ci_text = json.dumps(parse_yaml_file(GHCR_WORKFLOW_PATH))
    pull_text = GADI_PULL_SCRIPT.read_text(encoding="utf-8")

    for role in EXPECTED_CONTAINER_ROLES:
        expected_name = f"pathogen-disco-{role}"
        assert expected_name in gadi_cfg_text or expected_name in base_cfg_text
        assert role in db_manifest.containers and expected_name in db_manifest.containers[role]
        assert role in mini_manifest.containers and expected_name in mini_manifest.containers[role]
        assert (CONTAINERS_DIR / role / "Dockerfile").is_file()
        assert re.search(rf"\b{role}\b", ci_text)
        assert expected_name in pull_text or re.search(rf"\b{role}\b", pull_text)


def test_t3_06_stub_trace_accepted_by_pathogen_disco_accounting(tmp_path: Path) -> None:
    """T3-06: Live -stub-run trace.txt parses cleanly via `pathogen-disco accounting`."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "nf_run",
    )
    assert res.returncode == 0
    assert res.trace_path.exists()

    acc_out = tmp_path / "accounting_out"
    acc_proc = run_cli(
        [
            "accounting",
            "--trace",
            str(res.trace_path),
            "--gadi-project",
            "on47",
            "--out-dir",
            str(acc_out),
        ],
        cwd=REPO_ROOT,
    )
    assert acc_proc.returncode == 0, f"accounting failed on stub trace:\n{acc_proc.stdout}\n{acc_proc.stderr}"
    tsv_path = acc_out / "su_accounting_report.tsv"
    json_path = acc_out / "su_accounting_report.json"
    assert tsv_path.exists() and json_path.exists()
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        assert len(rows) == len(res.trace_rows)


def test_t3_07_allow_partial_batch_vs_strict_batch_qc_wiring(tmp_path: Path) -> None:
    """T3-07: Strict batch-qc rejects missing non-NTC sample while --allow-partial-batch succeeds with incomplete flag."""
    cfg = run_nextflow_config_json(profile=None, tmp_path=tmp_path / "cfg")
    params = cfg.get("params", {})
    assert "allow_partial_batch" in params, "nextflow.config must expose params.allow_partial_batch"

    manifest_tsv = tmp_path / "batch_manifest.tsv"
    manifest_tsv.write_text(
        (
            "sample_id\tbatch_id\tflowcell_lane\ti7_index\ti5_index\tis_negative_control\traw_read_pairs\n"
            "S_DONE\tB1\tL001\tATCACG\tTAGATC\tfalse\t1000\n"
            "S_MISSING\tB1\tL001\tCGATGT\tCTCTCT\tfalse\t1000\n"
            "NTC_1\tB1\tL001\tTTAGGC\tTATCCT\ttrue\t100\n"
        ),
        encoding="utf-8",
    )

    for sid in ("S_DONE", "NTC_1"):
        (tmp_path / f"{sid}.taxon_summary.json").write_text(
            json.dumps({"sample_id": sid, "status": "COMPLETED_NO_CONTIGS", "n_contigs": 0, "calls": []}),
            encoding="utf-8",
        )
        (tmp_path / f"{sid}.host_qc.json").write_text(
            json.dumps({"sample_id": sid}),
            encoding="utf-8",
        )

    strict_proc = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B1",
            "--mode",
            "clinical",
            "--batch-manifest",
            str(manifest_tsv),
            "--taxon-summaries",
            str(tmp_path / "S_DONE.taxon_summary.json"),
            "--taxon-summaries",
            str(tmp_path / "NTC_1.taxon_summary.json"),
            "--qc-statuses",
            str(tmp_path / "S_DONE.host_qc.json"),
            "--qc-statuses",
            str(tmp_path / "NTC_1.host_qc.json"),
            "--out-dir",
            str(tmp_path / "strict_out"),
        ],
        cwd=REPO_ROOT,
    )
    assert strict_proc.returncode != 0, "Strict batch-qc must fail when a non-NTC sample is missing"

    partial_out = tmp_path / "partial_out"
    partial_proc = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B1",
            "--mode",
            "clinical",
            "--batch-manifest",
            str(manifest_tsv),
            "--taxon-summaries",
            str(tmp_path / "S_DONE.taxon_summary.json"),
            "--taxon-summaries",
            str(tmp_path / "NTC_1.taxon_summary.json"),
            "--qc-statuses",
            str(tmp_path / "S_DONE.host_qc.json"),
            "--qc-statuses",
            str(tmp_path / "NTC_1.host_qc.json"),
            "--allow-partial-batch",
            "--out-dir",
            str(partial_out),
        ],
        cwd=REPO_ROOT,
    )
    assert partial_proc.returncode == 0, (
        f"--allow-partial-batch failed:\n{partial_proc.stdout}\n{partial_proc.stderr}"
    )
    summary = json.loads((partial_out / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert summary["batch_incomplete"] is True
    assert "S_MISSING" in summary["missing_or_failed_samples"]
