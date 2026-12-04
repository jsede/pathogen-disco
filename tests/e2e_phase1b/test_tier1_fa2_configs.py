"""Tier 1 — FA2: Configuration Separation & Verified Gadi Profile (6 tests)."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from conftest import (
    EXPECTED_CONTAINER_ROLES,
    EXPECTED_PROCESS_LABELS,
    REPO_ROOT,
    TRACE_REQUIRED_FIELDS,
    discover_nf_files,
    evaluate_nf_memory_gb,
    get_nextflow_profiles,
    parse_nf_memory_gb,
    run_nextflow_config_json,
    strip_groovy_comments,
)

pytestmark = pytest.mark.tier1


def test_t1_fa2_01_workflow_code_has_zero_gadi_infra_literals() -> None:
    """T1-FA2-01: main.nf/workflows/subworkflows/modules contain zero hardcoded Gadi infra literals."""
    nf_files = discover_nf_files()
    assert nf_files, "Expected Nextflow .nf files in repository"
    forbidden_patterns = (
        r"\bon47\b",
        r"\bxb25\b",
        r"\bbk56\b",
        r"/g/data\b",
        r"/scratch\b",
        r"#PBS\b",
        r"\bpbspro\b",
        r"\bmodule\s+load\b",
        r"\bhugemem\b",
    )
    for nf_path in nf_files:
        text = strip_groovy_comments(nf_path.read_text(encoding="utf-8"))
        for pat in forbidden_patterns:
            match = re.search(pat, text)
            assert match is None, (
                f"Workflow code {nf_path} leaks site-specific Gadi infra literal '{match.group(0)}' "
                f"(pattern: {pat})"
            )


def test_t1_fa2_02_base_config_resource_labels_and_diamond_jobfs(tmp_path: Path) -> None:
    """T1-FA2-02: conf/base.config defines all 9 resource labels, right-sized tiers, and 6 containers."""
    cfg = run_nextflow_config_json(profile=None, tmp_path=tmp_path)
    process_cfg = cfg.get("process", {})
    params_cfg = cfg.get("params", {})
    assert isinstance(process_cfg, dict)

    for label in EXPECTED_PROCESS_LABELS:
        key = f"withLabel:{label}"
        assert key in process_cfg, f"Missing process selector '{key}' in resolved Nextflow config"

    diamond_cfg = process_cfg["withLabel:process_diamond_chunk"]
    assert diamond_cfg.get("cpus") == 16
    ext_cfg = diamond_cfg.get("ext", {}) if isinstance(diamond_cfg, dict) else {}
    jobfs_gb = parse_nf_memory_gb(ext_cfg.get("jobfs"))
    assert jobfs_gb is not None and abs(jobfs_gb - 20.0) < 1e-3, (
        f"Expected process_diamond_chunk ext.jobfs == 20.GB, got {ext_cfg.get('jobfs')!r}"
    )

    cdd_cfg = process_cfg["withLabel:process_cdd_chunk"]
    assert cdd_cfg.get("cpus") == 8
    cdd_mem_gb = parse_nf_memory_gb(cdd_cfg.get("memory"))
    assert cdd_mem_gb is None or abs(cdd_mem_gb - 12.0) < 1e-3
    cdd_jobfs_gb = parse_nf_memory_gb((cdd_cfg.get("ext") or {}).get("jobfs"))
    assert cdd_jobfs_gb is not None and abs(cdd_jobfs_gb - 10.0) < 1e-3

    blast_cfg = process_cfg["withLabel:process_blast_chunk"]
    assert blast_cfg.get("cpus") == 8
    assert "72.GB" in str(blast_cfg.get("memory"))

    consensus_cfg = process_cfg["withLabel:process_consensus"]
    assert consensus_cfg.get("cpus") == 2
    consensus_mem_a1 = evaluate_nf_memory_gb(consensus_cfg.get("memory"), params=params_cfg, attempt=1)
    assert consensus_mem_a1 is not None and abs(consensus_mem_a1 - 16.0) < 1e-3, (
        f"Expected process_consensus attempt-1 memory == 16.GB, got {consensus_mem_a1} from {consensus_cfg.get('memory')!r}"
    )

    unasm_kmer_cfg = process_cfg["withName:UNASSEMBLED_KMER"]
    assert "144.GB" in str(unasm_kmer_cfg.get("memory"))
    unasm_verify_cfg = process_cfg["withName:UNASSEMBLED_VERIFY"]
    assert "72.GB" in str(unasm_verify_cfg.get("memory"))
    assert "3.h" in str(unasm_verify_cfg.get("time"))

    metacoxi_cfg = process_cfg["withName:METACOXI_PROFILE"]
    assert metacoxi_cfg.get("cpus") == 4
    mc_mem_a1 = evaluate_nf_memory_gb(metacoxi_cfg.get("memory"), params=params_cfg, attempt=1)
    assert mc_mem_a1 is not None and abs(mc_mem_a1 - 32.0) < 1e-3, (
        f"Expected METACOXI_PROFILE attempt-1 memory == 32.GB, got {mc_mem_a1} from {metacoxi_cfg.get('memory')!r}"
    )
    mc_jobfs_gb = parse_nf_memory_gb((metacoxi_cfg.get("ext") or {}).get("jobfs"))
    assert mc_jobfs_gb is not None and abs(mc_jobfs_gb - 10.0) < 1e-3, (
        f"Expected METACOXI_PROFILE ext.jobfs == 10.GB, got {(metacoxi_cfg.get('ext') or {}).get('jobfs')!r}"
    )

    assemble_cfg = process_cfg["withName:ASSEMBLE"]
    assert assemble_cfg.get("cpus") == 8
    asm_mem_a1 = evaluate_nf_memory_gb(assemble_cfg.get("memory"), params=params_cfg, attempt=1)
    assert asm_mem_a1 is not None and abs(asm_mem_a1 - 64.0) < 1e-3, (
        f"Expected ASSEMBLE attempt-1 memory == 64.GB, got {asm_mem_a1} from {assemble_cfg.get('memory')!r}"
    )
    asm_jobfs_gb = parse_nf_memory_gb((assemble_cfg.get("ext") or {}).get("jobfs"))
    assert asm_jobfs_gb is not None and abs(asm_jobfs_gb - 50.0) < 1e-3, (
        f"Expected ASSEMBLE ext.jobfs == 50.GB, got {(assemble_cfg.get('ext') or {}).get('jobfs')!r}"
    )

    rrna_cfg = process_cfg["withName:RRNA_DEPLETE_RIBODETECTOR"]
    assert rrna_cfg.get("cpus") == 8
    rrna_mem_a1 = evaluate_nf_memory_gb(rrna_cfg.get("memory"), params=params_cfg, attempt=1)
    assert rrna_mem_a1 is not None and abs(rrna_mem_a1 - 32.0) < 1e-3, (
        f"Expected RRNA_DEPLETE_RIBODETECTOR attempt-1 memory == 32.GB, got {rrna_mem_a1}"
    )

    assert params_cfg.get("blast_target_bp") == 4000000
    assert params_cfg.get("blast_max_chunks") == 10
    assert params_cfg.get("diamond_blastp_target_records") == 100000
    assert params_cfg.get("diamond_blastp_max_chunks") == 2
    assert params_cfg.get("diamond_blastx_target_records") == 25000
    assert params_cfg.get("diamond_blastx_max_chunks") == 1
    assert params_cfg.get("unasm_verify_max_reads") == 5000
    assert params_cfg.get("unasm_verify_dc_megablast") is False
    assert params_cfg.get("unasm_verify_dmnd_fallback") is False
    assert params_cfg.get("container_tag") == "2.0.0"
    assert params_cfg.get("core_container_tag") == "2.0.1"
    for core_sel in ("withLabel:container_core", "withLabel:process_consensus", "withLabel:process_batch_qc"):
        assert str((process_cfg.get(core_sel) or {}).get("container") or "").endswith(
            "/pathogen-disco-core:2.0.1"
        ), f"Expected {core_sel} container to use core_container_tag 2.0.1, got {process_cfg.get(core_sel)!r}"
    for bio_role in ("qc", "assemble", "kmer", "rrna", "align"):
        bio_sel = f"withLabel:container_{bio_role}"
        assert str((process_cfg.get(bio_sel) or {}).get("container") or "").endswith(
            f"/pathogen-disco-{bio_role}:2.0.0"
        ), f"Expected {bio_sel} container to stay on container_tag 2.0.0, got {process_cfg.get(bio_sel)!r}"

    base_config_path = REPO_ROOT / "conf" / "base.config"
    assert base_config_path.exists(), f"Missing {base_config_path}"
    combined_cfg_text = json.dumps(cfg) + "\n" + base_config_path.read_text(encoding="utf-8")
    for role in EXPECTED_CONTAINER_ROLES:
        assert f"pathogen-disco-{role}" in combined_cfg_text, (
            f"Container role 'pathogen-disco-{role}' missing from base/resolved config"
        )


def test_t1_fa2_03_gadi_profile_locked_site_constants(tmp_path: Path) -> None:
    """T1-FA2-03: Gadi profile locks on47, 3-root storage string (no bk56), module versions, and Singularity cache."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    params = cfg.get("params", {})
    singularity = cfg.get("singularity", {})

    assert params.get("gadi_project") == "on47"
    assert (
        params.get("gadi_storage_projects")
        == "scratch/on47+gdata/on47+gdata/xb25"
    )
    gadi_text = (REPO_ROOT / "conf" / "profiles" / "gadi.config").read_text(encoding="utf-8")
    assert "bk56" not in gadi_text, "Dead project bk56 must be removed from conf/profiles/gadi.config"
    assert params.get("nextflow_module") == "nextflow/25.10.4"
    assert params.get("singularity_module") == "singularity"

    assert singularity.get("enabled") is True
    cache_dir = str(singularity.get("cacheDir") or params.get("singularity_cache_dir") or "")
    assert cache_dir.startswith("/scratch/on47/"), f"Unexpected singularity cacheDir: {cache_dir!r}"
    assert "nxf_singularity_cache" in cache_dir
    assert "$HOME" not in cache_dir and "~" not in cache_dir


def test_t1_fa2_04_gadi_executor_cache_scratch_and_no_dup_dash_p(tmp_path: Path) -> None:
    """T1-FA2-04: Gadi profile sets pbspro, normalbw, on47, lenient cache, envWhitelist PBS_JOBFS, single trace, and no dup -P."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    params_cfg = cfg.get("params", {})
    proc = cfg.get("process", {})
    exec_cfg = cfg.get("executor", {})
    sing_cfg = cfg.get("singularity", {})
    env_cfg = cfg.get("env", {})

    assert params_cfg.get("gadi_queue_standard") == "normalbw"
    assert params_cfg.get("gadi_queue_rrna") == "normalbw"
    assert exec_cfg.get("queueSize") == 200
    assert exec_cfg.get("submitRateLimit") == "30/1min"
    assert "PBS_JOBFS" in str(sing_cfg.get("envWhitelist") or "")

    assert proc.get("executor") == "pbspro"
    assert proc.get("project") == "on47"
    assert proc.get("cache") == "lenient"
    assert proc.get("scratch") == "$PBS_JOBFS"

    cluster_opts_val = str(proc.get("clusterOptions") or "")
    assert "-P " not in cluster_opts_val, (
        f"Resolved process.clusterOptions must not duplicate -P: {cluster_opts_val!r}"
    )

    gadi_cfg_path = REPO_ROOT / "conf" / "profiles" / "gadi.config"
    assert gadi_cfg_path.exists(), f"Missing {gadi_cfg_path}"
    gadi_text = gadi_cfg_path.read_text(encoding="utf-8")
    assert not re.search(r"^\s*trace\s*\{", gadi_text, flags=re.MULTILINE), (
        "gadi.config must not duplicate trace {} block (consolidated in nextflow.config)"
    )
    assert re.search(r"clusterOptions\s*=", gadi_text), "Expected clusterOptions definition in gadi.config"
    assert "ncpus=" in gadi_text and "mem=" in gadi_text and "storage=" in gadi_text
    assert not re.search(r"(?:^|\s)-P(?:\s|$)", cluster_opts_val), (
        "gadi.config clusterOptions must not duplicate `-P` alongside `process.project`"
    )

    for var_name in ("APPTAINER_CACHEDIR", "SINGULARITY_CACHEDIR"):
        val = str(env_cfg.get(var_name) or "")
        assert val, f"Expected env.{var_name} to be configured in Gadi profile"
        assert "$HOME" not in val and not val.startswith("~/"), (
            f"env.{var_name} must not point to $HOME: {val!r}"
        )
    for forbidden_tmp in ("APPTAINER_TMPDIR", "SINGULARITY_TMPDIR", "TMPDIR"):
        assert forbidden_tmp not in env_cfg, (
            f"env.{forbidden_tmp} must not be set to literal '$PBS_JOBFS' in gadi.config: {env_cfg!r}"
        )


def test_t1_fa2_05_gadi_trace_fields_compatible_with_accounting(tmp_path: Path) -> None:
    """T1-FA2-05: Gadi trace.enabled and trace.fields match pathogen-disco accounting requirements."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    trace_cfg = cfg.get("trace", {})
    assert trace_cfg.get("enabled") is True
    raw_fields = trace_cfg.get("fields", "")
    if isinstance(raw_fields, list):
        field_list = [str(f).strip() for f in raw_fields]
    else:
        field_list = [f.strip() for f in str(raw_fields).split(",") if f.strip()]

    for req_col in TRACE_REQUIRED_FIELDS:
        assert req_col in field_list, (
            f"Missing trace field '{req_col}' in Gadi trace.fields: {field_list}"
        )


def test_t1_fa2_06_local_profiles_resolved(tmp_path: Path) -> None:
    """T1-FA2-06: local_docker, local_mamba, and gadi profiles resolve cleanly."""
    profiles = get_nextflow_profiles(tmp_path)
    for required_profile in ("gadi", "local_docker", "local_mamba"):
        assert required_profile in profiles, (
            f"Expected profile '{required_profile}' in `nextflow config -a`, got: {profiles}"
        )

    docker_cfg = run_nextflow_config_json(profile="local_docker", tmp_path=tmp_path)
    assert docker_cfg.get("docker", {}).get("enabled") is True
    assert docker_cfg.get("singularity", {}).get("enabled") is False
    run_opts = str(docker_cfg.get("docker", {}).get("runOptions") or "")
    assert "--platform" in run_opts and "linux/amd64" in run_opts, (
        f"local_docker must pass `--platform linux/amd64`, got: {run_opts!r}"
    )

    mamba_cfg = run_nextflow_config_json(profile="local_mamba", tmp_path=tmp_path)
    assert mamba_cfg.get("conda", {}).get("enabled") is True
    assert mamba_cfg.get("conda", {}).get("useMicromamba") is True
