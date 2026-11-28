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
    """T1-FA2-02: conf/base.config defines all 8 resource labels, diamond 300.GB jobfs, and 6 containers."""
    cfg = run_nextflow_config_json(profile=None, tmp_path=tmp_path)
    process_cfg = cfg.get("process", {})
    assert isinstance(process_cfg, dict)

    for label in EXPECTED_PROCESS_LABELS:
        key = f"withLabel:{label}"
        assert key in process_cfg, f"Missing process selector '{key}' in resolved Nextflow config"

    diamond_cfg = process_cfg["withLabel:process_diamond_chunk"]
    ext_cfg = diamond_cfg.get("ext", {}) if isinstance(diamond_cfg, dict) else {}
    jobfs_gb = parse_nf_memory_gb(ext_cfg.get("jobfs"))
    assert jobfs_gb is not None and abs(jobfs_gb - 300.0) < 1e-3, (
        f"Expected process_diamond_chunk ext.jobfs == 300.GB, got {ext_cfg.get('jobfs')!r}"
    )

    base_config_path = REPO_ROOT / "conf" / "base.config"
    assert base_config_path.exists(), f"Missing {base_config_path}"
    combined_cfg_text = json.dumps(cfg) + "\n" + base_config_path.read_text(encoding="utf-8")
    for role in EXPECTED_CONTAINER_ROLES:
        assert f"pathogen-disco-{role}" in combined_cfg_text, (
            f"Container role 'pathogen-disco-{role}' missing from base/resolved config"
        )


def test_t1_fa2_03_gadi_profile_locked_site_constants(tmp_path: Path) -> None:
    """T1-FA2-03: Gadi profile locks on47, 5-project storage string, module versions, and Singularity cache."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    params = cfg.get("params", {})
    singularity = cfg.get("singularity", {})

    assert params.get("gadi_project") == "on47"
    assert (
        params.get("gadi_storage_projects")
        == "scratch/on47+gdata/on47+gdata/xb25+scratch/bk56+gdata/bk56"
    )
    assert params.get("nextflow_module") == "nextflow/25.10.4"
    assert params.get("singularity_module") == "singularity"

    assert singularity.get("enabled") is True
    cache_dir = str(singularity.get("cacheDir") or params.get("singularity_cache_dir") or "")
    assert cache_dir.startswith("/scratch/on47/"), f"Unexpected singularity cacheDir: {cache_dir!r}"
    assert "nxf_singularity_cache" in cache_dir
    assert "$HOME" not in cache_dir and "~" not in cache_dir


def test_t1_fa2_04_gadi_executor_cache_scratch_and_no_dup_dash_p(tmp_path: Path) -> None:
    """T1-FA2-04: Gadi profile sets pbspro, on47 project, lenient cache, $PBS_JOBFS, and no duplicate -P."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    proc = cfg.get("process", {})
    env_cfg = cfg.get("env", {})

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
    # Verify clusterOptions block itself does not pass -P
    cluster_match = re.search(
        r"clusterOptions\s*=\s*(?:\{[^}]*\}|['\"][^'\"]*['\"])",
        gadi_text,
        flags=re.DOTALL,
    )
    assert cluster_match is not None, "Expected clusterOptions definition in gadi.config"
    assert not re.search(r"(?:^|\s)-P(?:\s|$)", cluster_match.group(0)), (
        "gadi.config clusterOptions must not duplicate `-P` alongside `process.project`"
    )

    for var_name in ("APPTAINER_CACHEDIR", "SINGULARITY_CACHEDIR", "TMPDIR"):
        val = str(env_cfg.get(var_name) or "")
        assert val, f"Expected env.{var_name} to be configured in Gadi profile"
        assert "$HOME" not in val and not val.startswith("~/"), (
            f"env.{var_name} must not point to $HOME: {val!r}"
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
