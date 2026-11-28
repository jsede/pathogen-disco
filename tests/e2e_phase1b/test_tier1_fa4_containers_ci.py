"""Tier 1 — FA4: Modular Dockerfiles & GHCR Build Workflow (7 tests)."""

from __future__ import annotations

import json
import re

import pytest
from conftest import (
    CONTAINERS_DIR,
    EXPECTED_CONTAINER_ROLES,
    GHCR_WORKFLOW_PATH,
    parse_dockerfile,
    parse_yaml_file,
)

pytestmark = pytest.mark.tier1

_ROLE_EXPECTED_TOKENS: dict[str, tuple[str, ...]] = {
    "qc": ("fastp", "bbmap", "hostile", "samtools", "sortmerna"),
    "assemble": ("megahit", "spades", "salmon", "bowtie2"),
    "kmer": ("ntcard", "kraken2", "bracken", "vsearch"),
    "rrna": ("ribodetector", "onnxruntime"),
    "align": ("blast", "diamond", "amrfinder", "pyrodigal"),
    "core": ("uv sync", "--frozen", "--no-dev", "pathogen-disco"),
}


@pytest.mark.parametrize("role", EXPECTED_CONTAINER_ROLES)
def test_t1_fa4_01_06_dockerfile_per_role(role: str) -> None:
    """T1-FA4-01..06: Each of the 6 Dockerfiles targets linux/amd64, installs procps, and installs role tools."""
    dockerfile = CONTAINERS_DIR / role / "Dockerfile"
    info = parse_dockerfile(dockerfile)
    assert info.from_lines, f"{dockerfile} must define at least one FROM instruction"
    assert info.has_linux_amd64, f"{dockerfile} must target linux/amd64"
    assert info.has_procps, f"{dockerfile} must install `procps` for Nextflow task telemetry"

    lowered = info.raw_text.lower()
    for token in _ROLE_EXPECTED_TOKENS[role]:
        assert token in lowered, f"{dockerfile} missing expected tool/flag token '{token}'"


def test_t1_fa4_07_ghcr_workflow_valid_yaml_and_6_amd64_images() -> None:
    """T1-FA4-07: .github/workflows/containers.yml is valid YAML building all 6 linux/amd64 GHCR images."""
    data = parse_yaml_file(GHCR_WORKFLOW_PATH)
    assert isinstance(data, dict), "containers.yml must parse to a YAML mapping"

    # PyYAML 1.1 parses unquoted `on:` as boolean True
    triggers = data.get("on") if "on" in data else data.get(True)
    assert isinstance(triggers, dict), "containers.yml must define `on:` triggers"
    assert "workflow_dispatch" in triggers, "containers.yml must support workflow_dispatch"
    push_cfg = triggers.get("push")
    assert isinstance(push_cfg, dict) and "tags" in push_cfg, (
        "containers.yml must trigger on tag pushes (`on.push.tags`)"
    )

    serialized = json.dumps(data)
    assert "linux/amd64" in serialized, "containers.yml must specify linux/amd64"
    assert "ghcr.io" in serialized, "containers.yml must target ghcr.io"

    jobs = data.get("jobs")
    assert isinstance(jobs, dict) and jobs, "containers.yml must define at least one job"
    build_push_steps = []
    for job in jobs.values():
        if not isinstance(job, dict):
            continue
        for step in job.get("steps") or []:
            if isinstance(step, dict) and str(step.get("uses") or "").startswith(
                "docker/build-push-action"
            ):
                build_push_steps.append(step)
    assert build_push_steps, "containers.yml must invoke docker/build-push-action"
    for step in build_push_steps:
        with_cfg = step.get("with") or {}
        assert isinstance(with_cfg, dict)
        push_val = with_cfg.get("push")
        assert push_val is not None and push_val is not False, (
            f"containers.yml build-push-action step must enable push, got {push_val!r}"
        )
        if isinstance(push_val, str):
            stripped_push = push_val.strip()
            assert stripped_push.lower() != "false", "build-push-action push must not be 'false'"
            assert stripped_push.lower() == "true" or (
                "${{" in stripped_push and "}}" in stripped_push
            ), f"Unexpected build-push-action push expression: {push_val!r}"
        else:
            assert push_val is True, f"Unexpected build-push-action push value: {push_val!r}"

    for role in EXPECTED_CONTAINER_ROLES:
        assert (f"pathogen-disco-{role}" in serialized) or (
            "pathogen-disco-" in serialized and re.search(rf"\b{role}\b", serialized) is not None
        ), f"containers.yml missing role '{role}'"
    assert "pathogen-disco-" in serialized
