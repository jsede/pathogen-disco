"""Tier 1 — FA5 (Gadi offline pull script) & FA6 (Stub fixtures, Base_scripts, Core pkg) (11 tests)."""

from __future__ import annotations

import gzip
import json
import re
import subprocess
from pathlib import Path

import pytest
from conftest import (
    CORE_PKG_DIR,
    EXPECTED_CONTAINER_ROLES,
    FIXTURES_STUB_DIR,
    GADI_PULL_SCRIPT,
    REPO_ROOT,
    find_stub_manifest,
    find_stub_samplesheet,
    list_stub_samplesheets,
    mock_singularity_env,
    read_samplesheet_rows,
    run_cli,
)

pytestmark = pytest.mark.tier1


def test_t1_fa5_01_gadi_pull_bash_syntax_and_strict_mode() -> None:
    """T1-FA5-01: scripts/gadi_pull_containers.sh passes `bash -n` and uses strict bash mode."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    proc = subprocess.run(
        ["bash", "-n", str(GADI_PULL_SCRIPT)],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert proc.returncode == 0, f"bash -n failed:\n{proc.stderr}"
    text = GADI_PULL_SCRIPT.read_text(encoding="utf-8")
    assert re.search(r"set\s+-[A-Za-z]*e[A-Za-z]*u[A-Za-z]*o\s+pipefail|set\s+-euo\s+pipefail", text), (
        "gadi_pull_containers.sh must enable `set -euo pipefail`"
    )


def test_t1_fa5_02_gadi_pull_targets_scratch_on47_and_keeps_home_clean() -> None:
    """T1-FA5-02: Pull script defaults to /scratch/on47/$USER/nxf_singularity_cache and redirects caches off $HOME."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    text = GADI_PULL_SCRIPT.read_text(encoding="utf-8")
    assert "/scratch/on47" in text
    assert "nxf_singularity_cache" in text
    assert "SINGULARITY_CACHEDIR" in text or "APPTAINER_CACHEDIR" in text
    assert "SINGULARITY_TMPDIR" in text or "APPTAINER_TMPDIR" in text
    assert "module load" in text and "singularity" in text


def test_t1_fa5_03_gadi_pull_covers_all_6_images_via_mock_singularity(tmp_path: Path) -> None:
    """T1-FA5-03: Sandbox execution pulls all 6 GHCR images and leaves $HOME clean."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, f"gadi_pull_containers.sh failed:\n{proc.stdout}\n{proc.stderr}"
    assert sandbox.log_file.exists(), "Mock singularity was never invoked"
    log_text = sandbox.log_file.read_text(encoding="utf-8")
    for role in EXPECTED_CONTAINER_ROLES:
        assert f"pathogen-disco-{role}" in log_text, (
            f"Pull script did not invoke singularity pull for role '{role}':\n{log_text}"
        )
    home_entries = list(sandbox.home_dir.rglob("*"))
    assert home_entries == [], f"Pull script polluted $HOME: {home_entries}"


def test_t1_fa5_04_gadi_pull_sif_naming_passes_preflight_check_containers(tmp_path: Path) -> None:
    """T1-FA5-04: Populated cache has Nextflow .sif names and passes `preflight --check-containers`."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, f"gadi_pull_containers.sh failed:\n{proc.stdout}\n{proc.stderr}"

    for role in EXPECTED_CONTAINER_ROLES:
        role_tag = "2.0.1" if role == "core" else "2.0.0"
        nxf_sif = sandbox.cache_dir / f"ghcr.io-jsede-pathogen-disco-{role}-{role_tag}.sif"
        assert nxf_sif.exists() and nxf_sif.stat().st_size > 0, (
            f"Missing Nextflow-named .sif file: {nxf_sif}"
        )

    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    out_report = tmp_path / "preflight_report.json"
    out_prov = tmp_path / "provenance.json"
    pf = run_cli(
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
            str(out_report),
            "--provenance-out",
            str(out_prov),
        ],
        cwd=REPO_ROOT,
    )
    assert pf.returncode == 0, f"preflight --check-containers failed:\n{pf.stdout}\n{pf.stderr}"
    report = json.loads(out_report.read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in report["checks"]}
    assert by_name["containers"]["status"] == "PASS"


def test_t1_fa5_05_gadi_pull_skips_or_idempotent_on_existing_sifs(tmp_path: Path) -> None:
    """T1-FA5-05: Re-running pull script on an already-populated cache is idempotent and exits 0."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    first = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert first.returncode == 0
    second = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert second.returncode == 0, f"Second idempotent run failed:\n{second.stdout}\n{second.stderr}"
    for role in EXPECTED_CONTAINER_ROLES:
        role_tag = "2.0.1" if role == "core" else "2.0.0"
        nxf_sif = sandbox.cache_dir / f"ghcr.io-jsede-pathogen-disco-{role}-{role_tag}.sif"
        assert nxf_sif.exists() and nxf_sif.stat().st_size > 0


def test_t1_fa6_01_checked_in_stub_fixtures_cover_all_quadrants_ntc_zero_contig() -> None:
    """T1-FA6-01: Stub fixtures + mini_manifest.yaml cover all 4 quadrants, NTC, and 0-contig cases."""
    manifest = find_stub_manifest()
    assert manifest.exists()
    assert FIXTURES_STUB_DIR.exists(), f"Missing {FIXTURES_STUB_DIR}"

    fastqs = sorted(FIXTURES_STUB_DIR.rglob("*.fastq.gz"))
    assert fastqs, f"No .fastq.gz files found under {FIXTURES_STUB_DIR}"
    for fq in fastqs:
        with gzip.open(fq, "rt", encoding="utf-8") as handle:
            first_line = handle.readline()
        assert first_line.startswith("@"), f"FASTQ {fq} does not start with '@': {first_line!r}"

    sheets = list_stub_samplesheets()
    all_rows = [row for sheet in sheets for row in read_samplesheet_rows(sheet)]
    combined_names = " ".join(s.name.lower() for s in sheets)
    combined_rows = json.dumps(all_rows).lower()

    for mode in ("clinical", "wildlife"):
        assert mode in combined_names or mode in combined_rows, (
            f"Stub samplesheets do not cover mode '{mode}'"
        )
    for itype in ("rna", "dna"):
        assert itype in combined_names or itype in combined_rows, (
            f"Stub samplesheets do not cover input_type '{itype}'"
        )
    assert any(
        (r.get("is_negative_control") or r.get("is_ntc") or "").lower() in {"true", "1", "yes"}
        for r in all_rows
    ), "Stub samplesheets must include at least one NTC row (`is_negative_control=true`)"
    assert any(
        token in combined_rows or token in combined_names
        for token in ("zero", "0_contig", "empty", "no_contig")
    ), "Stub fixtures must include a 0-contig / empty edge-case sample"


def test_t1_fa6_02_base_scripts_unmodified() -> None:
    """T1-FA6-02: Legacy Base_scripts/ directory has zero modifications or untracked files."""
    diff_proc = subprocess.run(
        ["git", "diff", "--exit-code", "Base_scripts/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert diff_proc.returncode == 0, f"Base_scripts/ has uncommitted diffs:\n{diff_proc.stdout}"
    status_proc = subprocess.run(
        ["git", "status", "--porcelain", "--", "Base_scripts/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert status_proc.returncode == 0
    assert status_proc.stdout.strip() == "", f"Base_scripts/ is dirty:\n{status_proc.stdout}"


def test_t1_fa6_03_core_package_pytest_passes() -> None:
    """T1-FA6-03: Phase 1a packages/pathogen-disco-core pytest suite passes with zero regressions."""
    proc = subprocess.run(
        ["uv", "run", "pytest", "-q"],
        cwd=str(CORE_PKG_DIR),
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )
    assert proc.returncode == 0, f"Core package pytest failed:\n{proc.stdout}\n{proc.stderr}"


def test_t1_fa6_04_core_package_ruff_passes() -> None:
    """T1-FA6-04: Phase 1a packages/pathogen-disco-core ruff check passes."""
    proc = subprocess.run(
        ["uv", "run", "ruff", "check", "."],
        cwd=str(CORE_PKG_DIR),
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, f"Core package ruff failed:\n{proc.stdout}\n{proc.stderr}"


def test_t1_fa6_05_core_package_mypy_passes() -> None:
    """T1-FA6-05: Phase 1a packages/pathogen-disco-core mypy strict check passes."""
    proc = subprocess.run(
        ["uv", "run", "mypy", "src", "tests"],
        cwd=str(CORE_PKG_DIR),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, f"Core package mypy failed:\n{proc.stdout}\n{proc.stderr}"


def test_t1_fa6_06_no_phase1b_docker_push_or_gadi_qsub_side_effects() -> None:
    """T1-FA6-06: Repository root has no stray .sif, work/, or .nextflow.log side effects."""
    stray_sifs = list(REPO_ROOT.glob("*.sif"))
    stray_logs = list(REPO_ROOT.glob(".nextflow.log*"))
    assert not stray_sifs, f"Stray .sif images found in repo root: {stray_sifs}"
    assert not (REPO_ROOT / "work").exists(), f"Stray work/ directory in repo root: {REPO_ROOT / 'work'}"
    assert not stray_logs, f"Stray .nextflow.log* files in repo root: {stray_logs}"


def test_t1_fa6_07_gitignore_script_permissions_and_bash_syntax() -> None:
    """T1-FA6-07: gadi_test/ is git-ignored, bin/* & scripts/* are executable (0755), and all .sh pass bash -n."""
    ig_proc = subprocess.run(
        ["git", "check-ignore", "gadi_test/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert ig_proc.returncode == 0, f"gadi_test/ is not git-ignored: {ig_proc.stderr}"

    for folder in (REPO_ROOT / "bin", REPO_ROOT / "scripts"):
        for item in sorted(folder.iterdir()):
            if item.is_file():
                mode = item.stat().st_mode & 0o777
                assert (mode & 0o111) == 0o111, f"Script {item} is not executable (mode={oct(mode)})"
                if item.suffix == ".sh":
                    syn = subprocess.run(
                        ["bash", "-n", str(item)],
                        capture_output=True,
                        text=True,
                        timeout=30,
                        check=False,
                    )
                    assert syn.returncode == 0, f"bash -n failed on {item}:\n{syn.stderr}"
