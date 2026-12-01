"""M2a regression tests for modules/local/kraken2_rrna.nf JSON math and DB key fallback."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from conftest import REPO_ROOT


def test_m2a_kraken2_rrna_nf_json_parsing_and_db_fallback(tmp_path: Path) -> None:
    """kraken2_rrna.nf parses nonrrna_pairs/rrna_pairs via python3 and supports kraken2_rrna fallback."""
    nf_path = REPO_ROOT / "modules" / "local" / "kraken2_rrna.nf"
    nf_text = nf_path.read_text(encoding="utf-8")

    # Verify DB fallback key alignment with subworkflows/local/qc_host.nf and preflight/checks.py
    assert "manifest_map?.databases?.kraken2_silva?.path" in nf_text
    assert "manifest_map?.databases?.kraken2_rrna?.path" in nf_text

    # Extract script heredoc from kraken2_rrna.nf and execute the exact shell math on Bat_RNA_BC01E03 counts
    match = re.search(r'script:\s*\n.*?\n\s*"""\n(.*?)\n\s*"""', nf_text, re.DOTALL)
    assert match is not None, "Could not extract script block from modules/local/kraken2_rrna.nf"
    script_template = match.group(1)

    counts_json = tmp_path / "Bat_RNA_BC01E03_counts.json"
    counts_json.write_text(
        json.dumps(
            {
                "post_complexity_pairs": 276045,
                "nonrrna_pairs": 260112,
                "rrna_pairs": 15933,
            }
        ),
        encoding="utf-8",
    )

    rendered = (
        script_template.replace("\\$", "$")
        .replace("${counts_json}", str(counts_json))
        .replace("${silva_db}", "")
        .replace("${task.cpus}", "1")
        .replace("${rrna_r1}", str(tmp_path / "unused_r1.fq.gz"))
        .replace("${rrna_r2}", str(tmp_path / "unused_r2.fq.gz"))
        .replace("${meta.id}", "Bat_RNA_BC01E03")
    )

    env = os.environ.copy()
    shim_dir = tmp_path / "shim_bin"
    shim_dir.mkdir(exist_ok=True)
    # Ensure python3 resolves to the active Python executable and gawk falls back to awk on macOS
    py_shim = shim_dir / "python3"
    py_shim.symlink_to(sys.executable)
    if shutil.which("gawk") is None:
        awk_path = shutil.which("awk")
        assert awk_path is not None, "POSIX awk is required"
        gawk_shim = shim_dir / "gawk"
        gawk_shim.write_text(f'#!/usr/bin/env bash\nexec {awk_path} "$@"\n', encoding="utf-8")
        gawk_shim.chmod(0o755)
    env["PATH"] = f"{shim_dir}:{env.get('PATH', '')}"

    proc = subprocess.run(
        ["bash", "-c", rendered],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"kraken2_rrna script failed:\n{proc.stdout}\n{proc.stderr}"

    stats_path = tmp_path / "Bat_RNA_BC01E03_rrna_stats.json"
    assert stats_path.is_file()
    stats = json.loads(stats_path.read_text(encoding="utf-8"))
    assert stats["nonrrna_pairs"] == 260112
    assert stats["rrna_pairs"] == 15933
    assert stats["post_complexity_pairs"] == 276045
    assert stats["rrna_total_pct"] == 5.77


def test_m2a_kraken2_rrna_nf_handles_json_null_values(tmp_path: Path) -> None:
    """kraken2_rrna.nf handles JSON null values in nonrrna_pairs/rrna_pairs without TypeError."""
    nf_path = REPO_ROOT / "modules" / "local" / "kraken2_rrna.nf"
    nf_text = nf_path.read_text(encoding="utf-8")
    match = re.search(r'script:\s*\n.*?\n\s*"""\n(.*?)\n\s*"""', nf_text, re.DOTALL)
    assert match is not None
    script_template = match.group(1)

    shim_dir = tmp_path / "shim_bin"
    shim_dir.mkdir(exist_ok=True)
    py_shim = shim_dir / "python3"
    py_shim.symlink_to(sys.executable)
    if shutil.which("gawk") is None:
        awk_path = shutil.which("awk")
        assert awk_path is not None
        gawk_shim = shim_dir / "gawk"
        gawk_shim.write_text(f'#!/usr/bin/env bash\nexec {awk_path} "$@"\n', encoding="utf-8")
        gawk_shim.chmod(0o755)
    env = os.environ.copy()
    env["PATH"] = f"{shim_dir}:{env.get('PATH', '')}"

    for case_name, payload, exp_nonrrna, exp_rrna, exp_pct in [
        (
            "all_null",
            {"post_complexity_pairs": None, "nonrrna_pairs": None, "rrna_pairs": None},
            0,
            0,
            0.0,
        ),
        ("partial_null", {"nonrrna_pairs": 1000, "rrna_pairs": None}, 1000, 0, 0.0),
    ]:
        case_dir = tmp_path / case_name
        case_dir.mkdir()
        counts_json = case_dir / "counts.json"
        counts_json.write_text(json.dumps(payload), encoding="utf-8")
        rendered = (
            script_template.replace("\\$", "$")
            .replace("${counts_json}", str(counts_json))
            .replace("${silva_db}", "")
            .replace("${task.cpus}", "1")
            .replace("${rrna_r1}", str(case_dir / "unused_r1.fq.gz"))
            .replace("${rrna_r2}", str(case_dir / "unused_r2.fq.gz"))
            .replace("${meta.id}", case_name)
        )
        proc = subprocess.run(
            ["bash", "-c", rendered],
            cwd=str(case_dir),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"{case_name} failed:\n{proc.stdout}\n{proc.stderr}"
        stats = json.loads((case_dir / f"{case_name}_rrna_stats.json").read_text(encoding="utf-8"))
        assert stats["nonrrna_pairs"] == exp_nonrrna
        assert stats["rrna_pairs"] == exp_rrna
        assert stats["post_complexity_pairs"] == exp_nonrrna + exp_rrna
        assert stats["rrna_total_pct"] == exp_pct
