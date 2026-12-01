"""Unit tests for NCI Gadi SU accounting parser/summarizer (`accounting/gadi_su.py`)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from pathogen_disco.accounting import (
    parse_duration_sec,
    parse_mem_gb,
    parse_nci_account,
    run_accounting,
)
from pathogen_disco.cli import app
from pathogen_disco.schemas.evidence import SchemaValidationError

TRACE_COLS: tuple[str, ...] = (
    "task_id",
    "hash",
    "native_id",
    "name",
    "status",
    "exit",
    "submit",
    "start",
    "complete",
    "duration",
    "realtime",
    "%cpu",
    "peak_rss",
    "peak_vmem",
    "rchar",
    "wchar",
)


def _write_trace(path: Path, rows: list[dict[str, str]]) -> Path:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(TRACE_COLS), delimiter="\t")
        writer.writeheader()
        for row in rows:
            defaults = {
                "task_id": "1",
                "hash": "aa/111111",
                "native_id": "101.gadi-pbs",
                "name": "CONSENSUS (S1)",
                "status": "COMPLETED",
                "exit": "0",
                "submit": "2026-11-27 00:00:00.000",
                "start": "2026-11-27 00:00:05.000",
                "complete": "2026-11-27 00:10:05.000",
                "duration": "10m",
                "realtime": "10m",
                "%cpu": "100.0%",
                "peak_rss": "4 GB",
                "peak_vmem": "6 GB",
                "rchar": "10 MB",
                "wchar": "2 MB",
            }
            defaults.update(row)
            writer.writerow(defaults)
    return path


def _write_qstat(path: Path, jobs: dict[str, Any]) -> Path:
    path.write_text(json.dumps({"Jobs": jobs}, indent=2), encoding="utf-8")
    return path


def test_unit_normalization_durations_and_binary_sizes() -> None:
    """Normalizes Nextflow/PBS durations and binary IEC memory/JOBFS units."""
    assert parse_duration_sec("0ms") == 0.0
    assert parse_duration_sec("500ms") == pytest.approx(0.5)
    assert parse_duration_sec("1h 30m 5s") == pytest.approx(5405.0)
    assert parse_duration_sec("1d 2h") == pytest.approx(93600.0)
    assert parse_duration_sec("01:30:00") == pytest.approx(5400.0)
    assert parse_duration_sec("00:00:00") == 0.0
    assert parse_duration_sec("-") is None

    assert parse_mem_gb("0b") == 0.0
    assert parse_mem_gb("1048576kb") == pytest.approx(1.0)
    assert parse_mem_gb("512mb") == pytest.approx(0.5)
    assert parse_mem_gb("10.5 GB") == pytest.approx(10.5)
    assert parse_mem_gb("2 TB") == pytest.approx(2048.0)
    assert parse_mem_gb("-") is None

    with pytest.raises(SchemaValidationError):
        parse_duration_sec("invalid_dur")
    with pytest.raises(SchemaValidationError):
        parse_mem_gb("not_a_size")


def test_nci_account_parsing_and_su_delta(tmp_path: Path) -> None:
    """Parses nci_account snapshots and computes su_delta + project inference."""
    trace = _write_trace(tmp_path / "trace.txt", [{"task_id": "1", "native_id": "101.gadi-pbs"}])
    before = tmp_path / "before.txt"
    after = tmp_path / "after.txt"
    before.write_text(
        "Project: on47\nAllocation: 50000.00 SU\nUsed: 1200.00 SU\nRemaining: 48800.00 SU\n",
        encoding="utf-8",
    )
    after.write_text(
        "Project: on47\nAllocation: 50000.00 SU\nUsed: 1245.75 SU\nRemaining: 48754.25 SU\n",
        encoding="utf-8",
    )

    parsed = parse_nci_account(before)
    assert parsed["project"] == "on47"
    assert parsed["used_su"] == pytest.approx(1200.0)

    out_dir = tmp_path / "acct_nci"
    summary = run_accounting(
        trace_path=trace,
        nci_account_before=before,
        nci_account_after=after,
        out_dir=out_dir,
    )
    assert summary["gadi_project"] == "on47"
    assert summary["su_balance_before"] == pytest.approx(1200.0)
    assert summary["su_balance_after"] == pytest.approx(1245.75)
    assert summary["su_delta"] == pytest.approx(45.75)


def test_qstat_join_efficiency_flagging_and_zero_guards(tmp_path: Path) -> None:
    """Flags <25% CPU/RAM efficiency and guards 00:00:00, 0b, ncpus=0, and CACHED tasks."""
    trace = _write_trace(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "201.gadi-pbs",
                "name": "HUGEMEM_TASK (S1)",
                "duration": "2h",
                "realtime": "2h",
                "peak_rss": "8 GB",
            },
            {
                "task_id": "2",
                "native_id": "202.gadi-pbs",
                "name": "GOOD_TASK (S1)",
                "duration": "1h",
                "realtime": "1h",
                "peak_rss": "24 GB",
            },
            {
                "task_id": "3",
                "native_id": "203.gadi-pbs",
                "name": "ZERO_TASK (S2)",
                "duration": "0ms",
                "realtime": "0ms",
                "%cpu": "0%",
                "peak_rss": "0",
            },
            {
                "task_id": "4",
                "native_id": "-",
                "name": "CACHED_TASK (S2)",
                "status": "CACHED",
                "duration": "0ms",
                "realtime": "0ms",
                "%cpu": "0%",
                "peak_rss": "0",
            },
            {
                "task_id": "5",
                "native_id": "205.gadi-pbs",
                "name": "KILLED_TASK (S2)",
                "status": "FAILED",
                "exit": "137",
                "duration": "30m",
                "realtime": "30m",
            },
        ],
    )
    qstat = _write_qstat(
        tmp_path / "qstat.json",
        {
            "201.gadi-pbs": {
                "queue": "hugemem",
                "Resource_List": {
                    "ncpus": 24,
                    "mem": "384gb",
                    "walltime": "04:00:00",
                    "jobfs": "50gb",
                },
                "resources_used": {
                    "cput": "01:00:00",
                    "walltime": "02:00:00",
                    "mem": "8gb",
                    "vmem": "10gb",
                    "jobfs": "2gb",
                },
            },
            "202": {
                "queue": "normal",
                "Resource_List": {
                    "ncpus": 8,
                    "mem": "32gb",
                    "walltime": "02:00:00",
                    "jobfs": "100gb",
                },
                "resources_used": {
                    "cput": "07:00:00",
                    "walltime": "01:00:00",
                    "mem": "24gb",
                    "vmem": "26gb",
                    "jobfs": "50gb",
                },
            },
            "203.gadi-pbs": {
                "queue": "express",
                "Resource_List": {"ncpus": 0, "mem": "0b", "walltime": "00:00:00", "jobfs": "0b"},
                "resources_used": {
                    "cput": "00:00:00",
                    "walltime": "00:00:00",
                    "mem": "0b",
                    "vmem": "0b",
                    "jobfs": "0b",
                },
            },
        },
    )
    out_dir = tmp_path / "acct_out"
    summary = run_accounting(
        trace_path=trace,
        qstat_json_paths=[qstat],
        gadi_project="on47",
        out_dir=out_dir,
    )
    assert summary["total_tasks"] == 5
    assert summary["completed_tasks"] == 3
    assert summary["cached_tasks"] == 1
    assert summary["failed_tasks"] == 1
    assert summary["low_efficiency_processes"] == ["HUGEMEM_TASK"]
    assert "GOOD_TASK" in summary["stage_summaries"]
    assert "S1" in summary["sample_summaries"]
    assert "S2" in summary["sample_summaries"]

    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        rows = {r["task_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert rows["1"]["low_efficiency_flag"] == "true"
    assert float(rows["1"]["cpu_efficiency"]) == pytest.approx(1.0 / 48.0, abs=1e-4)
    assert float(rows["1"]["ram_efficiency"]) == pytest.approx(8.0 / 384.0, abs=1e-4)
    assert rows["2"]["low_efficiency_flag"] == "false"
    assert rows["3"]["cpu_efficiency"] == ""
    assert rows["4"]["low_efficiency_flag"] == "false"


def test_empty_header_only_trace_and_fail_loud_errors(tmp_path: Path) -> None:
    """Header-only trace succeeds with 0 tasks; missing/malformed inputs raise loudly."""
    empty_trace = _write_trace(tmp_path / "empty_trace.txt", [])
    out_dir = tmp_path / "acct_empty"
    summary = run_accounting(trace_path=empty_trace, out_dir=out_dir)
    assert summary["total_tasks"] == 0
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []

    with pytest.raises(FileNotFoundError):
        run_accounting(trace_path=tmp_path / "missing.txt", out_dir=tmp_path / "err1")

    valid_trace = _write_trace(tmp_path / "valid.txt", [{"task_id": "1"}])
    bad_qstat = tmp_path / "bad_qstat.json"
    bad_qstat.write_text("{bad json", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        run_accounting(
            trace_path=valid_trace,
            qstat_json_paths=[bad_qstat],
            out_dir=tmp_path / "err2",
        )

    bad_trace = tmp_path / "bad_trace.txt"
    bad_trace.write_text("col_a\tcol_b\n1\t2\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        run_accounting(trace_path=bad_trace, out_dir=tmp_path / "err3")


def test_accounting_cli_integration(tmp_path: Path) -> None:
    """CLI `pathogen-disco accounting` runs cleanly via Typer CliRunner."""
    trace = _write_trace(tmp_path / "trace.txt", [{"task_id": "1", "name": "QC_HOST (S1)"}])
    out_dir = tmp_path / "cli_acct"
    runner = CliRunner()
    res = runner.invoke(
        app,
        ["accounting", "--trace", str(trace), "--out-dir", str(out_dir)],
    )
    assert res.exit_code == 0, res.output
    assert (out_dir / "su_accounting_report.json").is_file()
    assert (out_dir / "su_accounting_report.tsv").is_file()


def test_nan_inf_rejection_and_stage_completed_with_nonzero_exit(tmp_path: Path) -> None:
    """Rejects NaN/inf in durations/mem for strict JSON and excludes non-zero exit from stage completed_tasks."""
    assert parse_duration_sec("NaN") is None
    assert parse_duration_sec("inf") is None
    assert parse_duration_sec(float("nan")) is None
    assert parse_mem_gb(float("nan")) is None
    assert parse_mem_gb("inf") is None

    trace = _write_trace(
        tmp_path / "trace_edge.txt",
        [
            {
                "task_id": "1",
                "native_id": "901.gadi-pbs",
                "name": "ALIGN_NT (S1)",
                "status": "COMPLETED",
                "exit": "137",
                "duration": "NaN",
                "realtime": "inf",
                "%cpu": "NaN",
                "peak_rss": "NaN",
            },
            {
                "task_id": "2",
                "native_id": "902.gadi-pbs",
                "name": "ALIGN_NT (S2)",
                "status": "COMPLETED",
                "exit": "0",
                "duration": "10m",
                "realtime": "10m",
                "%cpu": "100.0%",
                "peak_rss": "4 GB",
            },
        ],
    )
    out_dir = tmp_path / "acct_edge"
    summary = run_accounting(trace_path=trace, out_dir=out_dir)
    assert summary["completed_tasks"] == 1
    assert summary["failed_tasks"] == 1
    assert summary["stage_summaries"]["ALIGN_NT"]["completed_tasks"] == 1
    assert summary["stage_summaries"]["ALIGN_NT"]["failed_tasks"] == 1

    def _reject_nonfinite(constant: str) -> Any:
        raise ValueError(f"Non-standard JSON constant: {constant}")

    json.loads(
        (out_dir / "su_accounting_report.json").read_text(encoding="utf-8"),
        parse_constant=_reject_nonfinite,
    )


def test_accounting_handles_large_trace_cells_over_131kb_and_bom(tmp_path: Path) -> None:
    """M1a: _read_trace_rows & run_accounting tolerate >131KB cells and UTF-8 BOM."""
    huge_name = f"ALIGN_NT ({'S' * 160_000})"
    trace = tmp_path / "huge_bom_trace.txt"
    trace.write_bytes(
        b"\xef\xbb\xbf"
        + f"task_id\tnative_id\tname\tstatus\texit\n1\t901.gadi-pbs\t{huge_name}\tCOMPLETED\t0\n".encode()
    )
    summary = run_accounting(trace_path=trace, out_dir=tmp_path / "acct_huge")
    assert summary["total_tasks"] == 1
    assert summary["completed_tasks"] == 1
