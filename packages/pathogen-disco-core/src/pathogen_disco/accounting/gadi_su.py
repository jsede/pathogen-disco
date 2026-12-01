"""Nextflow trace.txt, qstat -xf -F json, and nci_account SU summarizer (M4)."""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from pathogen_disco.schemas.evidence import SchemaValidationError

SU_ACCOUNTING_COLS: tuple[str, ...] = (
    "task_id",
    "native_id",
    "name",
    "process_name",
    "sample_id",
    "status",
    "exit_code",
    "queue",
    "ncpus",
    "cput_sec",
    "walltime_sec",
    "walltime_requested_sec",
    "walltime_efficiency",
    "mem_requested_gb",
    "mem_used_gb",
    "ram_efficiency",
    "jobfs_requested_gb",
    "jobfs_used_gb",
    "jobfs_efficiency",
    "peak_rss_gb",
    "peak_vmem_gb",
    "cpu_efficiency",
    "low_efficiency_flag",
)

LOW_EFFICIENCY_THRESHOLD: float = 0.25

_REQUIRED_TRACE_COLS: tuple[str, ...] = ("task_id", "native_id", "name", "status")
_DURATION_TOKEN_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(ms|s|m|h|d)", flags=re.IGNORECASE)
_MEM_RE = re.compile(
    r"^\s*(\d+(?:\.\d+)?)\s*(b|kb|kib|k|mb|mib|m|gb|gib|g|tb|tib|t)?\s*$",
    flags=re.IGNORECASE,
)
_NAME_SAMPLE_RE = re.compile(r"^(.+?)\s*\(([^()]+)\)\s*$")


_NON_FINITE_TOKENS: set[str] = {"nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"}


def _sanitize_json_value(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _sanitize_json_value(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize_json_value(v) for v in obj]
    if isinstance(obj, tuple):
        return [_sanitize_json_value(v) for v in obj]
    return obj


def _ensure_file(path: Path, label: str) -> None:
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")


def parse_duration_sec(value: str | float | int | None) -> float | None:
    """Normalize Nextflow (`1h 30m 5s`, `500ms`) and PBS (`HH:MM:SS`) durations to seconds."""
    if value is None:
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        fval = float(value)
        if not math.isfinite(fval):
            return None
        if fval < 0.0:
            raise SchemaValidationError(f"Negative duration value: {value!r}")
        return fval

    cleaned = value.strip()
    if cleaned == "" or cleaned in {"-", "NA", "na", "null", "None"}:
        return None
    if cleaned.lower() in _NON_FINITE_TOKENS:
        return None

    if ":" in cleaned:
        parts = cleaned.split(":")
        try:
            nums = [float(p) for p in parts]
        except ValueError as exc:
            raise SchemaValidationError(f"Invalid colon duration string: {value!r}") from exc
        if not all(math.isfinite(n) for n in nums):
            return None
        if any(n < 0.0 for n in nums):
            raise SchemaValidationError(f"Negative duration value: {value!r}")
        if len(nums) == 3:
            hours, minutes, seconds = nums
            total = hours * 3600.0 + minutes * 60.0 + seconds
            return total if math.isfinite(total) else None
        if len(nums) == 4:
            days, hours, minutes, seconds = nums
            total = days * 86400.0 + hours * 3600.0 + minutes * 60.0 + seconds
            return total if math.isfinite(total) else None
        if len(nums) == 2:
            minutes, seconds = nums
            total = minutes * 60.0 + seconds
            return total if math.isfinite(total) else None
        raise SchemaValidationError(f"Unsupported colon duration format: {value!r}")

    matches = _DURATION_TOKEN_RE.findall(cleaned)
    if matches:
        remainder = _DURATION_TOKEN_RE.sub("", cleaned).strip()
        if remainder != "":
            raise SchemaValidationError(f"Unrecognized duration token in {value!r}")
        unit_scale = {
            "ms": 0.001,
            "s": 1.0,
            "m": 60.0,
            "h": 3600.0,
            "d": 86400.0,
        }
        total = 0.0
        for num_str, unit in matches:
            total += float(num_str) * unit_scale[unit.lower()]
        if total < 0.0:
            raise SchemaValidationError(f"Negative duration value: {value!r}")
        return total if math.isfinite(total) else None

    try:
        fval = float(cleaned)
    except ValueError as exc:
        raise SchemaValidationError(f"Unrecognized duration string: {value!r}") from exc
    if not math.isfinite(fval):
        return None
    if fval < 0.0:
        raise SchemaValidationError(f"Negative duration value: {value!r}")
    return fval


def parse_mem_gb(value: str | float | int | None) -> float | None:
    """Normalize memory/storage sizes (`b`, `kb`, `MB`, `GB`, `TB`) to binary GiB/GB (1024-scaled)."""
    if value is None:
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        fval = float(value)
        if not math.isfinite(fval):
            return None
        if fval < 0.0:
            raise SchemaValidationError(f"Negative memory size: {value!r}")
        if fval == 0.0:
            return 0.0
        scaled = fval / float(1024**3)
        return scaled if math.isfinite(scaled) else None

    cleaned = value.strip()
    if cleaned == "" or cleaned in {"-", "NA", "na", "null", "None"}:
        return None
    if cleaned.lower() in _NON_FINITE_TOKENS:
        return None

    match = _MEM_RE.match(cleaned)
    if match is None:
        raise SchemaValidationError(f"Unrecognized memory/size string: {value!r}")

    amount = float(match.group(1))
    if not math.isfinite(amount):
        return None
    if amount < 0.0:
        raise SchemaValidationError(f"Negative memory size: {value!r}")
    unit = (match.group(2) or "b").lower()
    if amount == 0.0:
        return 0.0

    scale_to_gb: dict[str, float] = {
        "b": 1.0 / float(1024**3),
        "k": 1.0 / float(1024**2),
        "kb": 1.0 / float(1024**2),
        "kib": 1.0 / float(1024**2),
        "m": 1.0 / 1024.0,
        "mb": 1.0 / 1024.0,
        "mib": 1.0 / 1024.0,
        "g": 1.0,
        "gb": 1.0,
        "gib": 1.0,
        "t": 1024.0,
        "tb": 1024.0,
        "tib": 1024.0,
    }
    scaled = amount * scale_to_gb[unit]
    return scaled if math.isfinite(scaled) else None


def _parse_pct(value: str | float | int | None) -> float | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        fval = float(value)
        return fval if math.isfinite(fval) else None
    cleaned = value.strip()
    if cleaned in {"", "-", "NA", "na", "null", "None"}:
        return None
    if cleaned.endswith("%"):
        cleaned = cleaned[:-1].strip()
    try:
        fval = float(cleaned)
    except ValueError:
        return None
    return fval if math.isfinite(fval) else None


def _parse_exit_code(value: str | int | None) -> int | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    cleaned = value.strip()
    if cleaned in {"", "-", "NA", "na", "null", "None"}:
        return None
    try:
        return int(cleaned)
    except ValueError:
        return None


def _parse_process_and_sample(name: str) -> tuple[str, str]:
    cleaned = name.strip()
    match = _NAME_SAMPLE_RE.match(cleaned)
    if match:
        return match.group(1).strip(), match.group(2).strip()
    return cleaned or "UNKNOWN_PROCESS", "UNKNOWN"


def parse_nci_account(path: Path) -> dict[str, Any]:
    """Parse an `nci_account` text snapshot for project, allocation, used, and remaining SU."""
    _ensure_file(path, "nci_account")
    text = path.read_text(encoding="utf-8", errors="replace")

    project_match = re.search(r"Project:\s*([A-Za-z0-9_.-]+)", text)
    alloc_match = re.search(r"Allocation:\s*([0-9,]+(?:\.[0-9]+)?)\s*SU", text, flags=re.IGNORECASE)
    used_match = re.search(r"Used:\s*([0-9,]+(?:\.[0-9]+)?)\s*SU", text, flags=re.IGNORECASE)
    rem_match = re.search(r"Remaining:\s*([0-9,]+(?:\.[0-9]+)?)\s*SU", text, flags=re.IGNORECASE)

    def _to_float(m: re.Match[str] | None) -> float | None:
        if m is None:
            return None
        return float(m.group(1).replace(",", ""))

    used_su = _to_float(used_match)
    if used_su is None:
        raise SchemaValidationError(f"Could not find 'Used: <value> SU' in {path}")

    return {
        "project": project_match.group(1) if project_match else None,
        "allocation_su": _to_float(alloc_match),
        "used_su": used_su,
        "remaining_su": _to_float(rem_match),
    }


def _read_trace_rows(trace_path: Path) -> list[dict[str, str]]:
    _ensure_file(trace_path, "trace")
    csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
    try:
        raw_text = trace_path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError as exc:
        raise SchemaValidationError(f"Failed reading Nextflow trace {trace_path}: {exc}") from exc

    lines = [ln for ln in raw_text.splitlines() if ln.strip() != ""]
    if not lines:
        raise SchemaValidationError(f"Empty Nextflow trace file (missing header): {trace_path}")

    try:
        reader = csv.DictReader(lines, delimiter="\t")
        if not reader.fieldnames:
            raise SchemaValidationError(f"Missing header in Nextflow trace {trace_path}")

        missing = [col for col in _REQUIRED_TRACE_COLS if col not in reader.fieldnames]
        if missing:
            raise SchemaValidationError(
                f"Missing required trace columns in {trace_path}: {missing}. Found: {reader.fieldnames}"
            )

        expected_len = len(reader.fieldnames)
        rows: list[dict[str, str]] = []
        for line_no, row in enumerate(reader, start=2):
            if None in row or len(row) != expected_len:
                raise SchemaValidationError(
                    f"Ragged row in Nextflow trace {trace_path} at line {line_no}"
                )
            rows.append({k: (v if v is not None else "") for k, v in row.items()})
        return rows
    except csv.Error as exc:
        raise SchemaValidationError(f"Failed parsing Nextflow trace {trace_path}: {exc}") from exc


def _read_qstat_jobs(qstat_json_paths: Sequence[Path]) -> dict[str, dict[str, Any]]:
    jobs: dict[str, dict[str, Any]] = {}
    for qp in qstat_json_paths:
        _ensure_file(qp, "qstat_json")
        try:
            payload = json.loads(qp.read_text(encoding="utf-8-sig"))
        except (OSError, json.JSONDecodeError) as exc:
            raise SchemaValidationError(f"Malformed qstat JSON in {qp}: {exc}") from exc

        if not isinstance(payload, dict):
            raise SchemaValidationError(f"Expected JSON object in qstat file {qp}")

        raw_jobs = payload.get("Jobs", payload)
        if not isinstance(raw_jobs, dict):
            raise SchemaValidationError(f"Expected 'Jobs' object in qstat file {qp}")

        for job_id, job_info in raw_jobs.items():
            if not isinstance(job_info, dict):
                raise SchemaValidationError(
                    f"Expected job object for '{job_id}' in qstat file {qp}"
                )
            jobs[str(job_id)] = job_info
    return jobs


def _lookup_qstat_job(native_id: str, jobs: dict[str, dict[str, Any]]) -> dict[str, Any] | None:
    cleaned = native_id.strip()
    if cleaned in {"", "-", "NA", "na"}:
        return None
    if cleaned in jobs:
        return jobs[cleaned]
    base_id = cleaned.split(".", 1)[0]
    if base_id in jobs:
        return jobs[base_id]
    for job_key, job_val in jobs.items():
        if job_key.split(".", 1)[0] == base_id:
            return job_val
    return None


def _safe_ratio(numerator: float | None, denominator: float | None) -> float | None:
    if (
        numerator is None
        or denominator is None
        or not math.isfinite(numerator)
        or not math.isfinite(denominator)
        or denominator <= 0.0
    ):
        return None
    ratio = numerator / denominator
    return ratio if math.isfinite(ratio) else None


def _round_opt(val: float | None, digits: int = 6) -> float | None:
    if val is None or not math.isfinite(val):
        return None
    return round(val, digits)


def run_accounting(
    trace_path: Path,
    qstat_json_paths: Sequence[Path] = (),
    nci_account_before: Path | None = None,
    nci_account_after: Path | None = None,
    gadi_project: str | None = None,
    out_dir: Path = Path("accounting_out"),
) -> dict[str, Any]:
    """Summarize Nextflow trace + PBS qstat + nci_account SU usage (M4)."""
    trace_rows = _read_trace_rows(trace_path)
    qstat_jobs = _read_qstat_jobs(qstat_json_paths)
    before_info = parse_nci_account(nci_account_before) if nci_account_before is not None else None
    after_info = parse_nci_account(nci_account_after) if nci_account_after is not None else None

    su_before: float | None = before_info["used_su"] if before_info is not None else None
    su_after: float | None = after_info["used_su"] if after_info is not None else None
    su_delta: float | None = (
        round(su_after - su_before, 6) if su_before is not None and su_after is not None else None
    )

    resolved_project = (
        gadi_project
        or (after_info["project"] if after_info is not None else None)
        or (before_info["project"] if before_info is not None else None)
    )

    tasks: list[dict[str, Any]] = []
    completed_tasks = 0
    cached_tasks = 0
    failed_tasks = 0
    low_eff_processes: set[str] = set()

    for row in trace_rows:
        task_id = row.get("task_id", "").strip()
        native_id = row.get("native_id", "").strip()
        name = row.get("name", "").strip()
        process_name, sample_id = _parse_process_and_sample(name)
        status = row.get("status", "").strip().upper()
        exit_code = _parse_exit_code(row.get("exit"))

        is_cached = status == "CACHED"
        is_failed = (status in {"FAILED", "ABORTED"}) or (
            not is_cached and exit_code is not None and exit_code != 0
        )
        if is_cached:
            cached_tasks += 1
        elif is_failed:
            failed_tasks += 1
        elif status == "COMPLETED":
            completed_tasks += 1

        trace_realtime_sec = parse_duration_sec(row.get("realtime"))
        trace_duration_sec = parse_duration_sec(row.get("duration"))
        trace_cpu_pct = _parse_pct(row.get("%cpu"))
        peak_rss_gb = parse_mem_gb(row.get("peak_rss"))
        peak_vmem_gb = parse_mem_gb(row.get("peak_vmem"))

        qjob = _lookup_qstat_job(native_id, qstat_jobs)
        queue: str | None = None
        ncpus: int | None = None
        mem_req_gb: float | None = None
        mem_used_gb: float | None = peak_rss_gb
        jobfs_req_gb: float | None = None
        jobfs_used_gb: float | None = None
        walltime_req_sec: float | None = None
        walltime_sec: float | None = (
            trace_realtime_sec if trace_realtime_sec is not None else trace_duration_sec
        )
        cput_sec: float | None = (
            walltime_sec * (trace_cpu_pct / 100.0)
            if walltime_sec is not None and trace_cpu_pct is not None
            else None
        )

        if qjob is not None:
            raw_queue = qjob.get("queue")
            queue = str(raw_queue) if raw_queue is not None else None
            res_list = qjob.get("Resource_List") or {}
            res_used = qjob.get("resources_used") or {}
            if not isinstance(res_list, dict) or not isinstance(res_used, dict):
                raise SchemaValidationError(
                    f"Invalid Resource_List / resources_used structure for PBS job {native_id}"
                )

            raw_ncpus = res_list.get("ncpus")
            if raw_ncpus is not None and str(raw_ncpus).strip() != "":
                if isinstance(raw_ncpus, bool):
                    raise SchemaValidationError(
                        f"Invalid boolean ncpus value for PBS job {native_id}: {raw_ncpus!r}"
                    )
                if isinstance(raw_ncpus, float) and (
                    not math.isfinite(raw_ncpus) or not raw_ncpus.is_integer()
                ):
                    raise SchemaValidationError(
                        f"Invalid non-integer ncpus value for PBS job {native_id}: {raw_ncpus!r}"
                    )
                try:
                    ncpus = int(raw_ncpus)
                except (TypeError, ValueError) as exc:
                    raise SchemaValidationError(
                        f"Invalid ncpus value for PBS job {native_id}: {raw_ncpus!r}"
                    ) from exc
                if ncpus < 0:
                    raise SchemaValidationError(
                        f"Negative ncpus value for PBS job {native_id}: {raw_ncpus!r}"
                    )

            mem_req_gb = parse_mem_gb(res_list.get("mem"))
            jobfs_req_gb = parse_mem_gb(res_list.get("jobfs"))
            walltime_req_sec = parse_duration_sec(res_list.get("walltime"))

            q_cput = parse_duration_sec(res_used.get("cput"))
            if q_cput is not None:
                cput_sec = q_cput
            q_wall = parse_duration_sec(res_used.get("walltime"))
            if q_wall is not None:
                walltime_sec = q_wall
            q_mem = parse_mem_gb(res_used.get("mem"))
            if q_mem is not None:
                mem_used_gb = q_mem
            q_vmem = parse_mem_gb(res_used.get("vmem"))
            if q_vmem is not None and peak_vmem_gb is None:
                peak_vmem_gb = q_vmem
            q_jobfs = parse_mem_gb(res_used.get("jobfs"))
            if q_jobfs is not None:
                jobfs_used_gb = q_jobfs

        cpu_eff: float | None = None
        if (
            not is_cached
            and ncpus is not None
            and ncpus > 0
            and walltime_sec is not None
            and walltime_sec > 0.0
            and cput_sec is not None
        ):
            cpu_eff = cput_sec / (float(ncpus) * walltime_sec)

        ram_eff: float | None = None if is_cached else _safe_ratio(mem_used_gb, mem_req_gb)
        jobfs_eff: float | None = None if is_cached else _safe_ratio(jobfs_used_gb, jobfs_req_gb)
        walltime_eff: float | None = (
            None if is_cached else _safe_ratio(walltime_sec, walltime_req_sec)
        )

        low_eff = False
        if not is_cached and (
            (cpu_eff is not None and cpu_eff < LOW_EFFICIENCY_THRESHOLD)
            or (ram_eff is not None and ram_eff < LOW_EFFICIENCY_THRESHOLD)
        ):
            low_eff = True
            low_eff_processes.add(process_name)

        tasks.append(
            {
                "task_id": task_id,
                "native_id": native_id,
                "name": name,
                "process_name": process_name,
                "sample_id": sample_id,
                "status": status,
                "exit_code": exit_code,
                "queue": queue,
                "ncpus": ncpus,
                "cput_sec": _round_opt(cput_sec, 4),
                "walltime_sec": _round_opt(walltime_sec, 4),
                "walltime_requested_sec": _round_opt(walltime_req_sec, 4),
                "walltime_efficiency": _round_opt(walltime_eff, 6),
                "mem_requested_gb": _round_opt(mem_req_gb, 6),
                "mem_used_gb": _round_opt(mem_used_gb, 6),
                "ram_efficiency": _round_opt(ram_eff, 6),
                "jobfs_requested_gb": _round_opt(jobfs_req_gb, 6),
                "jobfs_used_gb": _round_opt(jobfs_used_gb, 6),
                "jobfs_efficiency": _round_opt(jobfs_eff, 6),
                "peak_rss_gb": _round_opt(peak_rss_gb, 6),
                "peak_vmem_gb": _round_opt(peak_vmem_gb, 6),
                "cpu_efficiency": _round_opt(cpu_eff, 6),
                "low_efficiency_flag": low_eff,
            }
        )

    stage_map: dict[str, list[dict[str, Any]]] = {}
    sample_map: dict[str, list[dict[str, Any]]] = {}
    for task in tasks:
        stage_map.setdefault(str(task["process_name"]), []).append(task)
        sample_map.setdefault(str(task["sample_id"]), []).append(task)

    stage_summaries: dict[str, dict[str, Any]] = {}
    for proc, proc_tasks in sorted(stage_map.items()):
        cpu_vals = [t["cpu_efficiency"] for t in proc_tasks if t["cpu_efficiency"] is not None]
        ram_vals = [t["ram_efficiency"] for t in proc_tasks if t["ram_efficiency"] is not None]
        wall_vals = [t["walltime_sec"] for t in proc_tasks if t["walltime_sec"] is not None]
        stage_summaries[proc] = {
            "total_tasks": len(proc_tasks),
            "completed_tasks": sum(
                1 for t in proc_tasks if t["status"] == "COMPLETED" and t["exit_code"] in {None, 0}
            ),
            "cached_tasks": sum(1 for t in proc_tasks if t["status"] == "CACHED"),
            "failed_tasks": sum(
                1
                for t in proc_tasks
                if t["status"] in {"FAILED", "ABORTED"}
                or (t["status"] != "CACHED" and t["exit_code"] not in {None, 0})
            ),
            "total_walltime_sec": round(sum(wall_vals), 4),
            "mean_cpu_efficiency": round(sum(cpu_vals) / len(cpu_vals), 6) if cpu_vals else None,
            "mean_ram_efficiency": round(sum(ram_vals) / len(ram_vals), 6) if ram_vals else None,
            "low_efficiency_count": sum(1 for t in proc_tasks if t["low_efficiency_flag"]),
        }

    sample_summaries: dict[str, dict[str, Any]] = {}
    for sid, sid_tasks in sorted(sample_map.items()):
        wall_vals = [t["walltime_sec"] for t in sid_tasks if t["walltime_sec"] is not None]
        rss_vals = [t["peak_rss_gb"] for t in sid_tasks if t["peak_rss_gb"] is not None]
        sample_summaries[sid] = {
            "total_tasks": len(sid_tasks),
            "total_walltime_sec": round(sum(wall_vals), 4),
            "max_peak_rss_gb": round(max(rss_vals), 6) if rss_vals else None,
            "low_efficiency_count": sum(1 for t in sid_tasks if t["low_efficiency_flag"]),
        }

    summary: dict[str, Any] = _sanitize_json_value(
        {
            "schema_version": "2.0",
            "gadi_project": resolved_project,
            "total_tasks": len(tasks),
            "completed_tasks": completed_tasks,
            "cached_tasks": cached_tasks,
            "failed_tasks": failed_tasks,
            "low_efficiency_threshold": LOW_EFFICIENCY_THRESHOLD,
            "low_efficiency_processes": sorted(low_eff_processes),
            "su_balance_before": su_before,
            "su_balance_after": su_after,
            "su_delta": su_delta,
            "stage_summaries": stage_summaries,
            "sample_summaries": sample_summaries,
            "tasks": tasks,
        }
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "su_accounting_report.tsv"
    json_path = out_dir / "su_accounting_report.json"

    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(SU_ACCOUNTING_COLS),
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for task in tasks:
            row_out: dict[str, Any] = {}
            for col in SU_ACCOUNTING_COLS:
                val = task.get(col)
                if isinstance(val, bool):
                    row_out[col] = "true" if val else "false"
                elif val is None:
                    row_out[col] = ""
                else:
                    row_out[col] = val
            writer.writerow(row_out)

    json_path.write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return summary


__all__ = [
    "LOW_EFFICIENCY_THRESHOLD",
    "SU_ACCOUNTING_COLS",
    "parse_duration_sec",
    "parse_mem_gb",
    "parse_nci_account",
    "run_accounting",
]
