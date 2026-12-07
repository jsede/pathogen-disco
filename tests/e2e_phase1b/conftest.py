"""Shared opaque-box fixtures, runners, and static/runtime parsers for Phase 1b E2E tests."""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from collections import deque
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

import pytest
import yaml

REPO_ROOT: Path = Path(__file__).resolve().parents[2]
CORE_PKG_DIR: Path = REPO_ROOT / "packages" / "pathogen-disco-core"
BASE_SCRIPTS_DIR: Path = REPO_ROOT / "Base_scripts"
FIXTURES_DIR: Path = REPO_ROOT / "tests" / "fixtures"
FIXTURES_STUB_DIR: Path = FIXTURES_DIR / "stub"
CONTAINERS_DIR: Path = REPO_ROOT / "containers"
GADI_PULL_SCRIPT: Path = REPO_ROOT / "scripts" / "gadi_pull_containers.sh"
GHCR_WORKFLOW_PATH: Path = REPO_ROOT / ".github" / "workflows" / "containers.yml"

EXPECTED_CONTAINER_ROLES: tuple[str, ...] = (
    "qc",
    "assemble",
    "kmer",
    "rrna",
    "align",
    "core",
)

EXPECTED_PROCESS_LABELS: tuple[str, ...] = (
    "process_tiny",
    "process_low",
    "process_medium",
    "process_high_mem",
    "process_blast_chunk",
    "process_diamond_chunk",
    "process_cdd_chunk",
    "process_consensus",
    "process_batch_qc",
)

EXPECTED_CLI_SUBCOMMANDS: tuple[str, ...] = (
    "preflight",
    "qc-host",
    "build-orf-map",
    "consensus",
    "batch-qc",
    "report",
    "accounting",
    "shadow-audit",
)

TRACE_REQUIRED_FIELDS: tuple[str, ...] = (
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


def _core_src_on_sys_path() -> None:
    core_src = str(CORE_PKG_DIR / "src")
    if core_src not in sys.path:
        sys.path.insert(0, core_src)


def _base_env(extra: Mapping[str, str] | None = None) -> dict[str, str]:
    env = os.environ.copy()
    env["NXF_ANSI_LOG"] = "false"
    env["NXF_DISABLE_CHECK_LATEST"] = "true"
    if extra:
        env.update(extra)
    return env


def resolve_cli_executable() -> list[str]:
    """Return command prefix to invoke the pathogen-disco CLI."""
    venv_cli = CORE_PKG_DIR / ".venv" / "bin" / "pathogen-disco"
    if venv_cli.exists() and os.access(venv_cli, os.X_OK):
        return [str(venv_cli)]
    which_cli = shutil.which("pathogen-disco")
    if which_cli:
        return [which_cli]
    return ["uv", "--project", str(CORE_PKG_DIR), "run", "pathogen-disco"]


def run_cli(
    args: Sequence[str],
    *,
    cwd: Path | None = None,
    env: Mapping[str, str] | None = None,
    timeout: int = 120,
) -> subprocess.CompletedProcess[str]:
    """Run pathogen-disco CLI as an opaque-box subprocess."""
    cmd = [*resolve_cli_executable(), *args]
    return subprocess.run(
        cmd,
        cwd=str(cwd or REPO_ROOT),
        env=_base_env(env),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def run_uv_cli(
    args: Sequence[str],
    *,
    cwd: Path | None = None,
    env: Mapping[str, str] | None = None,
    timeout: int = 120,
) -> subprocess.CompletedProcess[str]:
    """Run `uv --project packages/pathogen-disco-core run pathogen-disco ...`."""
    cmd = ["uv", "--project", str(CORE_PKG_DIR), "run", "pathogen-disco", *args]
    return subprocess.run(
        cmd,
        cwd=str(cwd or REPO_ROOT),
        env=_base_env(env),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def parse_yaml_file(path: Path) -> Any:
    """Parse a YAML file strictly via yaml.safe_load."""
    assert path.exists(), f"Expected YAML file does not exist: {path}"
    return yaml.safe_load(path.read_text(encoding="utf-8"))


@dataclass(frozen=True)
class DockerfileInfo:
    path: Path
    from_lines: tuple[str, ...]
    platforms: tuple[str, ...]
    has_linux_amd64: bool
    has_procps: bool
    raw_text: str


def parse_dockerfile(path: Path) -> DockerfileInfo:
    """Inspect a Dockerfile for FROM platform targeting linux/amd64 and procps installation."""
    assert path.exists(), f"Dockerfile does not exist: {path}"
    raw_text = path.read_text(encoding="utf-8")

    logical_lines: list[str] = []
    buf = ""
    for line in raw_text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            if buf:
                continue
            continue
        if stripped.endswith("\\"):
            buf += stripped[:-1] + " "
        else:
            logical_lines.append((buf + stripped).strip())
            buf = ""
    if buf.strip():
        logical_lines.append(buf.strip())

    from_lines = tuple(ln for ln in logical_lines if re.match(r"^FROM\b", ln, flags=re.IGNORECASE))
    platforms: list[str] = []
    for ln in from_lines:
        match = re.search(r"--platform=([^\s]+)", ln)
        if match:
            platforms.append(match.group(1).strip("\"'"))

    non_comment_text = "\n".join(logical_lines)
    explicit_amd64_in_from = any(
        re.search(
            r"--platform=(?:[\"']?)(?:linux/amd64|linux/x86_64)(?:[\"']?)(?:\s|$)",
            ln,
            flags=re.IGNORECASE,
        )
        for ln in from_lines
    )
    uses_arg_platform_amd64_in_from = any(
        re.search(
            r"--platform=(?:[\"']?)\$\{?(?:TARGETPLATFORM|BUILDPLATFORM)\}?(?:[\"']?)(?:\s|$)",
            ln,
            flags=re.IGNORECASE,
        )
        for ln in from_lines
    ) and bool(
        re.search(
            r"^ARG\s+(?:TARGETPLATFORM|BUILDPLATFORM)\s*=\s*[\"']?linux/amd64\b",
            non_comment_text,
            flags=re.IGNORECASE | re.MULTILINE,
        )
    )
    has_arm64_in_from = any("arm64" in p.lower() for p in platforms)
    has_linux_amd64 = (
        explicit_amd64_in_from or uses_arg_platform_amd64_in_from
    ) and not has_arm64_in_from

    pkg_install_re = re.compile(
        r"(?:\b(?:apt-get|apt|dnf|yum|microdnf|zypper|micromamba|mamba|conda)\s+install\b.*\bprocps\b"
        r"|\bapk\s+add\b.*\bprocps\b)",
        flags=re.IGNORECASE,
    )
    has_procps = False
    for ln in logical_lines:
        if not re.match(r"^RUN\b", ln, flags=re.IGNORECASE):
            continue
        cmd_body = re.sub(r"^RUN(?:\s+--[A-Za-z0-9_-]+=\S+)*\s+", "", ln, flags=re.IGNORECASE)
        for segment in re.split(r"\s*(?:&&|\|\||;)\s*", cmd_body):
            if pkg_install_re.search(segment):
                has_procps = True
                break
        if has_procps:
            break

    return DockerfileInfo(
        path=path,
        from_lines=from_lines,
        platforms=tuple(platforms),
        has_linux_amd64=has_linux_amd64,
        has_procps=has_procps,
        raw_text=raw_text,
    )


def _advance_groovy_token(text: str, idx: int) -> tuple[int, str]:
    """Advance one Groovy/Nextflow token, classifying comments, strings, or code."""
    n = len(text)
    if text.startswith("//", idx):
        nl = text.find("\n", idx + 2)
        return (n if nl == -1 else nl + 1), "comment"
    if text.startswith("/*", idx):
        end = text.find("*/", idx + 2)
        return (n if end == -1 else end + 2), "comment"
    for tq in ('"""', "'''"):
        if text.startswith(tq, idx):
            j = idx + 3
            while j < n:
                if text[j] == "\\" and tq == '"""':
                    j += 2
                    continue
                if text.startswith(tq, j):
                    return j + 3, "string"
                j += 1
            return n, "string"
    if text[idx] in ('"', "'"):
        q = text[idx]
        j = idx + 1
        while j < n:
            if text[j] == "\\":
                j += 2
                continue
            if text[j] == q:
                return j + 1, "string"
            j += 1
        return n, "string"
    return idx + 1, "code"


def strip_groovy_comments(text: str) -> str:
    """Strip Groovy/Nextflow `//` and `/* ... */` comments while preserving strings and line structure."""
    out: list[str] = []
    idx = 0
    n = len(text)
    while idx < n:
        nxt, kind = _advance_groovy_token(text, idx)
        if kind == "comment":
            out.append("".join("\n" if ch == "\n" else " " for ch in text[idx:nxt]))
        else:
            out.append(text[idx:nxt])
        idx = nxt
    return "".join(out)


def _mask_groovy_noncode(text: str) -> str:
    """Replace Groovy comments and string contents with spaces (preserving newlines and length)."""
    out: list[str] = []
    idx = 0
    n = len(text)
    while idx < n:
        nxt, kind = _advance_groovy_token(text, idx)
        if kind in {"comment", "string"}:
            out.append("".join("\n" if ch == "\n" else " " for ch in text[idx:nxt]))
        else:
            out.append(text[idx:nxt])
        idx = nxt
    return "".join(out)


def parse_nextflow_profiles(config_text: str) -> list[str]:
    """Parse profile names at brace-depth 1 inside `profiles { ... }` of `nextflow config -a` output."""
    masked = _mask_groovy_noncode(config_text)
    profiles: list[str] = []
    depth = 0
    in_profiles = False
    ident_chars: list[str] = []
    last_ident = ""

    for ch in masked:
        if ch.isalnum() or ch in "_.-":
            ident_chars.append(ch)
            continue

        if ident_chars:
            last_ident = "".join(ident_chars)
            ident_chars.clear()

        if ch in "{":
            if not in_profiles and depth == 0 and last_ident == "profiles":
                in_profiles = True
                depth = 1
                last_ident = ""
                continue
            if in_profiles and depth == 1 and last_ident:
                profiles.append(last_ident)
                last_ident = ""
            depth += 1
        elif ch == "}":
            if in_profiles and depth == 1:
                in_profiles = False
                depth = 0
                last_ident = ""
                continue
            if depth > 0:
                depth -= 1
            last_ident = ""
        elif not ch.isspace():
            last_ident = ""

    return profiles


def parse_nextflow_config_json(stdout_text: str) -> dict[str, Any]:
    """Parse JSON payload from `nextflow config -o json`, stripping leading WARN:/info lines."""
    lines = stdout_text.splitlines()
    for idx, line in enumerate(lines):
        if line.lstrip().startswith("{"):
            candidate = "\n".join(lines[idx:])
            try:
                parsed = json.loads(candidate)
            except json.JSONDecodeError:
                continue
            if isinstance(parsed, dict):
                return parsed
    raise ValueError(f"Could not locate JSON object in nextflow config output:\n{stdout_text[:500]}")


def get_nextflow_profiles(tmp_path: Path, *, project_dir: Path | None = None) -> list[str]:
    """Return available profile names reported by `nextflow config -a`."""
    target_dir = project_dir or REPO_ROOT
    assert (target_dir / "main.nf").exists() or (target_dir / "nextflow.config").exists(), (
        f"Nextflow entrypoint/config missing under {target_dir}"
    )
    tmp_path.mkdir(parents=True, exist_ok=True)
    log_path = tmp_path / "nf_profiles.log"
    proc = subprocess.run(
        ["nextflow", "-log", str(log_path), "config", "-a", str(target_dir)],
        cwd=str(tmp_path),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"`nextflow config -a` failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
        )
    return parse_nextflow_profiles(proc.stdout)


def run_nextflow_config_json(
    *,
    profile: str | None = None,
    tmp_path: Path,
    extra_args: Sequence[str] = (),
    config_files: Sequence[Path] = (),
    project_dir: Path | None = None,
) -> dict[str, Any]:
    """Run `nextflow config -o json` in isolated `tmp_path` and parse JSON cleanly."""
    target_dir = project_dir or REPO_ROOT
    assert (target_dir / "nextflow.config").exists(), (
        f"Missing nextflow.config at {target_dir / 'nextflow.config'}"
    )
    tmp_path.mkdir(parents=True, exist_ok=True)
    log_path = tmp_path / f"nf_cfg_{profile or 'default'}.log"
    cmd = ["nextflow", "-log", str(log_path)]
    for cf in config_files:
        cmd.extend(["-c", str(cf)])
    cmd.append("config")
    if profile:
        cmd.extend(["-profile", profile])
    cmd.extend(["-o", "json", *extra_args, str(target_dir)])
    proc = subprocess.run(
        cmd,
        cwd=str(tmp_path),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert proc.returncode == 0, (
        f"`{' '.join(cmd)}` failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )
    return parse_nextflow_config_json(proc.stdout)


def parse_nf_memory_gb(val: Any) -> float | None:
    """Convert Nextflow JSON MemoryUnit / string representation to gigabytes."""
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        return float(val) / (1024**3)
    if isinstance(val, dict):
        if "bytes" in val and isinstance(val["bytes"], (int, float)):
            return float(val["bytes"]) / (1024**3)
        if "giga" in val and isinstance(val["giga"], (int, float)):
            return float(val["giga"])
    if isinstance(val, str):
        cleaned = val.strip().upper().replace(".", " ")
        m = re.match(r"^(\d+(?:\.\d+)?)\s*(B|KB|MB|GB|TB)$", cleaned)
        if not m:
            return None
        num = float(m.group(1))
        unit = m.group(2)
        factors = {"B": 1 / (1024**3), "KB": 1 / (1024**2), "MB": 1 / 1024, "GB": 1.0, "TB": 1024.0}
        return num * factors[unit]
    return None


def _eval_nf_bool_condition(cond: str, params: Mapping[str, Any]) -> bool:
    c = cond.strip()
    negate = False
    while c.startswith("!"):
        negate = not negate
        c = c[1:].strip()
    m = re.match(r"^params\.([A-Za-z_][A-Za-z0-9_]*)$", c)
    if m:
        val = bool(params.get(m.group(1), False))
        return (not val) if negate else val
    if c.lower() in {"true", "false"}:
        val = c.lower() == "true"
        return (not val) if negate else val
    raise ValueError(f"Unsupported Nextflow closure condition: {cond!r}")


def evaluate_nf_memory_gb(
    val: Any,
    *,
    params: Mapping[str, Any] | None = None,
    attempt: int = 1,
    exit_status: int | None = None,
    prev_mem_gb: float | None = None,
) -> float | None:
    """Evaluate static Nextflow memory values or Groovy memory closures (including OOM-only scaling)."""
    direct = parse_nf_memory_gb(val)
    if direct is not None:
        return direct
    if not isinstance(val, str):
        return None
    stripped = val.strip()
    if not (stripped.startswith("{") and stripped.endswith("}")):
        return None
    expr = stripped[1:-1].strip()
    param_map = params or {}

    # Support OOM-only scaling closures of the form:
    # { task.attempt == 1 ? 128.GB : (task.exitStatus in [137, 140, 265, 271] ? ... : ...) }
    if "task.exitStatus" in expr and "task.attempt == 1" in expr:
        base_match = re.search(
            r"task\.attempt\s*==\s*1\s*\?\s*([0-9]+(?:\.[0-9]+)?\s*\.\s*(?:B|KB|MB|GB|TB))",
            expr,
        )
        codes_match = re.search(r"task\.exitStatus\s+in\s+\[([^\]]+)\]", expr)
        if base_match and codes_match:
            base_gb = parse_nf_memory_gb(base_match.group(1).replace(" ", ""))
            if base_gb is None:
                return None
            if attempt <= 1:
                return base_gb
            oom_codes = {
                int(tok.strip())
                for tok in codes_match.group(1).split(",")
                if tok.strip().isdigit()
            }
            if exit_status is not None and exit_status in oom_codes:
                return (prev_mem_gb + base_gb) if prev_mem_gb is not None else (base_gb * attempt)
            return prev_mem_gb if prev_mem_gb is not None else base_gb

    if "?" in expr and ":" in expr:
        q_idx = expr.find("?")
        c_idx = expr.find(":", q_idx + 1)
        if q_idx != -1 and c_idx != -1:
            cond = expr[:q_idx].strip()
            t_branch = expr[q_idx + 1 : c_idx].strip()
            f_branch = expr[c_idx + 1 :].strip()
            chosen = t_branch if _eval_nf_bool_condition(cond, param_map) else f_branch
            return evaluate_nf_memory_gb(
                f"{{ {chosen} }}",
                params=param_map,
                attempt=attempt,
                exit_status=exit_status,
                prev_mem_gb=prev_mem_gb,
            )

    # Support `<mem> * task.attempt` or `task.attempt * <mem>` or bare `<mem>`
    substituted = re.sub(r"\btask\.attempt\b", str(attempt), expr)
    parts = [p.strip() for p in substituted.split("*")]
    mem_gb: float | None = None
    factor = 1.0
    for part in parts:
        parsed_part = parse_nf_memory_gb(part)
        if parsed_part is not None and mem_gb is None:
            mem_gb = parsed_part
        else:
            try:
                factor *= float(part)
            except ValueError:
                return None
    return None if mem_gb is None else mem_gb * factor


@dataclass(frozen=True)
class DagNode:
    node_id: str
    label: str
    xlabel: str
    shape: str
    is_collect: bool
    is_group_tuple: bool


@dataclass
class DagGraph:
    nodes: dict[str, DagNode]
    edges: list[tuple[str, str]]
    adj: dict[str, list[str]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.adj:
            adj_map: dict[str, list[str]] = {nid: [] for nid in self.nodes}
            for src, dst in self.edges:
                adj_map.setdefault(src, []).append(dst)
                adj_map.setdefault(dst, [])
            self.adj = adj_map

    def find_nodes(self, predicate: Any) -> set[str]:
        return {nid for nid, node in self.nodes.items() if predicate(node)}

    def reachable_from(
        self,
        start_ids: Iterable[str],
        *,
        blocked_ids: set[str] | None = None,
    ) -> set[str]:
        blocked = blocked_ids or set()
        visited: set[str] = set()
        queue: deque[str] = deque()
        for sid in start_ids:
            if sid in self.nodes and sid not in blocked and sid not in visited:
                visited.add(sid)
                queue.append(sid)
        while queue:
            cur = queue.popleft()
            for nxt in self.adj.get(cur, ()):
                if nxt in blocked or nxt in visited:
                    continue
                visited.add(nxt)
                queue.append(nxt)
        return visited

    def has_path(self, src_ids: Iterable[str], dst_ids: Iterable[str]) -> bool:
        dst_set = set(dst_ids)
        if not dst_set:
            return False
        return bool(self.reachable_from(src_ids) & dst_set)

    def paths_pass_through(
        self,
        src_ids: Iterable[str],
        dst_ids: Iterable[str],
        barrier_ids: set[str],
    ) -> bool:
        """Return True iff >=1 path exists src->dst AND every path passes through `barrier_ids`."""
        src_list = [s for s in src_ids if s in self.nodes]
        dst_set = {d for d in dst_ids if d in self.nodes}
        if not src_list or not dst_set or not barrier_ids:
            return False
        if not self.has_path(src_list, dst_set):
            return False
        reachable_without_barrier = self.reachable_from(src_list, blocked_ids=barrier_ids)
        return not bool(reachable_without_barrier & dst_set)


def _parse_dot_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for match in re.finditer(r'([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(?:"([^"]*)"|([^\s,\]]+))', attr_str):
        key = match.group(1)
        val = match.group(2) if match.group(2) is not None else match.group(3)
        attrs[key] = val
    return attrs


def parse_dot_dag(dot_text: str) -> DagGraph:
    """Parse Nextflow `-with-dag` Graphviz DOT output without requiring Graphviz `dot`."""
    nodes: dict[str, DagNode] = {}
    edges: list[tuple[str, str]] = []

    node_re = re.compile(r"^\s*([A-Za-z0-9_]+)\s*\[(.+)\]\s*;?\s*$")
    edge_re = re.compile(r"^\s*([A-Za-z0-9_]+)\s*->\s*([A-Za-z0-9_]+)(?:\s*\[.*\])?\s*;?\s*$")

    for raw_line in dot_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith(("digraph", "}", "{", "//", "#")):
            continue
        edge_match = edge_re.match(line)
        if edge_match:
            src, dst = edge_match.group(1), edge_match.group(2)
            edges.append((src, dst))
            if src not in nodes:
                nodes[src] = DagNode(src, "", "", "", False, False)
            if dst not in nodes:
                nodes[dst] = DagNode(dst, "", "", "", False, False)
            continue

        node_match = node_re.match(line)
        if node_match:
            nid = node_match.group(1)
            attrs = _parse_dot_attrs(node_match.group(2))
            label = attrs.get("label", "")
            xlabel = attrs.get("xlabel", "")
            shape = attrs.get("shape", "")
            combined = f"{label} {xlabel}".lower()
            is_collect = "collect" in combined or "tosortedlist" in combined
            is_group_tuple = "grouptuple" in combined or "groupkey" in combined
            nodes[nid] = DagNode(
                node_id=nid,
                label=label,
                xlabel=xlabel,
                shape=shape,
                is_collect=is_collect,
                is_group_tuple=is_group_tuple,
            )

    return DagGraph(nodes=nodes, edges=edges)


def parse_trace_tsv(trace_path: Path) -> list[dict[str, str]]:
    """Parse Nextflow `-with-trace` TSV file into row dictionaries."""
    assert trace_path.exists(), f"Trace file does not exist: {trace_path}"
    with trace_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def parse_trace_timestamp(ts: str | None) -> float | None:
    """Parse Nextflow trace timestamp strings to POSIX seconds for ordering checks."""
    if not ts:
        return None
    cleaned = ts.strip()
    if cleaned in {"-", "NA", "null", "None", ""}:
        return None
    for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S.%fZ", "%Y-%m-%dT%H:%M:%SZ"):
        try:
            return datetime.strptime(cleaned, fmt).timestamp()
        except ValueError:
            continue
    try:
        return float(cleaned)
    except ValueError:
        return None


@dataclass
class StubRunResult:
    returncode: int
    stdout: str
    stderr: str
    tmp_path: Path
    work_dir: Path
    outdir: Path
    trace_path: Path
    dag_path: Path
    nf_log_path: Path
    trace_rows: list[dict[str, str]]
    dag: DagGraph | None
    task_logs: list[dict[str, str]]

    def find_outputs(self, pattern: str) -> list[Path]:
        if not self.outdir.exists():
            return []
        return sorted(self.outdir.rglob(pattern))


def _query_nextflow_task_logs(
    cwd_path: Path,
    log_dir: Path,
    *,
    run_name: str | None = None,
) -> list[dict[str, str]]:
    """Query `nextflow log` for the specified or latest run in `cwd_path`."""
    cwd_path.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)
    target_run = run_name
    if not target_run:
        list_proc = subprocess.run(
            ["nextflow", "-log", str(log_dir / "nf_log_list.log"), "log", "-q"],
            cwd=str(cwd_path),
            env=_base_env(),
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        run_names = [ln.strip() for ln in list_proc.stdout.splitlines() if ln.strip()]
        if not run_names:
            return []
        target_run = run_names[-1]
    fields = "hash,name,status,exit,container,workdir,cpus,memory,disk,scratch"
    log_proc = subprocess.run(
        ["nextflow", "-log", str(log_dir / "nf_log_detail.log"), "log", target_run, "-f", fields],
        cwd=str(cwd_path),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    if log_proc.returncode != 0:
        return []
    col_names = fields.split(",")
    rows: list[dict[str, str]] = []
    for raw_line in log_proc.stdout.splitlines():
        if not raw_line.strip():
            continue
        parts = raw_line.split("\t")
        if len(parts) == len(col_names):
            rows.append(dict(zip(col_names, parts, strict=True)))
    return rows


def run_nextflow_stub(
    *,
    samplesheet: Path | None,
    manifest: Path | None,
    mode: str | None,
    input_type: str | None,
    tmp_path: Path,
    cwd: Path | None = None,
    artifact_dir: Path | None = None,
    run_name: str | None = None,
    main_nf: Path | None = None,
    extra_args: Sequence[str] = (),
    work_dir: Path | None = None,
    outdir: Path | None = None,
    resume: bool = False,
    profile: str | None = None,
    entry: str | None = None,
    with_dag: bool = True,
    with_trace: bool = True,
    timeout: int = 180,
) -> StubRunResult:
    """Execute `nextflow run main.nf -stub-run` inside isolated `cwd` / `artifact_dir`."""
    resolved_main_nf = main_nf or (REPO_ROOT / "main.nf")
    assert resolved_main_nf.exists(), f"Missing Nextflow entrypoint: {resolved_main_nf}"
    project_dir = resolved_main_nf.parent

    run_cwd = cwd or tmp_path
    art_dir = artifact_dir or tmp_path
    run_cwd.mkdir(parents=True, exist_ok=True)
    art_dir.mkdir(parents=True, exist_ok=True)

    resolved_work = work_dir or (art_dir / "work")
    resolved_outdir = outdir or (art_dir / "outdir")
    trace_path = art_dir / "trace.txt"
    dag_path = art_dir / "dag.dot"
    nf_log_path = art_dir / "nf.log"

    # Discover profile & param names dynamically without guessing internals
    available_profiles = get_nextflow_profiles(art_dir, project_dir=project_dir)
    chosen_profile = profile
    if chosen_profile is None and "stub" in available_profiles:
        chosen_profile = "stub"

    cfg = run_nextflow_config_json(profile=chosen_profile, tmp_path=art_dir, project_dir=project_dir)
    params_cfg = cfg.get("params", {}) if isinstance(cfg.get("params"), dict) else {}

    manifest_flag = "--db_manifest" if "db_manifest" in params_cfg else (
        "--manifest" if "manifest" in params_cfg else "--db_manifest"
    )
    samplesheet_flag = "--samplesheet" if "samplesheet" in params_cfg else (
        "--input" if "input" in params_cfg else "--samplesheet"
    )

    cmd = [
        "nextflow",
        "-log",
        str(nf_log_path),
        "run",
        str(resolved_main_nf),
        "-stub-run",
        "-w",
        str(resolved_work),
    ]
    if chosen_profile:
        cmd.extend(["-profile", chosen_profile])
    if run_name:
        cmd.extend(["-name", run_name])
    if entry:
        cmd.extend(["-entry", entry])
    if resume:
        cmd.append("-resume")
    if with_trace:
        cmd.extend(["-with-trace", str(trace_path)])
    if with_dag:
        cmd.extend(["-with-dag", str(dag_path)])
    if samplesheet is not None:
        cmd.extend([samplesheet_flag, str(samplesheet)])
    if manifest is not None:
        cmd.extend([manifest_flag, str(manifest)])
    if mode is not None:
        cmd.extend(["--mode", mode])
    if input_type is not None:
        cmd.extend(["--input_type", input_type])
    cmd.extend(["--outdir", str(resolved_outdir)])
    cmd.extend(extra_args)

    proc = subprocess.run(
        cmd,
        cwd=str(run_cwd),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )

    trace_rows = parse_trace_tsv(trace_path) if trace_path.exists() else []
    dag = parse_dot_dag(dag_path.read_text(encoding="utf-8")) if dag_path.exists() else None
    task_logs = _query_nextflow_task_logs(run_cwd, art_dir, run_name=run_name)

    return StubRunResult(
        returncode=proc.returncode,
        stdout=proc.stdout,
        stderr=proc.stderr,
        tmp_path=art_dir,
        work_dir=resolved_work,
        outdir=resolved_outdir,
        trace_path=trace_path,
        dag_path=dag_path,
        nf_log_path=nf_log_path,
        trace_rows=trace_rows,
        dag=dag,
        task_logs=task_logs,
    )


def discover_nf_files() -> list[Path]:
    """Dynamically discover all Nextflow DSL2 source files in the repository."""
    files: list[Path] = []
    main_nf = REPO_ROOT / "main.nf"
    if main_nf.exists():
        files.append(main_nf)
    for folder in ("workflows", "subworkflows", "modules"):
        sub = REPO_ROOT / folder
        if sub.exists():
            files.extend(sorted(sub.rglob("*.nf")))
    return files


def discover_helper_scripts() -> list[Path]:
    """Discover helper scripts in `bin/` (or `scripts/` referenced by Nextflow)."""
    bin_dir = REPO_ROOT / "bin"
    if not bin_dir.exists():
        return []
    return sorted(p for p in bin_dir.rglob("*") if p.is_file())


@dataclass(frozen=True)
class NfProcessBlock:
    name: str
    path: Path
    body: str
    labels: tuple[str, ...]
    has_stub: bool
    has_script: bool


def extract_nf_processes(nf_files: Sequence[Path] | None = None) -> list[NfProcessBlock]:
    """Extract all `process <NAME> { ... }` blocks from dynamically discovered `.nf` files."""
    files = list(nf_files) if nf_files is not None else discover_nf_files()
    blocks: list[NfProcessBlock] = []
    proc_header_re = re.compile(r"(?:^|\n)\s*process\s+([A-Za-z_][A-Za-z0-9_]*)\s*\{")

    for path in files:
        text = path.read_text(encoding="utf-8")
        masked = _mask_groovy_noncode(text)
        for match in proc_header_re.finditer(masked):
            name = match.group(1)
            brace_start = match.end() - 1
            depth = 0
            end_idx = len(text)
            for idx in range(brace_start, len(masked)):
                ch = masked[idx]
                if ch == "{":
                    depth += 1
                elif ch == "}":
                    depth -= 1
                    if depth == 0:
                        end_idx = idx + 1
                        break
            body = text[brace_start:end_idx]
            body_no_comments = strip_groovy_comments(body)
            body_masked = masked[brace_start:end_idx]
            labels = tuple(re.findall(r"""label\s+['"]([^'"]+)['"]""", body_no_comments))
            has_stub = bool(re.search(r"^\s*stub\s*:", body_masked, flags=re.MULTILINE))
            has_script = bool(
                re.search(r"^\s*(?:script|shell|exec)\s*:", body_masked, flags=re.MULTILINE)
            )
            blocks.append(
                NfProcessBlock(
                    name=name,
                    path=path,
                    body=body,
                    labels=labels,
                    has_stub=has_stub,
                    has_script=has_script,
                )
            )
    return blocks


def find_kraken2_entry(manifest: Any) -> tuple[str, Any]:
    """Locate Kraken2 PlusPF entry robustly across `kraken2_pluspfp` / `kraken2_pluspf`."""
    for key in ("kraken2_pluspfp", "kraken2_pluspf"):
        if key in manifest.databases:
            return key, manifest.databases[key]
    for key, entry in manifest.databases.items():
        haystack = f"{key} {entry.path or ''} {entry.db_prefix or ''}".lower()
        if "pluspf" in haystack:
            return key, entry
    raise AssertionError(
        f"Kraken2 PlusPF entry not found in manifest.databases: {sorted(manifest.databases.keys())}"
    )


@dataclass(frozen=True)
class MockSingularityEnv:
    env: dict[str, str]
    bin_dir: Path
    home_dir: Path
    cache_dir: Path
    log_file: Path


def mock_singularity_env(
    tmp_path: Path,
    *,
    pull_exit_code: int = 0,
    user_name: str = "testuser",
) -> MockSingularityEnv:
    """Create an isolated PATH sandbox with mocked `singularity` and `module` binaries."""
    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    home_dir = tmp_path / "mock_home"
    home_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = tmp_path / "mock_scratch" / "on47" / user_name / "nxf_singularity_cache"
    log_file = tmp_path / "singularity_calls.log"

    module_bin = bin_dir / "module"
    module_bin.write_text(
        f'#!/usr/bin/env bash\necho "MODULE:$*" >> "{log_file}"\nexit 0\n',
        encoding="utf-8",
    )
    module_bin.chmod(0o755)

    singularity_bin = bin_dir / "singularity"
    singularity_bin.write_text(
        f"""#!/usr/bin/env bash
set -euo pipefail
echo "SINGULARITY:$*" >> "{log_file}"
if [[ "{pull_exit_code}" -ne 0 ]]; then
    echo "mock singularity failure" >&2
    exit {pull_exit_code}
fi
if [[ "${{1:-}}" == "pull" ]]; then
    shift
    dir_arg=""
    target=""
    uri=""
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --dir)
                dir_arg="$2"
                shift 2
                ;;
            --name)
                target="$2"
                shift 2
                ;;
            --force|-F|--disable-cache)
                shift
                ;;
            docker://*)
                uri="$1"
                shift
                ;;
            -*)
                shift
                ;;
            *)
                if [[ -z "$target" ]]; then
                    target="$1"
                fi
                shift
                ;;
        esac
    done
    if [[ -z "$target" && -n "$uri" ]]; then
        base="${{uri##*/}}"
        target="${{base//:/_}}.sif"
    fi
    if [[ -n "$target" ]]; then
        if [[ -n "$dir_arg" && "$target" != /* ]]; then
            out_file="${{dir_arg}}/${{target}}"
        else
            out_file="$target"
        fi
        mkdir -p "$(dirname "$out_file")"
        printf "MOCK_SIF_IMAGE_%s\\n" "${{uri:-unknown}}" > "$out_file"
    fi
fi
exit 0
""",
        encoding="utf-8",
    )
    singularity_bin.chmod(0o755)

    env = _base_env(
        {
            "PATH": f"{bin_dir}:{os.environ.get('PATH', '')}",
            "HOME": str(home_dir),
            "USER": user_name,
            "NXF_SINGULARITY_CACHEDIR": str(cache_dir),
            "SINGULARITY_CACHE_DIR": str(cache_dir),
        }
    )
    return MockSingularityEnv(
        env=env,
        bin_dir=bin_dir,
        home_dir=home_dir,
        cache_dir=cache_dir,
        log_file=log_file,
    )


def build_minimal_taxdump(taxdump_dir: Path) -> Path:
    """Create a minimal valid 4-file NCBI TaxDump directory for CLI tests."""
    taxdump_dir.mkdir(parents=True, exist_ok=True)
    (taxdump_dir / "nodes.dmp").write_text(
        (
            "1\t|\t1\t|\tno rank\t|\t\t|\t8\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n"
            "10239\t|\t1\t|\tsuperkingdom\t|\t\t|\t9\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n"
            "2697049\t|\t10239\t|\tspecies\t|\t\t|\t9\t|\t1\t|\t1\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\n"
            "2759\t|\t1\t|\tsuperkingdom\t|\t\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n"
            "9606\t|\t2759\t|\tspecies\t|\t\t|\t1\t|\t1\t|\t1\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\n"
        ),
        encoding="utf-8",
    )
    (taxdump_dir / "names.dmp").write_text(
        (
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "10239\t|\tViruses\t|\t\t|\tscientific name\t|\n"
            "2697049\t|\tSevere acute respiratory syndrome coronavirus 2\t|\t\t|\tscientific name\t|\n"
            "2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        ),
        encoding="utf-8",
    )
    (taxdump_dir / "merged.dmp").write_text("999999\t|\t2697049\t|\n", encoding="utf-8")
    (taxdump_dir / "delnodes.dmp").write_text("888888\t|\n", encoding="utf-8")
    return taxdump_dir


def write_valid_fastq_gz(path: Path, sample_tag: str = "read1", n_reads: int = 2) -> Path:
    """Write a minimal valid gzipped FASTQ file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    for idx in range(1, n_reads + 1):
        lines.extend(
            [
                f"@{sample_tag}_{idx}",
                "ACGTACGTACGTACGTACGTACGTACGTACGT",
                "+",
                "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ]
        )
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def find_stub_manifest() -> Path:
    """Locate mini_manifest.yaml at repo root."""
    manifest = REPO_ROOT / "mini_manifest.yaml"
    assert manifest.exists(), f"Missing mini_manifest.yaml at {manifest}"
    return manifest


def list_stub_samplesheets() -> list[Path]:
    """Discover samplesheet CSV/TSV files under tests/fixtures/stub/."""
    assert FIXTURES_STUB_DIR.exists(), f"Missing stub fixtures directory: {FIXTURES_STUB_DIR}"
    sheets = [
        p
        for p in sorted(FIXTURES_STUB_DIR.rglob("*"))
        if p.is_file()
        and p.suffix.lower() in {".csv", ".tsv"}
        and (
            "samplesheet" in p.name.lower()
            or "sheet" in p.name.lower()
            or "cohort" in p.name.lower()
        )
    ]
    if not sheets:
        # Fallback: inspect any CSV/TSV containing a sample_id header
        for p in sorted(FIXTURES_STUB_DIR.rglob("*")):
            if p.is_file() and p.suffix.lower() in {".csv", ".tsv"}:
                first_line = p.read_text(encoding="utf-8", errors="replace").splitlines()[:1]
                if first_line and "sample_id" in first_line[0]:
                    sheets.append(p)
    assert sheets, f"No samplesheet CSV/TSV files found in {FIXTURES_STUB_DIR}"
    return sheets


def read_samplesheet_rows(path: Path) -> list[dict[str, str]]:
    """Read a samplesheet CSV or TSV into cleaned row dicts."""
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return [{k.strip(): (v or "").strip() for k, v in row.items() if k is not None} for row in reader]


def find_stub_samplesheet(
    *,
    mode: str | None = None,
    input_type: str | None = None,
    require_ntc: bool = False,
    host_substring: str | None = None,
    zero_contig_hint: bool = False,
) -> Path:
    """Find a stub samplesheet matching the requested quadrant/features without hardcoding filenames."""
    sheets = list_stub_samplesheets()
    scored: list[tuple[int, Path]] = []
    for sheet in sheets:
        name_l = sheet.name.lower()
        rows = read_samplesheet_rows(sheet)
        if not rows:
            continue
        score = 0
        row_text = json.dumps(rows).lower()
        if mode:
            if mode.lower() in name_l:
                score += 4
            if any((r.get("mode") or "").lower() == mode.lower() for r in rows):
                score += 3
            if mode.lower() == "clinical" and "homo_sapiens" in row_text:
                score += 2
            if mode.lower() == "wildlife" and (
                "anser_anser" in row_text or "pteropus_alecto" in row_text or "sus_scrofa" in row_text
            ):
                score += 2
        if input_type:
            if input_type.lower() in name_l:
                score += 4
            if any((r.get("input_type") or "").lower() == input_type.lower() for r in rows):
                score += 3
        if require_ntc:
            has_ntc = any(
                (r.get("is_negative_control") or r.get("is_ntc") or "").lower()
                in {"true", "1", "yes"}
                for r in rows
            )
            if has_ntc:
                score += 3
            else:
                continue
        if host_substring:
            if host_substring.lower() in row_text or host_substring.lower() in name_l:
                score += 5
            else:
                continue
        if zero_contig_hint and (
            "zero" in row_text or "0_contig" in row_text or "empty" in row_text or "zero" in name_l
        ):
            score += 5
        scored.append((score, sheet))
    if scored:
        scored.sort(key=lambda item: (-item[0], item[1].name))
        if scored[0][0] > 0:
            return scored[0][1]
    # Fallback to first samplesheet matching mode/host if filename didn't distinguish rna/dna
    return sheets[0]


def semantic_process_map() -> dict[str, str]:
    """Map discovered `.nf` process names to semantic pipeline roles by inspecting process bodies."""
    role_map: dict[str, str] = {}
    for proc in extract_nf_processes():
        nl = proc.name.lower()
        bl = proc.body.lower()
        if "pathogen-disco preflight" in bl or "preflight" in nl:
            role_map[proc.name] = "preflight"
        elif "pathogen-disco qc-host" in bl or "qc_sex" in nl or "host_summary" in nl or "qc_host_summary" in nl:
            role_map[proc.name] = "qc_host_summary"
        elif "pathogen-disco consensus" in bl or "consensus" in nl:
            role_map[proc.name] = "consensus"
        elif "pathogen-disco batch-qc" in bl or "batch_qc" in nl:
            role_map[proc.name] = "batch_qc"
        elif "pathogen-disco report" in bl or "final_report" in nl or nl.endswith("report"):
            role_map[proc.name] = "report"
        elif "pathogen-disco build-orf-map" in bl or "orf_map" in nl:
            role_map[proc.name] = "build_orf_map"
        elif "ribodetector" in bl or "sortmerna" in bl or "rrna" in nl or "ribo" in nl:
            role_map[proc.name] = "rrna_deplete"
        elif "hprc" in bl or "hprc" in nl:
            role_map[proc.name] = "hprc_deplete"
        elif "megahit" in bl or "rnaviralspades" in bl or "spades" in bl or "assembl" in nl:
            role_map[proc.name] = "assembly"
        elif "blastn" in bl or "blastn" in nl:
            role_map[proc.name] = "blastn"
        elif "diamond" in bl or "diamond" in nl:
            role_map[proc.name] = "diamond"
        elif "rpsblast" in bl or "rpsblast" in nl or "cdd" in nl:
            role_map[proc.name] = "rpsblast"
        elif "fastp" in bl or "metacoxi" in bl or "hostile" in bl or "spikein" in bl or "bbduk" in bl or "wildlife_handler" in nl:
            role_map[proc.name] = "qc_host"
    return role_map


def dag_nodes_for_role(dag: DagGraph, role: str, role_map: Mapping[str, str]) -> set[str]:
    """Find DAG node IDs whose Nextflow process label maps to `role`."""
    matching: set[str] = set()
    for nid, node in dag.nodes.items():
        if not node.label:
            continue
        short_name = node.label.split(":")[-1].strip()
        if role_map.get(short_name) == role or role_map.get(node.label) == role:
            matching.add(nid)
    return matching


@pytest.fixture
def repo_root() -> Path:
    return REPO_ROOT
