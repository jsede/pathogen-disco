#!/usr/bin/env python3
"""Resolve CWD-relative samplesheet FASTQ paths and site_root for Nextflow workDir execution."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path
from typing import Any, Optional

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


def _parse_bool(raw: Optional[str], default: bool = False) -> bool:
    if raw is None:
        return default
    val = raw.strip().lower()
    if val in {"true", "1", "yes", "y"}:
        return True
    if val in {"false", "0", "no", "n", ""}:
        return False
    return default


def _parse_int(raw: Optional[str]) -> Optional[int]:
    if raw is None:
        return None
    s = raw.strip()
    if not s:
        return None
    try:
        return int(s)
    except ValueError:
        return None


def _parse_float(raw: Optional[str]) -> Optional[float]:
    if raw is None:
        return None
    s = raw.strip()
    if not s:
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    if not math.isfinite(val):
        return None
    return val


def _resolve_path_str(raw: str, candidates: list[Path]) -> str:
    s = raw.strip()
    if not s:
        return s
    p = Path(s)
    if p.is_absolute():
        return str(p)
    for base in candidates:
        candidate = base / p
        if candidate.exists():
            return str(candidate.resolve())
    return str((candidates[0] / p).resolve())


def _extract_site_root_from_manifest(manifest_path: Path) -> str:
    text = manifest_path.read_text(encoding="utf-8-sig")
    if yaml is not None:
        loaded = yaml.safe_load(text)
        if isinstance(loaded, dict):
            sr = loaded.get("site_root")
            return str(sr).strip() if sr is not None else ""
    else:
        try:
            loaded = json.loads(text)
            if isinstance(loaded, dict):
                sr = loaded.get("site_root")
                return str(sr).strip() if sr is not None else ""
        except json.JSONDecodeError:
            m = re.search(r'^site_root:\s*["\']?([^"\'\n#]+)["\']?', text, flags=re.MULTILINE)
            if m:
                return m.group(1).strip()
    return ""


def _load_hosts_from_manifest(manifest_path: Path) -> dict[str, dict[str, Any]]:
    text = manifest_path.read_text(encoding="utf-8-sig")
    loaded: Any = None
    if yaml is not None:
        loaded = yaml.safe_load(text)
    else:
        try:
            loaded = json.loads(text)
        except json.JSONDecodeError:
            loaded = None
    if isinstance(loaded, dict):
        hosts = loaded.get("hosts")
        if isinstance(hosts, dict):
            return {
                str(k): (v if isinstance(v, dict) else {})
                for k, v in hosts.items()
            }
    hosts_fallback: dict[str, dict[str, Any]] = {}
    in_hosts = False
    current_host: str | None = None
    hosts_indent = -1
    host_indent = -1
    for raw_line in text.splitlines():
        if not raw_line.strip() or raw_line.lstrip().startswith("#"):
            continue
        indent = len(raw_line) - len(raw_line.lstrip())
        stripped = raw_line.strip()
        if not in_hosts:
            if re.match(r"^hosts\s*:\s*$", stripped):
                in_hosts = True
                hosts_indent = indent
            continue
        if indent <= hosts_indent:
            break
        if host_indent == -1 or indent == host_indent:
            m_host = re.match(r"^([A-Za-z0-9_.\- ]+)\s*:\s*$", stripped)
            if m_host:
                host_indent = indent
                current_host = m_host.group(1).strip().strip("\"'")
                hosts_fallback[current_host] = {}
                continue
        if current_host is not None and indent > host_indent:
            m_tid = re.match(r"^host_taxid\s*:\s*(\d+)\b", stripped)
            if m_tid:
                hosts_fallback[current_host]["host_taxid"] = int(m_tid.group(1))
    return hosts_fallback


def _norm_host_key(name: str) -> str:
    return " ".join(name.strip().lower().replace("_", " ").split())


def _resolve_canonical_host(
    hosts_map: dict[str, dict[str, Any]],
    raw_host_name: str,
    declared_host_taxid: int | None,
    default_host: str,
) -> str:
    cleaned_name = raw_host_name.strip()
    if cleaned_name:
        if cleaned_name in hosts_map:
            return cleaned_name
        target_norm = _norm_host_key(cleaned_name)
        for canon_key in hosts_map:
            if _norm_host_key(canon_key) == target_norm:
                return canon_key

    if declared_host_taxid is not None:
        for canon_key, spec in hosts_map.items():
            spec_taxid = spec.get("host_taxid")
            if spec_taxid is not None:
                try:
                    if int(spec_taxid) == declared_host_taxid:
                        return canon_key
                except (TypeError, ValueError):
                    continue

    if cleaned_name:
        return cleaned_name

    if declared_host_taxid is not None:
        return ""

    cleaned_default = default_host.strip()
    if cleaned_default:
        if cleaned_default in hosts_map:
            return cleaned_default
        default_norm = _norm_host_key(cleaned_default)
        for canon_key in hosts_map:
            if _norm_host_key(canon_key) == default_norm:
                return canon_key
    return cleaned_default


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare preflight inputs for Nextflow workDir")
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--launch-dir", required=True)
    parser.add_argument("--project-dir", required=True)
    parser.add_argument("--samplesheet-dir", required=True)
    parser.add_argument("--manifest-dir", required=True)
    parser.add_argument("--site-root", default="")
    parser.add_argument("--default-batch-id", default="batch_001")
    parser.add_argument("--default-mode", default="clinical")
    parser.add_argument("--default-input-type", default="rna")
    parser.add_argument("--default-specimen-class", default="unspecified")
    parser.add_argument("--default-host", default="Homo_sapiens")
    parser.add_argument("--out-samplesheet", required=True)
    parser.add_argument("--out-samples-meta", required=True)
    parser.add_argument("--out-site-root", required=True)
    parser.add_argument("--out-host", default="")
    args = parser.parse_args()

    samplesheet_path = Path(args.samplesheet)
    manifest_path = Path(args.manifest)
    launch_dir = Path(args.launch_dir)
    project_dir = Path(args.project_dir)
    samplesheet_dir = Path(args.samplesheet_dir)
    manifest_dir = Path(args.manifest_dir)

    path_candidates = [launch_dir, samplesheet_dir, project_dir]

    hosts_map = _load_hosts_from_manifest(manifest_path)

    delimiter = "\t" if samplesheet_path.suffix.lower() == ".tsv" else ","
    with samplesheet_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        fieldnames = [f.strip() for f in (reader.fieldnames or []) if f is not None]
        rows: list[dict[str, str]] = []
        for raw_row in reader:
            cleaned_row = {
                k.strip(): (v.strip() if v is not None else "")
                for k, v in raw_row.items()
                if k is not None
            }
            if any(cleaned_row.values()):
                rows.append(cleaned_row)

    r1_col = "fastq_1" if "fastq_1" in fieldnames else ("r1" if "r1" in fieldnames else None)
    r2_col = "fastq_2" if "fastq_2" in fieldnames else ("r2" if "r2" in fieldnames else None)

    resolved_rows: list[dict[str, str]] = []
    samples_meta: list[dict[str, Any]] = []

    for row in rows:
        out_row = dict(row)
        fq1 = _resolve_path_str(row.get(r1_col, "") if r1_col else "", path_candidates)
        fq2 = _resolve_path_str(row.get(r2_col, "") if r2_col else "", path_candidates)
        if r1_col:
            out_row[r1_col] = fq1
        if r2_col:
            out_row[r2_col] = fq2

        sid = (row.get("sample_id") or "").strip()
        is_ntc = _parse_bool(row.get("is_negative_control") or row.get("is_ntc"), default=False)
        is_pos = _parse_bool(row.get("is_positive_control"), default=False)
        stub_cnt = _parse_int(row.get("stub_contig_count"))
        if stub_cnt is None:
            stub_cnt = 0 if is_ntc else 3

        raw_host_name = (row.get("declared_host_name") or "").strip() or (row.get("host") or "").strip()
        declared_host_taxid = _parse_int(row.get("declared_host_taxid"))
        declared_host_name = _resolve_canonical_host(
            hosts_map,
            raw_host_name,
            declared_host_taxid,
            args.default_host,
        )
        if declared_host_name:
            if "declared_host_name" in out_row:
                out_row["declared_host_name"] = declared_host_name
            elif "host" in out_row:
                out_row["host"] = declared_host_name
        resolved_rows.append(out_row)
        declared_sex = (row.get("declared_sex") or "").strip() or "Unknown"
        batch_id = (row.get("batch_id") or "").strip() or args.default_batch_id
        specimen_class = (row.get("specimen_class") or "").strip() or args.default_specimen_class
        read_layout = (row.get("read_layout") or "").strip() or "paired_end"

        samples_meta.append(
            {
                "sample_id": sid,
                "fastq_1": fq1,
                "fastq_2": fq2,
                "batch_id": batch_id,
                "mode": args.default_mode,
                "input_type": args.default_input_type,
                "specimen_class": specimen_class,
                "declared_host_name": declared_host_name,
                "declared_host_taxid": declared_host_taxid,
                "declared_sex": declared_sex,
                "flowcell_lane": (row.get("flowcell_lane") or "").strip() or None,
                "i7_index": (row.get("i7_index") or "").strip() or None,
                "i5_index": (row.get("i5_index") or "").strip() or None,
                "is_negative_control": is_ntc,
                "is_positive_control": is_pos,
                "input_dna_rna_ng_ul": _parse_float(row.get("input_dna_rna_ng_ul")),
                "read_layout": read_layout,
                "stub_contig_count": stub_cnt,
            }
        )

    out_sheet_path = Path(args.out_samplesheet)
    out_delim = "\t" if out_sheet_path.suffix.lower() == ".tsv" else ","
    with out_sheet_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=out_delim, lineterminator="\n")
        writer.writeheader()
        writer.writerows(resolved_rows)

    Path(args.out_samples_meta).write_text(
        json.dumps(samples_meta, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    site_root_raw = args.site_root.strip()
    if not site_root_raw:
        site_root_raw = _extract_site_root_from_manifest(manifest_path)

    resolved_site_root = ""
    if site_root_raw:
        sr_path = Path(site_root_raw)
        if sr_path.is_absolute() or site_root_raw.startswith("$"):
            resolved_site_root = site_root_raw
        else:
            resolved_site_root = _resolve_path_str(
                site_root_raw,
                [launch_dir, manifest_dir, project_dir],
            )

    Path(args.out_site_root).write_text(resolved_site_root, encoding="utf-8")

    if args.out_host:
        resolved_host = _resolve_canonical_host(
            hosts_map,
            args.default_host,
            None,
            args.default_host,
        )
        Path(args.out_host).write_text(resolved_host, encoding="utf-8")


if __name__ == "__main__":
    main()
