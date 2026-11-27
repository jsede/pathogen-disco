"""v1.3.1 vs v2.0 shadow-mode delta audit comparator (M4)."""

from __future__ import annotations

import csv
import json
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    EvidenceBasis,
    QuarantineStatus,
    ShadowDeltaCategory,
    ShadowDeltaRecord,
    TaxonSummaryCall,
)

SHADOW_DELTA_TSV_COLS: tuple[str, ...] = (
    "sample_id",
    "taxid",
    "scientific_name",
    "kingdom_group",
    "delta_category",
    "v1_present",
    "v1_rank",
    "v1_confidence",
    "v1_top10_included",
    "v1_tpm",
    "v2_present",
    "v2_rank",
    "v2_confidence_tier",
    "v2_quarantine_status",
    "v2_call_tier",
    "v2_rpm",
    "rationale",
    "decision_trace",
)

_UNRESOLVED_KEY_TAXID_RE = re.compile(r"^(?:DELETED|MERGED|MISSING_OR_ZERO):([0-9]+)$")
_TOP10_AWK_RE = re.compile(
    r"ID:\s*(\S+)\s*\|\s*Kingdom:[^|]*\|\s*Length:[^|]*\|\s*TPM:\s*([^|]+?)\s*\|\s*Hit:\s*(.+?)\s*\((?:nt|nr|None)\)",
    flags=re.IGNORECASE,
)
_TOP10_AWK_SHORT_RE = re.compile(
    r"ID:\s*(\S+)\s*\|.*?\bHit:\s*(.+?)(?:\s*\((?:nt|nr|None)\))?(?:\s*\|.*)?$",
    flags=re.IGNORECASE,
)
_GENERIC_V1_FILENAMES: set[str] = {
    "pipeline-summary.tsv",
    "pipeline-top10.tsv",
    "pipeline-consolidated.tsv",
    "summary.tsv",
    "top10.tsv",
}
_NA_TOKENS: set[str] = {"", "na", "none", "null", "no hit", "-"}
_UNCLASSIFIED_TOKENS: set[str] = {"", "na", "none", "null", "no hit", "unclassified"}
_TOP10_COL2_HEADERS: frozenset[str] = frozenset(
    {"tpm", "tpm_nonhost_sum", "abundance", "reads", "read_count", "est_counts"}
)
_TOP10_COL3_HEADERS: frozenset[str] = frozenset(
    {"hit_name", "taxon", "taxon_name", "scientific_name", "species", "name", "organism"}
)

_QUARANTINE_TO_DELTA: dict[QuarantineStatus, ShadowDeltaCategory] = {
    QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT: ShadowDeltaCategory.QUARANTINED_VECTOR_OR_SPIKEIN,
    QuarantineStatus.POSSIBLE_KITOME: ShadowDeltaCategory.QUARANTINED_KITOME,
    QuarantineStatus.LIKELY_KITOME: ShadowDeltaCategory.QUARANTINED_KITOME,
    QuarantineStatus.CLONAL_STACK_ARTIFACT: ShadowDeltaCategory.QUARANTINED_KITOME,
    QuarantineStatus.INDEX_HOP_SUSPECT: ShadowDeltaCategory.QUARANTINED_INDEX_HOP,
    QuarantineStatus.EVE_ARTIFACT: ShadowDeltaCategory.QUARANTINED_EVE,
    QuarantineStatus.HOST_EXON_BLEED: ShadowDeltaCategory.QUARANTINED_HOST_BLEED,
    QuarantineStatus.DB_CONTAMINANT_OR_REPEAT: ShadowDeltaCategory.QUARANTINED_DB_CONTAMINATION,
    QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE: ShadowDeltaCategory.QUARANTINED_CHIMERA,
}


@dataclass
class V1Top10Index:
    """Parsed contig IDs and taxon names present in a v1.3.1 `pipeline-top10.tsv`."""

    contig_ids: set[str] = field(default_factory=set)
    taxon_names: set[str] = field(default_factory=set)


@dataclass
class V1TaxonGroup:
    """Aggregated v1.3.1 taxon record across one or more contigs."""

    sample_id: str
    primary_taxid: int | None
    all_taxids: set[int]
    scientific_name: str
    v1_rank: str | None
    v1_confidence: str | None
    v1_tpm: float | None
    contig_ids: list[str]
    names: set[str]
    lineage_by_rank: dict[str, set[str]]
    v1_top10_included: bool | None
    unit_bug_detected: bool
    unit_bug_notes: list[str]


def _ensure_file(path: Path, label: str) -> None:
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")


def _norm_name(val: str | None) -> str:
    if not val:
        return ""
    return " ".join(val.strip().lower().split())


def _parse_float_opt(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        fval = float(val)
        return fval if math.isfinite(fval) else None
    cleaned = str(val).strip()
    if cleaned.lower() in _NA_TOKENS:
        return None
    try:
        fval = float(cleaned)
    except ValueError:
        return None
    return fval if math.isfinite(fval) else None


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


def _parse_staxids(val: Any) -> list[int]:
    if val is None:
        return []
    cleaned = str(val).strip()
    if cleaned.lower() in _NA_TOKENS:
        return []
    out: list[int] = []
    for tok in re.split(r"[;,]", cleaned):
        part = tok.strip()
        if part.lower() in _NA_TOKENS or part == "0":
            continue
        if re.fullmatch(r"[0-9]+", part):
            parsed = int(part)
            if parsed > 0 and parsed not in out:
                out.append(parsed)
        elif re.fullmatch(r"[0-9]+\.0+", part):
            parsed = int(float(part))
            if parsed > 0 and parsed not in out:
                out.append(parsed)
    return out


def _infer_v1_sample_id(path: Path) -> str | None:
    name = path.name
    if name.lower() in _GENERIC_V1_FILENAMES:
        return None
    for suffix in (
        ".pipeline-summary.tsv",
        ".pipeline-top10.tsv",
        ".pipeline-consolidated.tsv",
        ".top10.tsv",
        ".summary.tsv",
        ".tsv",
    ):
        if name.endswith(suffix) and len(name) > len(suffix):
            return name[: -len(suffix)]
    stem = path.stem.split(".", 1)[0]
    return stem or None


def _infer_v2_sample_id(path: Path) -> str:
    name = path.name
    for suffix in (".sample_report.json", ".taxon_summary.json", ".json"):
        if name.endswith(suffix) and len(name) > len(suffix):
            return name[: -len(suffix)]
    return path.stem.split(".", 1)[0]


def _match_awk_top10_line(line: str) -> tuple[str, str] | None:
    awk_match = _TOP10_AWK_RE.search(line)
    if awk_match:
        return awk_match.group(1).strip(), awk_match.group(3)
    short_match = _TOP10_AWK_SHORT_RE.search(line)
    if short_match:
        return short_match.group(1).strip(), short_match.group(2)
    return None


def _is_tabular_top10_line(line: str) -> bool:
    if "\t" not in line:
        return False
    parts = [p.strip() for p in line.split("\t")]
    if len(parts) != 3:
        return False
    lowered_cols = {p.lower() for p in parts}
    if "contig_id" in lowered_cols or "hit_staxid" in lowered_cols:
        return False
    if not parts[0] or not parts[2]:
        return False
    return _parse_float_opt(parts[1]) is not None


def _is_top10_file(path: Path) -> bool:
    _ensure_file(path, "v1_summary")
    lowered_name = path.name.lower()
    saw_3col_header = False
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            stripped = raw_line.rstrip("\r\n")
            if not stripped.strip():
                continue
            line_clean = stripped.strip()
            if (
                line_clean.startswith("===")
                or _match_awk_top10_line(line_clean) is not None
                or _is_tabular_top10_line(line_clean)
            ):
                return True
            if saw_3col_header and "\t" in stripped:
                parts = [p.strip() for p in stripped.split("\t")]
                if (
                    len(parts) == 3
                    and parts[0]
                    and (
                        _parse_float_opt(parts[1]) is not None
                        or parts[1].lower() in {"na", "nan", "n/a", "-", "none", "null", ""}
                    )
                ):
                    if parts[2]:
                        return True
                    continue
            if not saw_3col_header and "\t" in stripped:
                parts = [p.strip() for p in stripped.split("\t")]
                lowered_cols = {p.lower() for p in parts}
                if len(parts) == 3 and parts[0].lower() == "contig_id":
                    if "summary" in lowered_name and "top10" not in lowered_name:
                        return False
                    if (
                        "hit_staxid" not in lowered_cols
                        and parts[1].lower() in _TOP10_COL2_HEADERS
                        and parts[2].lower() in _TOP10_COL3_HEADERS
                    ):
                        saw_3col_header = True
                        continue
            return False
    return saw_3col_header and "top10" in lowered_name


def emulate_pick_best(
    nt_rec: dict[str, Any] | None,
    nr_rec: dict[str, Any] | None,
    *,
    prefer: str = "nt",
) -> str | None:
    """Emulate legacy v1.3.1 `merge_outputs.py:pick_best` raw-bitscore tie-breaking."""

    def _has_hit(rec: dict[str, Any] | None) -> bool:
        if not rec:
            return False
        return any(
            _parse_float_opt(rec.get(k)) is not None for k in ("bitscore", "evalue", "pident")
        )

    nt_present = _has_hit(nt_rec)
    nr_present = _has_hit(nr_rec)
    if nt_present and not nr_present:
        return "nt"
    if nr_present and not nt_present:
        return "nr"
    if not nt_present and not nr_present:
        return None

    assert nt_rec is not None and nr_rec is not None
    nb = _parse_float_opt(nt_rec.get("bitscore"))
    rb = _parse_float_opt(nr_rec.get("bitscore"))
    if nb is not None and rb is not None:
        if nb > rb:
            return "nt"
        if rb > nb:
            return "nr"
    elif nb is not None:
        return "nt"
    elif rb is not None:
        return "nr"

    ne = _parse_float_opt(nt_rec.get("evalue"))
    re_val = _parse_float_opt(nr_rec.get("evalue"))
    if ne is not None and re_val is not None:
        if ne < re_val:
            return "nt"
        if re_val < ne:
            return "nr"
    elif ne is not None:
        return "nt"
    elif re_val is not None:
        return "nr"

    np_val = _parse_float_opt(nt_rec.get("pident"))
    rp_val = _parse_float_opt(nr_rec.get("pident"))
    if np_val is not None and rp_val is not None:
        if np_val > rp_val:
            return "nt"
        if rp_val > np_val:
            return "nr"
    elif np_val is not None:
        return "nt"
    elif rp_val is not None:
        return "nr"

    return "nt" if prefer == "nt" else "nr"


def parse_v1_top10(path: Path) -> V1Top10Index:
    """Parse legacy v1.3.1 `pipeline-top10.tsv` (both AWK and tabular row formats)."""
    _ensure_file(path, "v1_top10")
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    has_banners = any(ln.strip().startswith("===") for ln in lines)
    index = V1Top10Index()
    in_top10_section = not has_banners
    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("==="):
            lowered = line.lower()
            in_top10_section = "top 10" in lowered or "divergent" in lowered
            continue
        if not in_top10_section:
            continue
        if line.lower().startswith("no explicitly annotated"):
            continue
        awk_parsed = _match_awk_top10_line(line)
        if awk_parsed is not None:
            cid, raw_hit = awk_parsed
            hit_name = _norm_name(raw_hit)
            if cid:
                index.contig_ids.add(cid)
            if hit_name and hit_name not in _UNCLASSIFIED_TOKENS:
                index.taxon_names.add(hit_name)
            continue
        if "\t" in line:
            parts = line.split("\t")
            cid = parts[0].strip()
            if (
                cid.lower() == "contig_id"
                and len(parts) >= 2
                and _parse_float_opt(parts[1]) is None
            ):
                continue
            if cid and not cid.lower().startswith("total_"):
                index.contig_ids.add(cid)
            if len(parts) >= 3:
                hit_name = _norm_name(parts[2])
                if hit_name and hit_name not in _UNCLASSIFIED_TOKENS:
                    index.taxon_names.add(hit_name)
    return index


def parse_v1_pipeline_summary(path: Path) -> list[dict[str, str]]:
    """Parse and strictly validate v1.3.1 `pipeline-summary.tsv` (requires contig_id & hit_staxid)."""
    _ensure_file(path, "v1_summary")
    try:
        raw_lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        raise SchemaValidationError(f"Failed reading v1 summary {path}: {exc}") from exc

    header_fields: list[str] | None = None
    first_blank: int | None = None
    data_rows: list[dict[str, str]] = []

    for line_no, raw_line in enumerate(raw_lines, start=1):
        stripped = raw_line.rstrip("\r\n")
        if stripped == "":
            if header_fields is not None:
                raise SchemaValidationError(
                    f"TSV schema mismatch in {path} at line {line_no}: unexpected blank line"
                )
            if first_blank is None:
                first_blank = line_no
            continue
        if first_blank is not None:
            raise SchemaValidationError(
                f"TSV schema mismatch in {path} at line {first_blank}: unexpected leading blank line"
            )
        fields = stripped.split("\t")
        if header_fields is None:
            header_fields = fields
            missing = [col for col in ("contig_id", "hit_staxid") if col not in header_fields]
            if missing:
                raise SchemaValidationError(
                    f"Missing required v1.3.1 summary columns in {path}: {missing}"
                )
            continue
        if len(fields) != len(header_fields):
            raise SchemaValidationError(
                f"Ragged v1.3.1 TSV row in {path} at line {line_no}: "
                f"expected {len(header_fields)} columns, got {len(fields)}"
            )
        data_rows.append(dict(zip(header_fields, fields, strict=True)))

    if header_fields is None:
        raise SchemaValidationError(f"Empty v1.3.1 summary file (missing header): {path}")

    return data_rows


def _detect_nr_unit_bug(row: dict[str, str], active_source: str | None) -> tuple[bool, str | None]:
    if active_source != "nr" and str(row.get("hit_source", "")).strip().lower() != "nr":
        return False, None

    contig_len = _parse_float_opt(row.get("length"))
    nr_qlen = _parse_float_opt(row.get("nr_qlen"))
    nr_bitscore = _parse_float_opt(row.get("nr_bitscore"))
    if nr_bitscore is None:
        nr_bitscore = _parse_float_opt(row.get("hit_bitscore"))
    if (
        contig_len is None
        or contig_len <= 0
        or nr_qlen is None
        or nr_qlen <= 0
        or nr_bitscore is None
        or nr_bitscore <= 0
    ):
        return False, None

    legacy_bpk = _parse_float_opt(row.get("nr_bits_per_kbp"))
    if legacy_bpk is None:
        nr_bpb = _parse_float_opt(row.get("nr_bits_per_bp"))
        if nr_bpb is not None:
            legacy_bpk = nr_bpb * 1000.0
        else:
            hit_bpb = _parse_float_opt(row.get("hit_bits_per_bp"))
            if hit_bpb is not None:
                legacy_bpk = hit_bpb * 1000.0

    if legacy_bpk is None:
        return False, None

    true_bpk = nr_bitscore / (contig_len / 1000.0)
    if true_bpk <= 0:
        return False, None

    len_ratio = contig_len / nr_qlen
    bpk_ratio = legacy_bpk / true_bpk
    if len_ratio >= 2.0 and bpk_ratio >= 2.0:
        note = (
            f"v1.3.1 nr_bits_per_kbp={legacy_bpk:.2f} inflated {bpk_ratio:.2f}x "
            f"(AA qlen={nr_qlen:.0f} vs nt length={contig_len:.0f}, true_bpk={true_bpk:.2f})"
        )
        return True, note
    return False, None


def _extract_v1_rank_and_lineage(
    row: dict[str, str],
    active_source: str | None,
) -> tuple[str | None, dict[str, set[str]]]:
    lineage: dict[str, set[str]] = {}
    rank_cols: tuple[tuple[str, str], ...] = (
        ("species", "hit_s"),
        ("genus", "hit_g"),
        ("family", "hit_f"),
        ("order", "hit_o"),
        ("class", "hit_c"),
        ("phylum", "hit_p"),
        ("domain", "hit_k"),
    )
    deepest_rank: str | None = None
    prefix = active_source if active_source in {"nt", "nr"} else None

    for rank_name, hit_col in rank_cols:
        val = row.get(hit_col, "").strip()
        if val.lower() in _NA_TOKENS and prefix is not None:
            src_col = f"{prefix}_{hit_col.split('_', 1)[1]}"
            val = row.get(src_col, "").strip()
        if val.lower() not in _UNCLASSIFIED_TOKENS:
            lineage.setdefault(rank_name, set()).add(_norm_name(val))
            if deepest_rank is None:
                deepest_rank = rank_name

    if deepest_rank is None:
        hit_s = row.get("hit_s", "").strip().lower()
        if hit_s == "unclassified":
            deepest_rank = "unclassified"
    return deepest_rank, lineage


def _aggregate_v1_rows(
    sample_id: str,
    rows: Sequence[dict[str, str]],
    top10_indices: Sequence[V1Top10Index],
) -> list[V1TaxonGroup]:
    has_top10 = len(top10_indices) > 0
    top10_cids: set[str] = set()
    top10_names: set[str] = set()
    for idx in top10_indices:
        top10_cids.update(idx.contig_ids)
        top10_names.update(idx.taxon_names)

    grouped: dict[tuple[str, str], dict[str, Any]] = {}

    for row in rows:
        contig_id = row.get("contig_id", "").strip()
        nt_rec = {
            "bitscore": row.get("nt_bitscore"),
            "evalue": row.get("nt_evalue"),
            "pident": row.get("nt_pident"),
        }
        nr_rec = {
            "bitscore": row.get("nr_bitscore"),
            "evalue": row.get("nr_evalue"),
            "pident": row.get("nr_pident"),
        }
        raw_src = row.get("hit_source", "").strip().lower()
        active_source = (
            raw_src if raw_src in {"nt", "nr"} else emulate_pick_best(nt_rec, nr_rec, prefer="nt")
        )

        hit_taxids = _parse_staxids(row.get("hit_staxid"))
        if not hit_taxids:
            if active_source == "nt":
                hit_taxids = _parse_staxids(row.get("nt_staxid")) or _parse_staxids(
                    row.get("nt_taxid")
                )
            elif active_source == "nr":
                hit_taxids = _parse_staxids(row.get("nr_staxid")) or _parse_staxids(
                    row.get("nr_taxid")
                )
        all_taxids = set(hit_taxids)
        all_taxids.update(_parse_staxids(row.get("nt_staxid")))
        all_taxids.update(_parse_staxids(row.get("nr_staxid")))
        primary_taxid = hit_taxids[0] if hit_taxids else None

        hit_name = row.get("hit_name", "").strip()
        if hit_name.lower() in _NA_TOKENS:
            for candidate_col in ("hit_s", "hit_g", "hit_stitle", "nt_stitle", "nr_stitle"):
                cand = row.get(candidate_col, "").strip()
                if cand.lower() not in _NA_TOKENS:
                    hit_name = cand
                    break
        if hit_name.lower() in _NA_TOKENS:
            hit_name = "Unclassified"

        if primary_taxid is None and hit_name.lower() in _UNCLASSIFIED_TOKENS:
            continue

        if primary_taxid is not None:
            gkey = ("TAXID", str(primary_taxid))
        else:
            gkey = ("NAME", _norm_name(hit_name))

        v1_rank, lineage = _extract_v1_rank_and_lineage(row, active_source)
        tpm_val = _parse_float_opt(row.get("tpm_tpm"))
        unit_bug, bug_note = _detect_nr_unit_bug(row, active_source)
        pident_val = _parse_float_opt(row.get("hit_pident"))
        if pident_val is None and active_source in {"nt", "nr"}:
            pident_val = _parse_float_opt(row.get(f"{active_source}_pident"))
        v1_conf = (
            f"{active_source}:{pident_val:.1f}%"
            if active_source and pident_val is not None
            else (active_source or None)
        )

        bucket = grouped.get(gkey)
        if bucket is None:
            bucket = {
                "primary_taxid": primary_taxid,
                "all_taxids": set(all_taxids),
                "scientific_name": hit_name,
                "v1_rank": v1_rank,
                "v1_confidence": v1_conf,
                "tpm_vals": [tpm_val] if tpm_val is not None else [],
                "contig_ids": [contig_id] if contig_id else [],
                "names": {hit_name},
                "lineage_by_rank": lineage,
                "unit_bug_detected": unit_bug,
                "unit_bug_notes": [bug_note] if bug_note else [],
            }
            grouped[gkey] = bucket
        else:
            bucket["all_taxids"].update(all_taxids)
            if (
                bucket["scientific_name"].lower() in _UNCLASSIFIED_TOKENS
                and hit_name.lower() not in _UNCLASSIFIED_TOKENS
            ):
                bucket["scientific_name"] = hit_name
            if bucket["v1_rank"] in (None, "unclassified") and v1_rank not in (
                None,
                "unclassified",
            ):
                bucket["v1_rank"] = v1_rank
            if tpm_val is not None:
                bucket["tpm_vals"].append(tpm_val)
            if contig_id:
                bucket["contig_ids"].append(contig_id)
            bucket["names"].add(hit_name)
            for rname, rvals in lineage.items():
                bucket["lineage_by_rank"].setdefault(rname, set()).update(rvals)
            if unit_bug:
                bucket["unit_bug_detected"] = True
                if bug_note:
                    bucket["unit_bug_notes"].append(bug_note)

    groups: list[V1TaxonGroup] = []
    for bucket in grouped.values():
        cids: list[str] = bucket["contig_ids"]
        names: set[str] = bucket["names"]
        if not has_top10:
            in_top10: bool | None = None
        else:
            in_top10 = any(cid in top10_cids for cid in cids) or any(
                _norm_name(nm) in top10_names for nm in names
            )
        tpm_list: list[float] = bucket["tpm_vals"]
        groups.append(
            V1TaxonGroup(
                sample_id=sample_id,
                primary_taxid=bucket["primary_taxid"],
                all_taxids=bucket["all_taxids"],
                scientific_name=bucket["scientific_name"],
                v1_rank=bucket["v1_rank"],
                v1_confidence=bucket["v1_confidence"],
                v1_tpm=round(sum(tpm_list), 6) if tpm_list else None,
                contig_ids=cids,
                names=names,
                lineage_by_rank=bucket["lineage_by_rank"],
                v1_top10_included=in_top10,
                unit_bug_detected=bucket["unit_bug_detected"],
                unit_bug_notes=bucket["unit_bug_notes"],
            )
        )
    return groups


def _load_v2_reports(
    paths: Sequence[Path],
) -> dict[str, list[TaxonSummaryCall]]:
    by_sample: dict[str, list[TaxonSummaryCall]] = {}
    seen_keys: dict[str, set[tuple[str, str, str]]] = {}

    for path in paths:
        _ensure_file(path, "v2_report")
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise SchemaValidationError(f"Invalid v2 report JSON {path}: {exc}") from exc

        inferred_sid = _infer_v2_sample_id(path)
        raw_items: list[Any] = []
        if isinstance(payload, list):
            raw_items = payload
            report_sid = inferred_sid
        elif isinstance(payload, dict):
            raw_sid = payload.get("sample_id")
            report_sid = (
                str(raw_sid).strip()
                if isinstance(raw_sid, str) and raw_sid.strip()
                else inferred_sid
            )
            found_key = False
            for key in (
                "calls",
                "quarantined_calls",
                "taxon_calls",
                "taxon_summaries",
                "organisms",
                "results",
            ):
                if key in payload:
                    val = payload[key]
                    if not isinstance(val, list):
                        raise SchemaValidationError(f"Expected list for '{key}' in {path}")
                    raw_items.extend(val)
                    found_key = True
            if not found_key:
                raise SchemaValidationError(f"Unrecognized v2 report JSON structure in {path}")
        else:
            raise SchemaValidationError(f"Expected dict or list in v2 report JSON {path}")

        by_sample.setdefault(report_sid, [])
        seen_keys.setdefault(report_sid, set())

        for item in raw_items:
            if not isinstance(item, dict):
                raise SchemaValidationError(f"Expected object call in v2 report {path}")
            try:
                call = TaxonSummaryCall.model_validate(item)
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(f"Invalid TaxonSummaryCall in {path}: {exc}") from exc

            sid = call.sample_id or report_sid
            by_sample.setdefault(sid, [])
            seen_keys.setdefault(sid, set())
            base_dedup_key = (
                ("TAXID", str(call.taxid))
                if call.taxid is not None
                else (
                    "UNRESOLVED",
                    call.unresolved_taxid_key
                    or f"{call.taxid_resolution_status.value.upper()}:{call.scientific_name}",
                )
            )
            dedup_key = (*base_dedup_key, call.quarantine_status.value)
            if dedup_key not in seen_keys[sid]:
                seen_keys[sid].add(dedup_key)
                by_sample[sid].append(call)

    return by_sample


def _unresolved_key_taxid(call: TaxonSummaryCall) -> int | None:
    if not call.unresolved_taxid_key:
        return None
    match = _UNRESOLVED_KEY_TAXID_RE.match(call.unresolved_taxid_key.strip())
    return int(match.group(1)) if match else None


def _match_score(v1: V1TaxonGroup, v2: TaxonSummaryCall) -> tuple[int, str]:
    """Return match tier (higher is better, 0 = no match) and match rationale."""
    if v1.primary_taxid is not None and v2.taxid is not None and v1.primary_taxid == v2.taxid:
        return 4, "exact_taxid"

    unres_tid = _unresolved_key_taxid(v2)
    if v1.primary_taxid is not None and v2.taxid is None and unres_tid == v1.primary_taxid:
        return 3, "deleted_or_unresolved_taxid_key"

    v2_taxids: set[int] = set()
    if v2.taxid is not None:
        v2_taxids.add(v2.taxid)
    v2_taxids.update(c.taxid for c in v2.competing_taxa)
    if v1.all_taxids & v2_taxids:
        return 2, "secondary_or_competing_taxid"

    v2_name_norm = _norm_name(v2.scientific_name)
    v2_rank_norm = v2.rank.strip().lower()
    if v2_name_norm:
        lineage_names = v1.lineage_by_rank.get(v2_rank_norm, set())
        if v2_name_norm in lineage_names:
            return 2, "lineage_rank_name_match"
        if v2_rank_norm == "genus" and any(
            _norm_name(n).startswith(f"{v2_name_norm} ") for n in v1.names
        ):
            return 2, "genus_prefix_match"
        if (v1.primary_taxid is None or v2.taxid is None) and any(
            _norm_name(n) == v2_name_norm for n in v1.names
        ):
            return 1, "name_fallback_match"

    return 0, ""


def _classify_matched_pair(
    v1: V1TaxonGroup,
    v2: TaxonSummaryCall,
    match_kind: str,
) -> tuple[ShadowDeltaCategory, str, list[str]]:
    trace: list[str] = [f"match:{match_kind}"]
    if v1.unit_bug_notes:
        trace.extend(v1.unit_bug_notes)
    if v1.v1_top10_included is False:
        trace.append("v1_top10_occluded:true")

    if v2.quarantine_status != QuarantineStatus.CLEAN:
        cat = _QUARANTINE_TO_DELTA.get(
            v2.quarantine_status,
            ShadowDeltaCategory.QUARANTINED_DB_CONTAMINATION,
        )
        return (
            cat,
            f"v1.3.1 reported {v1.scientific_name}; v2.0 quarantined as {v2.quarantine_status.value}.",
            trace,
        )

    if v1.unit_bug_detected:
        return (
            ShadowDeltaCategory.UNIT_BUG_FIXED,
            "; ".join(v1.unit_bug_notes)
            or "Fixed 3x AA/NT nr_bits_per_kbp unit inflation in v2.0.",
            trace,
        )

    if v1.v1_top10_included is False:
        return (
            ShadowDeltaCategory.RESCUED_FROM_TOP10_OCCLUSION,
            f"v1.3.1 contig(s) {v1.contig_ids} omitted from pipeline-top10.tsv; retained in v2.0.",
            trace,
        )

    v1_name_lower = v1.scientific_name.strip().lower()
    v1_rank_norm = (v1.v1_rank or "").strip().lower()
    v2_rank_norm = v2.rank.strip().lower()
    if (
        (
            v1_name_lower in _UNCLASSIFIED_TOKENS
            and v2.scientific_name.strip().lower() not in _UNCLASSIFIED_TOKENS
        )
        or (v1.primary_taxid != v2.taxid and match_kind != "deleted_or_unresolved_taxid_key")
        or (v1_rank_norm not in {"", "unclassified"} and v1_rank_norm != v2_rank_norm)
    ):
        return (
            ShadowDeltaCategory.RANK_REFINED,
            f"v1.3.1 ({v1.scientific_name}, rank={v1.v1_rank}) refined to v2.0 ({v2.scientific_name}, rank={v2.rank}).",
            trace,
        )

    return (
        ShadowDeltaCategory.CONCORDANT,
        f"v1.3.1 and v2.0 concordant on {v2.scientific_name} (taxid={v2.taxid}).",
        trace,
    )


def classify_shadow_delta(
    sample_id: str,
    v1_groups: Sequence[V1TaxonGroup],
    v2_calls: Sequence[TaxonSummaryCall],
) -> list[ShadowDeltaRecord]:
    """Compare aggregated v1.3.1 taxa against v2.0 `TaxonSummaryCall` records for one sample."""
    candidate_pairs: list[tuple[int, int, int, str]] = []
    for i, v1 in enumerate(v1_groups):
        for j, v2 in enumerate(v2_calls):
            score, kind = _match_score(v1, v2)
            if score > 0:
                candidate_pairs.append((score, i, j, kind))

    candidate_pairs.sort(key=lambda item: (-item[0], item[1], item[2]))
    matched_v1: set[int] = set()
    matched_v2: set[int] = set()
    records: list[ShadowDeltaRecord] = []

    for _score, i, j, kind in candidate_pairs:
        if i in matched_v1 or j in matched_v2:
            continue
        matched_v1.add(i)
        matched_v2.add(j)
        v1 = v1_groups[i]
        v2 = v2_calls[j]
        cat, rationale, trace = _classify_matched_pair(v1, v2, kind)
        records.append(
            ShadowDeltaRecord(
                sample_id=sample_id,
                taxid=v2.taxid if v2.taxid is not None else v1.primary_taxid,
                scientific_name=v2.scientific_name,
                kingdom_group=v2.kingdom_group,
                delta_category=cat,
                v1_present=True,
                v1_rank=v1.v1_rank,
                v1_confidence=v1.v1_confidence,
                v1_top10_included=v1.v1_top10_included,
                v1_tpm=v1.v1_tpm,
                v2_present=True,
                v2_rank=v2.rank,
                v2_confidence_tier=v2.confidence_tier,
                v2_quarantine_status=v2.quarantine_status,
                v2_call_tier=v2.call_tier,
                v2_rpm=v2.rpm_total_reads,
                rationale=rationale,
                decision_trace=[*trace, *v2.decision_trace],
            )
        )

    for j, v2 in enumerate(v2_calls):
        if j in matched_v2:
            continue
        is_unassembled = (
            v2.evidence_basis in {EvidenceBasis.READ_ONLY_VERIFIED, EvidenceBasis.READ_ONLY_KMER}
            or v2.assembly_status == "unassembled_read_rescue"
            or (v2.n_contigs == 0 and v2.unassembled_verified_reads > 0)
        )
        if is_unassembled and v2.quarantine_status == QuarantineStatus.CLEAN:
            cat = ShadowDeltaCategory.RESCUED_UNASSEMBLED
            rationale = (
                f"v2.0 rescued {v2.scientific_name} via unassembled verified reads "
                f"({v2.unassembled_verified_reads} reads)."
            )
        elif v2.quarantine_status != QuarantineStatus.CLEAN:
            cat = _QUARANTINE_TO_DELTA.get(
                v2.quarantine_status,
                ShadowDeltaCategory.QUARANTINED_DB_CONTAMINATION,
            )
            rationale = f"v2.0 detected and quarantined {v2.scientific_name} ({v2.quarantine_status.value})."
        else:
            cat = ShadowDeltaCategory.V2_ONLY_NEW_CALL
            rationale = f"v2.0 call {v2.scientific_name} absent from v1.3.1 summary."

        records.append(
            ShadowDeltaRecord(
                sample_id=sample_id,
                taxid=v2.taxid,
                scientific_name=v2.scientific_name,
                kingdom_group=v2.kingdom_group,
                delta_category=cat,
                v1_present=False,
                v1_rank=None,
                v1_confidence=None,
                v1_top10_included=None,
                v1_tpm=None,
                v2_present=True,
                v2_rank=v2.rank,
                v2_confidence_tier=v2.confidence_tier,
                v2_quarantine_status=v2.quarantine_status,
                v2_call_tier=v2.call_tier,
                v2_rpm=v2.rpm_total_reads,
                rationale=rationale,
                decision_trace=list(v2.decision_trace),
            )
        )

    for i, v1 in enumerate(v1_groups):
        if i in matched_v1:
            continue
        records.append(
            ShadowDeltaRecord(
                sample_id=sample_id,
                taxid=v1.primary_taxid,
                scientific_name=v1.scientific_name,
                kingdom_group=None,
                delta_category=ShadowDeltaCategory.V1_ONLY_UNEXPLAINED,
                v1_present=True,
                v1_rank=v1.v1_rank,
                v1_confidence=v1.v1_confidence,
                v1_top10_included=v1.v1_top10_included,
                v1_tpm=v1.v1_tpm,
                v2_present=False,
                v2_rank=None,
                v2_confidence_tier=None,
                v2_quarantine_status=None,
                v2_call_tier=None,
                v2_rpm=None,
                rationale=f"v1.3.1 call {v1.scientific_name} absent from v2.0 report.",
                decision_trace=list(v1.unit_bug_notes),
            )
        )

    return records


def run_shadow_audit(
    v1_summary_paths: Sequence[Path] = (),
    v2_report_paths: Sequence[Path] = (),
    sample_id: str | None = None,
    out_dir: Path = Path("shadow_audit_out"),
) -> dict[str, Any]:
    """Compare legacy v1.3.1 summaries against v2.0 sample_report.json outputs (M4)."""
    raw_v1_rows: dict[str | None, list[dict[str, str]]] = {}
    raw_v1_top10: dict[str | None, list[V1Top10Index]] = {}

    for path in v1_summary_paths:
        skey = _infer_v1_sample_id(path)
        if _is_top10_file(path):
            raw_v1_top10.setdefault(skey, []).append(parse_v1_top10(path))
        else:
            raw_v1_rows.setdefault(skey, []).extend(parse_v1_pipeline_summary(path))

    v2_by_sample = _load_v2_reports(v2_report_paths)

    v1_rows_by_sample: dict[str, list[dict[str, str]]] = {}
    v1_top10_by_sample: dict[str, list[V1Top10Index]] = {}

    if sample_id is not None:
        target_samples = [sample_id]
        for k, rows in raw_v1_rows.items():
            dest_k = sample_id if k is None else k
            v1_rows_by_sample.setdefault(dest_k, []).extend(rows)
        for k, idxs in raw_v1_top10.items():
            dest_k = sample_id if k is None else k
            v1_top10_by_sample.setdefault(dest_k, []).extend(idxs)

        if sample_id not in v1_rows_by_sample and len(v1_rows_by_sample) == 1:
            only_key = next(iter(v1_rows_by_sample))
            if only_key not in v2_by_sample:
                v1_rows_by_sample[sample_id] = v1_rows_by_sample.pop(only_key)
        if sample_id not in v1_top10_by_sample and len(v1_top10_by_sample) == 1:
            only_key = next(iter(v1_top10_by_sample))
            if only_key not in v2_by_sample:
                v1_top10_by_sample[sample_id] = v1_top10_by_sample.pop(only_key)
    else:
        generic_target = next(iter(v2_by_sample)) if len(v2_by_sample) == 1 else "UNKNOWN_SAMPLE"
        for k, rows in raw_v1_rows.items():
            dest_k = generic_target if k is None else k
            v1_rows_by_sample.setdefault(dest_k, []).extend(rows)
        for k, idxs in raw_v1_top10.items():
            dest_k = generic_target if k is None else k
            v1_top10_by_sample.setdefault(dest_k, []).extend(idxs)

        target_samples = sorted(
            set(v2_by_sample.keys())
            | set(v1_rows_by_sample.keys())
            | set(v1_top10_by_sample.keys())
        )

    all_deltas: list[ShadowDeltaRecord] = []
    for sid in target_samples:
        v1_groups = _aggregate_v1_rows(
            sid,
            v1_rows_by_sample.get(sid, []),
            v1_top10_by_sample.get(sid, []),
        )
        v2_calls = v2_by_sample.get(sid, [])
        all_deltas.extend(classify_shadow_delta(sid, v1_groups, v2_calls))

    summary_counts: dict[str, int] = {}
    for rec in all_deltas:
        cat_key = rec.delta_category.value
        summary_counts[cat_key] = summary_counts.get(cat_key, 0) + 1

    payload: dict[str, Any] = _sanitize_json_value(
        {
            "schema_version": "2.0",
            "samples_compared": target_samples,
            "total_deltas": len(all_deltas),
            "summary_counts": summary_counts,
            "deltas": [rec.model_dump(mode="json") for rec in all_deltas],
        }
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "shadow_delta_report.json"
    tsv_path = out_dir / "shadow_delta_report.tsv"

    json_path.write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(SHADOW_DELTA_TSV_COLS),
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for rec in all_deltas:
            dumped = rec.model_dump(mode="json")
            row_out: dict[str, Any] = {}
            for col in SHADOW_DELTA_TSV_COLS:
                val = dumped.get(col)
                if isinstance(val, list):
                    row_out[col] = ";".join(str(x) for x in val)
                elif isinstance(val, bool):
                    row_out[col] = "true" if val else "false"
                elif val is None:
                    row_out[col] = ""
                else:
                    row_out[col] = val
            writer.writerow(row_out)

    return payload


__all__ = [
    "SHADOW_DELTA_TSV_COLS",
    "V1TaxonGroup",
    "V1Top10Index",
    "classify_shadow_delta",
    "emulate_pick_best",
    "parse_v1_pipeline_summary",
    "parse_v1_top10",
    "run_shadow_audit",
]
