"""Read retention, CIGAR host depletion, and RiboDepletionQC module (M2)."""

from __future__ import annotations

import csv
import json
import math
import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from pathogen_disco.schemas.config import InputType, RunConfig, RunMode
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import QCStatus

_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDNSHP=X])")

_RECOGNIZED_RRNA_NUMERIC_KEYS: tuple[str, ...] = (
    "post_complexity_pairs",
    "post_complexity_reads",
    "total_complex_reads",
    "rrna_pairs",
    "sortmerna_rrna_pairs",
    "ribodetector_rrna_pairs",
    "rrna_reads",
    "nonrrna_pairs",
    "nonrrna_reads",
    "nonhost_pairs",
    "nonhost_reads",
    "rrna_host_pct",
    "rrna_bacterial_pct",
    "rrna_euk_microbial_pct",
    "rrna_other_pct",
    "other_rRNA_pct",
    "rrna_total_pct",
)


def _safe_int(value: Any) -> int | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return int(value) if math.isfinite(value) else None
    cleaned = str(value).strip()
    if not cleaned:
        return None
    try:
        num = float(cleaned)
    except ValueError:
        return None
    return int(num) if math.isfinite(num) else None


def _safe_float(value: Any) -> float | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        num = float(value)
        return num if math.isfinite(num) else None
    cleaned = str(value).strip()
    if not cleaned:
        return None
    try:
        num = float(cleaned)
    except ValueError:
        return None
    return num if math.isfinite(num) else None


def _first_present(mapping: Mapping[str, Any], keys: Sequence[str]) -> Any:
    for key in keys:
        if key in mapping and mapping[key] is not None:
            return mapping[key]
    return None


def _parse_fastp_json(path: Path) -> dict[str, int | None]:
    if not path.exists():
        raise FileNotFoundError(f"fastp JSON not found: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SchemaValidationError(f"Invalid fastp JSON in {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise SchemaValidationError(f"Expected JSON object in fastp report {path}")

    raw_summary = payload.get("summary")
    summary: dict[str, Any] = raw_summary if isinstance(raw_summary, dict) else {}
    raw_before = summary.get("before_filtering")
    before: dict[str, Any] = raw_before if isinstance(raw_before, dict) else {}
    raw_after = summary.get("after_filtering")
    after: dict[str, Any] = raw_after if isinstance(raw_after, dict) else {}
    raw_filtering = payload.get("filtering_result")
    filtering: dict[str, Any] = raw_filtering if isinstance(raw_filtering, dict) else {}

    def _parse_fastp_nonneg_int(metric_name: str, raw_val: Any) -> int | None:
        if raw_val is None:
            return None
        if isinstance(raw_val, str) and not raw_val.strip():
            return None
        parsed = _safe_int(raw_val)
        if parsed is None or parsed < 0:
            raise SchemaValidationError(
                f"Invalid or negative fastp metric {metric_name!r} in {path}: {raw_val!r}"
            )
        return parsed

    before_reads = _parse_fastp_nonneg_int(
        "before_filtering.total_reads", before.get("total_reads")
    )
    after_reads = _parse_fastp_nonneg_int("after_filtering.total_reads", after.get("total_reads"))
    raw_polyx = _first_present(payload, ("polyx_length_dropped",))
    if raw_polyx is None:
        raw_polyx = _first_present(summary, ("polyx_length_dropped",))
    if raw_polyx is None:
        raw_polyx = _first_present(filtering, ("polyx_length_dropped", "too_short_reads"))
    polyx_dropped = _parse_fastp_nonneg_int("polyx_length_dropped", raw_polyx)
    return {
        "before_reads": before_reads,
        "after_reads": after_reads,
        "polyx_length_dropped": polyx_dropped,
    }


def _parse_rrna_stats(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"rRNA stats file not found: {path}")
    raw_text = path.read_text(encoding="utf-8").strip()
    if not raw_text:
        return {}

    parsed: dict[str, Any]
    if path.suffix.lower() == ".json" or raw_text.startswith("{"):
        try:
            loaded = json.loads(raw_text)
        except ValueError as exc:
            raise SchemaValidationError(f"Invalid rRNA stats JSON in {path}: {exc}") from exc
        if not isinstance(loaded, dict):
            raise SchemaValidationError(f"Expected JSON object in rRNA stats {path}")
        parsed = loaded
    else:
        lines = [ln for ln in raw_text.splitlines() if ln.strip()]
        rows = list(csv.reader(lines, delimiter="\t"))
        if not rows:
            return {}
        if len(rows) >= 2 and len(rows[0]) > 2:
            headers = [h.strip() for h in rows[0]]
            values = [v.strip() for v in rows[1]]
            if len(values) != len(headers):
                raise SchemaValidationError(f"Malformed rRNA stats TSV in {path}")
            parsed = dict(zip(headers, values, strict=True))
        elif all(len(r) == 2 for r in rows):
            if len(rows) >= 2:
                h0, h1 = rows[0][0].strip(), rows[0][1].strip()
                v0, v1 = rows[1][0].strip(), rows[1][1].strip()
                headers_non_numeric = _safe_float(h0) is None and _safe_float(h1) is None
                row1_all_numeric = _safe_float(v0) is not None and _safe_float(v1) is not None
                row1_metric_header = (
                    h1 in _RECOGNIZED_RRNA_NUMERIC_KEYS and _safe_float(v1) is not None
                )
                if headers_non_numeric and (row1_all_numeric or row1_metric_header):
                    parsed = {h0: v0, h1: v1}
                else:
                    parsed = {r[0].strip(): r[1].strip() for r in rows}
            else:
                parsed = {r[0].strip(): r[1].strip() for r in rows}
        else:
            raise SchemaValidationError(f"Unsupported rRNA stats TSV layout in {path}")

    if parsed:
        recognized_vals: list[tuple[str, Any, float]] = []
        invalid_entries: list[tuple[str, Any]] = []
        for key in _RECOGNIZED_RRNA_NUMERIC_KEYS:
            if key not in parsed or parsed[key] is None:
                continue
            raw_val = parsed[key]
            if isinstance(raw_val, str) and not raw_val.strip():
                continue
            val = _safe_float(raw_val)
            if val is None:
                invalid_entries.append((key, raw_val))
            else:
                recognized_vals.append((key, raw_val, val))
        if not recognized_vals:
            raise SchemaValidationError(
                f"Non-empty rRNA stats in {path} contains no recognized numeric rRNA metric"
            )
        if invalid_entries:
            bad_key, bad_raw = invalid_entries[0]
            raise SchemaValidationError(
                f"Invalid non-numeric or non-finite value for rRNA metric {bad_key!r} in {path}: {bad_raw!r}"
            )
        for key, raw_val, val in recognized_vals:
            if val < 0.0:
                raise SchemaValidationError(
                    f"Negative value for rRNA metric {key!r} in {path}: {raw_val!r}"
                )
    return parsed


def parse_cigar_stats(cigar: str) -> tuple[int, int]:
    """Return (aligned_len, query_len) from a SAM/BAM CIGAR string."""
    cleaned = cigar.strip()
    if not cleaned:
        raise ValueError("Empty CIGAR string")
    if cleaned == "*":
        return 0, 0
    tokens = _CIGAR_TOKEN_RE.findall(cleaned)
    reconstructed = "".join(f"{n}{op}" for n, op in tokens)
    if not tokens or reconstructed != cleaned:
        raise ValueError(f"Malformed CIGAR string: {cigar!r}")
    aligned_len = sum(int(n) for n, op in tokens if op in {"M", "=", "X"})
    query_len = sum(int(n) for n, op in tokens if op in {"M", "I", "S", "=", "X"})
    return aligned_len, query_len


def cigar_aligned_length(cigar: str) -> int:
    """Return total reference-aligned bases (M, =, X) in a CIGAR string."""
    aligned_len, _ = parse_cigar_stats(cigar)
    return aligned_len


def is_host_aligned_read(
    cigar: str,
    read_len: int | None = None,
    nm: int = 0,
    *,
    input_type: InputType,
    is_spliced: bool = False,
    config: RunConfig | None = None,
) -> bool:
    """Evaluate Trade-Off 3 Option A CIGAR aligned-fraction and edit-distance host gating."""
    if read_len is not None and read_len <= 0:
        return False
    cfg = config or RunConfig(input_type=input_type)
    aligned_len, query_len = parse_cigar_stats(cigar)
    if aligned_len <= 0:
        return False
    effective_len = read_len if read_len is not None else query_len
    if effective_len <= 0:
        return False

    aligned_frac = aligned_len / effective_len
    nm_frac = max(0, nm) / aligned_len
    if nm_frac > cfg.host_max_nm_frac:
        return False

    if input_type == InputType.DNA:
        return aligned_frac >= cfg.host_cigar_aligned_frac_dna

    # RNA mode: require >= 50 bp local alignment (unless spliced across host exons)
    if aligned_len < 50 and not is_spliced:
        return False
    return is_spliced or aligned_frac >= cfg.host_cigar_aligned_frac_rna


def should_retain_read_pair(
    r1_cigar: str,
    r1_len: int,
    r1_nm: int,
    r2_cigar: str,
    r2_len: int,
    r2_nm: int,
    *,
    mode: RunMode,
    input_type: InputType,
    hprc_hit_groups: int = 0,
    hprc_confidence: float = 0.0,
    r1_is_spliced: bool = False,
    r2_is_spliced: bool = False,
    r1_low_quality: bool = False,
    r2_low_quality: bool = False,
    config: RunConfig | None = None,
) -> bool:
    """Return True if pair should be retained as non-host under Trade-Off 3 (FM-B3)."""
    cfg = config or RunConfig(mode=mode, input_type=input_type)

    r1_host = is_host_aligned_read(
        r1_cigar,
        r1_len,
        r1_nm,
        input_type=input_type,
        is_spliced=r1_is_spliced,
        config=cfg,
    )
    r2_host = is_host_aligned_read(
        r2_cigar,
        r2_len,
        r2_nm,
        input_type=input_type,
        is_spliced=r2_is_spliced,
        config=cfg,
    )

    r1_aln = cigar_aligned_length(r1_cigar)
    r2_aln = cigar_aligned_length(r2_cigar)
    r1_strict = (
        r1_len > 0
        and r1_aln > 0
        and (r1_aln / r1_len) >= 0.90
        and (max(0, r1_nm) / r1_aln) <= cfg.host_max_nm_frac
    )
    r2_strict = (
        r2_len > 0
        and r2_aln > 0
        and (r2_aln / r2_len) >= 0.90
        and (max(0, r2_nm) / r2_aln) <= cfg.host_max_nm_frac
    )

    if (r1_host and r2_host) or (r1_strict and r2_low_quality) or (r2_strict and r1_low_quality):
        return False

    enforce_hprc = (mode == RunMode.CLINICAL) or (not cfg.skip_hprc_in_wildlife)
    return not (
        enforce_hprc
        and hprc_hit_groups >= cfg.hprc_min_hit_groups
        and hprc_confidence >= cfg.hprc_kraken2_confidence
    )


def trim_poly_g_and_poly_x(seq: str, *, min_poly_len: int = 10) -> str:
    """Trim 3' homopolymer poly-G and poly-X tails >= min_poly_len (FM-C3)."""
    trimmed = seq.strip().upper()
    if min_poly_len < 1 or not trimmed:
        return trimmed
    while trimmed:
        tail_base = trimmed[-1]
        run_len = 0
        for ch in reversed(trimmed):
            if ch == tail_base:
                run_len += 1
            else:
                break
        if run_len >= min_poly_len:
            trimmed = trimmed[:-run_len]
        else:
            break
    return trimmed


def screen_spikeins_and_polyx(
    read_pairs: Sequence[Mapping[str, Any]],
    *,
    min_len: int = 50,
    min_poly_len: int = 10,
    spikein_min_pident: float = 95.0,
    spikein_min_qcov: float = 0.80,
) -> dict[str, Any]:
    """Screen pre-assembly read pairs for poly-G/poly-X stubs, PhiX174, and ERCC92 (FM-C3)."""
    retained_pairs: list[dict[str, Any]] = []
    phix_removed = 0
    ercc_removed = 0
    polyx_length_dropped = 0

    for pair in read_pairs:
        r1_seq = str(pair.get("r1_seq", ""))
        r2_seq_raw = pair.get("r2_seq")
        r1_trimmed = trim_poly_g_and_poly_x(r1_seq, min_poly_len=min_poly_len)
        r2_trimmed = (
            trim_poly_g_and_poly_x(str(r2_seq_raw), min_poly_len=min_poly_len)
            if r2_seq_raw is not None
            else None
        )

        too_short = len(r1_trimmed) < min_len or (
            r2_trimmed is not None and len(r2_trimmed) < min_len
        )
        if too_short:
            polyx_length_dropped += 1
            continue

        target = str(pair.get("spikein_target") or "").strip().lower()
        pident = _safe_float(pair.get("spikein_pident")) or 0.0
        qcov = _safe_float(pair.get("spikein_qcov")) or 0.0
        is_phix = (
            target in {"phix", "phix174", "nc_001422.1"}
            or target.startswith(("phix", "nc_001422.1"))
            or "phix174" in target
        )
        if is_phix and pident >= spikein_min_pident and qcov >= spikein_min_qcov:
            phix_removed += 1
            continue
        if target.startswith("ercc") and pident >= spikein_min_pident and qcov >= spikein_min_qcov:
            ercc_removed += 1
            continue

        updated = dict(pair)
        updated["r1_seq"] = r1_trimmed
        if r2_trimmed is not None:
            updated["r2_seq"] = r2_trimmed
        retained_pairs.append(updated)

    return {
        "retained_pairs": retained_pairs,
        "phix_reads_removed": phix_removed,
        "ercc_reads_removed": ercc_removed,
        "polyx_length_dropped": polyx_length_dropped,
    }


def evaluate_read_retention(
    sample_id: str,
    mode: RunMode,
    input_type: InputType,
    fastp_json: Path | None = None,
    rrna_stats: Path | None = None,
    phix_removed: int = 0,
    ercc_removed: int = 0,
    human_handler_reads_rpm: float = 0.0,
    config: RunConfig | None = None,
) -> QCStatus:
    """Evaluate read retention and rRNA depletion QC thresholds (implemented in M2)."""
    if phix_removed < 0:
        raise SchemaValidationError(f"Negative phix_removed count: {phix_removed}")
    if ercc_removed < 0:
        raise SchemaValidationError(f"Negative ercc_removed count: {ercc_removed}")
    if not math.isfinite(human_handler_reads_rpm) or human_handler_reads_rpm < 0.0:
        raise SchemaValidationError(
            f"Invalid or negative human_handler_reads_rpm: {human_handler_reads_rpm!r}"
        )
    cfg = config or RunConfig(mode=mode, input_type=input_type)

    fastp_info = _parse_fastp_json(fastp_json) if fastp_json is not None else {}
    rrna_info = _parse_rrna_stats(rrna_stats) if rrna_stats is not None else None

    after_reads = fastp_info.get("after_reads")
    polyx_dropped = fastp_info.get("polyx_length_dropped") or 0

    qc_flags: list[str] = []
    if mode == RunMode.WILDLIFE and human_handler_reads_rpm >= 100.0:
        qc_flags.append("HUMAN_HANDLER_CONTAMINATION")

    if input_type == InputType.DNA:
        post_complex = (
            _safe_int(
                _first_present(
                    rrna_info,
                    ("post_complexity_pairs", "post_complexity_reads", "total_complex_reads"),
                )
            )
            if rrna_info is not None
            else None
        )
        effective_nonrrna = (
            post_complex
            if post_complex is not None
            else (after_reads // 2 if after_reads is not None else None)
        )
        return QCStatus(
            sample_id=sample_id,
            phix_reads_removed=max(0, phix_removed),
            ercc_reads_removed=max(0, ercc_removed),
            polyx_length_dropped=max(0, polyx_dropped),
            rrna_reads_discarded=0,
            rrna_total_pct=None,
            rrna_host_pct=None,
            rrna_bacterial_pct=None,
            rrna_euk_microbial_pct=None,
            rrna_other_pct=None,
            effective_nonrrna_read_pairs=effective_nonrrna,
            ribo_depletion_status="NOT_APPLICABLE",
            can_certify_negative=True,
            human_handler_reads_rpm=max(0.0, human_handler_reads_rpm),
            qc_flags=qc_flags,
        )

    # RNA input_type
    if not rrna_info:
        effective_nonrrna = after_reads // 2 if after_reads is not None else None
        return QCStatus(
            sample_id=sample_id,
            phix_reads_removed=max(0, phix_removed),
            ercc_reads_removed=max(0, ercc_removed),
            polyx_length_dropped=max(0, polyx_dropped),
            rrna_reads_discarded=0,
            rrna_total_pct=None,
            rrna_host_pct=None,
            rrna_bacterial_pct=None,
            rrna_euk_microbial_pct=None,
            rrna_other_pct=None,
            effective_nonrrna_read_pairs=effective_nonrrna,
            ribo_depletion_status="NOT_RUN",
            can_certify_negative=True,
            human_handler_reads_rpm=max(0.0, human_handler_reads_rpm),
            qc_flags=qc_flags,
        )

    post_complex = _safe_int(
        _first_present(
            rrna_info,
            ("post_complexity_pairs", "post_complexity_reads", "total_complex_reads"),
        )
    )
    rrna_pairs = _safe_int(
        _first_present(
            rrna_info,
            ("rrna_pairs", "sortmerna_rrna_pairs", "ribodetector_rrna_pairs", "rrna_reads"),
        )
    )
    nonrrna_pairs = _safe_int(_first_present(rrna_info, ("nonrrna_pairs", "nonrrna_reads")))
    if nonrrna_pairs is None and post_complex is not None and rrna_pairs is not None:
        nonrrna_pairs = max(0, post_complex - rrna_pairs)

    rrna_host_pct = _safe_float(_first_present(rrna_info, ("rrna_host_pct",)))
    rrna_bacterial_pct = _safe_float(_first_present(rrna_info, ("rrna_bacterial_pct",)))
    rrna_euk_microbial_pct = _safe_float(_first_present(rrna_info, ("rrna_euk_microbial_pct",)))
    rrna_other_pct = _safe_float(_first_present(rrna_info, ("rrna_other_pct", "other_rRNA_pct")))
    rrna_total_pct = _safe_float(_first_present(rrna_info, ("rrna_total_pct",)))
    if (
        rrna_total_pct is None
        and post_complex is not None
        and post_complex > 0
        and rrna_pairs is not None
    ):
        rrna_total_pct = round((rrna_pairs / post_complex) * 100.0, 4)

    can_certify_negative = True
    if (rrna_total_pct is not None and rrna_total_pct >= cfg.rrna_fail_pct) or (
        rrna_host_pct is not None and rrna_host_pct > cfg.rrna_host_fail_pct
    ):
        ribo_status = "FAIL"
        qc_flags.append("RIBO_DEPLETION_FAILURE")
        can_certify_negative = False
    elif rrna_total_pct is not None and rrna_total_pct >= cfg.rrna_warn_pct:
        ribo_status = "WARN"
        qc_flags.append("PARTIAL_RIBO_DEPLETION_WARN")
    else:
        ribo_status = "PASS"

    if nonrrna_pairs is not None:
        if mode == RunMode.CLINICAL:
            if nonrrna_pairs < cfg.min_effective_nonrrna_clinical:
                qc_flags.append("INSUFFICIENT_NONRRNA_DEPTH")
                can_certify_negative = False
        else:
            if nonrrna_pairs < cfg.min_effective_nonrrna_wildlife_fail:
                qc_flags.append("INSUFFICIENT_NONRRNA_DEPTH")
                can_certify_negative = False
            elif nonrrna_pairs < cfg.min_effective_nonrrna_wildlife_warn:
                qc_flags.append("LOW_NONRRNA_DEPTH_ADVISORY")

    if rrna_other_pct is not None and rrna_other_pct > cfg.rrna_other_audit_pct:
        qc_flags.append("OTHER_RRNA_AUDIT_REQUIRED")

    return QCStatus(
        sample_id=sample_id,
        phix_reads_removed=max(0, phix_removed),
        ercc_reads_removed=max(0, ercc_removed),
        polyx_length_dropped=max(0, polyx_dropped),
        rrna_reads_discarded=max(0, rrna_pairs or 0),
        rrna_total_pct=rrna_total_pct,
        rrna_host_pct=rrna_host_pct,
        rrna_bacterial_pct=rrna_bacterial_pct,
        rrna_euk_microbial_pct=rrna_euk_microbial_pct,
        rrna_other_pct=rrna_other_pct,
        effective_nonrrna_read_pairs=nonrrna_pairs,
        ribo_depletion_status=ribo_status,
        can_certify_negative=can_certify_negative,
        human_handler_reads_rpm=max(0.0, human_handler_reads_rpm),
        qc_flags=qc_flags,
    )


__all__ = [
    "cigar_aligned_length",
    "evaluate_read_retention",
    "is_host_aligned_read",
    "parse_cigar_stats",
    "screen_spikeins_and_polyx",
    "should_retain_read_pair",
    "trim_poly_g_and_poly_x",
]
