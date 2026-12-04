"""Cohort-level batch-qc synchronization barrier (M3)."""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import defaultdict
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import polars as pl
from polars.exceptions import PolarsError
from pydantic import ValidationError

from pathogen_disco.schemas.config import (
    BatchManifestRow,
    RunConfig,
    RunMode,
    SampleContext,
    SpecimenClass,
)
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    QCStatus,
    QuarantineStatus,
    TaxonSummaryCall,
)

_MAX_FINITE_RATIO = 1e300


def _reject_nonfinite_json_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant not permitted: {token!r}")


def _assert_all_floats_finite(obj: Any, *, source: Path | str) -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise SchemaValidationError(f"Non-finite float value {obj!r} in {source}")
        return
    if isinstance(obj, dict):
        for val in obj.values():
            _assert_all_floats_finite(val, source=source)
        return
    if isinstance(obj, (list, tuple)):
        for val in obj:
            _assert_all_floats_finite(val, source=source)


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


def _append_unique(target: list[str], value: str) -> None:
    if value not in target:
        target.append(value)


def _student_t_one_sided_pvalue(t_stat: float, df: int) -> float:
    """Compute exact one-sided Student-t p-value P(T_df >= t_stat) via bounded angular quadrature."""
    if df <= 0:
        return 1.0
    if t_stat == 0.0:
        return 0.5
    if t_stat < 0.0:
        return max(0.0, min(1.0, 1.0 - _student_t_one_sided_pvalue(-t_stat, df)))

    # Under x = sqrt(df) * cot(phi), phi in [0, atan2(sqrt(df), t_stat)],
    # P(T_df >= t_stat) = C_df * int_0^{phi0} sin(phi)^(df - 1) dphi,
    # eliminating tail truncation and fixed-step resolution collapse for large t_stat.
    phi0 = math.atan2(math.sqrt(df), t_stat)
    log_const = math.lgamma(0.5 * (df + 1)) - math.lgamma(0.5 * df) - 0.5 * math.log(math.pi)

    def integrand(phi: float) -> float:
        if df == 1:
            return math.exp(log_const)
        if phi <= 0.0:
            return 0.0
        sin_phi = math.sin(phi)
        if sin_phi <= 0.0:
            return 0.0
        return math.exp(log_const + (df - 1) * math.log(sin_phi))

    n_steps = 400
    h = phi0 / n_steps
    total = integrand(0.0) + integrand(phi0)
    for idx in range(1, n_steps):
        weight = 4.0 if idx % 2 == 1 else 2.0
        total += weight * integrand(idx * h)
    p_val = (h / 3.0) * total
    return max(0.0, min(1.0, p_val))


def _pearson_one_sided_p(x: Sequence[float], y: Sequence[float]) -> tuple[float, float]:
    n = len(x)
    if n < 3 or len(y) != n:
        return (0.0, 1.0)
    mx = sum(x) / n
    my = sum(y) / n
    dx = [xi - mx for xi in x]
    dy = [yi - my for yi in y]
    ssx = sum(a * a for a in dx)
    ssy = sum(b * b for b in dy)
    if ssx <= 1e-12 or ssy <= 1e-12:
        return (0.0, 1.0)
    r = sum(a * b for a, b in zip(dx, dy, strict=True)) / math.sqrt(ssx * ssy)
    r = max(-1.0, min(1.0, r))
    if r >= 1.0 - 1e-12:
        return (1.0, 0.0)
    if r <= -1.0 + 1e-12:
        return (-1.0, 1.0)
    t_stat = r * math.sqrt((n - 2) / (1.0 - r * r))
    p_val = _student_t_one_sided_pvalue(t_stat, n - 2)
    return (r, p_val)


def _infer_sample_id_from_path(path: Path) -> str:
    name = path.name
    for suffix in (
        ".taxon_summary.json",
        ".taxon.json",
        ".host_qc.json",
        ".qc.json",
        ".json",
        ".parquet",
    ):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _load_taxon_summary_file(
    path: Path,
) -> tuple[str | None, list[TaxonSummaryCall], dict[str, Any] | None]:
    if not path.exists():
        raise FileNotFoundError(f"Taxon summary file not found: {path}")
    if not path.is_file():
        raise SchemaValidationError(f"Taxon summary path is not a regular file: {path}")
    if path.suffix.lower() == ".parquet":
        try:
            df = pl.read_parquet(path)
        except (PolarsError, OSError, ValueError) as exc:
            raise SchemaValidationError(
                f"Failed reading taxon summary Parquet {path}: {exc}"
            ) from exc
        calls: list[TaxonSummaryCall] = []
        for row in df.iter_rows(named=True):
            cleaned = dict(row)
            for list_field in (
                "hallmark_domains",
                "amr_genes",
                "eve_risk_flags",
                "qc_flags",
                "competing_taxa",
                "decision_trace",
                "warnings",
            ):
                val = cleaned.get(list_field)
                if isinstance(val, str):
                    try:
                        cleaned[list_field] = (
                            json.loads(val, parse_constant=_reject_nonfinite_json_constant)
                            if val.strip()
                            else []
                        )
                    except ValueError as exc:
                        raise SchemaValidationError(
                            f"Invalid JSON in '{list_field}' of {path}: {exc}"
                        ) from exc
            try:
                call = TaxonSummaryCall.model_validate(cleaned)
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(f"Invalid TaxonSummaryCall in {path}: {exc}") from exc
            _assert_all_floats_finite(call.model_dump(mode="python"), source=path)
            calls.append(call)
        sid = calls[0].sample_id if calls else None
        return (sid, calls, None)

    try:
        raw = json.loads(
            path.read_text(encoding="utf-8-sig"),
            parse_constant=_reject_nonfinite_json_constant,
        )
    except (ValueError, OSError) as exc:
        raise SchemaValidationError(f"Malformed JSON taxon summary {path}: {exc}") from exc
    sid_hint: str | None = None
    envelope: dict[str, Any] | None = None
    items: list[dict[str, Any]]
    if isinstance(raw, list):
        if not all(isinstance(x, dict) for x in raw):
            raise SchemaValidationError(f"Expected JSON object items in {path}")
        items = [dict(x) for x in raw]
    elif isinstance(raw, dict):
        sid_val = raw.get("sample_id")
        if isinstance(sid_val, str) and sid_val.strip():
            sid_hint = sid_val.strip()
        extracted: list[dict[str, Any]] | None = None
        matched_key: str | None = None
        for key in ("calls", "taxon_calls", "taxon_summaries", "organisms", "results"):
            val = raw.get(key)
            if isinstance(val, list):
                if not all(isinstance(x, dict) for x in val):
                    raise SchemaValidationError(f"Expected JSON object items for '{key}' in {path}")
                extracted = [dict(x) for x in val]
                matched_key = key
                break
        if extracted is None:
            raise SchemaValidationError(f"Unable to locate taxon calls list in {path}")
        items = extracted
        envelope = {k: v for k, v in raw.items() if k != matched_key}
        envelope["_calls_key"] = matched_key or "calls"
    else:
        raise SchemaValidationError(f"Unexpected JSON payload type in {path}")

    try:
        calls = [TaxonSummaryCall.model_validate(item) for item in items]
    except (ValidationError, ValueError) as exc:
        raise SchemaValidationError(f"Invalid TaxonSummaryCall in {path}: {exc}") from exc
    for call in calls:
        _assert_all_floats_finite(call.model_dump(mode="python"), source=path)
    if sid_hint is None and calls:
        sid_hint = calls[0].sample_id
    return (sid_hint, calls, envelope)


def _load_batch_manifest(path: Path, batch_id: str) -> list[BatchManifestRow]:
    if not path.exists():
        raise FileNotFoundError(f"Batch manifest not found: {path}")
    if not path.is_file():
        raise SchemaValidationError(f"Batch manifest path is not a regular file: {path}")
    if path.stat().st_size == 0:
        raise SchemaValidationError(f"Empty batch manifest file: {path}")
    rows_raw: list[dict[str, Any]]
    has_batch_col: bool
    if path.suffix.lower() == ".json":
        try:
            loaded = json.loads(
                path.read_text(encoding="utf-8-sig"),
                parse_constant=_reject_nonfinite_json_constant,
            )
        except (ValueError, OSError) as exc:
            raise SchemaValidationError(f"Malformed JSON batch manifest {path}: {exc}") from exc
        if not isinstance(loaded, list):
            raise SchemaValidationError(f"Expected list in JSON batch manifest {path}")
        if not all(isinstance(r, dict) for r in loaded):
            raise SchemaValidationError(f"Expected JSON object elements in batch manifest {path}")
        rows_raw = [dict(r) for r in loaded]
        has_batch_col = any("batch_id" in row for row in rows_raw)
    else:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
        csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
        try:
            with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
                reader = csv.DictReader(handle, delimiter=delimiter)
                fieldnames = [f.strip() for f in (reader.fieldnames or ()) if f is not None]
                if not fieldnames or "sample_id" not in fieldnames:
                    raise SchemaValidationError(
                        f"Empty or headerless batch manifest (missing 'sample_id' column) in {path}"
                    )
                has_batch_col = "batch_id" in fieldnames
                rows_raw = []
                for row in reader:
                    if None in row:
                        raise SchemaValidationError(f"Ragged row in batch manifest {path}")
                    cleaned_row: dict[str, Any] = {}
                    for k, v in row.items():
                        if k is None:
                            continue
                        key = k.strip()
                        if isinstance(v, str):
                            cleaned = v.strip()
                            cleaned_row[key] = cleaned if cleaned != "" else None
                        else:
                            cleaned_row[key] = v
                    rows_raw.append(cleaned_row)
        except (OSError, csv.Error) as exc:
            raise SchemaValidationError(f"Failed reading batch manifest {path}: {exc}") from exc

    if not rows_raw:
        raise SchemaValidationError(f"Batch manifest contains no sample rows: {path}")

    try:
        parsed = [BatchManifestRow.model_validate(r) for r in rows_raw]
    except (ValidationError, ValueError) as exc:
        raise SchemaValidationError(f"Invalid row in batch manifest {path}: {exc}") from exc
    for row_obj in parsed:
        _assert_all_floats_finite(row_obj.model_dump(mode="python"), source=path)

    norm_batch_id = batch_id.strip()
    if has_batch_col:
        return [r for r in parsed if r.batch_id == norm_batch_id]
    return parsed


def _load_ani_matrix(path: Path) -> dict[tuple[int | None, str, str], float]:
    if not path.exists():
        raise FileNotFoundError(f"ANI matrix not found: {path}")
    lookup: dict[tuple[int | None, str, str], float] = {}
    csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
    try:
        with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                return lookup
            for line_no, row in enumerate(reader, start=2):
                sa = (row.get("sample_a") or "").strip()
                sb = (row.get("sample_b") or "").strip()
                raw_ani = (row.get("ani_pct") or row.get("ani") or "").strip()
                if not sa or not sb or not raw_ani:
                    continue
                try:
                    ani_val = float(raw_ani)
                except ValueError as exc:
                    raise SchemaValidationError(
                        f"Invalid ANI value in {path} at line {line_no}: {raw_ani!r}"
                    ) from exc
                if not math.isfinite(ani_val):
                    raise SchemaValidationError(
                        f"Non-finite ANI value in {path} at line {line_no}: {raw_ani!r}"
                    )
                raw_tid = (row.get("taxid") or "").strip()
                tid = int(raw_tid) if raw_tid and raw_tid.lstrip("+-").isdigit() else None
                lookup[(tid, sa, sb)] = ani_val
                lookup[(tid, sb, sa)] = ani_val
    except (OSError, csv.Error) as exc:
        raise SchemaValidationError(f"Failed reading ANI matrix {path}: {exc}") from exc
    return lookup


def _taxon_key(call: TaxonSummaryCall) -> tuple[str, int | str]:
    if call.taxid is not None:
        return ("taxid", call.taxid)
    return ("unresolved", call.unresolved_taxid_key or call.scientific_name)


def _resolve_sample_specimen_class(
    sid: str,
    call: TaxonSummaryCall,
    ctx_by_sample: dict[str, SampleContext],
    manifest_by_sid: dict[str, BatchManifestRow],
) -> SpecimenClass:
    ctx_s = ctx_by_sample.get(sid)
    if ctx_s is not None and ctx_s.specimen_class != SpecimenClass.UNSPECIFIED:
        return ctx_s.specimen_class
    mrow_s = manifest_by_sid.get(sid)
    if mrow_s is not None and mrow_s.specimen_class != SpecimenClass.UNSPECIFIED:
        return mrow_s.specimen_class
    if call.specimen_class != SpecimenClass.UNSPECIFIED:
        return call.specimen_class
    return SpecimenClass.UNSPECIFIED


def run_batch_qc(
    batch_id: str,
    mode: RunMode,
    taxon_summary_paths: Sequence[Path] = (),
    qc_status_paths: Sequence[Path] = (),
    sample_context_paths: Sequence[Path] = (),
    batch_manifest_path: Path | None = None,
    ani_matrix_path: Path | None = None,
    allow_partial_batch: bool = False,
    config: RunConfig | None = None,
    out_dir: Path | None = None,
) -> tuple[list[TaxonSummaryCall], list[QCStatus], dict[str, Any]]:
    """Run cohort NTC/decontam, raw-read bleed + ANI, and COI/sex discordance checks (M3)."""
    cfg = config or RunConfig(mode=mode, allow_partial_batch=allow_partial_batch)

    calls_by_sample: dict[str, list[TaxonSummaryCall]] = defaultdict(list)
    envelopes_by_sample: dict[str, dict[str, Any]] = {}
    loaded_taxon_sids: set[str] = set()
    for tpath in taxon_summary_paths:
        sid_hint, calls, envelope = _load_taxon_summary_file(tpath)
        target_sid: str
        if calls:
            for c in calls:
                calls_by_sample[c.sample_id].append(c)
                loaded_taxon_sids.add(c.sample_id)
            target_sid = calls[0].sample_id
        elif sid_hint is not None:
            calls_by_sample.setdefault(sid_hint, [])
            loaded_taxon_sids.add(sid_hint)
            target_sid = sid_hint
        else:
            inferred = _infer_sample_id_from_path(tpath)
            calls_by_sample.setdefault(inferred, [])
            loaded_taxon_sids.add(inferred)
            target_sid = inferred
        if envelope is not None and target_sid not in envelopes_by_sample:
            envelopes_by_sample[target_sid] = envelope

    qc_by_sample: dict[str, QCStatus] = {}
    for qpath in qc_status_paths:
        if not qpath.exists():
            raise FileNotFoundError(f"QC status file not found: {qpath}")
        if not qpath.is_file():
            raise SchemaValidationError(f"QC status path is not a regular file: {qpath}")
        try:
            raw_qc = json.loads(
                qpath.read_text(encoding="utf-8-sig"),
                parse_constant=_reject_nonfinite_json_constant,
            )
            qc = QCStatus.model_validate(raw_qc)
        except (ValueError, ValidationError, OSError) as exc:
            raise SchemaValidationError(f"Invalid QC status JSON {qpath}: {exc}") from exc
        _assert_all_floats_finite(qc.model_dump(mode="python"), source=qpath)
        sid = qc.sample_id or _infer_sample_id_from_path(qpath)
        qc.sample_id = sid
        qc_by_sample[sid] = qc

    ctx_by_sample: dict[str, SampleContext] = {}
    for cpath in sample_context_paths:
        if not cpath.exists():
            raise FileNotFoundError(f"Sample context file not found: {cpath}")
        if not cpath.is_file():
            raise SchemaValidationError(f"Sample context path is not a regular file: {cpath}")
        try:
            raw_ctx = json.loads(
                cpath.read_text(encoding="utf-8-sig"),
                parse_constant=_reject_nonfinite_json_constant,
            )
            ctx = SampleContext.model_validate(raw_ctx)
        except (ValueError, ValidationError, OSError) as exc:
            raise SchemaValidationError(f"Invalid SampleContext JSON {cpath}: {exc}") from exc
        _assert_all_floats_finite(ctx.model_dump(mode="python"), source=cpath)
        ctx_by_sample[ctx.sample_id] = ctx

    manifest_rows: list[BatchManifestRow] = (
        _load_batch_manifest(batch_manifest_path, batch_id)
        if batch_manifest_path is not None
        else []
    )
    manifest_by_sid: dict[str, BatchManifestRow] = {r.sample_id: r for r in manifest_rows}
    ani_lookup = _load_ani_matrix(ani_matrix_path) if ani_matrix_path is not None else {}

    # Identify NTCs, missing/failed samples, and completeness
    ntc_sample_ids: set[str] = {r.sample_id for r in manifest_rows if r.is_negative_control} | {
        sid for sid, ctx in ctx_by_sample.items() if ctx.is_negative_control
    }

    missing_or_failed: list[str] = []
    failed_ntcs: list[str] = []
    completed_sids: set[str] = set()

    if manifest_rows:
        for row in manifest_rows:
            is_present = (
                row.sample_id in loaded_taxon_sids
                or row.sample_id in qc_by_sample
                or row.sample_id in calls_by_sample
            )
            if row.status != "COMPLETED" or not is_present:
                missing_or_failed.append(row.sample_id)
                if row.is_negative_control:
                    failed_ntcs.append(row.sample_id)
            else:
                completed_sids.add(row.sample_id)
        # Also include any extra loaded samples not in manifest
        completed_sids |= (loaded_taxon_sids | set(qc_by_sample)) - set(missing_or_failed)
    else:
        completed_sids = loaded_taxon_sids | set(qc_by_sample) | set(calls_by_sample)

    batch_incomplete = len(missing_or_failed) > 0
    if batch_incomplete and not allow_partial_batch:
        raise ValueError(
            f"Incomplete batch '{batch_id}': missing or failed samples {sorted(missing_or_failed)}. "
            "Pass --allow-partial-batch to proceed with incomplete-controls capping."
        )

    completed_ntcs = sorted(sid for sid in ntc_sample_ids if sid in completed_sids)
    controls_incomplete = bool(failed_ntcs) or (
        mode == RunMode.CLINICAL and len(completed_ntcs) == 0
    )

    # Ensure QCStatus and calls list exist for all completed samples
    for sid in sorted(completed_sids):
        if sid not in qc_by_sample:
            qc_by_sample[sid] = QCStatus(sample_id=sid)
        calls_by_sample.setdefault(sid, [])

    non_ntc_sids = sorted(sid for sid in completed_sids if sid not in ntc_sample_ids)

    # 1. R_NTC Ratio Gate
    ntc_rpm_max: dict[tuple[str, int | str], float] = defaultdict(float)
    ntc_asm_max: dict[tuple[str, int | str], int] = defaultdict(int)
    for ntc_sid in completed_ntcs:
        for call in calls_by_sample.get(ntc_sid, []):
            tkey = _taxon_key(call)
            if call.rpm_total_reads > ntc_rpm_max[tkey]:
                ntc_rpm_max[tkey] = call.rpm_total_reads
            if call.total_assembled_bp > ntc_asm_max[tkey]:
                ntc_asm_max[tkey] = call.total_assembled_bp

    for sid in non_ntc_sids:
        for call in calls_by_sample[sid]:
            if not completed_ntcs:
                call.batch_ntc_ratio = None
                continue
            tkey = _taxon_key(call)
            ntc_max = ntc_rpm_max.get(tkey, 0.0)
            if ntc_max > 0.0:
                r_ntc = call.rpm_total_reads / ntc_max
                if not math.isfinite(r_ntc):
                    r_ntc = _MAX_FINITE_RATIO
                call.batch_ntc_ratio = round(r_ntc, 6)
                if r_ntc < cfg.r_ntc_likely_kitome:
                    if call.quarantine_status in {
                        QuarantineStatus.CLEAN,
                        QuarantineStatus.POSSIBLE_KITOME,
                    }:
                        call.quarantine_status = QuarantineStatus.LIKELY_KITOME
                        call.confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                    _append_unique(call.warnings, "ntc_background_exceeded")
                    _append_unique(call.decision_trace, f"R_NTC_LIKELY_KITOME:{r_ntc:.3f}")
                elif r_ntc < cfg.r_ntc_threshold:
                    ntc_asm = ntc_asm_max.get(tkey, 0)
                    spec_class = _resolve_sample_specimen_class(
                        sid, call, ctx_by_sample, manifest_by_sid
                    )
                    if (
                        call.quarantine_status == QuarantineStatus.CLEAN
                        and spec_class == SpecimenClass.NON_STERILE
                        and call.total_assembled_bp >= cfg.ntc_asm_rescue_min_bp
                        and call.n_contigs >= cfg.ntc_asm_rescue_min_contigs
                        and call.total_reads_attributed >= cfg.ntc_asm_rescue_min_reads
                        and call.total_assembled_bp
                        >= cfg.ntc_asm_rescue_ratio * max(ntc_asm, cfg.ntc_asm_rescue_floor_bp)
                    ):
                        _append_unique(call.warnings, "ntc_trace_rescued_by_assembly")
                        _append_unique(
                            call.decision_trace,
                            f"R_NTC_POSSIBLE_KITOME_RESCUED_BY_ASSEMBLY:{r_ntc:.3f}",
                        )
                    else:
                        if call.quarantine_status == QuarantineStatus.CLEAN:
                            call.quarantine_status = QuarantineStatus.POSSIBLE_KITOME
                            if call.confidence_tier in {
                                ConfidenceTier.HIGH_CONFIDENCE,
                                ConfidenceTier.MODERATE_CONFIDENCE,
                            }:
                                call.confidence_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                        _append_unique(call.warnings, "ntc_background_possible_kitome")
                        _append_unique(call.decision_trace, f"R_NTC_POSSIBLE_KITOME:{r_ntc:.3f}")
            else:
                if call.rpm_total_reads > 0.0:
                    ratio_no_ntc = call.rpm_total_reads / 1e-9
                    if not math.isfinite(ratio_no_ntc):
                        ratio_no_ntc = _MAX_FINITE_RATIO
                    call.batch_ntc_ratio = round(ratio_no_ntc, 2)
                else:
                    call.batch_ntc_ratio = 0.0

    # 2. Pure-Python decontam Frequency Test (>= 3 NTCs & homogeneous matrix)
    if len(completed_ntcs) >= cfg.decontam_min_ntcs:
        spec_classes: set[SpecimenClass] = set()
        conc_by_sid: dict[str, float] = {}
        for sid in non_ntc_sids:
            ctx_s = ctx_by_sample.get(sid)
            mrow_s = manifest_by_sid.get(sid)
            sc = (
                ctx_s.specimen_class
                if ctx_s is not None
                else (mrow_s.specimen_class if mrow_s is not None else SpecimenClass.UNSPECIFIED)
            )
            if sc != SpecimenClass.UNSPECIFIED:
                spec_classes.add(sc)
            conc = (
                ctx_s.input_dna_rna_ng_ul
                if ctx_s is not None and ctx_s.input_dna_rna_ng_ul is not None
                else (mrow_s.input_dna_rna_ng_ul if mrow_s is not None else None)
            )
            if conc is not None and math.isfinite(conc) and conc > 0.0:
                conc_by_sid[sid] = conc

        homogeneous = len(spec_classes) <= 1
        if homogeneous and len(conc_by_sid) >= 4:
            candidate_keys: set[tuple[str, int | str]] = set(ntc_rpm_max.keys())
            rpm_by_sid_key: dict[tuple[str, tuple[str, int | str]], float] = defaultdict(float)
            for sid in non_ntc_sids:
                for call in calls_by_sample[sid]:
                    tkey = _taxon_key(call)
                    if math.isfinite(call.rpm_total_reads) and call.rpm_total_reads >= 0.0:
                        rpm_by_sid_key[(sid, tkey)] += call.rpm_total_reads

            for tkey in sorted(candidate_keys, key=lambda k: (k[0], str(k[1]))):
                x_vals: list[float] = []
                y_vals: list[float] = []
                for sid, conc in sorted(conc_by_sid.items()):
                    if not math.isfinite(conc) or conc <= 0.0:
                        continue
                    rpm = rpm_by_sid_key.get((sid, tkey), 0.0)
                    rpm_safe = rpm if math.isfinite(rpm) and rpm >= 0.0 else 0.0
                    x_vals.append(math.log10(1.0 / conc))
                    y_vals.append(math.log10(max(rpm_safe, 1e-6)))
                if len(x_vals) < 4:
                    continue
                r_val, p_val = _pearson_one_sided_p(x_vals, y_vals)
                if r_val > 0.0 and p_val < cfg.decontam_p_threshold:
                    for sid in non_ntc_sids:
                        for call in calls_by_sample[sid]:
                            if _taxon_key(call) != tkey:
                                continue
                            if call.quarantine_status in {
                                QuarantineStatus.CLEAN,
                                QuarantineStatus.POSSIBLE_KITOME,
                            }:
                                call.quarantine_status = QuarantineStatus.LIKELY_KITOME
                                call.confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                            _append_unique(call.warnings, "decontam_frequency_contaminant")
                            _append_unique(call.decision_trace, f"DECONTAM_FREQ_P:{p_val:.4e}")

    # 3. Raw-Read Index-Hopping Bleed + ANI Gate
    lane_of: dict[str, str] = {}
    i7_of: dict[str, str | None] = {}
    i5_of: dict[str, str | None] = {}
    for sid in completed_sids:
        mrow_l = manifest_by_sid.get(sid)
        ctx_l = ctx_by_sample.get(sid)
        lane = (
            (ctx_l.flowcell_lane if ctx_l and ctx_l.flowcell_lane else None)
            or (mrow_l.flowcell_lane if mrow_l and mrow_l.flowcell_lane else None)
            or "__DEFAULT_LANE__"
        )
        i7 = (ctx_l.i7_index if ctx_l and ctx_l.i7_index else None) or (
            mrow_l.i7_index if mrow_l and mrow_l.i7_index else None
        )
        i5 = (ctx_l.i5_index if ctx_l and ctx_l.i5_index else None) or (
            mrow_l.i5_index if mrow_l and mrow_l.i5_index else None
        )
        lane_of[sid] = lane
        i7_of[sid] = i7.strip() if i7 else None
        i5_of[sid] = i5.strip() if i5 else None

    calls_by_lane_taxon: dict[
        tuple[str, tuple[str, int | str]], list[tuple[str, TaxonSummaryCall]]
    ] = defaultdict(list)
    for sid in sorted(completed_sids):
        for call in calls_by_sample[sid]:
            calls_by_lane_taxon[(lane_of[sid], _taxon_key(call))].append((sid, call))

    for (_lane, _tkey), entries in calls_by_lane_taxon.items():
        if len(entries) < 2:
            continue
        for victim_sid, vc in entries:
            if victim_sid in ntc_sample_ids or vc.total_reads_attributed <= 0:
                continue
            donors = [
                (dsid, dc)
                for dsid, dc in entries
                if dsid != victim_sid
                and dc.total_reads_attributed > vc.total_reads_attributed
                and (
                    dc.total_reads_attributed >= cfg.hop_donor_min_reads
                    or dc.rpm_total_reads >= cfg.hop_donor_min_rpm
                )
            ]
            if not donors:
                continue
            donors.sort(key=lambda item: (-item[1].total_reads_attributed, item[0]))
            for donor_sid, dc in donors:
                b_raw = vc.total_reads_attributed / dc.total_reads_attributed
                if not math.isfinite(b_raw):
                    b_raw = _MAX_FINITE_RATIO
                shared_arm = (
                    i7_of[victim_sid] is not None and i7_of[victim_sid] == i7_of[donor_sid]
                ) or (i5_of[victim_sid] is not None and i5_of[victim_sid] == i5_of[donor_sid])
                theta_hop = cfg.hop_combinatorial_ceiling if shared_arm else cfg.hop_udi_ceiling

                ani_pct = ani_lookup.get((vc.taxid, donor_sid, victim_sid))
                if ani_pct is None:
                    ani_pct = ani_lookup.get((None, donor_sid, victim_sid))

                is_unassembled_victim = (
                    vc.n_contigs == 0 or vc.assembly_status == "unassembled_read_rescue"
                )
                assembled_hop = (
                    ani_pct is not None and ani_pct >= cfg.hop_ani_min and b_raw <= theta_hop
                )
                unassembled_shared_arm_hop = (
                    ani_pct is None
                    and shared_arm
                    and is_unassembled_victim
                    and b_raw <= cfg.hop_combinatorial_ceiling
                )
                if assembled_hop or unassembled_shared_arm_hop:
                    if vc.quarantine_status in {
                        QuarantineStatus.CLEAN,
                        QuarantineStatus.POSSIBLE_KITOME,
                    }:
                        vc.quarantine_status = QuarantineStatus.INDEX_HOP_SUSPECT
                        vc.confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                        vc.donor_sample_id = donor_sid
                        vc.batch_lane_max_ratio = round(b_raw, 6)
                    _append_unique(vc.warnings, "suspected_index_hopping_bleed")
                    if shared_arm:
                        _append_unique(vc.warnings, f"shared_index_arm_with_donor:{donor_sid}")
                    if unassembled_shared_arm_hop:
                        _append_unique(vc.warnings, "unassembled_shared_arm_hop")
                    ani_str = f"{ani_pct:.2f}" if ani_pct is not None else "NA"
                    _append_unique(
                        vc.decision_trace,
                        f"INDEX_HOP_BLEED:donor={donor_sid}:b_raw={b_raw:.6f}:ani={ani_str}",
                    )
                    break

    # 4. Controls-Incomplete Cap & Cohort COI/Sex QC Propagation
    coi_mismatches: list[str] = []
    sex_discordances: list[str] = []
    for sid in sorted(completed_sids):
        qc = qc_by_sample[sid]
        if controls_incomplete:
            _append_unique(qc.qc_flags, "BATCH_CONTROLS_INCOMPLETE")
            qc.can_certify_negative = False
        # Re-run model validator to sync QC flag aliases
        qc = QCStatus.model_validate(
            qc.model_dump(exclude={"ribo_depletion_qc_status", "called_sex"})
        )
        qc_by_sample[sid] = qc

        if any(
            f in {"HOST_COI_MISMATCH", "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION"}
            for f in qc.qc_flags
        ):
            coi_mismatches.append(sid)
        if any(f in {"SEX_DISCORDANCE", "SEX_MISMATCH_ALERT"} for f in qc.qc_flags):
            sex_discordances.append(sid)

        for call in calls_by_sample[sid]:
            if controls_incomplete:
                _append_unique(call.decision_trace, "BATCH_CONTROLS_INCOMPLETE")
                if (
                    mode == RunMode.CLINICAL
                    and call.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
                ):
                    call.confidence_tier = ConfidenceTier.MODERATE_CONFIDENCE
                    _append_unique(
                        call.decision_trace, "CLINICAL_HIGH_CAPPED_BY_CONTROLS_INCOMPLETE"
                    )

    quarantined_counts: dict[str, int] = defaultdict(int)
    all_calls: list[TaxonSummaryCall] = []
    all_qcs: list[QCStatus] = []
    for sid in sorted(completed_sids):
        all_qcs.append(qc_by_sample[sid])
        for call in calls_by_sample[sid]:
            all_calls.append(call)
            if call.quarantine_status != QuarantineStatus.CLEAN:
                quarantined_counts[call.quarantine_status.value] += 1

    summary: dict[str, Any] = {
        "batch_id": batch_id,
        "mode": mode.value,
        "batch_incomplete": batch_incomplete,
        "controls_incomplete": controls_incomplete,
        "n_samples_expected": len(manifest_rows) if manifest_rows else len(completed_sids),
        "n_samples_completed": len(completed_sids),
        "n_ntcs": len(completed_ntcs),
        "missing_or_failed_samples": sorted(missing_or_failed),
        "coi_mismatches": coi_mismatches,
        "sex_discordances": sex_discordances,
        "quarantined_counts": dict(sorted(quarantined_counts.items())),
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "batch_qc_summary.json").write_text(
            json.dumps(
                _sanitize_json_value(summary),
                indent=2,
                sort_keys=False,
                allow_nan=False,
            )
            + "\n",
            encoding="utf-8",
        )
        for sid in sorted(completed_sids):
            env = dict(envelopes_by_sample.get(sid) or {})
            calls_key = str(env.pop("_calls_key", "calls"))
            if not env:
                env = {
                    "sample_id": sid,
                    "status": "ok" if calls_by_sample[sid] else "no_calls",
                    "n_contigs": sum(c.n_contigs for c in calls_by_sample[sid]),
                }
            else:
                env.setdefault("sample_id", sid)
            env[calls_key] = [c.model_dump(mode="json") for c in calls_by_sample[sid]]
            (out_dir / f"{sid}.taxon_summary.json").write_text(
                json.dumps(
                    _sanitize_json_value(env),
                    indent=2,
                    sort_keys=False,
                    allow_nan=False,
                )
                + "\n",
                encoding="utf-8",
            )
            (out_dir / f"{sid}.host_qc.json").write_text(
                json.dumps(
                    _sanitize_json_value(qc_by_sample[sid].model_dump(mode="json")),
                    indent=2,
                    sort_keys=False,
                    allow_nan=False,
                )
                + "\n",
                encoding="utf-8",
            )

    return (all_calls, all_qcs, summary)


__all__ = ["run_batch_qc"]
