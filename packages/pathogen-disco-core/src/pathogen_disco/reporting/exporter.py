"""Organism-level HTML/JSON/TSV report and provenance exporter (M4)."""

from __future__ import annotations

import csv
import html
import json
import math
import re
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import polars as pl
from polars.exceptions import PolarsError
from pydantic import ValidationError

from pathogen_disco import __version__
from pathogen_disco.schemas.config import InputType, RunMode, SampleContext, SpecimenClass
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    EMPTY_RUN_STATUS,
    EMPTY_STATUS_ALIASES,
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    TaxonSummaryCall,
    normalize_empty_status,
)

ORGANISM_SUMMARY_COLS: tuple[str, ...] = (
    "sample_id",
    "taxid",
    "unresolved_taxid_key",
    "taxid_resolution_status",
    "scientific_name",
    "rank",
    "kingdom_group",
    "ictv_binomial",
    "confidence_tier",
    "quarantine_status",
    "contamination_status",
    "call_tier",
    "final_confidence",
    "status",
    "reported_as_pathogen",
    "evidence_basis",
    "assembly_status",
    "n_contigs",
    "total_assembled_bp",
    "max_contig_len_bp",
    "unassembled_verified_reads",
    "total_reads_attributed",
    "read_pairs",
    "rpm_total_reads",
    "tpm_nonhost_sum",
    "estimated_genome_breadth_pct",
    "n_distinct_orfs",
    "hallmark_domains",
    "amr_genes",
    "clinical_context_flag",
    "wildlife_novelty_flag",
    "donor_sample_id",
    "batch_ntc_ratio",
    "batch_lane_max_ratio",
    "flags",
    "decision_trace",
)

COHORT_SUMMARY_COLS: tuple[str, ...] = (
    "sample_id",
    "batch_id",
    "mode",
    "input_type",
    "specimen_class",
    "is_negative_control",
    "status",
    "n_contigs",
    "n_clean_calls",
    "n_pathogen_calls",
    "n_tier1_alerts",
    "n_quarantined_calls",
    "coi_status",
    "host_coi_top_name",
    "host_coi_fraction",
    "host_coi_concordant",
    "called_sex",
    "sex_concordant",
    "ribo_depletion_status",
    "ribo_depletion_qc_status",
    "can_certify_negative",
    "qc_flags",
    "batch_incomplete",
)

_CONFIDENCE_ORDER: dict[ConfidenceTier, int] = {
    ConfidenceTier.HIGH_CONFIDENCE: 0,
    ConfidenceTier.MODERATE_CONFIDENCE: 1,
    ConfidenceTier.LOW_CONFIDENCE_CANDIDATE: 2,
    ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND: 3,
}

_ACTIONABLE_KINGDOM_ORDER: tuple[tuple[KingdomGroup, str], ...] = (
    (KingdomGroup.VIRUSES, "Viruses"),
    (KingdomGroup.BACTERIA, "Bacteria"),
    (KingdomGroup.FUNGI, "Fungi"),
    (KingdomGroup.EUK_PARASITE, "Eukaryotic Parasites"),
    (KingdomGroup.ARCHAEA, "Archaea"),
)


def _ensure_file(path: Path, label: str) -> None:
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")


def _infer_sample_id_from_path(path: Path) -> str | None:
    name = path.name
    for suffix in (
        ".taxon_summary.json",
        ".taxon_summary.parquet",
        ".taxon_summary.tsv",
        ".taxon.json",
        ".host_qc.json",
        ".qc.json",
        ".sample_context.json",
        ".ctx.json",
        ".sample_report.json",
    ):
        if name.endswith(suffix) and len(name) > len(suffix):
            return name[: -len(suffix)]
    return None


def _parse_json_file(path: Path, label: str) -> Any:
    _ensure_file(path, label)
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SchemaValidationError(f"Failed parsing {label} JSON {path}: {exc}") from exc


def _parse_list_cell(val: Any) -> list[Any]:
    if val is None:
        return []
    if isinstance(val, list):
        return list(val)
    if isinstance(val, tuple):
        return list(val)
    if isinstance(val, str):
        stripped = val.strip()
        if stripped == "" or stripped.upper() == "NA":
            return []
        if stripped.startswith("["):
            try:
                loaded = json.loads(stripped)
                if isinstance(loaded, list):
                    return loaded
            except json.JSONDecodeError:
                pass
        return [tok.strip() for tok in stripped.split(";") if tok.strip()]
    return [val]


def _parse_optional_dict_cell(val: Any) -> dict[str, Any] | None:
    if val is None:
        return None
    if isinstance(val, dict):
        return dict(val)
    if isinstance(val, str):
        stripped = val.strip()
        if stripped == "" or stripped.upper() == "NA":
            return None
        if stripped.startswith("{"):
            try:
                loaded = json.loads(stripped)
                if isinstance(loaded, dict):
                    return loaded
            except json.JSONDecodeError:
                return None
    return None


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


def _sanitize_sample_filename_stem(sample_id: str) -> str:
    cleaned = sample_id.replace("\x00", "_")
    cleaned = re.sub(r"[\\/]+", "_", cleaned)
    while ".." in cleaned:
        cleaned = cleaned.replace("..", "_")
    cleaned = re.sub(r"[^A-Za-z0-9._-]", "_", cleaned)
    cleaned = cleaned.strip("._")
    if cleaned in {"", ".", ".."}:
        return "UNKNOWN_SAMPLE"
    return cleaned


def _resolve_safe_output_path(out_dir: Path, filename: str) -> Path:
    resolved_root = out_dir.resolve()
    candidate = out_dir / filename
    resolved_candidate = candidate.resolve()
    if not resolved_candidate.is_relative_to(resolved_root) or resolved_candidate == resolved_root:
        raise SchemaValidationError(
            f"Unsafe output path {resolved_candidate} escapes output directory {resolved_root}"
        )
    return candidate


def _parse_optional_bool(val: Any, default: bool = False) -> bool:
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, int):
        return bool(val)
    if isinstance(val, float):
        return bool(val) if math.isfinite(val) else default
    if isinstance(val, str):
        cleaned = val.strip().lower()
        if cleaned in {"true", "1", "yes", "y"}:
            return True
        if cleaned in {"false", "0", "no", "n", "", "na", "none", "null"}:
            return False
    return default


def _parse_optional_int(val: Any) -> int | None:
    if val is None:
        return None
    if isinstance(val, bool):
        raise SchemaValidationError(f"Expected integer, got bool: {val!r}")
    if isinstance(val, int):
        return val
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        return int(val)
    if isinstance(val, str):
        cleaned = val.strip()
        if cleaned == "" or cleaned.upper() in {"NA", "NONE", "NULL", "NAN", "INF", "-INF", "+INF"}:
            return None
        return int(cleaned)
    return int(val)


def _parse_optional_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        fval = float(val)
        return fval if math.isfinite(fval) else None
    if isinstance(val, str):
        cleaned = val.strip()
        if cleaned == "" or cleaned.upper() in {"NA", "NONE", "NULL"}:
            return None
        try:
            fval = float(cleaned)
        except ValueError as exc:
            raise SchemaValidationError(f"Invalid float value: {val!r}") from exc
        return fval if math.isfinite(fval) else None
    fval = float(val)
    return fval if math.isfinite(fval) else None


def _read_tabular_rows(path: Path, label: str) -> list[dict[str, Any]]:
    _ensure_file(path, label)
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        try:
            df = pl.read_parquet(path)
        except (PolarsError, OSError, ValueError) as exc:
            raise SchemaValidationError(f"Failed reading {label} Parquet {path}: {exc}") from exc
        return df.to_dicts()
    if suffix in {".tsv", ".txt", ".csv"}:
        delimiter = "," if suffix == ".csv" else "\t"
        try:
            with path.open("r", encoding="utf-8", errors="replace") as handle:
                lines = handle.read().splitlines()
        except OSError as exc:
            raise SchemaValidationError(
                f"Failed reading {label} tabular file {path}: {exc}"
            ) from exc
        non_empty = [ln for ln in lines if ln.strip() != ""]
        if not non_empty:
            return []
        reader = csv.DictReader(non_empty, delimiter=delimiter)
        if not reader.fieldnames:
            return []
        expected_len = len(reader.fieldnames)
        rows: list[dict[str, Any]] = []
        for idx, row in enumerate(reader, start=2):
            if None in row or len(row) != expected_len:
                raise SchemaValidationError(
                    f"Ragged row in {label} tabular file {path} at line {idx}"
                )
            rows.append(dict(row))
        return rows
    raise SchemaValidationError(f"Unsupported file extension for {label}: {path}")


def _normalize_taxon_row_for_model(raw: dict[str, Any]) -> dict[str, Any]:
    row = dict(raw)
    na_like = {"", "na", "none", "null"}
    for list_key in (
        "hallmark_domains",
        "amr_genes",
        "eve_risk_flags",
        "qc_flags",
        "decision_trace",
        "warnings",
        "competing_taxa",
    ):
        if list_key in row:
            row[list_key] = _parse_list_cell(row[list_key])
    if "warnings" not in row and "flags" in row:
        row["warnings"] = _parse_list_cell(row["flags"])
    for opt_str_key in (
        "unresolved_taxid_key",
        "ictv_binomial",
        "clinical_context_flag",
        "wildlife_novelty_flag",
        "donor_sample_id",
    ):
        if isinstance(row.get(opt_str_key), str) and row[opt_str_key].strip().lower() in na_like:
            row[opt_str_key] = None
    for default_str_key in (
        "taxid_resolution_status",
        "quarantine_status",
        "contamination_status",
        "assembly_status",
    ):
        val = row.get(default_str_key)
        if val is None or (isinstance(val, str) and val.strip().lower() in na_like):
            row.pop(default_str_key, None)
    for bool_key in (
        "is_univec_vector_artifact",
        "is_spikein_artifact",
        "is_split_daughter",
        "is_tier1_alert",
    ):
        if bool_key in row:
            row[bool_key] = _parse_optional_bool(row[bool_key])
    for default_int_key in (
        "n_contigs",
        "total_assembled_bp",
        "max_contig_len_bp",
        "unassembled_verified_reads",
        "total_reads_attributed",
        "n_distinct_orfs",
    ):
        if default_int_key in row:
            parsed_int = _parse_optional_int(row[default_int_key])
            if parsed_int is None:
                row.pop(default_int_key, None)
            else:
                row[default_int_key] = parsed_int
    if "rpm_total_reads" in row:
        parsed_rpm = _parse_optional_float(row["rpm_total_reads"])
        if parsed_rpm is None:
            row.pop("rpm_total_reads", None)
        else:
            row["rpm_total_reads"] = parsed_rpm
    for opt_float_key in (
        "tpm_nonhost_sum",
        "estimated_genome_breadth_pct",
        "batch_ntc_ratio",
        "batch_lane_max_ratio",
    ):
        if opt_float_key in row:
            row[opt_float_key] = _parse_optional_float(row[opt_float_key])
    if "distinct_kmer_positions" in row:
        row["distinct_kmer_positions"] = _parse_optional_int(row["distinct_kmer_positions"])
    if "taxid" in row:
        row["taxid"] = _parse_optional_int(row["taxid"])
    return row


def _normalize_contig_row_for_model(raw: dict[str, Any]) -> dict[str, Any]:
    row = dict(raw)
    for list_key in (
        "eve_risk_flags",
        "cdd_domains",
        "amr_genes",
        "decision_trace",
        "warnings",
        "competing_taxa",
    ):
        if list_key in row:
            row[list_key] = _parse_list_cell(row[list_key])
    if "warnings" not in row and "flags" in row:
        row["warnings"] = _parse_list_cell(row["flags"])
    for dict_key in ("nt_support_summary", "nr_support_summary"):
        if dict_key in row:
            row[dict_key] = _parse_optional_dict_cell(row[dict_key])
    for opt_str_key in ("split_parent_contig_id", "ictv_binomial", "vernacular_alias"):
        if row.get(opt_str_key) in ("", "NA", "None", "null"):
            row[opt_str_key] = None
    for bool_key in (
        "is_chimeric_suspect",
        "is_rrna_or_its_locus",
        "is_conserved_housekeeping",
        "is_univec_vector_artifact",
        "is_db_contaminant_or_host_repeat",
        "is_spikein_artifact",
        "amr_suppressed_vector",
    ):
        if bool_key in row:
            row[bool_key] = _parse_optional_bool(row[bool_key])
    for opt_float_key in ("tpm_nonhost", "mean_depth", "host_autosomal_median_depth"):
        if opt_float_key in row:
            row[opt_float_key] = _parse_optional_float(row[opt_float_key])
    if "read_dispersion_kmer_bins" in row:
        row["read_dispersion_kmer_bins"] = _parse_optional_int(row["read_dispersion_kmer_bins"])
    if "final_taxid" in row and row["final_taxid"] in ("", "NA", "None", "null"):
        row["final_taxid"] = None
    return row


def _load_taxon_summaries(
    paths: Sequence[Path],
) -> tuple[list[TaxonSummaryCall], dict[str, str], dict[str, int]]:
    calls: list[TaxonSummaryCall] = []
    explicit_status_by_sample: dict[str, str] = {}
    explicit_n_contigs_by_sample: dict[str, int] = {}

    for path in paths:
        _ensure_file(path, "taxon_summary")
        if path.suffix.lower() == ".json":
            payload = _parse_json_file(path, "taxon_summary")
            if isinstance(payload, list):
                items = payload
            elif isinstance(payload, dict):
                sid_hint = payload.get("sample_id") or _infer_sample_id_from_path(path)
                if isinstance(sid_hint, str) and sid_hint:
                    raw_status = payload.get("status")
                    if isinstance(raw_status, str) and raw_status.strip():
                        explicit_status_by_sample[sid_hint] = normalize_empty_status(
                            raw_status.strip()
                        )
                    if "n_contigs" in payload and payload["n_contigs"] is not None:
                        raw_n_contigs = payload["n_contigs"]
                        if isinstance(raw_n_contigs, bool):
                            raise SchemaValidationError(
                                f"Invalid boolean n_contigs in {path}: {raw_n_contigs!r}"
                            )
                        try:
                            n_contigs_val = int(raw_n_contigs)
                        except (TypeError, ValueError) as exc:
                            raise SchemaValidationError(
                                f"Invalid integer n_contigs in {path}: {raw_n_contigs!r}"
                            ) from exc
                        if n_contigs_val < 0:
                            raise SchemaValidationError(
                                f"Negative n_contigs in {path}: {raw_n_contigs!r}"
                            )
                        explicit_n_contigs_by_sample[sid_hint] = n_contigs_val

                extracted: list[Any] = []
                found_list_key = False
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
                            raise SchemaValidationError(
                                f"Expected list for '{key}' in {path}, got {type(val).__name__}"
                            )
                        extracted.extend(val)
                        found_list_key = True
                if found_list_key:
                    items = extracted
                elif "scientific_name" in payload and "sample_id" in payload:
                    items = [payload]
                else:
                    raise SchemaValidationError(
                        f"Unrecognized taxon_summary JSON structure in {path}"
                    )
            else:
                raise SchemaValidationError(
                    f"Expected list or dict in taxon_summary JSON {path}, got {type(payload).__name__}"
                )
        else:
            items = _read_tabular_rows(path, "taxon_summary")

        for item in items:
            if not isinstance(item, dict):
                raise SchemaValidationError(
                    f"Expected object row in taxon_summary {path}, got {type(item).__name__}"
                )
            try:
                calls.append(TaxonSummaryCall.model_validate(_normalize_taxon_row_for_model(item)))
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(f"Invalid TaxonSummaryCall in {path}: {exc}") from exc

    return calls, explicit_status_by_sample, explicit_n_contigs_by_sample


def _load_contig_decisions(paths: Sequence[Path]) -> list[ContigDecisionRecord]:
    records: list[ContigDecisionRecord] = []
    for path in paths:
        _ensure_file(path, "contig_decision")
        if path.suffix.lower() == ".json":
            payload = _parse_json_file(path, "contig_decision")
            if isinstance(payload, list):
                items = payload
            elif isinstance(payload, dict):
                extracted: list[Any] = []
                found = False
                for key in ("contig_decisions", "contigs", "records", "calls", "results"):
                    if key in payload:
                        val = payload[key]
                        if not isinstance(val, list):
                            raise SchemaValidationError(f"Expected list for '{key}' in {path}")
                        extracted.extend(val)
                        found = True
                        break
                if found:
                    items = extracted
                elif "contig_id" in payload and "sample_id" in payload:
                    items = [payload]
                else:
                    raise SchemaValidationError(
                        f"Unrecognized contig_decision JSON structure in {path}"
                    )
            else:
                raise SchemaValidationError(f"Expected list or dict in contig_decision JSON {path}")
        else:
            items = _read_tabular_rows(path, "contig_decision")

        for item in items:
            if not isinstance(item, dict):
                raise SchemaValidationError(f"Expected object row in contig_decision {path}")
            try:
                records.append(
                    ContigDecisionRecord.model_validate(_normalize_contig_row_for_model(item))
                )
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(
                    f"Invalid ContigDecisionRecord in {path}: {exc}"
                ) from exc
    return records


def _load_qc_statuses(paths: Sequence[Path]) -> list[QCStatus]:
    statuses: list[QCStatus] = []
    for path in paths:
        _ensure_file(path, "qc_status")
        if path.suffix.lower() == ".json":
            payload = _parse_json_file(path, "qc_status")
            if isinstance(payload, list):
                items = payload
            elif isinstance(payload, dict):
                if "qc_statuses" in payload and isinstance(payload["qc_statuses"], list):
                    items = payload["qc_statuses"]
                elif "qc_status" in payload and isinstance(payload["qc_status"], dict):
                    items = [payload["qc_status"]]
                else:
                    items = [payload]
            else:
                raise SchemaValidationError(f"Expected list or dict in qc_status JSON {path}")
        else:
            items = _read_tabular_rows(path, "qc_status")

        inferred_sid = _infer_sample_id_from_path(path)
        for item in items:
            if not isinstance(item, dict):
                raise SchemaValidationError(f"Invalid QCStatus row in {path}")
            normalized = dict(item)
            if "qc_flags" in normalized:
                normalized["qc_flags"] = _parse_list_cell(normalized["qc_flags"])
            if normalized.get("sample_id") in (None, "") and inferred_sid:
                normalized["sample_id"] = inferred_sid
            try:
                statuses.append(QCStatus.model_validate(normalized))
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(f"Invalid QCStatus in {path}: {exc}") from exc
    return statuses


def _load_sample_contexts(paths: Sequence[Path]) -> list[SampleContext]:
    contexts: list[SampleContext] = []
    for path in paths:
        _ensure_file(path, "sample_context")
        if path.suffix.lower() == ".json":
            payload = _parse_json_file(path, "sample_context")
            if isinstance(payload, list):
                items = payload
            elif isinstance(payload, dict):
                if "sample_contexts" in payload and isinstance(payload["sample_contexts"], list):
                    items = payload["sample_contexts"]
                else:
                    items = [payload]
            else:
                raise SchemaValidationError(f"Expected list or dict in sample_context JSON {path}")
        else:
            items = _read_tabular_rows(path, "sample_context")

        for item in items:
            if not isinstance(item, dict):
                raise SchemaValidationError(f"Invalid SampleContext row in {path}")
            try:
                contexts.append(SampleContext.model_validate(item))
            except (ValidationError, ValueError) as exc:
                raise SchemaValidationError(f"Invalid SampleContext in {path}: {exc}") from exc
    return contexts


def _load_or_synthesize_provenance(
    provenance_path: Path | None,
    contexts: Sequence[SampleContext],
) -> ProvenanceBundle:
    if provenance_path is not None:
        payload = _parse_json_file(provenance_path, "provenance")
        if not isinstance(payload, dict):
            raise SchemaValidationError(f"Expected dict in provenance JSON {provenance_path}")
        try:
            return ProvenanceBundle.model_validate(payload)
        except (ValidationError, ValueError) as exc:
            raise SchemaValidationError(
                f"Invalid ProvenanceBundle in {provenance_path}: {exc}"
            ) from exc

    first_ctx = contexts[0] if contexts else None
    return ProvenanceBundle(
        schema_version="2.0",
        manifest_id=None,
        manifest_sha256="0" * 64,
        resolved_manifest={},
        override_reasons=[],
        preflight_passed=None,
        mode=first_ctx.mode if first_ctx is not None else RunMode.CLINICAL,
        input_type=first_ctx.input_type if first_ctx is not None else InputType.RNA,
        specimen_class=first_ctx.specimen_class
        if first_ctx is not None
        else SpecimenClass.UNSPECIFIED,
        batch_incomplete=False,
        container_digests={},
        tool_versions={"pathogen-disco-core": __version__},
        git_commit=None,
        created_utc=datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
    )


def _dedup_ordered(items: Sequence[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _canonical_taxon_key(call: TaxonSummaryCall) -> tuple[str, str]:
    if call.taxid is not None:
        return ("TAXID", str(call.taxid))
    unresolved = call.unresolved_taxid_key or (
        f"{call.taxid_resolution_status.value.upper()}:{call.scientific_name}"
    )
    return ("UNRESOLVED", unresolved)


def _merge_taxon_calls(group: Sequence[TaxonSummaryCall]) -> TaxonSummaryCall:
    if len(group) == 1:
        return group[0]

    ordered = sorted(
        group,
        key=lambda c: (
            0 if c.quarantine_status == QuarantineStatus.CLEAN else 1,
            _CONFIDENCE_ORDER.get(c.confidence_tier, 99),
            -c.total_reads_attributed,
            c.quarantine_status.value,
        ),
    )
    best = ordered[0]
    chosen_quarantine = best.quarantine_status

    tpm_vals = [
        c.tpm_nonhost_sum
        for c in group
        if c.tpm_nonhost_sum is not None and math.isfinite(c.tpm_nonhost_sum)
    ]
    breadth_vals = [
        c.estimated_genome_breadth_pct
        for c in group
        if c.estimated_genome_breadth_pct is not None
        and math.isfinite(c.estimated_genome_breadth_pct)
    ]
    kmer_vals = [c.distinct_kmer_positions for c in group if c.distinct_kmer_positions is not None]
    ntc_vals = [
        c.batch_ntc_ratio
        for c in group
        if c.batch_ntc_ratio is not None and math.isfinite(c.batch_ntc_ratio)
    ]
    lane_vals = [
        c.batch_lane_max_ratio
        for c in group
        if c.batch_lane_max_ratio is not None and math.isfinite(c.batch_lane_max_ratio)
    ]

    hallmarks = _dedup_ordered([d for c in group for d in c.hallmark_domains])
    amrs = _dedup_ordered([g for c in group for g in c.amr_genes])
    eves = _dedup_ordered([f for c in group for f in c.eve_risk_flags])
    qcs = _dedup_ordered([f for c in group for f in c.qc_flags])
    traces = _dedup_ordered([t for c in group for t in c.decision_trace])
    warns = _dedup_ordered([w for c in group for w in c.warnings])

    seen_competing: dict[int, Any] = {}
    for c in group:
        for comp in c.competing_taxa:
            if comp.taxid not in seen_competing:
                seen_competing[comp.taxid] = comp

    return TaxonSummaryCall(
        sample_id=best.sample_id,
        taxid=best.taxid,
        unresolved_taxid_key=best.unresolved_taxid_key,
        taxid_resolution_status=best.taxid_resolution_status,
        scientific_name=best.scientific_name,
        rank=best.rank,
        kingdom_group=best.kingdom_group,
        ictv_binomial=next((c.ictv_binomial for c in group if c.ictv_binomial), None),
        confidence_tier=best.confidence_tier,
        quarantine_status=chosen_quarantine,
        evidence_basis=best.evidence_basis,
        assembly_status=best.assembly_status,
        n_contigs=sum(c.n_contigs for c in group),
        total_assembled_bp=sum(c.total_assembled_bp for c in group),
        max_contig_len_bp=max(c.max_contig_len_bp for c in group),
        unassembled_verified_reads=sum(c.unassembled_verified_reads for c in group),
        distinct_kmer_positions=max(kmer_vals) if kmer_vals else None,
        total_reads_attributed=sum(c.total_reads_attributed for c in group),
        rpm_total_reads=sum(c.rpm_total_reads for c in group),
        tpm_nonhost_sum=sum(tpm_vals) if tpm_vals else None,
        estimated_genome_breadth_pct=max(breadth_vals) if breadth_vals else None,
        n_distinct_orfs=max(c.n_distinct_orfs for c in group),
        hallmark_domains=hallmarks,
        amr_genes=amrs,
        clinical_context_flag=next(
            (c.clinical_context_flag for c in group if c.clinical_context_flag), None
        ),
        wildlife_novelty_flag=next(
            (c.wildlife_novelty_flag for c in group if c.wildlife_novelty_flag), None
        ),
        donor_sample_id=next((c.donor_sample_id for c in group if c.donor_sample_id), None),
        batch_ntc_ratio=max(ntc_vals) if ntc_vals else None,
        batch_lane_max_ratio=max(lane_vals) if lane_vals else None,
        is_univec_vector_artifact=any(c.is_univec_vector_artifact for c in group),
        is_spikein_artifact=any(c.is_spikein_artifact for c in group),
        is_split_daughter=any(c.is_split_daughter for c in group),
        is_tier1_alert=any(c.is_tier1_alert for c in group),
        eve_risk_flags=eves,
        qc_flags=qcs,
        competing_taxa=list(seen_competing.values()),
        decision_trace=traces,
        warnings=warns,
    )


def _sort_calls(calls: Sequence[TaxonSummaryCall]) -> list[TaxonSummaryCall]:
    return sorted(
        calls,
        key=lambda c: (
            0 if c.reported_as_pathogen else 1,
            _CONFIDENCE_ORDER.get(c.confidence_tier, 99),
            -(
                c.tpm_nonhost_sum
                if c.tpm_nonhost_sum is not None and math.isfinite(c.tpm_nonhost_sum)
                else -1.0
            ),
            -c.total_reads_attributed,
            c.scientific_name.lower(),
            c.taxid if c.taxid is not None else -1,
        ),
    )


def _aggregate_calls_for_sample(calls: Sequence[TaxonSummaryCall]) -> list[TaxonSummaryCall]:
    buckets: dict[tuple[str, tuple[str, str], bool], list[TaxonSummaryCall]] = {}
    for call in calls:
        is_clean = call.quarantine_status == QuarantineStatus.CLEAN
        key = (call.sample_id, _canonical_taxon_key(call), is_clean)
        buckets.setdefault(key, []).append(call)
    merged = [_merge_taxon_calls(group) for group in buckets.values()]
    return _sort_calls(merged)


def _is_tier1_alert(call: TaxonSummaryCall) -> bool:
    return call.quarantine_status == QuarantineStatus.CLEAN and (
        call.is_tier1_alert or call.call_tier == "TRACE_ALERT_REVIEW"
    )


def _is_commensal_or_background(call: TaxonSummaryCall) -> bool:
    if call.quarantine_status != QuarantineStatus.CLEAN:
        return False
    if _is_tier1_alert(call):
        return False
    if call.clinical_context_flag == "COMMENSAL_FLORA":
        return True
    if call.kingdom_group in {
        KingdomGroup.HOST_METAZOA,
        KingdomGroup.OTHER_EUK,
        KingdomGroup.UNCLASSIFIED,
    }:
        return True
    return not call.reported_as_pathogen


def _esc(val: object) -> str:
    return html.escape("" if val is None else str(val), quote=True)


def _format_taxid_cell(call: TaxonSummaryCall) -> str:
    if call.taxid is not None:
        return _esc(call.taxid)
    return _esc(call.unresolved_taxid_key or "UNRESOLVED")


def _format_num(val: float | None, digits: int = 2) -> str:
    if val is None or not math.isfinite(val):
        return "-"
    return f"{val:.{digits}f}"


def _render_call_rows(
    calls: Sequence[TaxonSummaryCall], *, include_quarantine_cols: bool = False
) -> str:
    rows_html: list[str] = []
    for call in calls:
        evidence = (
            call.evidence_basis.value
            if isinstance(call.evidence_basis, EvidenceBasis)
            else str(call.evidence_basis)
        )
        flags_text = "; ".join(call.flags) if call.flags else "-"
        amr_text = "; ".join(call.amr_genes) if call.amr_genes else "-"
        domain_text = "; ".join(call.hallmark_domains) if call.hallmark_domains else "-"
        extra_cols = ""
        if include_quarantine_cols:
            extra_cols = (
                f"<td>{_esc(call.quarantine_status.value)}</td>"
                f"<td>{_esc(call.donor_sample_id or '-')}</td>"
                f"<td>{_esc(_format_num(call.batch_ntc_ratio))}</td>"
            )
        rows_html.append(
            "<tr>"
            f"<td><strong>{_esc(call.scientific_name)}</strong>"
            + (
                f'<br><span class="muted">ICTV: {_esc(call.ictv_binomial)}</span>'
                if call.ictv_binomial
                else ""
            )
            + "</td>"
            f"<td>{_format_taxid_cell(call)}</td>"
            f"<td>{_esc(call.rank)}</td>"
            f"<td>{_esc(call.kingdom_group.value)}</td>"
            f'<td><span class="badge">{_esc(call.call_tier)}</span></td>'
            f"<td>{_esc(call.confidence_tier.value)}</td>"
            f"{extra_cols}"
            f"<td>{_esc(evidence)}</td>"
            f"<td>{_esc(call.n_contigs)}</td>"
            f"<td>{_esc(call.total_assembled_bp)}</td>"
            f"<td>{_esc(call.total_reads_attributed)}</td>"
            f"<td>{_esc(_format_num(call.rpm_total_reads))}</td>"
            f"<td>{_esc(_format_num(call.tpm_nonhost_sum))}</td>"
            f"<td>{_esc(domain_text)}</td>"
            f"<td>{_esc(amr_text)}</td>"
            f"<td>{_esc(flags_text)}</td>"
            "</tr>"
        )
    return "\n".join(rows_html)


def _render_table(
    calls: Sequence[TaxonSummaryCall], *, include_quarantine_cols: bool = False
) -> str:
    extra_headers = ""
    if include_quarantine_cols:
        extra_headers = "<th>Quarantine Status</th><th>Donor Sample</th><th>NTC Ratio</th>"
    return (
        "<table>"
        "<thead><tr>"
        "<th>Organism</th><th>TaxID / Key</th><th>Rank</th><th>Kingdom</th>"
        f"<th>Call Tier</th><th>Confidence Tier</th>{extra_headers}"
        "<th>Evidence</th><th>Contigs</th><th>Assembled bp</th>"
        "<th>Reads</th><th>RPM</th><th>TPM</th>"
        "<th>Domains</th><th>AMR</th><th>Flags</th>"
        "</tr></thead>"
        f"<tbody>{_render_call_rows(calls, include_quarantine_cols=include_quarantine_cols)}</tbody>"
        "</table>"
    )


def _render_sample_html(
    *,
    sample_id: str,
    status: str,
    n_contigs: int,
    clean_calls: Sequence[TaxonSummaryCall],
    quarantined_calls: Sequence[TaxonSummaryCall],
    qc: QCStatus,
    ctx: SampleContext | None,
    provenance: ProvenanceBundle,
) -> str:
    tier1_alerts = [c for c in clean_calls if _is_tier1_alert(c)]
    actionable = [
        c for c in clean_calls if not _is_tier1_alert(c) and not _is_commensal_or_background(c)
    ]
    commensals_bg = [c for c in clean_calls if _is_commensal_or_background(c)]

    show_invalidity_banner = not qc.can_certify_negative
    banner_css = ""
    banner_html = ""
    if show_invalidity_banner:
        banner_css = (
            ".invalidity-banner { background-color: #fef2f2; border: 2px solid #dc2626; "
            "color: #7f1d1d; padding: 14px 16px; border-radius: 6px; margin: 16px 0; }"
        )
        causes = list(qc.qc_flags)
        if qc.ribo_depletion_status == "FAIL" and "RIBO_DEPLETION_FAILURE" not in causes:
            causes.append("RIBO_DEPLETION_FAILURE")
        if provenance.batch_incomplete and "BATCH_CONTROLS_INCOMPLETE" not in causes:
            causes.append("BATCH_CONTROLS_INCOMPLETE")
        cause_str = ", ".join(causes) if causes else qc.ribo_depletion_qc_status
        banner_html = (
            '<div class="invalidity-banner" role="alert">'
            "<strong>Negative-Result Invalidity Banner:</strong> "
            "Cannot certify negative result for this sample due to QC/control failure(s): "
            f"<span>{_esc(cause_str)}</span>."
            "</div>"
        )

    tier1_section = ""
    if tier1_alerts:
        tier1_section = (
            '<section class="section alert-box">'
            "<h2>Tier-1 High-Consequence Alert Review</h2>"
            "<p>Low-abundance verified read-only trace alerts requiring immediate clinical/biosecurity review.</p>"
            f"{_render_table(tier1_alerts)}"
            "</section>"
        )

    kingdom_blocks: list[str] = []
    if not actionable:
        kingdom_blocks.append(
            '<p class="empty-note">No pathogens detected above actionable reporting thresholds.</p>'
        )
    else:
        for kgroup, klabel in _ACTIONABLE_KINGDOM_ORDER:
            kcalls = [c for c in actionable if c.kingdom_group == kgroup]
            if not kcalls:
                continue
            kingdom_blocks.append(f"<h3>{_esc(klabel)} ({len(kcalls)})</h3>{_render_table(kcalls)}")
        remaining_actionable = [
            c
            for c in actionable
            if c.kingdom_group not in {kg for kg, _ in _ACTIONABLE_KINGDOM_ORDER}
        ]
        if remaining_actionable:
            kingdom_blocks.append(
                f"<h3>Other Actionable Taxa ({len(remaining_actionable)})</h3>"
                f"{_render_table(remaining_actionable)}"
            )

    commensals_section = (
        '<p class="empty-note">No commensal, low-confidence, or host background calls recorded.</p>'
        if not commensals_bg
        else _render_table(commensals_bg)
    )

    quarantine_drawer_body = (
        '<p class="empty-note">No quarantined artifact or contamination calls recorded.</p>'
        if not quarantined_calls
        else _render_table(quarantined_calls, include_quarantine_cols=True)
    )

    mode_label = ctx.mode.value if ctx is not None else provenance.mode.value
    input_label = ctx.input_type.value if ctx is not None else provenance.input_type.value
    specimen_label = (
        ctx.specimen_class.value if ctx is not None else provenance.specimen_class.value
    )
    batch_label = ctx.batch_id if ctx is not None else "-"
    declared_host = (
        ctx.declared_host_name
        if ctx is not None and ctx.declared_host_name
        else (str(ctx.declared_host_taxid) if ctx is not None and ctx.declared_host_taxid else "-")
    )
    qc_flags_str = ", ".join(qc.qc_flags) if qc.qc_flags else "None"
    cert_status_text = (
        "Valid (QC and batch controls passed)"
        if qc.can_certify_negative
        else "Withheld (see alert banner above)"
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Pathogen-Disco Report — {_esc(sample_id)}</title>
  <style>
    body {{
      font-family: Arial, Helvetica, sans-serif;
      background-color: #ffffff;
      color: #111827;
      margin: 24px;
      line-height: 1.5;
      font-size: 14px;
    }}
    h1, h2, h3 {{
      color: #111827;
      margin-top: 20px;
      margin-bottom: 8px;
    }}
    h1 {{
      font-size: 22px;
      border-bottom: 2px solid #e5e7eb;
      padding-bottom: 8px;
    }}
    h2 {{
      font-size: 17px;
      border-bottom: 1px solid #e5e7eb;
      padding-bottom: 4px;
    }}
    h3 {{
      font-size: 15px;
    }}
    .meta-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
      gap: 10px;
      background-color: #f9fafb;
      border: 1px solid #e5e7eb;
      border-radius: 6px;
      padding: 12px 16px;
      margin-bottom: 16px;
    }}
    .meta-item strong {{
      display: block;
      font-size: 11px;
      text-transform: uppercase;
      color: #4b5563;
    }}
    .section {{
      margin-top: 20px;
    }}
    .alert-box {{
      background-color: #fffbeb;
      border: 1px solid #f59e0b;
      border-radius: 6px;
      padding: 12px 16px;
    }}
    {banner_css}
    table {{
      width: 100%;
      border-collapse: collapse;
      margin-top: 8px;
      margin-bottom: 16px;
      font-size: 13px;
    }}
    th, td {{
      border: 1px solid #e5e7eb;
      padding: 6px 8px;
      text-align: left;
      vertical-align: top;
    }}
    th {{
      background-color: #f3f4f6;
      color: #111827;
      font-weight: bold;
    }}
    .badge {{
      display: inline-block;
      background-color: #f3f4f6;
      border: 1px solid #d1d5db;
      border-radius: 4px;
      padding: 1px 6px;
      font-size: 12px;
    }}
    .muted {{
      color: #4b5563;
      font-size: 12px;
    }}
    .empty-note {{
      color: #4b5563;
      font-style: italic;
    }}
    details.audit-drawer {{
      margin-top: 24px;
      border: 1px solid #d1d5db;
      border-radius: 6px;
      background-color: #f9fafb;
      padding: 10px 14px;
    }}
    details.audit-drawer summary {{
      cursor: pointer;
      font-weight: bold;
      color: #111827;
    }}
    footer {{
      margin-top: 28px;
      padding-top: 12px;
      border-top: 1px solid #e5e7eb;
      color: #4b5563;
      font-size: 12px;
    }}
  </style>
</head>
<body>
  <h1>Pathogen-Disco Sample Report: {_esc(sample_id)}</h1>
  <div class="meta-grid">
    <div class="meta-item"><strong>Sample / Batch</strong>{_esc(sample_id)} / {_esc(batch_label)}</div>
    <div class="meta-item"><strong>Mode / Input / Specimen</strong>{_esc(mode_label)} / {_esc(input_label)} / {_esc(specimen_label)}</div>
    <div class="meta-item"><strong>Run Status / Contigs</strong>{_esc(status)} ({_esc(n_contigs)} contigs)</div>
    <div class="meta-item"><strong>Declared Host</strong>{_esc(declared_host)}</div>
    <div class="meta-item"><strong>Host COI Check</strong>{_esc(qc.coi_status)} — {_esc(qc.host_coi_top_name or "-")} ({_esc(_format_num(qc.host_coi_fraction))})</div>
    <div class="meta-item"><strong>Genetic Sex</strong>{_esc(qc.called_sex)} (concordant: {_esc(qc.sex_concordant)})</div>
    <div class="meta-item"><strong>Ribo-Depletion QC</strong>{_esc(qc.ribo_depletion_qc_status)} ({_esc(_format_num(qc.rrna_total_pct))}% rRNA)</div>
    <div class="meta-item"><strong>Negative Certification</strong>{_esc(cert_status_text)}</div>
    <div class="meta-item"><strong>QC Flags</strong>{_esc(qc_flags_str)}</div>
  </div>
  {banner_html}
  {tier1_section}
  <section class="section">
    <h2>Actionable Pathogens by Kingdom</h2>
    {"".join(kingdom_blocks)}
  </section>
  <section class="section">
    <h2>Commensals, Low-Confidence Candidates &amp; Background</h2>
    {commensals_section}
  </section>
  <details class="audit-drawer">
    <summary>Quarantine &amp; Artifact Audit Drawer ({_esc(len(quarantined_calls))} quarantined calls)</summary>
    <p class="muted">Segregated vector/spike-in, kitome, index-hop, EVE, host-bleed, repeat, and chimeric calls.</p>
    {quarantine_drawer_body}
  </details>
  <footer>
    <strong>Provenance:</strong> Schema v{_esc(provenance.schema_version)} |
    Manifest: {_esc(provenance.manifest_id or "default")} ({_esc(provenance.manifest_sha256[:12])}...) |
    Batch Incomplete: {_esc(provenance.batch_incomplete)} |
    Created UTC: {_esc(provenance.created_utc)}
  </footer>
</body>
</html>
"""


def _format_tsv_value(val: Any) -> Any:
    if val is None:
        return ""
    if isinstance(val, float) and not math.isfinite(val):
        return ""
    return val


def _write_tsv(path: Path, columns: Sequence[str], rows: Sequence[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(columns),
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({col: _format_tsv_value(row.get(col)) for col in columns})


def _finite_float_or_empty(val: float | None) -> float | str:
    if val is None or not math.isfinite(val):
        return ""
    return val


def _call_to_organism_row(call: TaxonSummaryCall) -> dict[str, Any]:
    return {
        "sample_id": call.sample_id,
        "taxid": "" if call.taxid is None else call.taxid,
        "unresolved_taxid_key": call.unresolved_taxid_key or "",
        "taxid_resolution_status": call.taxid_resolution_status.value,
        "scientific_name": call.scientific_name,
        "rank": call.rank,
        "kingdom_group": call.kingdom_group.value,
        "ictv_binomial": call.ictv_binomial or "",
        "confidence_tier": call.confidence_tier.value,
        "quarantine_status": call.quarantine_status.value,
        "contamination_status": call.contamination_status,
        "call_tier": call.call_tier,
        "final_confidence": call.final_confidence,
        "status": call.status,
        "reported_as_pathogen": str(call.reported_as_pathogen).lower(),
        "evidence_basis": call.evidence_basis.value,
        "assembly_status": call.assembly_status,
        "n_contigs": call.n_contigs,
        "total_assembled_bp": call.total_assembled_bp,
        "max_contig_len_bp": call.max_contig_len_bp,
        "unassembled_verified_reads": call.unassembled_verified_reads,
        "total_reads_attributed": call.total_reads_attributed,
        "read_pairs": call.read_pairs,
        "rpm_total_reads": _finite_float_or_empty(call.rpm_total_reads),
        "tpm_nonhost_sum": _finite_float_or_empty(call.tpm_nonhost_sum),
        "estimated_genome_breadth_pct": _finite_float_or_empty(call.estimated_genome_breadth_pct),
        "n_distinct_orfs": call.n_distinct_orfs,
        "hallmark_domains": ";".join(call.hallmark_domains),
        "amr_genes": ";".join(call.amr_genes),
        "clinical_context_flag": call.clinical_context_flag or "",
        "wildlife_novelty_flag": call.wildlife_novelty_flag or "",
        "donor_sample_id": call.donor_sample_id or "",
        "batch_ntc_ratio": _finite_float_or_empty(call.batch_ntc_ratio),
        "batch_lane_max_ratio": _finite_float_or_empty(call.batch_lane_max_ratio),
        "flags": ";".join(call.flags),
        "decision_trace": ";".join(call.decision_trace),
    }


def run_report(
    taxon_summary_paths: Sequence[Path] = (),
    contig_decision_paths: Sequence[Path] = (),
    qc_status_paths: Sequence[Path] = (),
    sample_context_paths: Sequence[Path] = (),
    provenance_path: Path | None = None,
    out_dir: Path = Path("report_out"),
) -> dict[str, Path]:
    """Export minimalist light-mode Arial HTML, JSON, TSV, and provenance (M4)."""
    taxon_calls, explicit_status, explicit_n_contigs = _load_taxon_summaries(taxon_summary_paths)
    contig_decisions = _load_contig_decisions(contig_decision_paths)
    qc_statuses = _load_qc_statuses(qc_status_paths)
    sample_contexts = _load_sample_contexts(sample_context_paths)
    provenance = _load_or_synthesize_provenance(provenance_path, sample_contexts)

    qc_by_sample: dict[str, QCStatus] = {}
    unassigned_qc: list[QCStatus] = []
    for qc in qc_statuses:
        if qc.sample_id:
            qc_by_sample[qc.sample_id] = qc
        else:
            unassigned_qc.append(qc)

    ctx_by_sample: dict[str, SampleContext] = {c.sample_id: c for c in sample_contexts}

    sample_ids_set: set[str] = set()
    sample_ids_set.update(c.sample_id for c in taxon_calls)
    sample_ids_set.update(d.sample_id for d in contig_decisions)
    sample_ids_set.update(qc_by_sample.keys())
    sample_ids_set.update(ctx_by_sample.keys())
    sample_ids_set.update(explicit_status.keys())
    sample_ids_set.update(explicit_n_contigs.keys())

    if not sample_ids_set:
        sample_ids_set.add("UNKNOWN_SAMPLE")

    ordered_samples = sorted(sample_ids_set)
    if len(ordered_samples) == 1 and unassigned_qc and ordered_samples[0] not in qc_by_sample:
        only_qc = unassigned_qc[0].model_copy(update={"sample_id": ordered_samples[0]})
        qc_by_sample[ordered_samples[0]] = only_qc

    out_dir.mkdir(parents=True, exist_ok=True)
    prov_out_path = _resolve_safe_output_path(out_dir, "provenance.json")
    prov_dump = _sanitize_json_value(provenance.model_dump(mode="json"))
    prov_out_path.write_text(
        json.dumps(prov_dump, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    organism_rows: list[dict[str, Any]] = []
    cohort_rows: list[dict[str, Any]] = []
    artifacts: dict[str, Path] = {"provenance_json": prov_out_path}
    used_safe_stems: set[str] = set()

    for idx, sid in enumerate(ordered_samples):
        raw_sample_calls = [c for c in taxon_calls if c.sample_id == sid]
        merged_calls = _aggregate_calls_for_sample(raw_sample_calls)
        clean_calls = [c for c in merged_calls if c.quarantine_status == QuarantineStatus.CLEAN]
        quarantined_calls = [
            c for c in merged_calls if c.quarantine_status != QuarantineStatus.CLEAN
        ]
        sample_contigs = [d for d in contig_decisions if d.sample_id == sid]
        qc = qc_by_sample.get(sid) or QCStatus(sample_id=sid)
        ctx = ctx_by_sample.get(sid)

        if sample_contigs:
            n_contigs = len(sample_contigs)
        elif merged_calls:
            n_contigs = max(sum(c.n_contigs for c in merged_calls), explicit_n_contigs.get(sid, 0))
        else:
            n_contigs = explicit_n_contigs.get(sid, 0)

        if (n_contigs == 0 and not merged_calls) or (
            sid in explicit_status
            and explicit_status[sid] in EMPTY_STATUS_ALIASES
            and not merged_calls
        ):
            status = EMPTY_RUN_STATUS
        else:
            status = "COMPLETED"

        kingdom_summary: dict[str, int] = {}
        for c in merged_calls:
            kg = c.kingdom_group.value
            kingdom_summary[kg] = kingdom_summary.get(kg, 0) + 1

        report_payload: dict[str, Any] = _sanitize_json_value(
            {
                "schema_version": "2.0",
                "sample_id": sid,
                "status": status,
                "n_contigs": n_contigs,
                "calls": [c.model_dump(mode="json") for c in clean_calls],
                "quarantined_calls": [c.model_dump(mode="json") for c in quarantined_calls],
                "qc_status": qc.model_dump(mode="json"),
                "sample_context": ctx.model_dump(mode="json") if ctx is not None else None,
                "contig_decisions": [d.model_dump(mode="json") for d in sample_contigs],
                "kingdom_summary": kingdom_summary,
                "provenance": provenance.model_dump(mode="json"),
            }
        )

        html_text = _render_sample_html(
            sample_id=sid,
            status=status,
            n_contigs=n_contigs,
            clean_calls=clean_calls,
            quarantined_calls=quarantined_calls,
            qc=qc,
            ctx=ctx,
            provenance=provenance,
        )

        base_stem = _sanitize_sample_filename_stem(sid)
        safe_stem = base_stem
        suffix = 1
        while safe_stem in used_safe_stems:
            safe_stem = f"{base_stem}_{suffix}"
            suffix += 1
        used_safe_stems.add(safe_stem)

        sample_json_path = _resolve_safe_output_path(out_dir, f"{safe_stem}.sample_report.json")
        sample_html_path = _resolve_safe_output_path(out_dir, f"{safe_stem}.sample_report.html")
        sample_json_text = json.dumps(report_payload, indent=2, allow_nan=False) + "\n"
        sample_json_path.write_text(sample_json_text, encoding="utf-8")
        sample_html_path.write_text(html_text, encoding="utf-8")
        artifacts[f"{sid}_json"] = sample_json_path
        artifacts[f"{sid}_html"] = sample_html_path

        if idx == 0:
            primary_json_path = _resolve_safe_output_path(out_dir, "sample_report.json")
            primary_html_path = _resolve_safe_output_path(out_dir, "sample_report.html")
            primary_json_path.write_text(sample_json_text, encoding="utf-8")
            primary_html_path.write_text(html_text, encoding="utf-8")
            artifacts["sample_report_json"] = primary_json_path
            artifacts["sample_report_html"] = primary_html_path

        for call in merged_calls:
            organism_rows.append(_call_to_organism_row(call))

        cohort_rows.append(
            {
                "sample_id": sid,
                "batch_id": ctx.batch_id if ctx is not None else "",
                "mode": ctx.mode.value if ctx is not None else provenance.mode.value,
                "input_type": ctx.input_type.value
                if ctx is not None
                else provenance.input_type.value,
                "specimen_class": (
                    ctx.specimen_class.value if ctx is not None else provenance.specimen_class.value
                ),
                "is_negative_control": (
                    str(ctx.is_negative_control).lower() if ctx is not None else "false"
                ),
                "status": status,
                "n_contigs": n_contigs,
                "n_clean_calls": len(clean_calls),
                "n_pathogen_calls": sum(1 for c in clean_calls if c.reported_as_pathogen),
                "n_tier1_alerts": sum(1 for c in clean_calls if _is_tier1_alert(c)),
                "n_quarantined_calls": len(quarantined_calls),
                "coi_status": qc.coi_status,
                "host_coi_top_name": qc.host_coi_top_name or "",
                "host_coi_fraction": _finite_float_or_empty(qc.host_coi_fraction),
                "host_coi_concordant": (
                    "" if qc.host_coi_concordant is None else str(qc.host_coi_concordant).lower()
                ),
                "called_sex": qc.called_sex,
                "sex_concordant": (
                    "" if qc.sex_concordant is None else str(qc.sex_concordant).lower()
                ),
                "ribo_depletion_status": qc.ribo_depletion_status,
                "ribo_depletion_qc_status": qc.ribo_depletion_qc_status,
                "can_certify_negative": str(qc.can_certify_negative).lower(),
                "qc_flags": ";".join(qc.qc_flags),
                "batch_incomplete": str(provenance.batch_incomplete).lower(),
            }
        )

    org_tsv_path = out_dir / "organism_summary.tsv"
    cohort_tsv_path = out_dir / "cohort_summary.tsv"
    _write_tsv(org_tsv_path, ORGANISM_SUMMARY_COLS, organism_rows)
    _write_tsv(cohort_tsv_path, COHORT_SUMMARY_COLS, cohort_rows)
    artifacts["organism_summary_tsv"] = org_tsv_path
    artifacts["cohort_summary_tsv"] = cohort_tsv_path
    return artifacts


__all__ = ["COHORT_SUMMARY_COLS", "ORGANISM_SUMMARY_COLS", "run_report"]
