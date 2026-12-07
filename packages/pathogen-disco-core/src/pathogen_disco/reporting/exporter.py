"""Organism-level HTML/JSON/TSV report and provenance exporter (M4)."""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import polars as pl
from polars.exceptions import PolarsError
from pydantic import ValidationError

from pathogen_disco import __version__
from pathogen_disco.reporting.templates.html_builder import render_cohort_html, render_sample_html
from pathogen_disco.schemas.config import InputType, RunMode, SampleContext, SpecimenClass
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    EMPTY_RUN_STATUS,
    EMPTY_STATUS_ALIASES,
    ConfidenceTier,
    ContigDecisionRecord,
    ContigDecisionsMode,
    EvidenceBasis,
    KingdomGroup,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    SampleReport,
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
    "subgenus",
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
    "max_contig_coverage_breadth_pct",
    "n_distinct_orfs",
    "hallmark_domains",
    "total_unique_domains",
    "amr_genes",
    "top_reference_accession",
    "top_reference_title",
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
    "flowcell_lane",
    "i7_index",
    "i5_index",
    "input_dna_rna_ng_ul",
    "raw_read_pairs",
    "nonhost_read_pairs",
    "effective_nonrrna_read_pairs",
    "rrna_total_pct",
    "human_handler_reads_rpm",
    "n_viral_calls",
    "n_unassembled_rescued",
    "controls_incomplete",
    "sample_report_html",
    "sample_report_json",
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

_QUARANTINED_FEATURED_CAP: int = 200
_ALWAYS_FEATURED_PER_TAXON_CAP: int = 25
_HTML_MAX_TOTAL_CONTIGS: int = 620
_HTML_ACTIONABLE_CALL_TIERS: frozenset[str] = frozenset(
    {
        "CONFIRMED_PATHOGEN",
        "PROBABLE_PATHOGEN",
        "CURATED_PATHOGEN",
        "TRACE_ALERT_REVIEW",
        "CONFIRMED_VIRAL_DETECTION",
        "PROBABLE_VIRAL_CANDIDATE",
        "DIVERGENT_VIRAL_CANDIDATE",
        "PROBABLE_UNASSEMBLED",
    }
)
_HTML_NON_ACTIONABLE_TIERS: frozenset[str] = frozenset(
    {
        "HOST_BACKGROUND",
        "BACKGROUND_EUKARYOTE",
        "UNCLASSIFIED_BACKGROUND",
        "COMMENSAL_BACKGROUND",
        "DETECTED_ORGANISM",
        "LOW_CONFIDENCE_CANDIDATE",
        "LOW_CONFIDENCE_READ_CANDIDATE",
        "SPLIT_LOW_CONFIDENCE",
    }
)
_TAXON_REPORT_EXCLUDE: set[str] = {"read_pairs", "donor_sample", "flags"}
_CONTIG_REPORT_EXCLUDE: set[str] = {
    "contamination_status",
    "final_assignment",
    "is_chimeric",
    "is_rrna_marker",
    "flags",
}


def _ensure_file(path: Path, label: str) -> None:
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")


def _infer_sample_id_from_path(path: Path) -> str | None:
    name = path.name
    for suffix in (
        ".taxon_summary.json",
        ".taxon_summary.parquet",
        ".taxon_summary.tsv.gz",
        ".taxon_summary.tsv",
        ".contig_calls.parquet",
        ".contig_calls.tsv.gz",
        ".contig_calls.tsv",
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
        return json.loads(path.read_text(encoding="utf-8-sig"))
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


def _unquote_rfc4180_tsv_cell(val: str) -> str:
    if len(val) >= 2 and val[0] == '"' and val[-1] == '"':
        inner = val[1:-1]
        if re.fullmatch(r'(?:[^"]|"")*', inner):
            return inner.replace('""', '"')
    return val


def _read_tabular_rows(path: Path, label: str) -> list[dict[str, Any]]:
    _ensure_file(path, label)
    suffixes = [s.lower() for s in path.suffixes]
    is_gzipped = len(suffixes) >= 2 and suffixes[-1] == ".gz"
    inner_suffix = suffixes[-2] if is_gzipped else (suffixes[-1] if suffixes else "")
    if not is_gzipped and inner_suffix == ".parquet":
        try:
            df = pl.read_parquet(path)
        except (PolarsError, OSError, ValueError) as exc:
            raise SchemaValidationError(f"Failed reading {label} Parquet {path}: {exc}") from exc
        return df.to_dicts()
    if inner_suffix in {".tsv", ".txt", ".csv"}:
        delimiter = "," if inner_suffix == ".csv" else "\t"
        csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
        try:
            if is_gzipped:
                with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
                    lines = handle.read().splitlines()
            else:
                with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
                    lines = handle.read().splitlines()
        except (OSError, EOFError) as exc:
            raise SchemaValidationError(
                f"Failed reading {label} tabular file {path}: {exc}"
            ) from exc
        non_empty = [ln for ln in lines if ln.strip() != ""]
        if not non_empty:
            return []
        try:
            reader = (
                csv.DictReader(non_empty, delimiter=delimiter, quoting=csv.QUOTE_NONE)
                if delimiter == "\t"
                else csv.DictReader(non_empty, delimiter=delimiter)
            )
            if not reader.fieldnames:
                return []
            if delimiter == "\t":
                reader.fieldnames = [
                    _unquote_rfc4180_tsv_cell(col) if isinstance(col, str) else col
                    for col in reader.fieldnames
                ]
            expected_len = len(reader.fieldnames)
            rows: list[dict[str, Any]] = []
            for idx, row in enumerate(reader, start=2):
                if None in row or len(row) != expected_len:
                    raise SchemaValidationError(
                        f"Ragged row in {label} tabular file {path} at line {idx}"
                    )
                if delimiter == "\t":
                    rows.append(
                        {
                            k: (_unquote_rfc4180_tsv_cell(v) if isinstance(v, str) else v)
                            for k, v in row.items()
                        }
                    )
                else:
                    rows.append(dict(row))
            return rows
        except csv.Error as exc:
            raise SchemaValidationError(
                f"CSV/TSV parse failure in {label} tabular file {path}: {exc}"
            ) from exc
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
        "subgenus",
        "ictv_binomial",
        "top_reference_accession",
        "top_reference_title",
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
        "mode",
        "specimen_class",
    ):
        val = row.get(default_str_key)
        if val is None or (isinstance(val, str) and val.strip().lower() in na_like):
            row.pop(default_str_key, None)
    for bool_key in (
        "is_univec_vector_artifact",
        "is_spikein_artifact",
        "is_split_daughter",
        "is_tier1_alert",
        "is_curated_pathogen",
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
        "total_unique_domains",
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
        "max_contig_coverage_breadth_pct",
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
    na_like = {"", "na", "none", "null"}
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
    for opt_str_key in (
        "split_parent_contig_id",
        "ictv_binomial",
        "subgenus",
        "vernacular_alias",
        "top_reference_accession",
        "top_reference_title",
    ):
        val = row.get(opt_str_key)
        if isinstance(val, str) and val.strip().lower() in na_like:
            row[opt_str_key] = None
    for default_str_key in (
        "taxid_resolution_status",
        "quarantine_status",
        "contamination_status",
        "mode",
        "specimen_class",
    ):
        val = row.get(default_str_key)
        if val is None or (isinstance(val, str) and val.strip().lower() in na_like):
            row.pop(default_str_key, None)
    for bool_key in (
        "is_chimeric_suspect",
        "is_rrna_or_its_locus",
        "is_conserved_housekeeping",
        "is_univec_vector_artifact",
        "is_db_contaminant_or_host_repeat",
        "is_spikein_artifact",
        "amr_suppressed_vector",
        "is_curated_pathogen",
        "is_tier1_alert",
    ):
        if bool_key in row:
            row[bool_key] = _parse_optional_bool(row[bool_key])
    for opt_float_key in ("tpm_nonhost", "mean_depth", "host_autosomal_median_depth"):
        if opt_float_key in row:
            row[opt_float_key] = _parse_optional_float(row[opt_float_key])
    if "coverage_breadth_pct" in row:
        parsed_breadth = _parse_optional_float(row["coverage_breadth_pct"])
        if parsed_breadth is None:
            row.pop("coverage_breadth_pct", None)
        else:
            row["coverage_breadth_pct"] = parsed_breadth
    if "read_dispersion_kmer_bins" in row:
        row["read_dispersion_kmer_bins"] = _parse_optional_int(row["read_dispersion_kmer_bins"])
    if "final_taxid" in row:
        row["final_taxid"] = _parse_optional_int(row["final_taxid"])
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
        c.max_contig_coverage_breadth_pct
        for c in group
        if c.max_contig_coverage_breadth_pct is not None
        and math.isfinite(c.max_contig_coverage_breadth_pct)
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
        subgenus=next((c.subgenus for c in group if c.subgenus), None),
        kingdom_group=best.kingdom_group,
        ictv_binomial=next((c.ictv_binomial for c in group if c.ictv_binomial), None),
        confidence_tier=best.confidence_tier,
        quarantine_status=chosen_quarantine,
        evidence_basis=best.evidence_basis,
        assembly_status=best.assembly_status,
        mode=best.mode,
        specimen_class=best.specimen_class,
        is_curated_pathogen=any(c.is_curated_pathogen for c in group),
        n_contigs=sum(c.n_contigs for c in group),
        total_assembled_bp=sum(c.total_assembled_bp for c in group),
        max_contig_len_bp=max(c.max_contig_len_bp for c in group),
        unassembled_verified_reads=sum(c.unassembled_verified_reads for c in group),
        distinct_kmer_positions=max(kmer_vals) if kmer_vals else None,
        total_reads_attributed=sum(c.total_reads_attributed for c in group),
        rpm_total_reads=sum(c.rpm_total_reads for c in group),
        tpm_nonhost_sum=sum(tpm_vals) if tpm_vals else None,
        max_contig_coverage_breadth_pct=max(breadth_vals) if breadth_vals else None,
        n_distinct_orfs=max(c.n_distinct_orfs for c in group),
        hallmark_domains=hallmarks,
        total_unique_domains=max([c.total_unique_domains for c in group] + [len(hallmarks)]),
        amr_genes=amrs,
        top_reference_accession=next(
            (c.top_reference_accession for c in group if c.top_reference_accession), None
        ),
        top_reference_title=next(
            (c.top_reference_title for c in group if c.top_reference_title), None
        ),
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
    if call.call_tier in {
        "HOST_BACKGROUND",
        "BACKGROUND_EUKARYOTE",
        "UNCLASSIFIED_BACKGROUND",
        "COMMENSAL_BACKGROUND",
        "DETECTED_ORGANISM",
        "LOW_CONFIDENCE_CANDIDATE",
        "LOW_CONFIDENCE_READ_CANDIDATE",
        "SPLIT_LOW_CONFIDENCE",
    }:
        return True
    if call.clinical_context_flag == "COMMENSAL_FLORA":
        return True
    if call.kingdom_group in {
        KingdomGroup.HOST_METAZOA,
        KingdomGroup.OTHER_EUK,
        KingdomGroup.UNCLASSIFIED,
    }:
        return True
    return not call.reported_as_pathogen


def _load_or_synthesize_batch_qc(
    batch_qc_path: Path | None,
    *,
    ordered_samples: Sequence[str],
    ctx_by_sample: dict[str, SampleContext],
    qc_by_sample: dict[str, QCStatus],
    merged_calls_by_sample: dict[str, list[TaxonSummaryCall]],
    provenance: ProvenanceBundle,
) -> dict[str, Any]:
    if batch_qc_path is not None:
        payload = _parse_json_file(batch_qc_path, "batch_qc_summary")
        if not isinstance(payload, dict) or "batch_id" not in payload or "mode" not in payload:
            raise SchemaValidationError(
                f"Invalid batch_qc_summary.json structure in {batch_qc_path}: expected dict with batch_id and mode"
            )
        return dict(payload)

    batch_ids = [ctx_by_sample[s].batch_id for s in ordered_samples if s in ctx_by_sample]
    batch_id = batch_ids[0] if batch_ids else "batch_001"
    mode_val = (
        ctx_by_sample[ordered_samples[0]].mode.value
        if ordered_samples and ordered_samples[0] in ctx_by_sample
        else provenance.mode.value
    )
    n_ntcs = sum(
        1 for s in ordered_samples if s in ctx_by_sample and ctx_by_sample[s].is_negative_control
    )
    coi_mm: list[str] = []
    sex_mm: list[str] = []
    q_counts: dict[str, int] = {}
    controls_incomplete = False
    for s in ordered_samples:
        qc = qc_by_sample.get(s)
        if qc is not None:
            if any(
                f in {"HOST_COI_MISMATCH", "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION"}
                for f in qc.qc_flags
            ):
                coi_mm.append(s)
            if any(f in {"SEX_DISCORDANCE", "SEX_MISMATCH_ALERT"} for f in qc.qc_flags):
                sex_mm.append(s)
            if "BATCH_CONTROLS_INCOMPLETE" in qc.qc_flags:
                controls_incomplete = True
        for c in merged_calls_by_sample.get(s, ()):
            if c.quarantine_status != QuarantineStatus.CLEAN:
                q_counts[c.quarantine_status.value] = q_counts.get(c.quarantine_status.value, 0) + 1

    return {
        "batch_id": batch_id,
        "mode": mode_val,
        "batch_incomplete": provenance.batch_incomplete,
        "controls_incomplete": controls_incomplete,
        "n_samples_expected": len(ordered_samples),
        "n_samples_completed": len(ordered_samples),
        "n_ntcs": n_ntcs,
        "missing_or_failed_samples": [],
        "coi_mismatches": coi_mm,
        "sex_discordances": sex_mm,
        "quarantined_counts": dict(sorted(q_counts.items())),
    }


def _heatmap_status_code(call: TaxonSummaryCall) -> int:
    if call.quarantine_status == QuarantineStatus.CLEAN:
        if (
            call.assembly_status == "unassembled_read_rescue"
            or call.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
        ):
            return 1
        if call.assembly_status == "mixed":
            return 2
        return 0
    if call.quarantine_status in {
        QuarantineStatus.LIKELY_KITOME,
        QuarantineStatus.POSSIBLE_KITOME,
        QuarantineStatus.CLONAL_STACK_ARTIFACT,
    }:
        return 3
    if call.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT:
        return 4
    return 5


def _shared_index_arm(v_ctx: SampleContext | None, d_ctx: SampleContext | None) -> str:
    if v_ctx is None or d_ctx is None:
        return "-"
    same_i7 = bool(v_ctx.i7_index and d_ctx.i7_index and v_ctx.i7_index == d_ctx.i7_index)
    same_i5 = bool(v_ctx.i5_index and d_ctx.i5_index and v_ctx.i5_index == d_ctx.i5_index)
    if same_i7 and same_i5:
        return "i7+i5"
    if same_i7:
        return "i7"
    if same_i5:
        return "i5"
    if v_ctx.flowcell_lane and d_ctx.flowcell_lane and v_ctx.flowcell_lane == d_ctx.flowcell_lane:
        return "same_lane"
    return "-"


def _build_cohort_dashboard_inputs(
    *,
    ordered_samples: Sequence[str],
    sample_records: Sequence[dict[str, Any]],
    merged_calls_by_sample: dict[str, list[TaxonSummaryCall]],
    ctx_by_sample: dict[str, SampleContext],
) -> tuple[list[dict[str, Any]], list[list[Any]], dict[str, Any]]:
    sample_idx_map = {sid: idx for idx, sid in enumerate(ordered_samples)}
    taxon_stats: dict[str, dict[str, Any]] = {}
    calls_by_tkey_sample: dict[tuple[str, str], list[TaxonSummaryCall]] = {}

    for sid in ordered_samples:
        ctx = ctx_by_sample.get(sid)
        is_ntc = bool(ctx.is_negative_control) if ctx is not None else False
        for call in merged_calls_by_sample.get(sid, ()):
            if (
                call.evidence_basis == EvidenceBasis.READ_ONLY_KMER
                and call.quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
            ):
                continue
            is_kitome_or_hop = call.quarantine_status in {
                QuarantineStatus.INDEX_HOP_SUSPECT,
                QuarantineStatus.LIKELY_KITOME,
                QuarantineStatus.POSSIBLE_KITOME,
                QuarantineStatus.CLONAL_STACK_ARTIFACT,
            }
            is_priority = (
                call.kingdom_group == KingdomGroup.VIRUSES
                or call.is_tier1_alert
                or _is_tier1_alert(call)
                or call.is_curated_pathogen
                or call.reported_as_pathogen
                or call.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
            )
            if not (is_priority or is_kitome_or_hop or is_ntc):
                continue

            tkey = (
                f"T:{call.taxid}"
                if call.taxid is not None
                else (call.unresolved_taxid_key or f"U:{call.scientific_name}")
            )
            calls_by_tkey_sample.setdefault((tkey, sid), []).append(call)
            st = taxon_stats.get(tkey)
            rpm_val = float(call.rpm_total_reads) if math.isfinite(call.rpm_total_reads) else 0.0
            if st is None:
                st = {
                    "key": tkey,
                    "tid": call.taxid,
                    "name": call.scientific_name,
                    "kg": call.kingdom_group.value,
                    "priority": is_priority,
                    "max_rpm": rpm_val,
                    "samples": set(),
                    "clean_samples": set(),
                    "ntcs": set(),
                    "quars": set(),
                }
                taxon_stats[tkey] = st
            else:
                st["priority"] = st["priority"] or is_priority
                st["max_rpm"] = max(st["max_rpm"], rpm_val)
            st["samples"].add(sid)
            if is_ntc:
                st["ntcs"].add(sid)
            if call.quarantine_status == QuarantineStatus.CLEAN:
                st["clean_samples"].add(sid)
            else:
                st["quars"].add(sid)

    priority_taxa = [t for t in taxon_stats.values() if t["priority"]]
    kitome_only_taxa = [t for t in taxon_stats.values() if not t["priority"]]
    kitome_only_taxa.sort(key=lambda t: (-len(t["samples"]), -t["max_rpm"], str(t["name"]).lower()))
    selected_taxa = priority_taxa + kitome_only_taxa[:100]
    selected_taxa.sort(
        key=lambda t: (
            0 if t["kg"] == "viruses" else 1,
            0 if t["priority"] else 1,
            -t["max_rpm"],
            str(t["name"]).lower(),
        )
    )

    taxa_records: list[dict[str, Any]] = []
    tkey_to_idx: dict[str, int] = {}
    for idx, t in enumerate(selected_taxa):
        tkey_to_idx[t["key"]] = idx
        taxa_records.append(
            {
                "key": t["key"],
                "tid": t["tid"],
                "name": t["name"],
                "kg": t["kg"],
                "max_rpm": round(t["max_rpm"], 2),
                "n_pos": len(t["samples"]),
                "n_clean": len(t["clean_samples"]),
                "n_ntc": len(t["ntcs"]),
                "n_quar": len(t["quars"]),
            }
        )

    matrix_cells: list[list[Any]] = []
    index_hop_events: list[dict[str, Any]] = []
    kitome_groups: dict[str, dict[str, Any]] = {}

    for tkey, t_idx in tkey_to_idx.items():
        for sid in ordered_samples:
            group = calls_by_tkey_sample.get((tkey, sid))
            if not group:
                continue
            s_idx = sample_idx_map[sid]
            # Pick primary cell representative (clean preferred, else highest RPM)
            chosen = sorted(
                group,
                key=lambda c: (
                    0 if c.quarantine_status == QuarantineStatus.CLEAN else 1,
                    -(c.rpm_total_reads if math.isfinite(c.rpm_total_reads) else 0.0),
                ),
            )[0]
            rpm_val = (
                round(float(chosen.rpm_total_reads), 2)
                if math.isfinite(chosen.rpm_total_reads)
                else 0.0
            )
            sc = _heatmap_status_code(chosen)
            d_idx = sample_idx_map.get(chosen.donor_sample_id) if chosen.donor_sample_id else None
            ntc_r = (
                round(float(chosen.batch_ntc_ratio), 3)
                if chosen.batch_ntc_ratio is not None and math.isfinite(chosen.batch_ntc_ratio)
                else None
            )
            lane_r = (
                round(float(chosen.batch_lane_max_ratio), 3)
                if chosen.batch_lane_max_ratio is not None
                and math.isfinite(chosen.batch_lane_max_ratio)
                else None
            )
            matrix_cells.append(
                [
                    s_idx,
                    t_idx,
                    rpm_val,
                    int(chosen.total_reads_attributed),
                    sc,
                    d_idx,
                    ntc_r,
                    lane_r,
                ]
            )

            ctx = ctx_by_sample.get(sid)
            is_ntc = bool(ctx.is_negative_control) if ctx is not None else False
            for call in group:
                c_rpm = (
                    round(float(call.rpm_total_reads), 2)
                    if math.isfinite(call.rpm_total_reads)
                    else 0.0
                )
                if call.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT:
                    d_sid = call.donor_sample_id
                    v_ctx = ctx_by_sample.get(sid)
                    d_ctx = ctx_by_sample.get(d_sid) if d_sid else None
                    index_hop_events.append(
                        {
                            "donor_sid": d_sid or "-",
                            "victim_sid": sid,
                            "victim_html": sample_records[s_idx]["html"],
                            "taxon_idx": t_idx,
                            "lane": v_ctx.flowcell_lane if v_ctx else None,
                            "shared_arm": _shared_index_arm(v_ctx, d_ctx),
                            "victim_rpm": c_rpm,
                            "lane_r": (
                                round(float(call.batch_lane_max_ratio), 3)
                                if call.batch_lane_max_ratio is not None
                                and math.isfinite(call.batch_lane_max_ratio)
                                else None
                            ),
                        }
                    )
                if is_ntc or call.quarantine_status in {
                    QuarantineStatus.LIKELY_KITOME,
                    QuarantineStatus.POSSIBLE_KITOME,
                    QuarantineStatus.CLONAL_STACK_ARTIFACT,
                }:
                    kg_entry = kitome_groups.setdefault(
                        tkey,
                        {
                            "taxon_idx": t_idx,
                            "status": call.quarantine_status.value,
                            "ntc_max_rpm": 0.0,
                            "affected": set(),
                            "ntc_ratios": [],
                        },
                    )
                    if is_ntc:
                        kg_entry["ntc_max_rpm"] = max(kg_entry["ntc_max_rpm"], c_rpm)
                    else:
                        kg_entry["affected"].add(sid)
                        if call.quarantine_status != QuarantineStatus.CLEAN:
                            kg_entry["status"] = call.quarantine_status.value
                        if call.batch_ntc_ratio is not None and math.isfinite(call.batch_ntc_ratio):
                            kg_entry["ntc_ratios"].append(float(call.batch_ntc_ratio))

    ntc_kitome_events: list[dict[str, Any]] = []
    for entry in kitome_groups.values():
        ratios = entry["ntc_ratios"]
        ntc_kitome_events.append(
            {
                "taxon_idx": entry["taxon_idx"],
                "status": entry["status"],
                "ntc_max_rpm": round(entry["ntc_max_rpm"], 2),
                "n_affected": len(entry["affected"]),
                "min_ntc_r": round(min(ratios), 3) if ratios else None,
                "max_ntc_r": round(max(ratios), 3) if ratios else None,
            }
        )
    ntc_kitome_events.sort(key=lambda e: (-e["n_affected"], -e["ntc_max_rpm"]))

    return (
        taxa_records,
        matrix_cells,
        {"index_hop": index_hop_events, "ntc_kitome": ntc_kitome_events},
    )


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
        "subgenus": call.subgenus or "",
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
        "max_contig_coverage_breadth_pct": _finite_float_or_empty(
            call.max_contig_coverage_breadth_pct
        ),
        "n_distinct_orfs": call.n_distinct_orfs,
        "hallmark_domains": ";".join(call.hallmark_domains),
        "total_unique_domains": call.total_unique_domains,
        "amr_genes": ";".join(call.amr_genes),
        "top_reference_accession": call.top_reference_accession or "",
        "top_reference_title": call.top_reference_title or "",
        "clinical_context_flag": call.clinical_context_flag or "",
        "wildlife_novelty_flag": call.wildlife_novelty_flag or "",
        "donor_sample_id": call.donor_sample_id or "",
        "batch_ntc_ratio": _finite_float_or_empty(call.batch_ntc_ratio),
        "batch_lane_max_ratio": _finite_float_or_empty(call.batch_lane_max_ratio),
        "flags": ";".join(call.flags),
        "decision_trace": ";".join(call.decision_trace),
    }


def _is_always_featured_contig(record: ContigDecisionRecord) -> bool:
    return (
        record.final_kingdom_group in {KingdomGroup.VIRUSES, KingdomGroup.EUK_PARASITE}
        or record.is_tier1_alert
        or record.is_curated_pathogen
        or record.split_parent_contig_id is not None
    )


def _contig_taxon_group_key(record: ContigDecisionRecord) -> tuple[str, int | str]:
    if record.final_taxid is not None:
        return ("TAXID", record.final_taxid)
    return ("NAME", record.final_name)


def _contig_rank_key(record: ContigDecisionRecord) -> tuple[int, int, str]:
    return (-record.mapped_reads, -record.contig_len_bp, record.contig_id)


def _select_featured_contigs(
    contigs: Sequence[ContigDecisionRecord],
    *,
    calls: Sequence[TaxonSummaryCall] = (),
    top_k: int = 5,
    max_non_actionable_contigs: int = 150,
    always_featured_per_taxon_cap: int = _ALWAYS_FEATURED_PER_TAXON_CAP,
) -> list[ContigDecisionRecord]:
    if not contigs:
        return []
    selected_indices: set[int] = set()

    call_by_group: dict[tuple[tuple[str, int | str], QuarantineStatus], TaxonSummaryCall] = {}
    for call in calls:
        gkey = ("TAXID", call.taxid) if call.taxid is not None else ("NAME", call.scientific_name)
        call_by_group[(gkey, call.quarantine_status)] = call

    # 1. Retain viruses, eukaryotic parasites, Tier-1 alerts, curated pathogens, and split daughters
    #    capped at always_featured_per_taxon_cap (25) per (taxon, quarantine_status) ranked by reads/length
    always_buckets: dict[
        tuple[tuple[str, int | str], QuarantineStatus],
        list[tuple[int, ContigDecisionRecord]],
    ] = {}
    for idx, rec in enumerate(contigs):
        if _is_always_featured_contig(rec):
            always_buckets.setdefault(
                (_contig_taxon_group_key(rec), rec.quarantine_status), []
            ).append((idx, rec))
    for bucket in always_buckets.values():
        bucket.sort(key=lambda item: _contig_rank_key(item[1]))
        for idx, _ in bucket[:always_featured_per_taxon_cap]:
            selected_indices.add(idx)

    # 2. Quarantined contigs: retain all if total quarantined <= 200, else top_k per (taxon, quarantine_status)
    total_quarantined = sum(
        1 for rec in contigs if rec.quarantine_status != QuarantineStatus.CLEAN
    )
    quarantined_indexed = [
        (idx, rec)
        for idx, rec in enumerate(contigs)
        if rec.quarantine_status != QuarantineStatus.CLEAN and not _is_always_featured_contig(rec)
    ]
    if total_quarantined <= _QUARANTINED_FEATURED_CAP:
        selected_indices.update(idx for idx, _ in quarantined_indexed)
    else:
        q_buckets: dict[
            tuple[tuple[str, int | str], QuarantineStatus],
            list[tuple[int, ContigDecisionRecord]],
        ] = {}
        for idx, rec in quarantined_indexed:
            q_buckets.setdefault((_contig_taxon_group_key(rec), rec.quarantine_status), []).append(
                (idx, rec)
            )
        for bucket in q_buckets.values():
            bucket.sort(key=lambda item: _contig_rank_key(item[1]))
            for idx, _ in bucket[:top_k]:
                selected_indices.add(idx)

    # 3. Remaining CLEAN contigs:
    #    - Small inputs (<= 500 contigs): top_k per non-background taxon, top-2 per background/unclassified
    #    - Large assemblies (> 500 contigs): top_k per actionable taxon, top-1 per non-actionable/background
    #      ordered by taxon priority up to max_non_actionable_contigs (full set lives in contig_calls.parquet)
    bg_kingdoms = {
        KingdomGroup.HOST_METAZOA,
        KingdomGroup.OTHER_EUK,
        KingdomGroup.UNCLASSIFIED,
    }
    large_assembly = len(contigs) > 500
    actionable_buckets: dict[tuple[str, int | str], list[tuple[int, ContigDecisionRecord]]] = {}
    non_actionable_buckets: dict[tuple[str, int | str], list[tuple[int, ContigDecisionRecord]]] = {}
    for idx, rec in enumerate(contigs):
        if (
            rec.quarantine_status != QuarantineStatus.CLEAN
            or idx in selected_indices
            or _is_always_featured_contig(rec)
        ):
            continue
        tkey = _contig_taxon_group_key(rec)
        if not large_assembly:
            if rec.final_kingdom_group in bg_kingdoms:
                non_actionable_buckets.setdefault(tkey, []).append((idx, rec))
            else:
                actionable_buckets.setdefault(tkey, []).append((idx, rec))
        else:
            matched_call = call_by_group.get((tkey, rec.quarantine_status))
            if _is_actionable_html_contig_taxon(rec, matched_call):
                actionable_buckets.setdefault(tkey, []).append((idx, rec))
            else:
                non_actionable_buckets.setdefault(tkey, []).append((idx, rec))

    for bucket in actionable_buckets.values():
        bucket.sort(key=lambda item: _contig_rank_key(item[1]))
        for idx, _ in bucket[:top_k]:
            selected_indices.add(idx)

    if not large_assembly:
        bg_cap = min(2, top_k)
        for bucket in non_actionable_buckets.values():
            bucket.sort(key=lambda item: _contig_rank_key(item[1]))
            for idx, _ in bucket[:bg_cap]:
                selected_indices.add(idx)
    else:

        def _non_act_priority(
            item: tuple[tuple[str, int | str], list[tuple[int, ContigDecisionRecord]]],
        ) -> tuple[float, int, str]:
            tkey, entries = item
            matched_call = call_by_group.get((tkey, QuarantineStatus.CLEAN))
            if matched_call is not None:
                rpm = (
                    float(matched_call.rpm_total_reads)
                    if math.isfinite(matched_call.rpm_total_reads)
                    else 0.0
                )
                reads = int(matched_call.total_reads_attributed)
            else:
                rpm = max(
                    (float(r.rpm_total_reads) if math.isfinite(r.rpm_total_reads) else 0.0)
                    for _, r in entries
                )
                reads = sum(int(r.mapped_reads) for _, r in entries)
            return (-rpm, -reads, str(tkey[1]))

        added_non_act = 0
        for _tkey, bucket in sorted(non_actionable_buckets.items(), key=_non_act_priority):
            if added_non_act >= max_non_actionable_contigs:
                break
            bucket.sort(key=lambda item: _contig_rank_key(item[1]))
            for idx, _ in bucket[:1]:
                if added_non_act >= max_non_actionable_contigs:
                    break
                selected_indices.add(idx)
                added_non_act += 1

    # Preserve original deterministic order
    return [rec for idx, rec in enumerate(contigs) if idx in selected_indices]


def _is_actionable_html_contig_taxon(
    rec: ContigDecisionRecord,
    call: TaxonSummaryCall | None,
) -> bool:
    if rec.quarantine_status != QuarantineStatus.CLEAN:
        return False
    if call is not None:
        if call.call_tier in _HTML_NON_ACTIONABLE_TIERS:
            return False
        if call.clinical_context_flag == "COMMENSAL_FLORA":
            return False
        if call.kingdom_group in {
            KingdomGroup.HOST_METAZOA,
            KingdomGroup.OTHER_EUK,
            KingdomGroup.UNCLASSIFIED,
        }:
            return False
        return bool(call.reported_as_pathogen or call.call_tier in _HTML_ACTIONABLE_CALL_TIERS)
    return rec.final_kingdom_group in {
        KingdomGroup.BACTERIA,
        KingdomGroup.FUNGI,
        KingdomGroup.ARCHAEA,
    } and rec.confidence_tier in {
        ConfidenceTier.HIGH_CONFIDENCE,
        ConfidenceTier.MODERATE_CONFIDENCE,
    }


def _select_html_featured_contigs(
    contigs: Sequence[ContigDecisionRecord],
    *,
    calls: Sequence[TaxonSummaryCall] = (),
    top_k_actionable: int = 5,
    top_k_background: int = 2,
    max_total_contigs: int = _HTML_MAX_TOTAL_CONTIGS,
    always_featured_per_taxon_cap: int = _ALWAYS_FEATURED_PER_TAXON_CAP,
) -> list[ContigDecisionRecord]:
    """Select contigs for single-sample HTML drill-down within Track D's <250 KB budget."""
    if not contigs:
        return []

    call_by_group: dict[tuple[tuple[str, int | str], QuarantineStatus], TaxonSummaryCall] = {}
    for call in calls:
        gkey = ("TAXID", call.taxid) if call.taxid is not None else ("NAME", call.scientific_name)
        call_by_group[(gkey, call.quarantine_status)] = call

    selected_indices: set[int] = set()

    # 1. Retain viruses, eukaryotic parasites, Tier-1 alerts, curated pathogens, and split daughters
    #    capped at always_featured_per_taxon_cap (25) per (taxon, quarantine_status) ranked by reads/length
    always_buckets: dict[
        tuple[tuple[str, int | str], QuarantineStatus],
        list[tuple[int, ContigDecisionRecord]],
    ] = {}
    for idx, rec in enumerate(contigs):
        if _is_always_featured_contig(rec):
            always_buckets.setdefault(
                (_contig_taxon_group_key(rec), rec.quarantine_status), []
            ).append((idx, rec))
    for bucket in always_buckets.values():
        bucket.sort(key=lambda item: _contig_rank_key(item[1]))
        for idx, _ in bucket[:always_featured_per_taxon_cap]:
            selected_indices.add(idx)

    # 2. Partition remaining contigs into actionable non-viral (top-5) vs background/quarantined (top-2)
    actionable_buckets: dict[
        tuple[tuple[str, int | str], QuarantineStatus],
        list[tuple[int, ContigDecisionRecord]],
    ] = {}
    background_buckets: dict[
        tuple[tuple[str, int | str], QuarantineStatus],
        list[tuple[int, ContigDecisionRecord]],
    ] = {}
    for idx, rec in enumerate(contigs):
        if idx in selected_indices or _is_always_featured_contig(rec):
            continue
        bkey = (_contig_taxon_group_key(rec), rec.quarantine_status)
        matched_call = call_by_group.get(bkey)
        if _is_actionable_html_contig_taxon(rec, matched_call):
            actionable_buckets.setdefault(bkey, []).append((idx, rec))
        else:
            background_buckets.setdefault(bkey, []).append((idx, rec))

    def _bucket_priority(
        item: tuple[
            tuple[tuple[str, int | str], QuarantineStatus],
            list[tuple[int, ContigDecisionRecord]],
        ],
    ) -> tuple[float, int, str]:
        bkey, entries = item
        matched_call = call_by_group.get(bkey)
        if matched_call is not None:
            rpm = (
                float(matched_call.rpm_total_reads)
                if math.isfinite(matched_call.rpm_total_reads)
                else 0.0
            )
            reads = int(matched_call.total_reads_attributed)
        else:
            rpm = max(
                (float(r.rpm_total_reads) if math.isfinite(r.rpm_total_reads) else 0.0)
                for _, r in entries
            )
            reads = sum(int(r.mapped_reads) for _, r in entries)
        return (-rpm, -reads, str(bkey[0][1]))

    for _bkey, entries in sorted(actionable_buckets.items(), key=_bucket_priority):
        if len(selected_indices) >= max_total_contigs:
            break
        entries.sort(key=lambda item: _contig_rank_key(item[1]))
        for idx, _ in entries[:top_k_actionable]:
            if len(selected_indices) >= max_total_contigs:
                break
            selected_indices.add(idx)

    for _bkey, entries in sorted(background_buckets.items(), key=_bucket_priority):
        if len(selected_indices) >= max_total_contigs:
            break
        entries.sort(key=lambda item: _contig_rank_key(item[1]))
        for idx, _ in entries[:top_k_background]:
            if len(selected_indices) >= max_total_contigs:
                break
            selected_indices.add(idx)

    # Preserve original deterministic order
    return [rec for idx, rec in enumerate(contigs) if idx in selected_indices]


def run_report(
    taxon_summary_paths: Sequence[Path] = (),
    contig_decision_paths: Sequence[Path] = (),
    qc_status_paths: Sequence[Path] = (),
    sample_context_paths: Sequence[Path] = (),
    provenance_path: Path | None = None,
    batch_qc_path: Path | None = None,
    out_dir: Path = Path("report_out"),
    contig_decisions_mode: ContigDecisionsMode | str = ContigDecisionsMode.FEATURED,
    featured_top_k_per_taxon: int = 5,
) -> dict[str, Path]:
    """Export minimalist light-mode Arial HTML, compacted JSON, cohort dashboard, and TSV reports."""
    mode_enum = (
        contig_decisions_mode
        if isinstance(contig_decisions_mode, ContigDecisionsMode)
        else ContigDecisionsMode(str(contig_decisions_mode).strip().lower())
    )
    if featured_top_k_per_taxon < 1:
        raise ValueError(f"featured_top_k_per_taxon must be >= 1, got {featured_top_k_per_taxon}")

    taxon_calls, explicit_status, explicit_n_contigs = _load_taxon_summaries(taxon_summary_paths)
    contig_decisions = _load_contig_decisions(contig_decision_paths)
    qc_statuses = _load_qc_statuses(qc_status_paths)
    sample_contexts = _load_sample_contexts(sample_context_paths)
    provenance = _load_or_synthesize_provenance(provenance_path, sample_contexts)

    contig_input_samples: set[str] = {d.sample_id for d in contig_decisions}
    for cpath in contig_decision_paths:
        inferred_csid = _infer_sample_id_from_path(cpath)
        if inferred_csid:
            contig_input_samples.add(inferred_csid)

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

    merged_calls_by_sample: dict[str, list[TaxonSummaryCall]] = {}
    for sid in ordered_samples:
        raw_sample_calls = [c for c in taxon_calls if c.sample_id == sid]
        merged_calls_by_sample[sid] = _aggregate_calls_for_sample(raw_sample_calls)

    batch_summary = _load_or_synthesize_batch_qc(
        batch_qc_path,
        ordered_samples=ordered_samples,
        ctx_by_sample=ctx_by_sample,
        qc_by_sample=qc_by_sample,
        merged_calls_by_sample=merged_calls_by_sample,
        provenance=provenance,
    )
    controls_incomplete = bool(batch_summary.get("controls_incomplete", False))

    out_dir.mkdir(parents=True, exist_ok=True)

    organism_rows: list[dict[str, Any]] = []
    cohort_rows: list[dict[str, Any]] = []
    cohort_sample_records: list[dict[str, Any]] = []
    artifacts: dict[str, Path] = {}
    used_safe_stems: set[str] = set()

    for sid in ordered_samples:
        merged_calls = merged_calls_by_sample[sid]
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

        base_stem = _sanitize_sample_filename_stem(sid)
        safe_stem = base_stem
        suffix = 1
        while safe_stem in used_safe_stems:
            safe_stem = f"{base_stem}_{suffix}"
            suffix += 1
        used_safe_stems.add(safe_stem)

        has_contig_input = (
            sid in contig_input_samples
            or safe_stem in contig_input_samples
            or (len(ordered_samples) == 1 and len(contig_decision_paths) > 0)
        )
        contig_calls_parquet_ref = (
            f"consensus/{safe_stem}.contig_calls.parquet" if has_contig_input else None
        )

        # HTML always uses its own bounded featured contigs independently of contig_decisions_mode (so NONE == ALL HTML)
        html_featured_contigs = _select_html_featured_contigs(
            sample_contigs,
            calls=merged_calls,
            top_k_actionable=featured_top_k_per_taxon,
        )
        if mode_enum == ContigDecisionsMode.NONE:
            selected_contigs: list[ContigDecisionRecord] = []
        elif mode_enum == ContigDecisionsMode.FEATURED:
            selected_contigs = _select_featured_contigs(
                sample_contigs, calls=merged_calls, top_k=featured_top_k_per_taxon
            )
        else:
            selected_contigs = list(sample_contigs)

        sample_report = SampleReport(
            schema_version="2.0",
            sample_id=sid,
            status=status,
            n_contigs=n_contigs,
            contig_decisions_mode=mode_enum,
            contig_decisions_total=len(sample_contigs),
            contig_calls_parquet=contig_calls_parquet_ref,
            calls=clean_calls,
            quarantined_calls=quarantined_calls,
            qc_status=qc,
            sample_context=ctx,
            contig_decisions=selected_contigs,
            kingdom_summary=kingdom_summary,
            provenance=provenance,
        )
        raw_payload = sample_report.model_dump(
            mode="json",
            exclude_none=True,
            exclude={
                "calls": {"__all__": _TAXON_REPORT_EXCLUDE},
                "quarantined_calls": {"__all__": _TAXON_REPORT_EXCLUDE},
                "contig_decisions": {"__all__": _CONTIG_REPORT_EXCLUDE},
            },
        )
        if mode_enum == ContigDecisionsMode.FEATURED and selected_contigs:
            compact_cds: list[dict[str, Any]] = []
            for rec in selected_contigs:
                item = rec.model_dump(
                    mode="json",
                    exclude_none=True,
                    exclude_defaults=True,
                    exclude=_CONTIG_REPORT_EXCLUDE,
                )
                item.setdefault("sample_id", rec.sample_id)
                item.setdefault("contig_id", rec.contig_id)
                item.setdefault("final_name", rec.final_name)
                item.setdefault("final_kingdom_group", rec.final_kingdom_group.value)
                item.setdefault("quarantine_status", rec.quarantine_status.value)
                item.setdefault("confidence_tier", rec.confidence_tier.value)
                item.setdefault("evidence_basis", rec.evidence_basis.value)
                compact_cds.append(item)
            raw_payload["contig_decisions"] = compact_cds
        report_payload: dict[str, Any] = _sanitize_json_value(raw_payload)

        html_text = render_sample_html(
            sample_id=sid,
            status=status,
            n_contigs=n_contigs,
            clean_calls=clean_calls,
            quarantined_calls=quarantined_calls,
            featured_contigs=html_featured_contigs,
            contig_calls_parquet=contig_calls_parquet_ref,
            qc=qc,
            ctx=ctx,
            provenance=provenance,
        )

        sample_html_filename = f"{safe_stem}.sample_report.html"
        sample_json_filename = f"{safe_stem}.sample_report.json"
        sample_json_path = _resolve_safe_output_path(out_dir, sample_json_filename)
        sample_html_path = _resolve_safe_output_path(out_dir, sample_html_filename)
        sample_json_text = json.dumps(report_payload, separators=(",", ":"), allow_nan=False) + "\n"
        sample_json_path.write_text(sample_json_text, encoding="utf-8")
        sample_html_path.write_text(html_text, encoding="utf-8")
        artifacts[f"{sid}_json"] = sample_json_path
        artifacts[f"{sid}_html"] = sample_html_path

        for call in merged_calls:
            organism_rows.append(_call_to_organism_row(call))

        n_pathogen_calls = sum(1 for c in clean_calls if c.reported_as_pathogen)
        n_tier1_alerts = sum(1 for c in clean_calls if _is_tier1_alert(c))
        n_viral_calls = sum(1 for c in clean_calls if c.kingdom_group == KingdomGroup.VIRUSES)
        n_unassembled_rescued = sum(
            1
            for c in clean_calls
            if c.assembly_status in {"unassembled_read_rescue", "mixed"}
            or c.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
        )
        sample_controls_inc = controls_incomplete or ("BATCH_CONTROLS_INCOMPLETE" in qc.qc_flags)

        eff_mode = ctx.mode.value if ctx is not None else provenance.mode.value
        eff_inp = ctx.input_type.value if ctx is not None else provenance.input_type.value
        eff_spec = ctx.specimen_class.value if ctx is not None else provenance.specimen_class.value
        eff_bid = ctx.batch_id if ctx is not None else str(batch_summary.get("batch_id") or "")

        cohort_rows.append(
            {
                "sample_id": sid,
                "batch_id": eff_bid,
                "mode": eff_mode,
                "input_type": eff_inp,
                "specimen_class": eff_spec,
                "is_negative_control": (
                    str(ctx.is_negative_control).lower() if ctx is not None else "false"
                ),
                "status": status,
                "n_contigs": n_contigs,
                "n_clean_calls": len(clean_calls),
                "n_pathogen_calls": n_pathogen_calls,
                "n_tier1_alerts": n_tier1_alerts,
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
                "flowcell_lane": ctx.flowcell_lane or "" if ctx is not None else "",
                "i7_index": ctx.i7_index or "" if ctx is not None else "",
                "i5_index": ctx.i5_index or "" if ctx is not None else "",
                "input_dna_rna_ng_ul": _finite_float_or_empty(ctx.input_dna_rna_ng_ul)
                if ctx is not None
                else "",
                "raw_read_pairs": ctx.raw_read_pairs if ctx is not None else "",
                "nonhost_read_pairs": ctx.nonhost_read_pairs if ctx is not None else "",
                "effective_nonrrna_read_pairs": (
                    ""
                    if qc.effective_nonrrna_read_pairs is None
                    else qc.effective_nonrrna_read_pairs
                ),
                "rrna_total_pct": _finite_float_or_empty(qc.rrna_total_pct),
                "human_handler_reads_rpm": _finite_float_or_empty(qc.human_handler_reads_rpm),
                "n_viral_calls": n_viral_calls,
                "n_unassembled_rescued": n_unassembled_rescued,
                "controls_incomplete": str(sample_controls_inc).lower(),
                "sample_report_html": sample_html_filename,
                "sample_report_json": sample_json_filename,
            }
        )

        cohort_sample_records.append(
            {
                "sid": sid,
                "stem": safe_stem,
                "bid": eff_bid,
                "mode": eff_mode,
                "inp": eff_inp,
                "spec": eff_spec,
                "ntc": bool(ctx.is_negative_control) if ctx is not None else False,
                "pos": bool(ctx.is_positive_control) if ctx is not None else False,
                "lane": ctx.flowcell_lane if ctx is not None else None,
                "i7": ctx.i7_index if ctx is not None else None,
                "i5": ctx.i5_index if ctx is not None else None,
                "ng": (
                    round(float(ctx.input_dna_rna_ng_ul), 2)
                    if ctx is not None
                    and ctx.input_dna_rna_ng_ul is not None
                    and math.isfinite(ctx.input_dna_rna_ng_ul)
                    else None
                ),
                "stat": status,
                "raw": ctx.raw_read_pairs if ctx is not None else None,
                "nonhost": ctx.nonhost_read_pairs if ctx is not None else None,
                "nonrrna": qc.effective_nonrrna_read_pairs,
                "rrna_pct": (
                    round(float(qc.rrna_total_pct), 2)
                    if qc.rrna_total_pct is not None and math.isfinite(qc.rrna_total_pct)
                    else None
                ),
                "hrpm": (
                    round(float(qc.human_handler_reads_rpm), 2)
                    if math.isfinite(qc.human_handler_reads_rpm)
                    else 0.0
                ),
                "n_ctg": n_contigs,
                "n_clean": len(clean_calls),
                "n_path": n_pathogen_calls,
                "n_vir": n_viral_calls,
                "n_t1": n_tier1_alerts,
                "n_unasm": n_unassembled_rescued,
                "n_quar": len(quarantined_calls),
                "coi_s": qc.coi_status,
                "coi_n": qc.host_coi_top_name,
                "coi_f": (
                    round(float(qc.host_coi_fraction), 4)
                    if math.isfinite(qc.host_coi_fraction)
                    else 0.0
                ),
                "coi_c": qc.host_coi_concordant,
                "csex": qc.called_sex,
                "sex_c": qc.sex_concordant,
                "ribo_s": qc.ribo_depletion_status,
                "ribo_qc": qc.ribo_depletion_qc_status,
                "ccn": bool(qc.can_certify_negative),
                "flags": list(qc.qc_flags),
                "html": sample_html_filename,
                "json": sample_json_filename,
            }
        )

    taxa_records, matrix_cells, cohort_events = _build_cohort_dashboard_inputs(
        ordered_samples=ordered_samples,
        sample_records=cohort_sample_records,
        merged_calls_by_sample=merged_calls_by_sample,
        ctx_by_sample=ctx_by_sample,
    )
    cohort_html_text = render_cohort_html(
        batch_summary=batch_summary,
        sample_records=cohort_sample_records,
        taxa_records=taxa_records,
        matrix_cells=matrix_cells,
        events=cohort_events,
        provenance=provenance,
    )
    cohort_html_path = out_dir / "cohort_report.html"
    cohort_html_path.write_text(cohort_html_text, encoding="utf-8")
    artifacts["cohort_report_html"] = cohort_html_path

    org_tsv_path = out_dir / "organism_summary.tsv"
    cohort_tsv_path = out_dir / "cohort_summary.tsv"
    _write_tsv(org_tsv_path, ORGANISM_SUMMARY_COLS, organism_rows)
    _write_tsv(cohort_tsv_path, COHORT_SUMMARY_COLS, cohort_rows)
    artifacts["organism_summary_tsv"] = org_tsv_path
    artifacts["cohort_summary_tsv"] = cohort_tsv_path
    return artifacts


__all__ = ["COHORT_SUMMARY_COLS", "ORGANISM_SUMMARY_COLS", "run_report"]
