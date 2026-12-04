"""Pre-submission validation of 2x2 config, biological metadata, samplesheet, manifest, and Gadi readiness."""

from __future__ import annotations

import csv
import gzip
import json
import math
import os
import re
import subprocess
import zlib
from collections.abc import Callable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, Field, ValidationError

from pathogen_disco import __version__
from pathogen_disco.schemas.config import InputType, ReadLayout, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.manifest import (
    JOBFS_HEADROOM_GB,
    DatabaseEntry,
    DatabaseManifest,
    HostSpec,
    compute_file_sha256,
    load_manifest,
)
from pathogen_disco.schemas.reports import ProvenanceBundle

SAMPLE_ID_PATTERN = re.compile(r"^[A-Za-z0-9._-]+$")
SHA256_HEX_PATTERN = re.compile(r"^[0-9a-fA-F]{64}\Z")

CommandRunner = Callable[[list[str]], subprocess.CompletedProcess[str]]


class PreflightCheckResult(BaseModel):
    """Result for a single preflight validation check."""

    name: str
    status: Literal["PASS", "WARN", "FAIL", "SKIP"]
    message: str
    details: dict[str, Any] = Field(default_factory=dict)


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


def _default_command_runner(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True, check=False)


def _is_placeholder(value: str | None) -> bool:
    if value is None:
        return False
    stripped = value.strip()
    return stripped.startswith("<") and stripped.endswith(">")


def _parse_bool(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    cleaned = str(value).strip().lower()
    if cleaned == "":
        return default
    if cleaned in {"true", "1", "yes", "y"}:
        return True
    if cleaned in {"false", "0", "no", "n"}:
        return False
    return default


def _parse_optional_int(value: Any) -> int | None:
    if value is None:
        return None
    cleaned = str(value).strip()
    if cleaned == "" or cleaned.lower() in {"na", "none", "null"}:
        return None
    return int(cleaned)


def _bowtie2_index_exists(prefix_str: str) -> bool:
    for ext in (".1.bt2", ".1.bt2l"):
        candidate = Path(f"{prefix_str}{ext}")
        if candidate.is_file() and candidate.stat().st_size > 0:
            return True
    return False


_OPTIONAL_SCREEN_SPECS: tuple[tuple[str, tuple[str, ...], tuple[str, ...]], ...] = (
    (
        "SPIKEIN_SCREEN_SKIPPED_NO_DB",
        ("phix174_ercc92", "spikein"),
        ("bowtie2_prefix", "path", "db_prefix"),
    ),
    ("KRAKEN2_RRNA_SKIPPED_NO_DB", ("kraken2_silva", "kraken2_rrna"), ("path",)),
    ("AMRFINDER_SKIPPED_NO_DB", ("amrfinder",), ("path",)),
    (
        "UNIVEC_SCREEN_SKIPPED_NO_DB",
        ("univec",),
        ("fasta_prefix", "bowtie2_prefix", "path", "db_prefix"),
    ),
    (
        "REPEAT_SCREEN_SKIPPED_NO_DB",
        ("dfam_repeats", "repeat_screen"),
        ("dfam_host_repeats_fasta", "host_class_proteins_dmnd", "path"),
    ),
)


def _evaluate_optional_databases(
    manifest: DatabaseManifest | None,
) -> tuple[list[str], list[str]]:
    if manifest is None:
        return [], []
    skipped: list[str] = []
    configured: list[str] = []
    for flag, keys, loc_fields in _OPTIONAL_SCREEN_SPECS:
        matched_key: str | None = None
        matched_entry: DatabaseEntry | None = None
        for key in keys:
            if key in manifest.databases:
                matched_key = key
                matched_entry = manifest.databases[key]
                break
        if matched_entry is None:
            skipped.append(flag)
            continue
        has_loc = any(
            isinstance(getattr(matched_entry, f, None), str)
            and bool(getattr(matched_entry, f).strip())
            for f in loc_fields
        ) or bool(matched_entry.refs)
        if has_loc and matched_key is not None:
            configured.append(matched_key)
        else:
            skipped.append(flag)
    return skipped, configured


def _prefix_exists(prefix_str: str) -> bool:
    prefix = Path(prefix_str)
    if prefix.exists():
        if prefix.is_file():
            return prefix.stat().st_size > 0
        return any(prefix.iterdir())
    parent = prefix.parent
    if not parent.exists() or not parent.is_dir():
        return False
    matches = [p for p in parent.glob(f"{prefix.name}*") if p.is_file() and p.stat().st_size > 0]
    return len(matches) > 0


def _path_exists_nonempty(path_str: str) -> bool:
    target = Path(path_str)
    if not target.exists():
        return False
    if target.is_file():
        return target.stat().st_size > 0
    if target.is_dir():
        return any(target.iterdir())
    return False


def _verify_sha256_manifest(manifest_file: Path, base_dir: Path) -> list[str]:
    errors: list[str] = []
    if not manifest_file.exists():
        return [f"Missing or empty sha256_manifest: {manifest_file}"]
    if not manifest_file.is_file():
        return [f"sha256_manifest is not a regular file: {manifest_file}"]
    try:
        if manifest_file.stat().st_size == 0:
            return [f"Missing or empty sha256_manifest: {manifest_file}"]
        content = manifest_file.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        return [f"Failed reading sha256_manifest {manifest_file}: {exc}"]
    for line_no, raw_line in enumerate(content.splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            errors.append(f"Malformed sha256_manifest line {line_no} in {manifest_file}")
            continue
        expected_hex = parts[0].lower()
        if not SHA256_HEX_PATTERN.match(expected_hex):
            errors.append(f"Invalid sha256 format on line {line_no} of {manifest_file}: {parts[0]}")
            continue
        rel_name = parts[-1].lstrip("*")
        target = base_dir / rel_name
        if not target.exists():
            errors.append(f"Missing file referenced by sha256_manifest: {target}")
            continue
        if not target.is_file():
            errors.append(f"Target referenced by sha256_manifest is not a regular file: {target}")
            continue
        try:
            actual_hex = compute_file_sha256(target)
        except OSError as exc:
            errors.append(f"Failed reading file referenced by sha256_manifest {target}: {exc}")
            continue
        if actual_hex != expected_hex:
            errors.append(
                f"SHA256 mismatch for {target}: expected {expected_hex}, got {actual_hex}"
            )
    return errors


def _validate_database_entry(db_name: str, entry: DatabaseEntry) -> list[str]:
    errors: list[str] = []
    string_fields = {
        "path": entry.path,
        "db_prefix": entry.db_prefix,
        "bowtie2_prefix": entry.bowtie2_prefix,
        "fasta_prefix": entry.fasta_prefix,
        "taxonomy_tsv": entry.taxonomy_tsv,
        "bracken_kmer_distrib": entry.bracken_kmer_distrib,
        "pfam_hmm": entry.pfam_hmm,
        "viral_hallmark_hmm": entry.viral_hallmark_hmm,
        "fcs_blocklist_tsv": entry.fcs_blocklist_tsv,
        "dfam_host_repeats_fasta": entry.dfam_host_repeats_fasta,
        "host_class_proteins_dmnd": entry.host_class_proteins_dmnd,
        "clinical_commensals_tsv": entry.clinical_commensals_tsv,
        "sha256": entry.sha256,
    }
    for field_name, val in string_fields.items():
        if _is_placeholder(val):
            errors.append(
                f"Database '{db_name}' has unresolved placeholder in '{field_name}': {val}"
            )

    for ref in entry.refs:
        if _is_placeholder(ref):
            errors.append(f"Database '{db_name}' has unresolved placeholder in refs: {ref}")
        elif not _path_exists_nonempty(ref):
            errors.append(f"Database '{db_name}' ref missing or empty: {ref}")

    if entry.path and not _is_placeholder(entry.path):
        if not _path_exists_nonempty(entry.path):
            errors.append(f"Database '{db_name}' path missing or empty: {entry.path}")
        elif entry.required_files and Path(entry.path).is_dir():
            base = Path(entry.path)
            for req in entry.required_files:
                req_path = base / req
                if not req_path.exists() or not req_path.is_file() or req_path.stat().st_size == 0:
                    errors.append(
                        f"Database '{db_name}' missing or empty required file: {req_path}"
                    )

    for prefix_field in ("db_prefix", "bowtie2_prefix", "fasta_prefix"):
        prefix_val = getattr(entry, prefix_field)
        if prefix_val and not _is_placeholder(prefix_val) and not _prefix_exists(prefix_val):
            errors.append(f"Database '{db_name}' {prefix_field} missing or empty: {prefix_val}")

    for file_field in (
        "taxonomy_tsv",
        "bracken_kmer_distrib",
        "pfam_hmm",
        "viral_hallmark_hmm",
        "fcs_blocklist_tsv",
        "dfam_host_repeats_fasta",
        "host_class_proteins_dmnd",
        "clinical_commensals_tsv",
    ):
        file_val = getattr(entry, file_field)
        if file_val and not _is_placeholder(file_val) and not _path_exists_nonempty(file_val):
            errors.append(f"Database '{db_name}' {file_field} missing or empty: {file_val}")

    if entry.sha256 and not _is_placeholder(entry.sha256):
        if not SHA256_HEX_PATTERN.match(entry.sha256):
            errors.append(f"Database '{db_name}' invalid sha256 format: {entry.sha256}")
        elif entry.path and Path(entry.path).is_file():
            try:
                actual = compute_file_sha256(Path(entry.path))
            except OSError as exc:
                errors.append(
                    f"Database '{db_name}' failed reading {entry.path} for SHA256 verification: {exc}"
                )
            else:
                if actual != entry.sha256.lower():
                    errors.append(
                        f"Database '{db_name}' SHA256 mismatch for {entry.path}: "
                        f"expected {entry.sha256.lower()}, got {actual}"
                    )

    return errors


def _validate_gzip_fastq(path: Path) -> str | None:
    if not path.exists():
        return f"FASTQ file does not exist: {path}"
    if not path.is_file():
        return f"FASTQ path is not a file: {path}"
    if path.stat().st_size == 0:
        return f"FASTQ file is 0 bytes: {path}"

    try:
        with path.open("rb") as raw_handle:
            magic = raw_handle.read(2)
        if magic != b"\x1f\x8b":
            return f"FASTQ file is not gzip-compressed (missing 1f8b magic): {path}"

        with gzip.open(path, "rb") as gz_handle:
            first_line = b""
            for raw_line in gz_handle:
                if raw_line.strip():
                    first_line = raw_line
                    break
            if not first_line:
                return f"Gzip FASTQ stream is empty: {path}"
            if not first_line.startswith(b"@"):
                return f"Gzip stream does not start with FASTQ '@' header: {path}"
    except (OSError, EOFError, gzip.BadGzipFile, zlib.error) as exc:
        return f"Corrupt gzip FASTQ stream in {path}: {exc}"

    return None


def _get_git_commit() -> str:
    env_commit = os.environ.get("PATHOGEN_DISCO_GIT_COMMIT", "").strip()
    if env_commit and env_commit.lower() != "unknown":
        return env_commit
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            return proc.stdout.strip()
    except OSError:
        pass
    return "unknown"


def _norm_host_key(value: str) -> str:
    return " ".join(value.strip().lower().replace("_", " ").split())


def _resolve_host_spec(
    manifest: DatabaseManifest | None,
    host_name: str | None,
    host_taxid: int | None = None,
) -> HostSpec | None:
    if manifest is None:
        return None
    if host_name and host_name in manifest.hosts:
        return manifest.hosts[host_name]
    if host_name:
        target_norm = _norm_host_key(host_name)
        for key, spec in manifest.hosts.items():
            if _norm_host_key(key) == target_norm:
                return spec
    if host_taxid is not None:
        for spec in manifest.hosts.values():
            if spec.host_taxid == host_taxid:
                return spec
    return None


def run_preflight(
    samplesheet: Path,
    manifest_path: Path | None = None,
    run_config_path: Path | None = None,
    mode: RunMode | None = None,
    input_type: InputType | None = None,
    host: str | None = None,
    specimen_class: SpecimenClass | None = None,
    db_override_path: Path | None = None,
    site_root: str | None = None,
    check_gadi: bool = False,
    gadi_project: str | None = None,
    gadi_storage_projects: str | None = None,
    check_containers: bool = False,
    singularity_cache_dir: Path | None = None,
    jobfs_budget_gb: float | None = None,
    stage_core_nt_to_jobfs: bool = False,
    check_lane_crosstalk: bool = True,
    strict_clinical_ntc: bool = True,
    out_report: Path | None = None,
    out_provenance: Path | None = None,
    command_runner: CommandRunner | None = None,
) -> tuple[int, dict[str, Any]]:
    """Run all M1 preflight checks and emit preflight_report.json + provenance.json."""
    checks: list[PreflightCheckResult] = []
    errors: list[str] = []
    warnings: list[str] = []

    # ------------------------------------------------------------------
    # Check 1: RunConfig & 2x2 Matrix Validation
    # ------------------------------------------------------------------
    config: RunConfig | None = None
    if run_config_path is None and (mode is None or input_type is None):
        msg = "Must provide --run-config or both --mode and --input-type for 2x2 matrix selection"
        checks.append(PreflightCheckResult(name="config_2x2", status="FAIL", message=msg))
        errors.append(msg)
        config = RunConfig(
            mode=mode or RunMode.CLINICAL,
            input_type=input_type or InputType.RNA,
            host=host,
            specimen_class=specimen_class or SpecimenClass.UNSPECIFIED,
            stage_core_nt_to_jobfs=stage_core_nt_to_jobfs,
        )
    else:
        try:
            config_data: dict[str, Any] = {}
            if run_config_path is not None:
                if not run_config_path.exists():
                    raise FileNotFoundError(f"Run config file not found: {run_config_path}")
                loaded = yaml.safe_load(run_config_path.read_text(encoding="utf-8-sig"))
                if not isinstance(loaded, dict):
                    raise ValueError(f"Run config must be a mapping: {run_config_path}")
                config_data = dict(loaded)
            if mode is not None:
                config_data["mode"] = mode.value
            if input_type is not None:
                config_data["input_type"] = input_type.value
            if host is not None:
                config_data["host"] = host
            if specimen_class is not None and (
                specimen_class != SpecimenClass.UNSPECIFIED or "specimen_class" not in config_data
            ):
                config_data["specimen_class"] = specimen_class.value
            if stage_core_nt_to_jobfs:
                config_data["stage_core_nt_to_jobfs"] = True

            config = RunConfig.model_validate(config_data)
            checks.append(
                PreflightCheckResult(
                    name="config_2x2",
                    status="PASS",
                    message=(
                        f"Validated 2x2 configuration: mode={config.mode.value}, "
                        f"input_type={config.input_type.value}"
                    ),
                    details={
                        "mode": config.mode.value,
                        "input_type": config.input_type.value,
                        "host": config.host,
                        "specimen_class": config.specimen_class.value,
                    },
                )
            )
        except (ValidationError, ValueError, FileNotFoundError, OSError, yaml.YAMLError) as exc:
            msg = f"Invalid RunConfig / 2x2 matrix parameters: {exc}"
            checks.append(PreflightCheckResult(name="config_2x2", status="FAIL", message=msg))
            errors.append(msg)
            config = RunConfig(
                mode=mode or RunMode.CLINICAL,
                input_type=input_type or InputType.RNA,
                host=host,
                specimen_class=specimen_class or SpecimenClass.UNSPECIFIED,
                stage_core_nt_to_jobfs=stage_core_nt_to_jobfs,
            )

    effective_host = host or config.host

    # ------------------------------------------------------------------
    # Check 2: Manifest, --db-override, Storage & $PBS_JOBFS Policy
    # ------------------------------------------------------------------
    manifest: DatabaseManifest | None = None
    manifest_sha256 = ""
    manifest_errors: list[str] = []

    try:
        manifest, manifest_sha256 = load_manifest(
            manifest_path=manifest_path,
            override_path=db_override_path,
            site_root=site_root,
        )
    except (ValidationError, ValueError, FileNotFoundError, OSError, yaml.YAMLError) as exc:
        manifest_errors.append(f"Failed loading DatabaseManifest / override: {exc}")

    if manifest is not None:
        if effective_host is not None:
            resolved_host = _resolve_host_spec(manifest, effective_host)
            if resolved_host is None:
                manifest_errors.append(
                    f"Declared host '{effective_host}' not found in manifest.hosts "
                    f"({sorted(manifest.hosts.keys())})"
                )
            else:
                for field_name in (
                    "assembly",
                    "accession",
                    "hostile_masked_bowtie2_prefix",
                    "expected_host_class",
                ):
                    if _is_placeholder(getattr(resolved_host, field_name)):
                        manifest_errors.append(
                            f"HostSpec '{effective_host}' has unresolved placeholder in '{field_name}'"
                        )
                if not _is_placeholder(
                    resolved_host.hostile_masked_bowtie2_prefix
                ) and not _bowtie2_index_exists(resolved_host.hostile_masked_bowtie2_prefix):
                    manifest_errors.append(
                        f"HostSpec '{effective_host}' Bowtie2 index missing or empty "
                        f"(.1.bt2/.1.bt2l): {resolved_host.hostile_masked_bowtie2_prefix}"
                    )

        if config.mode == RunMode.WILDLIFE:
            human_spec = _resolve_host_spec(manifest, "Homo_sapiens", 9606)
            if human_spec is None:
                manifest_errors.append(
                    "Wildlife mode requires 'Homo_sapiens' host entry in manifest.hosts "
                    "for WILDLIFE_HANDLER_CHECK Bowtie2 screening"
                )
            elif _is_placeholder(human_spec.hostile_masked_bowtie2_prefix):
                manifest_errors.append(
                    "Wildlife mode requires non-placeholder Homo_sapiens "
                    "hostile_masked_bowtie2_prefix"
                )
            elif not _bowtie2_index_exists(human_spec.hostile_masked_bowtie2_prefix):
                manifest_errors.append(
                    "Wildlife mode requires Homo_sapiens Bowtie2 index for handler check "
                    f"(.1.bt2/.1.bt2l): {human_spec.hostile_masked_bowtie2_prefix}"
                )

        if gadi_storage_projects is not None:
            mounted = {
                tok.strip() for tok in re.split(r"[+,\s]+", gadi_storage_projects) if tok.strip()
            }
            required_storage = set(manifest.required_gadi_storage)
            for req in manifest.taxonomy.ncbi_taxdump.required_gadi_storage:
                required_storage.add(req)
            for db_entry in manifest.databases.values():
                required_storage.update(db_entry.required_gadi_storage)
            missing_storage = sorted(required_storage - mounted)
            if missing_storage:
                manifest_errors.append(
                    f"Missing Gadi storage mount(s) in --gadi-storage-projects: {missing_storage}"
                )

        # Validate NCBI TaxDump
        taxdump = manifest.taxonomy.ncbi_taxdump
        if _is_placeholder(taxdump.path):
            manifest_errors.append(f"TaxDump path has unresolved placeholder: {taxdump.path}")
        else:
            taxdump_dir = Path(taxdump.path)
            if not taxdump_dir.exists() or not taxdump_dir.is_dir():
                manifest_errors.append(f"TaxDump directory missing: {taxdump_dir}")
            else:
                for req_file in taxdump.required_files:
                    req_path = taxdump_dir / req_file
                    if (
                        not req_path.exists()
                        or not req_path.is_file()
                        or req_path.stat().st_size == 0
                    ):
                        manifest_errors.append(f"Missing or empty TaxDump file: {req_path}")
                if isinstance(taxdump.sha256_manifest, dict):
                    for rel_name, expected_hex in taxdump.sha256_manifest.items():
                        if _is_placeholder(expected_hex):
                            manifest_errors.append(
                                f"TaxDump sha256_manifest has unresolved placeholder for {rel_name}"
                            )
                            continue
                        if not SHA256_HEX_PATTERN.match(expected_hex):
                            manifest_errors.append(
                                f"TaxDump sha256_manifest invalid sha256 format for {rel_name}: {expected_hex}"
                            )
                            continue
                        target = taxdump_dir / rel_name
                        if not target.exists():
                            manifest_errors.append(
                                f"Missing TaxDump file referenced by sha256_manifest: {target}"
                            )
                            continue
                        if not target.is_file():
                            manifest_errors.append(
                                f"TaxDump target referenced by sha256_manifest is not a regular file: {target}"
                            )
                            continue
                        try:
                            actual_hex = compute_file_sha256(target)
                        except OSError as exc:
                            manifest_errors.append(
                                f"Failed reading TaxDump file referenced by sha256_manifest {target}: {exc}"
                            )
                            continue
                        if actual_hex != expected_hex.lower():
                            manifest_errors.append(
                                f"TaxDump SHA256 mismatch for {target}: "
                                f"expected {expected_hex.lower()}, got {actual_hex}"
                            )
                elif taxdump.sha256_manifest and not _is_placeholder(taxdump.sha256_manifest):
                    manifest_errors.extend(
                        _verify_sha256_manifest(Path(taxdump.sha256_manifest), taxdump_dir)
                    )
        if _is_placeholder(taxdump.sha256):
            manifest_errors.append(f"TaxDump sha256 has unresolved placeholder: {taxdump.sha256}")
        elif taxdump.sha256:
            if not SHA256_HEX_PATTERN.match(taxdump.sha256):
                manifest_errors.append(f"TaxDump invalid sha256 format: {taxdump.sha256}")
            elif not _is_placeholder(taxdump.path) and Path(taxdump.path).is_file():
                try:
                    actual = compute_file_sha256(Path(taxdump.path))
                except OSError as exc:
                    manifest_errors.append(
                        f"Failed reading TaxDump for SHA256 check {taxdump.path}: {exc}"
                    )
                else:
                    if actual != taxdump.sha256.lower():
                        manifest_errors.append(
                            f"TaxDump SHA256 mismatch: expected {taxdump.sha256.lower()}, got {actual}"
                        )

        # Validate optional ICTV VMR
        ictv = manifest.taxonomy.ictv_vmr
        if ictv is not None:
            if _is_placeholder(ictv.path):
                manifest_errors.append(f"ICTV VMR path has unresolved placeholder: {ictv.path}")
            elif not _path_exists_nonempty(ictv.path):
                manifest_errors.append(f"ICTV VMR file missing or empty: {ictv.path}")

            if _is_placeholder(ictv.sha256):
                manifest_errors.append(f"ICTV VMR sha256 has unresolved placeholder: {ictv.sha256}")
            elif ictv.sha256:
                if not SHA256_HEX_PATTERN.match(ictv.sha256):
                    manifest_errors.append(f"ICTV VMR invalid sha256 format: {ictv.sha256}")
                elif not _is_placeholder(ictv.path) and Path(ictv.path).is_file():
                    try:
                        actual = compute_file_sha256(Path(ictv.path))
                    except OSError as exc:
                        manifest_errors.append(
                            f"Failed reading ICTV VMR for SHA256 check {ictv.path}: {exc}"
                        )
                    else:
                        if actual != ictv.sha256.lower():
                            manifest_errors.append(
                                f"ICTV VMR SHA256 mismatch: expected {ictv.sha256.lower()}, got {actual}"
                            )

        # Validate databases & $PBS_JOBFS staging policies
        if jobfs_budget_gb is not None and (
            isinstance(jobfs_budget_gb, bool)
            or not math.isfinite(jobfs_budget_gb)
            or jobfs_budget_gb < 0.0
        ):
            manifest_errors.append(
                f"Invalid JOBFS budget: jobfs_budget_gb={jobfs_budget_gb!r} "
                "must be a finite non-negative number"
            )

        if (
            isinstance(taxdump.approx_size_gb, bool)
            or not math.isfinite(taxdump.approx_size_gb)
            or taxdump.approx_size_gb < 0.0
        ):
            manifest_errors.append(
                f"Invalid TaxDump approx_size_gb={taxdump.approx_size_gb!r}: "
                "must be finite and >= 0"
            )

        effective_stage_core_nt = stage_core_nt_to_jobfs or config.stage_core_nt_to_jobfs
        for db_name, db_entry in manifest.databases.items():
            manifest_errors.extend(_validate_database_entry(db_name, db_entry))

            if db_entry.approx_size_gb is not None and (
                isinstance(db_entry.approx_size_gb, bool)
                or not math.isfinite(db_entry.approx_size_gb)
                or db_entry.approx_size_gb < 0.0
            ):
                manifest_errors.append(
                    f"Database '{db_name}' has invalid approx_size_gb={db_entry.approx_size_gb!r}"
                )
            if db_entry.recommended_jobfs_gb is not None and (
                isinstance(db_entry.recommended_jobfs_gb, bool)
                or not math.isfinite(db_entry.recommended_jobfs_gb)
                or db_entry.recommended_jobfs_gb < 0.0
            ):
                manifest_errors.append(
                    f"Database '{db_name}' has invalid recommended_jobfs_gb="
                    f"{db_entry.recommended_jobfs_gb!r}"
                )
            ext_jobfs_raw = getattr(db_entry, "ext_jobfs_gb", None)
            if (
                ext_jobfs_raw is not None
                and isinstance(ext_jobfs_raw, (int, float))
                and (
                    isinstance(ext_jobfs_raw, bool)
                    or not math.isfinite(float(ext_jobfs_raw))
                    or float(ext_jobfs_raw) < 0.0
                )
            ):
                manifest_errors.append(
                    f"Database '{db_name}' has invalid ext_jobfs_gb={ext_jobfs_raw!r}"
                )

            if db_name == "blast_core_nt":
                if not effective_stage_core_nt and db_entry.stage_to_jobfs_policy == "always":
                    manifest_errors.append(
                        "blast_core_nt cannot set stage_to_jobfs_policy='always' unless "
                        "stage_core_nt_to_jobfs=True (Trade-Off 6 requires direct_gdata)"
                    )
                elif (
                    effective_stage_core_nt
                    and db_entry.approx_size_gb is not None
                    and math.isfinite(db_entry.approx_size_gb)
                ):
                    budget = (
                        jobfs_budget_gb
                        if jobfs_budget_gb is not None
                        else db_entry.recommended_jobfs_gb
                    )
                    required_gb = db_entry.approx_size_gb + JOBFS_HEADROOM_GB
                    if (
                        budget is None
                        or not math.isfinite(budget)
                        or budget < 0.0
                        or budget < required_gb
                    ):
                        manifest_errors.append(
                            f"Insufficient JOBFS budget for blast_core_nt staging: "
                            f"need >= {required_gb:.1f} GB, got {budget}"
                        )
            elif (
                db_entry.stage_to_jobfs_policy == "always"
                and db_entry.approx_size_gb is not None
                and math.isfinite(db_entry.approx_size_gb)
            ):
                ext_jobfs = getattr(db_entry, "ext_jobfs_gb", None)
                manifest_jobfs = (
                    db_entry.recommended_jobfs_gb
                    if db_entry.recommended_jobfs_gb is not None
                    else (
                        float(ext_jobfs)
                        if isinstance(ext_jobfs, (int, float)) and not isinstance(ext_jobfs, bool)
                        else None
                    )
                )
                budget = jobfs_budget_gb if jobfs_budget_gb is not None else manifest_jobfs
                if budget is not None:
                    if not math.isfinite(budget) or budget < 0.0:
                        manifest_errors.append(f"Invalid JOBFS budget for '{db_name}': {budget!r}")
                    else:
                        if db_entry.approx_size_gb >= 50.0 or (
                            manifest_jobfs is not None and math.isfinite(manifest_jobfs)
                        ):
                            required_gb = db_entry.approx_size_gb + JOBFS_HEADROOM_GB
                        else:
                            headroom = 5.0 if budget < 55.0 else JOBFS_HEADROOM_GB
                            required_gb = db_entry.approx_size_gb + headroom
                        if budget < required_gb:
                            manifest_errors.append(
                                f"Insufficient JOBFS budget for '{db_name}' "
                                f"(size={db_entry.approx_size_gb:.2f} GB): "
                                f"need >= {required_gb:.2f} GB, got {budget:.2f} GB"
                            )

    if manifest_errors:
        checks.append(
            PreflightCheckResult(
                name="manifest_and_jobfs",
                status="FAIL",
                message="; ".join(manifest_errors),
                details={"errors": manifest_errors},
            )
        )
        errors.extend(manifest_errors)
    else:
        checks.append(
            PreflightCheckResult(
                name="manifest_and_jobfs",
                status="PASS",
                message="Manifest, DB paths, checksums, and JOBFS staging policies validated",
                details={
                    "manifest_id": manifest.manifest_id if manifest else None,
                    "manifest_sha256": manifest_sha256,
                },
            )
        )

    # ------------------------------------------------------------------
    # Check 3: Samplesheet Parsing, Sample ID Hygiene & Gzip FASTQ
    # ------------------------------------------------------------------
    rows: list[dict[str, str]] = []
    samplesheet_errors: list[str] = []

    if not samplesheet.exists():
        samplesheet_errors.append(f"Samplesheet not found: {samplesheet}")
    elif not samplesheet.is_file() or samplesheet.stat().st_size == 0:
        samplesheet_errors.append(f"Samplesheet is missing or empty: {samplesheet}")
    else:
        delimiter = "\t" if samplesheet.suffix.lower() == ".tsv" else ","
        try:
            with samplesheet.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter=delimiter)
                if reader.fieldnames is None:
                    samplesheet_errors.append(f"Samplesheet has no header row: {samplesheet}")
                else:
                    fieldnames = [f.strip() for f in reader.fieldnames if f is not None]
                    has_r1 = "fastq_1" in fieldnames or "r1" in fieldnames
                    if "sample_id" not in fieldnames or not has_r1:
                        samplesheet_errors.append(
                            f"Samplesheet must contain 'sample_id' and 'fastq_1' (or 'r1'); "
                            f"found {fieldnames}"
                        )
                    else:
                        for row_idx, raw_row in enumerate(reader, start=2):
                            if None in raw_row:
                                samplesheet_errors.append(
                                    f"Samplesheet row {row_idx} has unexpected extra column(s): "
                                    f"{raw_row[None]}"
                                )
                                continue
                            missing_cols = [k for k, v in raw_row.items() if v is None]
                            if missing_cols:
                                samplesheet_errors.append(
                                    f"Samplesheet row {row_idx} has fewer columns than header "
                                    f"(missing {missing_cols})"
                                )
                                continue
                            cleaned_row = {
                                k.strip(): v.strip()
                                for k, v in raw_row.items()
                                if k is not None and v is not None
                            }
                            if any(cleaned_row.values()):
                                rows.append(cleaned_row)
                        if not rows and not samplesheet_errors:
                            samplesheet_errors.append(
                                f"Samplesheet contains zero sample rows: {samplesheet}"
                            )
        except (OSError, csv.Error, UnicodeDecodeError) as exc:
            samplesheet_errors.append(f"Failed parsing samplesheet {samplesheet}: {exc}")

    seen_sample_ids: set[str] = set()
    for idx, row in enumerate(rows, start=1):
        sid = row.get("sample_id", "")
        if not sid or not SAMPLE_ID_PATTERN.match(sid):
            samplesheet_errors.append(
                f"Row {idx}: invalid sample_id '{sid}' (must match ^[A-Za-z0-9._-]+$)"
            )
        elif sid in seen_sample_ids:
            samplesheet_errors.append(f"Row {idx}: duplicate sample_id '{sid}'")
        else:
            seen_sample_ids.add(sid)

        fq1_str = row.get("fastq_1") or row.get("r1") or ""
        fq2_str = row.get("fastq_2") or row.get("r2") or ""
        layout_str = (row.get("read_layout") or ReadLayout.PAIRED_END.value).lower()
        requires_r2 = layout_str not in {
            ReadLayout.SINGLE_END.value,
            ReadLayout.LONG_READ.value,
        }

        if not fq1_str:
            samplesheet_errors.append(f"Sample '{sid or idx}': missing fastq_1")
        else:
            fq1_err = _validate_gzip_fastq(Path(fq1_str))
            if fq1_err:
                samplesheet_errors.append(f"Sample '{sid or idx}' fastq_1: {fq1_err}")

        if fq2_str:
            if fq1_str and Path(fq1_str).resolve() == Path(fq2_str).resolve():
                samplesheet_errors.append(
                    f"Sample '{sid or idx}': fastq_1 and fastq_2 point to the same file ({fq1_str})"
                )
            else:
                fq2_err = _validate_gzip_fastq(Path(fq2_str))
                if fq2_err:
                    samplesheet_errors.append(f"Sample '{sid or idx}' fastq_2: {fq2_err}")
        elif requires_r2:
            samplesheet_errors.append(
                f"Sample '{sid or idx}': missing fastq_2 for paired-end layout"
            )

    if samplesheet_errors:
        checks.append(
            PreflightCheckResult(
                name="samplesheet_and_fastqs",
                status="FAIL",
                message="; ".join(samplesheet_errors),
                details={"n_samples": len(rows), "errors": samplesheet_errors},
            )
        )
        errors.extend(samplesheet_errors)
    else:
        checks.append(
            PreflightCheckResult(
                name="samplesheet_and_fastqs",
                status="PASS",
                message=f"Validated {len(rows)} sample(s) and gzipped FASTQ headers",
                details={"n_samples": len(rows)},
            )
        )

    # ------------------------------------------------------------------
    # Check 4: Biological Metadata Sanity
    # ------------------------------------------------------------------
    bio_errors: list[str] = []
    bio_warnings: list[str] = []

    if config.mode == RunMode.CLINICAL and effective_host is not None:
        host_spec = _resolve_host_spec(manifest, effective_host)
        if _norm_host_key(effective_host) != "homo sapiens" and (
            host_spec is None or host_spec.host_taxid != 9606
        ):
            bio_errors.append(
                f"Clinical mode requires Homo_sapiens (taxid 9606); got host='{effective_host}'"
            )

    seen_lane_indices: dict[tuple[str, str, str], str] = {}
    has_ntc = False

    for row in rows:
        sid = row.get("sample_id", "<unknown>")
        is_ntc = _parse_bool(row.get("is_negative_control"), default=False) or _parse_bool(
            row.get("is_ntc"), default=False
        )
        if is_ntc:
            has_ntc = True

        row_host_name = row.get("declared_host_name") or row.get("host") or None
        try:
            row_host_taxid = _parse_optional_int(row.get("declared_host_taxid"))
        except ValueError:
            bio_errors.append(
                f"Sample '{sid}': invalid integer declared_host_taxid '{row.get('declared_host_taxid')}'"
            )
            row_host_taxid = None

        if config.mode == RunMode.CLINICAL and not is_ntc:
            if row_host_name and _norm_host_key(row_host_name) != "homo sapiens":
                bio_errors.append(
                    f"Sample '{sid}': clinical mode forbids non-human declared_host_name='{row_host_name}'"
                )
            if row_host_taxid is not None and row_host_taxid != 9606:
                bio_errors.append(
                    f"Sample '{sid}': clinical mode forbids non-human declared_host_taxid={row_host_taxid}"
                )

        if manifest is not None and (row_host_name is not None or row_host_taxid is not None):
            row_host_spec: HostSpec | None = None
            if row_host_name is not None and row_host_taxid is not None:
                spec_by_name = _resolve_host_spec(manifest, row_host_name, None)
                if spec_by_name is None:
                    bio_errors.append(
                        f"Sample '{sid}': declared host '{row_host_name}' not found in manifest.hosts "
                        f"({sorted(manifest.hosts.keys())})"
                    )
                elif spec_by_name.host_taxid != row_host_taxid:
                    bio_errors.append(
                        f"Sample '{sid}': declared host '{row_host_name}' has host_taxid="
                        f"{spec_by_name.host_taxid}, disagreeing with declared_host_taxid={row_host_taxid}"
                    )
                else:
                    row_host_spec = spec_by_name
            else:
                row_host_spec = _resolve_host_spec(manifest, row_host_name, row_host_taxid)
                if row_host_spec is None:
                    bio_errors.append(
                        f"Sample '{sid}': declared host (name={row_host_name!r}, "
                        f"taxid={row_host_taxid!r}) not found in manifest.hosts "
                        f"({sorted(manifest.hosts.keys())})"
                    )

            if row_host_spec is not None:
                prefix = row_host_spec.hostile_masked_bowtie2_prefix
                if _is_placeholder(prefix):
                    bio_errors.append(
                        f"Sample '{sid}': declared host Bowtie2 prefix has unresolved placeholder: {prefix}"
                    )
                elif not _bowtie2_index_exists(prefix):
                    bio_errors.append(
                        f"Sample '{sid}': declared host Bowtie2 index missing or empty "
                        f"(.1.bt2/.1.bt2l) for '{row_host_name or row_host_spec.host_taxid}': {prefix}"
                    )

        lane = row.get("flowcell_lane", "").strip()
        i7 = row.get("i7_index", "").strip()
        i5 = row.get("i5_index", "").strip()

        if check_lane_crosstalk and (not lane or not i7 or not i5):
            msg = (
                f"Sample '{sid}': missing flowcell_lane/i7_index/i5_index required for "
                "index-hopping crosstalk checks"
            )
            if len(rows) > 1:
                bio_errors.append(msg)
            else:
                bio_warnings.append(msg)

        if lane and i7 and i5:
            key = (lane, i7, i5)
            if key in seen_lane_indices:
                bio_errors.append(
                    f"Duplicate (flowcell_lane, i7_index, i5_index)={key} shared by "
                    f"'{seen_lane_indices[key]}' and '{sid}'"
                )
            else:
                seen_lane_indices[key] = sid

        declared_sex = row.get("declared_sex", "").strip()
        if declared_sex and declared_sex.lower() not in {
            "unknown",
            "na",
            "none",
            "u",
            "undetermined",
        }:
            row_spec = _resolve_host_spec(
                manifest,
                row_host_name or effective_host,
                row_host_taxid,
            )
            if row_spec is not None and not row_spec.sex_check_supported:
                bio_errors.append(
                    f"Sample '{sid}': declared_sex='{declared_sex}' supplied, but host "
                    f"(taxid={row_spec.host_taxid}) has sex_check_supported=False"
                )

    if config.mode == RunMode.CLINICAL and rows and not has_ntc:
        ntc_msg = (
            "BATCH_CONTROLS_INCOMPLETE_AT_PREFLIGHT: clinical run has no "
            "is_negative_control=true row"
        )
        if strict_clinical_ntc:
            bio_errors.append(ntc_msg)
        else:
            bio_warnings.append(ntc_msg)

    if bio_errors:
        checks.append(
            PreflightCheckResult(
                name="biological_metadata_sanity",
                status="FAIL",
                message="; ".join(bio_errors),
                details={"errors": bio_errors, "warnings": bio_warnings},
            )
        )
        errors.extend(bio_errors)
        warnings.extend(bio_warnings)
    elif bio_warnings:
        checks.append(
            PreflightCheckResult(
                name="biological_metadata_sanity",
                status="WARN",
                message="; ".join(bio_warnings),
                details={"warnings": bio_warnings},
            )
        )
        warnings.extend(bio_warnings)
    else:
        checks.append(
            PreflightCheckResult(
                name="biological_metadata_sanity",
                status="PASS",
                message="Biological metadata, lane/index uniqueness, sex support, and NTC checks passed",
            )
        )

    # ------------------------------------------------------------------
    # Check 5: Optional Offline Container Verification
    # ------------------------------------------------------------------
    container_digests: dict[str, str] = {}
    if not check_containers:
        checks.append(
            PreflightCheckResult(
                name="containers",
                status="SKIP",
                message="Offline Singularity container verification skipped (--check-containers not set)",
            )
        )
    else:
        container_errors: list[str] = []
        cache_dir = singularity_cache_dir or (
            Path(manifest.singularity_cache_dir)
            if manifest is not None
            else Path(os.environ.get("NXF_SINGULARITY_CACHEDIR", "."))
        )
        if not cache_dir.exists() or not cache_dir.is_dir():
            container_errors.append(f"Singularity cache directory missing: {cache_dir}")
        elif manifest is not None and manifest.containers:
            for name, image_ref in manifest.containers.items():
                ref_path = Path(image_ref)
                candidates = (
                    [ref_path]
                    if ref_path.is_absolute()
                    else [
                        cache_dir / image_ref,
                        cache_dir / f"{name}.sif",
                    ]
                )
                matched = next(
                    (c for c in candidates if c.exists() and c.is_file() and c.stat().st_size > 0),
                    None,
                )
                if matched is None:
                    container_errors.append(
                        f"Missing offline Singularity image for '{name}' ({image_ref}) in {cache_dir}"
                    )
                else:
                    try:
                        container_digests[name] = compute_file_sha256(matched)
                    except OSError as exc:
                        container_errors.append(
                            f"Failed reading offline Singularity image for '{name}' ({matched}): {exc}"
                        )
        else:
            sifs = sorted(
                p for p in cache_dir.glob("*.sif") if p.is_file() and p.stat().st_size > 0
            )
            if not sifs:
                container_errors.append(f"No non-empty .sif images found in {cache_dir}")
            else:
                for sif in sifs:
                    try:
                        container_digests[sif.name] = compute_file_sha256(sif)
                    except OSError as exc:
                        container_errors.append(
                            f"Failed reading offline Singularity image {sif}: {exc}"
                        )

        if container_errors:
            checks.append(
                PreflightCheckResult(
                    name="containers",
                    status="FAIL",
                    message="; ".join(container_errors),
                    details={"cache_dir": str(cache_dir), "errors": container_errors},
                )
            )
            errors.extend(container_errors)
        else:
            checks.append(
                PreflightCheckResult(
                    name="containers",
                    status="PASS",
                    message=f"Verified offline Singularity images in {cache_dir}",
                    details={"cache_dir": str(cache_dir)},
                )
            )

    # ------------------------------------------------------------------
    # Check 6: Optional Gadi Account & Quota Sanity
    # ------------------------------------------------------------------
    if not check_gadi:
        checks.append(
            PreflightCheckResult(
                name="gadi_account_and_quota",
                status="SKIP",
                message="Gadi nci_account/quota verification skipped (--check-gadi not set)",
            )
        )
    else:
        runner = command_runner or _default_command_runner
        project = gadi_project or (manifest.gadi_project if manifest else "on47")
        gadi_errors: list[str] = []
        gadi_details: dict[str, Any] = {"gadi_project": project}

        for cmd in (["nci_account", "-P", project], ["quota"]):
            try:
                proc = runner(cmd)
                gadi_details[cmd[0]] = {
                    "returncode": proc.returncode,
                    "stdout": proc.stdout.strip(),
                    "stderr": proc.stderr.strip(),
                }
                if proc.returncode != 0:
                    gadi_errors.append(
                        f"Command '{' '.join(cmd)}' failed (exit {proc.returncode}): "
                        f"{proc.stderr.strip() or proc.stdout.strip()}"
                    )
                else:
                    combined = f"{proc.stdout}\n{proc.stderr}".lower()
                    if "insufficient" in combined or "exceeded" in combined:
                        gadi_errors.append(
                            f"Command '{' '.join(cmd)}' reported quota/SU exhaustion: "
                            f"{proc.stdout.strip()}"
                        )
            except FileNotFoundError:
                gadi_errors.append(f"Gadi CLI command not found: {cmd[0]}")

        if gadi_errors:
            checks.append(
                PreflightCheckResult(
                    name="gadi_account_and_quota",
                    status="FAIL",
                    message="; ".join(gadi_errors),
                    details=gadi_details,
                )
            )
            errors.extend(gadi_errors)
        else:
            checks.append(
                PreflightCheckResult(
                    name="gadi_account_and_quota",
                    status="PASS",
                    message=f"Gadi account ({project}) and quota checks passed",
                    details=gadi_details,
                )
            )

    skipped_optional_dbs, configured_optional_dbs = _evaluate_optional_databases(manifest)
    if skipped_optional_dbs:
        checks.append(
            PreflightCheckResult(
                name="optional_databases",
                status="SKIP",
                message=(
                    "Optional screen DBs unconfigured (short-circuited): "
                    + ", ".join(skipped_optional_dbs)
                ),
                details={
                    "skipped_flags": skipped_optional_dbs,
                    "configured": configured_optional_dbs,
                },
            )
        )
    else:
        checks.append(
            PreflightCheckResult(
                name="optional_databases",
                status="PASS",
                message="All optional screen DBs configured and validated",
                details={
                    "skipped_flags": [],
                    "configured": configured_optional_dbs,
                },
            )
        )

    # ------------------------------------------------------------------
    # Artifact Emission: preflight_report.json & frozen provenance.json
    # ------------------------------------------------------------------
    exit_code = 1 if any(c.status == "FAIL" for c in checks) else 0
    timestamp_utc = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")

    effective_prov_specimen_class = config.specimen_class
    if effective_prov_specimen_class == SpecimenClass.UNSPECIFIED and rows:
        row_spec_classes = {
            row.get("specimen_class", "").strip().lower()
            for row in rows
            if row.get("specimen_class")
        }
        valid_non_unspec = {
            sc
            for sc in row_spec_classes
            if sc in {SpecimenClass.STERILE.value, SpecimenClass.NON_STERILE.value}
        }
        if len(valid_non_unspec) == 1 and row_spec_classes == valid_non_unspec:
            effective_prov_specimen_class = SpecimenClass(next(iter(valid_non_unspec)))

    report_payload: dict[str, Any] = {
        "schema_version": "2.0",
        "status": "PASS" if exit_code == 0 else "FAIL",
        "exit_code": exit_code,
        "timestamp_utc": timestamp_utc,
        "manifest_id": manifest.manifest_id if manifest is not None else None,
        "manifest_sha256": manifest_sha256,
        "mode": config.mode.value,
        "input_type": config.input_type.value,
        "specimen_class": effective_prov_specimen_class.value,
        "host": effective_host,
        "n_samples": len(rows),
        "skipped_optional_dbs": skipped_optional_dbs,
        "checks": [c.model_dump(mode="json") for c in checks],
        "errors": errors,
        "warnings": warnings,
    }

    report_path = out_report or Path("preflight_report.json")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        json.dumps(
            _sanitize_json_value(report_payload),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n",
        encoding="utf-8",
    )

    if manifest is not None:
        provenance = ProvenanceBundle(
            schema_version="2.0",
            manifest_id=manifest.manifest_id,
            manifest_sha256=manifest_sha256,
            resolved_manifest=manifest.model_dump(mode="json"),
            override_reasons=list(manifest.override_reasons),
            preflight_passed=(exit_code == 0),
            mode=config.mode,
            input_type=config.input_type,
            specimen_class=effective_prov_specimen_class,
            batch_incomplete=False,
            skipped_optional_dbs=skipped_optional_dbs,
            container_digests=container_digests,
            tool_versions={"pathogen-disco-core": __version__},
            git_commit=_get_git_commit(),
            created_utc=timestamp_utc,
        )
        provenance_path = out_provenance or Path("provenance.json")
        provenance_path.parent.mkdir(parents=True, exist_ok=True)
        provenance_path.write_text(
            json.dumps(
                _sanitize_json_value(provenance.model_dump(mode="json")),
                indent=2,
                allow_nan=False,
            )
            + "\n",
            encoding="utf-8",
        )

    return exit_code, report_payload
