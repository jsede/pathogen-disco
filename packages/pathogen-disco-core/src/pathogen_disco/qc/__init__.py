"""Host QC, MetaCOXI profiling, XY/ZW sex-check, and ribo-depletion QC package (M2)."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import polars as pl

from pathogen_disco.qc.metacoxi import METACOXI_SUMMARY_SCHEMA, profile_metacoxi
from pathogen_disco.qc.read_retention import evaluate_read_retention
from pathogen_disco.qc.sex_check import SEX_CHECK_SCHEMA, evaluate_sex_check
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode
from pathogen_disco.schemas.manifest import DatabaseManifest, HostSpec, load_manifest
from pathogen_disco.schemas.reports import QCStatus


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


def _lookup_host_spec(manifest: DatabaseManifest, host_name: str) -> HostSpec:
    if host_name in manifest.hosts:
        return manifest.hosts[host_name]
    target = " ".join(host_name.replace("_", " ").strip().lower().split())
    for key, spec in manifest.hosts.items():
        norm_key = " ".join(key.replace("_", " ").strip().lower().split())
        if norm_key == target:
            return spec
    raise ValueError(
        f"Host {host_name!r} not found in manifest.hosts: {sorted(manifest.hosts.keys())}"
    )


def run_qc_host(
    sample_id: str,
    mode: RunMode,
    input_type: InputType,
    host_spec: HostSpec | None = None,
    host_name: str | None = None,
    manifest_path: Path | None = None,
    metacoxi_pileup: Path | None = None,
    metacoxi_metadata: Path | None = None,
    host_pileup: Path | None = None,
    fastp_json: Path | None = None,
    rrna_stats: Path | None = None,
    taxdump_dir: Path | None = None,
    coi_taxid_slice: Path | None = None,
    declared_sex: str | None = None,
    phix_removed: int = 0,
    ercc_removed: int = 0,
    human_handler_reads_rpm: float = 0.0,
    config: RunConfig | None = None,
    out_dir: Path | None = None,
    out_qc_json: Path | None = None,
    out_metacoxi_tsv: Path | None = None,
    out_sex_tsv: Path | None = None,
    is_negative_control: bool = False,
    is_positive_control: bool = False,
    coi_blocklist: Path | None = None,
) -> QCStatus:
    """Run host QC, MetaCOXI profiling, sex check, and rRNA depletion audit (implemented in M2)."""
    cfg = config or RunConfig(mode=mode, input_type=input_type)

    manifest: DatabaseManifest | None = None
    if manifest_path is not None or (host_spec is None and host_name is not None):
        manifest, _ = load_manifest(manifest_path)

    resolved_host_spec = host_spec
    if resolved_host_spec is None and host_name is not None and manifest is not None:
        resolved_host_spec = _lookup_host_spec(manifest, host_name)

    resolved_taxdump_dir = taxdump_dir
    if resolved_taxdump_dir is None and manifest is not None:
        candidate_taxdump = Path(manifest.taxonomy.ncbi_taxdump.path)
        if candidate_taxdump.is_dir():
            resolved_taxdump_dir = candidate_taxdump

    resolved_metacoxi_meta = metacoxi_metadata
    if resolved_metacoxi_meta is None and metacoxi_pileup is not None and manifest is not None:
        mc_entry = manifest.databases.get("metacoxi")
        if mc_entry is not None and mc_entry.taxonomy_tsv:
            candidate_meta = Path(mc_entry.taxonomy_tsv)
            if candidate_meta.is_file():
                resolved_metacoxi_meta = candidate_meta

    base_qc = evaluate_read_retention(
        sample_id=sample_id,
        mode=mode,
        input_type=input_type,
        fastp_json=fastp_json,
        rrna_stats=rrna_stats,
        phix_removed=phix_removed,
        ercc_removed=ercc_removed,
        human_handler_reads_rpm=human_handler_reads_rpm,
        config=cfg,
    )

    updates: dict[str, Any] = {}
    combined_flags = list(base_qc.qc_flags)

    if metacoxi_pileup is not None:
        if resolved_metacoxi_meta is None:
            raise ValueError("metacoxi_metadata is required when metacoxi_pileup is provided")
        metacoxi_df, metacoxi_meta = profile_metacoxi(
            sample_id=sample_id,
            mode=mode,
            metacoxi_pileup=metacoxi_pileup,
            metacoxi_metadata=resolved_metacoxi_meta,
            declared_host_taxid=(
                resolved_host_spec.host_taxid if resolved_host_spec is not None else None
            ),
            declared_host_name=host_name,
            taxdump_dir=resolved_taxdump_dir,
            coi_taxid_slice=coi_taxid_slice,
            config=cfg,
            is_negative_control=is_negative_control,
            is_positive_control=is_positive_control,
            coi_blocklist_path=coi_blocklist,
        )
        updates["host_coi_top_taxid"] = metacoxi_meta["host_coi_top_taxid"]
        updates["host_coi_top_name"] = metacoxi_meta["host_coi_top_name"]
        updates["host_coi_fraction"] = metacoxi_meta["host_coi_fraction"]
        updates["host_coi_concordant"] = metacoxi_meta["host_coi_concordant"]
        updates["coi_status"] = metacoxi_meta["coi_status"]
        updates["species_table"] = metacoxi_meta["species_table"]
        combined_flags.extend(metacoxi_meta["qc_flags"])
    else:
        metacoxi_df = pl.DataFrame(schema=METACOXI_SUMMARY_SCHEMA)

    if host_pileup is not None:
        if resolved_host_spec is None:
            raise ValueError(
                "host_spec (or manifest + host) is required when host_pileup is provided"
            )
        sex_df, sex_meta = evaluate_sex_check(
            sample_id=sample_id,
            input_type=input_type,
            host_spec=resolved_host_spec,
            host_pileup=host_pileup,
            declared_sex=declared_sex,
            config=cfg,
        )
        updates["genetic_sex_call"] = sex_meta["genetic_sex_call"]
        updates["sex_concordant"] = sex_meta["sex_concordant"]
        combined_flags.extend(sex_meta["qc_flags"])
    else:
        sex_df = pl.DataFrame(schema=SEX_CHECK_SCHEMA)

    updates["qc_flags"] = combined_flags
    final_qc = QCStatus.model_validate(
        {**base_qc.model_dump(exclude={"ribo_depletion_qc_status", "called_sex"}), **updates}
    )

    qc_json_path = out_qc_json or (out_dir / "host_qc.json" if out_dir is not None else None)
    metacoxi_tsv_path = out_metacoxi_tsv or (
        out_dir / "metacoxi_summary.tsv" if out_dir is not None else None
    )
    sex_tsv_path = out_sex_tsv or (out_dir / "sex_check.tsv" if out_dir is not None else None)

    if qc_json_path is not None:
        qc_json_path.parent.mkdir(parents=True, exist_ok=True)
        qc_json_path.write_text(
            json.dumps(
                _sanitize_json_value(final_qc.model_dump(mode="json")),
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
            + "\n",
            encoding="utf-8",
        )
    if metacoxi_tsv_path is not None:
        metacoxi_tsv_path.parent.mkdir(parents=True, exist_ok=True)
        metacoxi_df.write_csv(metacoxi_tsv_path, separator="\t")
    if sex_tsv_path is not None:
        sex_tsv_path.parent.mkdir(parents=True, exist_ok=True)
        sex_df.write_csv(sex_tsv_path, separator="\t")

    return final_qc


__all__ = ["run_qc_host"]
