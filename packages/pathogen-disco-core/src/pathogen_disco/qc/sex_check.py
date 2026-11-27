"""XY/ZW non-PAR length-normalized genetic sex check module (M2)."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import polars as pl

from pathogen_disco.schemas.config import InputType, RunConfig, normalize_declared_sex
from pathogen_disco.schemas.evidence import SchemaValidationError, read_metacoxi_coverage
from pathogen_disco.schemas.manifest import HostSpec

SEX_CHECK_COLS: list[str] = [
    "sample_id",
    "host_taxid",
    "sex_system",
    "input_type",
    "chr_x_id",
    "chr_y_id",
    "x_reads",
    "y_reads",
    "autosomal_reads",
    "x_depth",
    "y_depth",
    "autosomal_depth",
    "x_autosome_ratio",
    "y_autosome_ratio",
    "y_x_ratio",
    "declared_sex",
    "genetic_sex_call",
    "called_sex",
    "sex_concordant",
]

SEX_CHECK_SCHEMA: dict[str, pl.DataType] = {
    "sample_id": pl.Utf8(),
    "host_taxid": pl.Int64(),
    "sex_system": pl.Utf8(),
    "input_type": pl.Utf8(),
    "chr_x_id": pl.Utf8(),
    "chr_y_id": pl.Utf8(),
    "x_reads": pl.Int64(),
    "y_reads": pl.Int64(),
    "autosomal_reads": pl.Int64(),
    "x_depth": pl.Float64(),
    "y_depth": pl.Float64(),
    "autosomal_depth": pl.Float64(),
    "x_autosome_ratio": pl.Float64(),
    "y_autosome_ratio": pl.Float64(),
    "y_x_ratio": pl.Float64(),
    "declared_sex": pl.Utf8(),
    "genetic_sex_call": pl.Utf8(),
    "called_sex": pl.Utf8(),
    "sex_concordant": pl.Boolean(),
}


def evaluate_sex_check(
    sample_id: str,
    input_type: InputType,
    host_spec: HostSpec,
    host_pileup: Path,
    declared_sex: str | None = None,
    config: RunConfig | None = None,
) -> tuple[pl.DataFrame, dict[str, Any]]:
    """Evaluate autosomal and non-PAR XY/ZW coverage sex ratio (implemented in M2)."""
    cfg = config or RunConfig(input_type=input_type)
    norm_declared_sex = normalize_declared_sex(declared_sex)
    pileup_df = read_metacoxi_coverage(host_pileup)

    sex_system = host_spec.sex_system or ""
    chr_x = host_spec.chrX or ""
    chr_y = host_spec.chrY or ""

    unsupported = (
        not host_spec.sex_check_supported
        or host_spec.sex_system is None
        or not host_spec.chrX
        or not host_spec.chrY
        or not host_spec.chrX_nonpar_len_bp
        or not host_spec.chrY_nonpar_len_bp
    )

    x_reads = 0
    y_reads = 0
    autosomal_reads = 0
    autosomal_len_bp = 0

    if pileup_df.height > 0:
        required_sex_cols = ("Length", "Plus_reads", "Minus_reads")
        null_cols: list[str] = []
        for col in required_sex_cols:
            if pileup_df.schema[col] in (pl.Float64, pl.Float32):
                invalid_count = int(
                    pileup_df.select(
                        (
                            pl.col(col).is_null()
                            | pl.col(col).is_nan().fill_null(False)
                            | pl.col(col).is_infinite().fill_null(False)
                        ).sum()
                    ).item()
                )
            else:
                invalid_count = pileup_df[col].null_count()
            if invalid_count > 0:
                null_cols.append(col)
        if null_cols:
            raise SchemaValidationError(
                f"Null or non-numeric values in required host_pileup columns {null_cols} of {host_pileup}"
            )
        neg_sex_cols = [
            col
            for col in required_sex_cols
            if bool(pileup_df.select((pl.col(col) < 0).fill_null(False).any()).item())
        ]
        if neg_sex_cols:
            raise SchemaValidationError(
                f"Negative values in required host_pileup columns {neg_sex_cols} of {host_pileup}"
            )
        with_reads = pileup_df.with_columns(
            (pl.col("Plus_reads") + pl.col("Minus_reads")).alias("total_reads")
        )
        if with_reads["total_reads"].null_count() > 0:
            raise SchemaValidationError(f"Null values in computed 'total_reads' for {host_pileup}")
        for row in with_reads.to_dicts():
            contig_id = str(row["ID"])
            raw_total = row.get("total_reads")
            raw_len = row.get("Length")
            if raw_total is None or raw_len is None:
                raise SchemaValidationError(
                    f"Missing numeric read/length values for contig {contig_id!r} in {host_pileup}"
                )
            reads = int(raw_total)
            length_bp = int(raw_len)
            if host_spec.chrX and contig_id == host_spec.chrX:
                x_reads += reads
            elif host_spec.chrY and contig_id == host_spec.chrY:
                y_reads += reads
            elif host_spec.mito and contig_id == host_spec.mito:
                continue
            else:
                autosomal_reads += reads
                autosomal_len_bp += max(0, length_bp)

    effective_auto_len = host_spec.autosomal_length_bp or autosomal_len_bp
    autosomal_depth: float | None = (
        round(autosomal_reads / (effective_auto_len / 1000.0), 6)
        if effective_auto_len > 0
        else None
    )

    if unsupported:
        row_data = {
            "sample_id": sample_id,
            "host_taxid": host_spec.host_taxid,
            "sex_system": sex_system,
            "input_type": input_type.value,
            "chr_x_id": chr_x,
            "chr_y_id": chr_y,
            "x_reads": x_reads,
            "y_reads": y_reads,
            "autosomal_reads": autosomal_reads,
            "x_depth": None,
            "y_depth": None,
            "autosomal_depth": autosomal_depth,
            "x_autosome_ratio": None,
            "y_autosome_ratio": None,
            "y_x_ratio": None,
            "declared_sex": norm_declared_sex,
            "genetic_sex_call": "SEX_CHECK_UNSUPPORTED",
            "called_sex": "SEX_CHECK_UNSUPPORTED",
            "sex_concordant": None,
        }
        return pl.DataFrame([row_data], schema=SEX_CHECK_SCHEMA), {
            "genetic_sex_call": "SEX_CHECK_UNSUPPORTED",
            "called_sex": "SEX_CHECK_UNSUPPORTED",
            "sex_concordant": None,
            "qc_flags": [],
        }

    assert host_spec.chrX_nonpar_len_bp is not None
    assert host_spec.chrY_nonpar_len_bp is not None
    x_depth = x_reads / (host_spec.chrX_nonpar_len_bp / 1000.0)
    y_depth = y_reads / (host_spec.chrY_nonpar_len_bp / 1000.0)

    if x_depth > 0.0:
        y_x_ratio: float | None = y_depth / x_depth
    elif y_depth > 0.0:
        y_x_ratio = math.inf
    else:
        y_x_ratio = None

    x_autosome_ratio = (
        round(x_depth / autosomal_depth, 6)
        if autosomal_depth is not None and autosomal_depth > 0.0
        else None
    )
    y_autosome_ratio = (
        round(y_depth / autosomal_depth, 6)
        if autosomal_depth is not None and autosomal_depth > 0.0
        else None
    )

    qc_flags: list[str] = []
    sex_concordant: bool | None = None

    if autosomal_reads < cfg.sex_min_autosomal_reads or (x_reads + y_reads) < cfg.sex_min_xy_reads:
        genetic_sex_call = "INDETERMINATE_LOW_DEPTH"
        called_sex = "Undetermined_Low_Depth"
    else:
        if host_spec.sex_system == "XY":
            if y_x_ratio is not None and y_x_ratio < cfg.sex_homogametic_ratio_max:
                base_call = "Female"
            elif (
                y_x_ratio is not None
                and cfg.sex_heterogametic_ratio_min <= y_x_ratio <= cfg.sex_heterogametic_ratio_max
                and y_reads >= cfg.sex_min_heterogametic_reads
            ):
                base_call = "Male"
            else:
                base_call = "INDETERMINATE"
        else:  # ZW: chrX=Z, chrY=W; heterogametic ZW is Female (no upper ratio cap)
            if (
                y_x_ratio is not None
                and math.isfinite(y_x_ratio)
                and y_x_ratio < cfg.sex_homogametic_ratio_max
            ):
                base_call = "Male"
            elif (
                y_x_ratio is not None
                and math.isfinite(y_x_ratio)
                and y_x_ratio >= cfg.sex_heterogametic_ratio_min
                and y_reads >= cfg.sex_min_heterogametic_reads
            ):
                base_call = "Female"
            else:
                base_call = "INDETERMINATE"

        if input_type == InputType.RNA:
            genetic_sex_call = f"RNA_EXPRESSION_SEX_MARKER_{base_call}"
            called_sex = genetic_sex_call
            sex_concordant = None
        else:
            genetic_sex_call = base_call
            called_sex = "Undetermined_Low_Depth" if base_call == "INDETERMINATE" else base_call
            if base_call in {"Male", "Female"} and norm_declared_sex in {"M", "F"}:
                expected = "Male" if norm_declared_sex == "M" else "Female"
                sex_concordant = base_call == expected
                if not sex_concordant:
                    qc_flags.append("SEX_DISCORDANCE")

    row_data = {
        "sample_id": sample_id,
        "host_taxid": host_spec.host_taxid,
        "sex_system": sex_system,
        "input_type": input_type.value,
        "chr_x_id": chr_x,
        "chr_y_id": chr_y,
        "x_reads": x_reads,
        "y_reads": y_reads,
        "autosomal_reads": autosomal_reads,
        "x_depth": round(x_depth, 6),
        "y_depth": round(y_depth, 6),
        "autosomal_depth": autosomal_depth,
        "x_autosome_ratio": x_autosome_ratio,
        "y_autosome_ratio": y_autosome_ratio,
        "y_x_ratio": (
            round(y_x_ratio, 6) if y_x_ratio is not None and math.isfinite(y_x_ratio) else y_x_ratio
        ),
        "declared_sex": norm_declared_sex,
        "genetic_sex_call": genetic_sex_call,
        "called_sex": called_sex,
        "sex_concordant": sex_concordant,
    }
    sex_df = pl.DataFrame([row_data], schema=SEX_CHECK_SCHEMA)
    meta_out: dict[str, Any] = {
        "genetic_sex_call": genetic_sex_call,
        "called_sex": called_sex,
        "sex_concordant": sex_concordant,
        "qc_flags": qc_flags,
    }
    return sex_df, meta_out


__all__ = ["SEX_CHECK_COLS", "SEX_CHECK_SCHEMA", "evaluate_sex_check"]
