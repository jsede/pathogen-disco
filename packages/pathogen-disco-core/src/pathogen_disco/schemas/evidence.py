"""Fail-loud Polars tabular evidence schemas, readers, and validators."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import polars as pl
from polars.exceptions import PolarsError


class SchemaValidationError(ValueError):
    """Raised on tabular/Parquet schema, header, column-count, or coercion errors."""


BLAST_OUTFMT6_COLS: list[str] = [
    "qseqid",
    "qlen",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "staxids",
    "sskingdoms",
]

DIAMOND_OUTFMT6_COLS: list[str] = [
    "qseqid",
    "qlen",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "staxids",
]

ORF_MAP_COLS: list[str] = [
    "orf_id",
    "prodigal_id",
    "parent_contig",
    "orf_number",
    "start",
    "end",
    "strand",
    "nt_length",
    "aa_length_est",
    "retained_for_diamond",
]

ORF_MAP_OPTIONAL_COLS: list[str] = [
    "caller",
    "score",
    "has_internal_stop",
    "internal_stop_count",
]

CDD_OUTFMT6_COLS: list[str] = [
    "qseqid",
    "qstart",
    "qend",
    "sseqid",
    "stitle",
    "evalue",
    "bitscore",
    "pident",
]

UNIVEC_COLS: list[str] = [
    "qseqid",
    "qlen",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
]

UNIVEC_REQUIRED_COLS: list[str] = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qstart",
    "qend",
    "evalue",
    "bitscore",
]

CONTAMINANT_BLOCKLIST_COLS: list[str] = ["accession", "reason"]

REPEAT_SCREEN_COLS: list[str] = [
    "contig_id",
    "repeat_name",
    "repeat_family",
    "pident",
    "aligned_bp",
    "coverage_pct",
]

RDNA_TAG_COLS: list[str] = [
    "contig_id",
    "marker_type",
    "aligned_bp",
    "contig_cov_frac",
    "pident",
]

AMRFINDER_REQUIRED_COLS: list[str] = [
    "Contig id",
    "Gene symbol",
    "Sequence name",
    "Class",
    "Subclass",
]

AMRFINDER_ALIAS_MAP: dict[str, str] = {
    "Contig id": "contig_id",
    "Gene symbol": "gene_symbol",
    "Sequence name": "sequence_name",
    "Class": "class",
    "Subclass": "subclass",
    "% Coverage of reference sequence": "cov_pct",
    "% Identity to reference sequence": "pident",
}

AMRFINDER_CANONICAL_REQUIRED_COLS: list[str] = [
    "contig_id",
    "gene_symbol",
    "sequence_name",
    "class",
    "subclass",
]

METACOXI_COVERAGE_COLS: list[str] = [
    "#ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
]

METACOXI_COVERAGE_NORMALIZED_COLS: list[str] = [
    "ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
]

METACOXI_METADATA_REQUIRED_COLS: list[str] = [
    "Accession",
    "Sequence_Length",
    "Kingdom",
    "Kingdom_Taxid",
    "Phylum",
    "Phylum_Taxid",
    "Class",
    "Class_Taxid",
    "Order",
    "Order_Taxid",
    "Family",
    "Family_Taxid",
    "Genus",
    "Genus_Taxid",
    "Species",
    "Species_Taxid",
    "MitochondrialGeneticCode",
    "host",
]

METACOXI_METADATA_ALL_COLS: list[str] = [
    "Accession",
    "Sequence_Length",
    "Kingdom",
    "Kingdom_Taxid",
    "Phylum",
    "Phylum_Taxid",
    "Class",
    "Class_Taxid",
    "Order",
    "Order_Taxid",
    "Family",
    "Family_Taxid",
    "Genus",
    "Genus_Taxid",
    "Species",
    "Species_Taxid",
    "MitochondrialGeneticCode",
    "country",
    "country_address",
    "host",
    "collection_year",
    "collection_complete_date",
    "geographical_coordinates",
    "RetrievalLink",
    "Provenance_DB",
]

ABUNDANCE_COLS: list[str] = [
    "contig_id",
    "contig_len_bp",
    "mapped_reads",
    "rpm_total_reads",
    "tpm_nonhost",
    "mean_depth",
    "median_depth",
    "coverage_breadth_pct",
]

PER_BASE_COVERAGE_COLS: list[str] = [
    "contig_id",
    "start",
    "end",
    "median_depth",
    "spanning_pairs",
]

UNASSEMBLED_COLS: list[str] = [
    "sample_id",
    "taxid",
    "scientific_name",
    "read_pairs",
    "distinct_kmer_positions",
    "read_dispersion_kmer_bins",
    "verified_by_alignment",
    "best_hit_taxid",
    "best_pident",
    "rpm_total_reads",
]

BLAST_SCHEMA: dict[str, pl.DataType] = {
    "qseqid": pl.Utf8(),
    "qlen": pl.Int64(),
    "sseqid": pl.Utf8(),
    "stitle": pl.Utf8(),
    "pident": pl.Float64(),
    "length": pl.Int64(),
    "qstart": pl.Int64(),
    "qend": pl.Int64(),
    "sstart": pl.Int64(),
    "send": pl.Int64(),
    "evalue": pl.Float64(),
    "bitscore": pl.Float64(),
    "staxids": pl.Utf8(),
    "sskingdoms": pl.Utf8(),
    "qcov": pl.Float64(),
}

DIAMOND_SCHEMA: dict[str, pl.DataType] = {
    "qseqid": pl.Utf8(),
    "qlen_aa": pl.Int64(),
    "sseqid": pl.Utf8(),
    "stitle": pl.Utf8(),
    "pident": pl.Float64(),
    "length": pl.Int64(),
    "qstart": pl.Int64(),
    "qend": pl.Int64(),
    "sstart": pl.Int64(),
    "send": pl.Int64(),
    "evalue": pl.Float64(),
    "bitscore": pl.Float64(),
    "staxids": pl.Utf8(),
    "qcov": pl.Float64(),
}

ORF_MAP_SCHEMA: dict[str, pl.DataType] = {
    "orf_id": pl.Utf8(),
    "prodigal_id": pl.Utf8(),
    "parent_contig": pl.Utf8(),
    "orf_number": pl.Int64(),
    "start": pl.Int64(),
    "end": pl.Int64(),
    "strand": pl.Utf8(),
    "nt_length": pl.Int64(),
    "aa_length_est": pl.Int64(),
    "retained_for_diamond": pl.Boolean(),
}

CDD_SCHEMA: dict[str, pl.DataType] = {
    "qseqid": pl.Utf8(),
    "qstart": pl.Int64(),
    "qend": pl.Int64(),
    "sseqid": pl.Utf8(),
    "stitle": pl.Utf8(),
    "evalue": pl.Float64(),
    "bitscore": pl.Float64(),
    "pident": pl.Float64(),
}

UNIVEC_SCHEMA: dict[str, pl.DataType] = {
    "qseqid": pl.Utf8(),
    "sseqid": pl.Utf8(),
    "pident": pl.Float64(),
    "length": pl.Int64(),
    "qstart": pl.Int64(),
    "qend": pl.Int64(),
    "evalue": pl.Float64(),
    "bitscore": pl.Float64(),
}

METACOXI_COVERAGE_SCHEMA: dict[str, pl.DataType] = {
    "ID": pl.Utf8(),
    "Avg_fold": pl.Float64(),
    "Length": pl.Int64(),
    "Ref_GC": pl.Float64(),
    "Covered_percent": pl.Float64(),
    "Covered_bases": pl.Int64(),
    "Plus_reads": pl.Int64(),
    "Minus_reads": pl.Int64(),
    "Read_GC": pl.Float64(),
    "Median_fold": pl.Float64(),
    "Std_Dev": pl.Float64(),
}


def _scan_named_tsv_header(path: Path) -> list[str] | None:
    header_fields: list[str] | None = None
    first_blank_line: int | None = None
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            stripped = raw_line.rstrip("\r\n")
            if stripped == "":
                if header_fields is not None:
                    raise SchemaValidationError(
                        f"TSV schema mismatch in {path} at line {line_no}: "
                        f"unexpected blank line (expected {len(header_fields)} columns)"
                    )
                if first_blank_line is None:
                    first_blank_line = line_no
                continue
            if first_blank_line is not None:
                raise SchemaValidationError(
                    f"TSV schema mismatch in {path} at line {first_blank_line}: "
                    f"unexpected leading blank line"
                )
            fields = stripped.split("\t")
            if header_fields is None:
                header_fields = fields
            elif len(fields) != len(header_fields):
                raise SchemaValidationError(
                    f"TSV schema mismatch in {path} at line {line_no}: "
                    f"expected {len(header_fields)} columns, got {len(fields)}"
                )
    return header_fields


def _empty_df(schema: Mapping[str, pl.DataType]) -> pl.DataFrame:
    return pl.DataFrame(schema=dict(schema))


def _read_raw_tsv(
    path: Path,
    *,
    has_header: bool,
    new_columns: Sequence[str] | None = None,
) -> pl.DataFrame:
    try:
        return pl.read_csv(
            path,
            separator="\t",
            has_header=has_header,
            new_columns=list(new_columns) if new_columns is not None else None,
            infer_schema_length=0,
            quote_char=None,
            truncate_ragged_lines=False,
        )
    except (PolarsError, OSError, ValueError) as exc:
        raise SchemaValidationError(f"Failed reading TSV {path}: {exc}") from exc


def _cast_and_check_coercion(
    df: pl.DataFrame,
    numeric_types: Mapping[str, pl.DataType],
    required_numeric_cols: Sequence[str],
    path: Path,
) -> pl.DataFrame:
    if df.height == 0:
        exprs = [
            pl.col(col).cast(dtype, strict=False)
            for col, dtype in numeric_types.items()
            if col in df.columns
        ]
        return df.with_columns(exprs) if exprs else df

    cast_exprs: list[pl.Expr] = []
    for col, dtype in numeric_types.items():
        if col not in df.columns:
            continue
        if df.schema[col] == dtype:
            continue
        if df.schema[col] == pl.Utf8:
            cast_exprs.append(pl.col(col).str.strip_chars().cast(dtype, strict=False))
        else:
            cast_exprs.append(pl.col(col).cast(dtype, strict=False))

    casted = df.with_columns(cast_exprs) if cast_exprs else df
    for col in required_numeric_cols:
        if col not in casted.columns:
            continue
        if casted.schema[col] in (pl.Float64, pl.Float32):
            invalid_count = int(
                casted.select(
                    (
                        pl.col(col).is_null()
                        | pl.col(col).is_nan().fill_null(False)
                        | pl.col(col).is_infinite().fill_null(False)
                    ).sum()
                ).item()
            )
        else:
            invalid_count = casted[col].null_count()
        if invalid_count > 0:
            raise SchemaValidationError(
                f"Numeric coercion failure (Null or non-numeric / Null or non-finite values: "
                f"{invalid_count}/{casted.height} rows) in column '{col}' of {path}"
            )
    return casted


def _check_nonnegative_cols(
    df: pl.DataFrame,
    path: Path,
    *,
    cols: Sequence[str],
) -> None:
    if df.height == 0:
        return
    for col in cols:
        if col in df.columns:
            bad = df.filter(pl.col(col).is_not_null() & (pl.col(col) < 0)).height
            if bad > 0:
                raise SchemaValidationError(
                    f"Negative value invariant violation in {path}: '{col}' must be >= 0 ({bad} rows)"
                )


def _check_positive_coords(
    df: pl.DataFrame,
    path: Path,
    *,
    positive_cols: Sequence[str] = (),
    qstart_col: str | None = None,
    qend_col: str | None = None,
) -> None:
    if df.height == 0:
        return
    for col in positive_cols:
        if col in df.columns:
            bad = df.filter(pl.col(col).is_not_null() & (pl.col(col) <= 0)).height
            if bad > 0:
                raise SchemaValidationError(
                    f"Coordinate/length invariant violation in {path}: '{col}' must be > 0 ({bad} rows)"
                )
    if qstart_col and qend_col and qstart_col in df.columns and qend_col in df.columns:
        bad_start = df.filter(pl.col(qstart_col).is_not_null() & (pl.col(qstart_col) < 1)).height
        if bad_start > 0:
            raise SchemaValidationError(
                f"Coordinate invariant violation in {path}: '{qstart_col}' must be >= 1 ({bad_start} rows)"
            )
        bad_order = df.filter(
            pl.col(qstart_col).is_not_null()
            & pl.col(qend_col).is_not_null()
            & (pl.col(qend_col) < pl.col(qstart_col))
        ).height
        if bad_order > 0:
            raise SchemaValidationError(
                f"Coordinate invariant violation in {path}: '{qend_col}' < '{qstart_col}' ({bad_order} rows)"
            )


def _read_outfmt6_strict(
    path: Path,
    *,
    tool_label: str,
    expected_cols: Sequence[str],
    empty_schema: Mapping[str, pl.DataType],
    numeric_types: Mapping[str, pl.DataType],
    required_numeric_cols: Sequence[str],
) -> pl.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Evidence file not found: {path}")
    if path.stat().st_size == 0:
        return _empty_df(empty_schema)

    expected_len = len(expected_cols)
    first_fields: list[str] | None = None
    first_blank_line: int | None = None
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            stripped = raw_line.rstrip("\r\n")
            if stripped == "":
                if first_fields is not None:
                    raise SchemaValidationError(
                        f"{tool_label} outfmt 6 schema mismatch in {path} at line {line_no}: "
                        f"unexpected blank line (expected {expected_len} columns)"
                    )
                if first_blank_line is None:
                    first_blank_line = line_no
                continue
            if first_blank_line is not None:
                raise SchemaValidationError(
                    f"{tool_label} outfmt 6 schema mismatch in {path} at line {first_blank_line}: "
                    f"unexpected leading blank line (expected {expected_len} columns)"
                )
            fields = stripped.split("\t")
            if len(fields) != expected_len:
                raise SchemaValidationError(
                    f"{tool_label} outfmt 6 schema mismatch in {path} at line {line_no}: "
                    f"expected {expected_len} columns, got {len(fields)}"
                )
            if first_fields is None:
                first_fields = fields

    if first_fields is None:
        return _empty_df(empty_schema)

    is_header = first_fields[0] == "qseqid"
    if is_header and first_fields != list(expected_cols):
        raise SchemaValidationError(
            f"{tool_label} header mismatch in {path}: expected {list(expected_cols)}, got {first_fields}"
        )

    df = _read_raw_tsv(
        path,
        has_header=is_header,
        new_columns=None if is_header else expected_cols,
    )
    if df.height == 0:
        return _empty_df(empty_schema)

    return _cast_and_check_coercion(df, numeric_types, required_numeric_cols, path)


def read_blast_hits(path: Path) -> pl.DataFrame:
    """Read and strictly validate 14-column BLASTn outfmt 6 hits."""
    df = _read_outfmt6_strict(
        path,
        tool_label="BLASTn",
        expected_cols=BLAST_OUTFMT6_COLS,
        empty_schema=BLAST_SCHEMA,
        numeric_types={
            "qlen": pl.Int64(),
            "pident": pl.Float64(),
            "length": pl.Int64(),
            "qstart": pl.Int64(),
            "qend": pl.Int64(),
            "sstart": pl.Int64(),
            "send": pl.Int64(),
            "evalue": pl.Float64(),
            "bitscore": pl.Float64(),
        },
        required_numeric_cols=[
            "qlen",
            "pident",
            "length",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
        ],
    )
    if df.height == 0:
        return df

    _check_positive_coords(
        df,
        path,
        positive_cols=["qlen", "length", "sstart", "send"],
        qstart_col="qstart",
        qend_col="qend",
    )
    _check_nonnegative_cols(df, path, cols=["pident", "evalue", "bitscore"])
    return df.with_columns((pl.col("length") / pl.col("qlen")).clip(upper_bound=1.0).alias("qcov"))


def read_diamond_hits(path: Path) -> pl.DataFrame:
    """Read and strictly validate 13-column DIAMOND outfmt 6 hits, renaming qlen -> qlen_aa."""
    df = _read_outfmt6_strict(
        path,
        tool_label="DIAMOND",
        expected_cols=DIAMOND_OUTFMT6_COLS,
        empty_schema=DIAMOND_SCHEMA,
        numeric_types={
            "qlen": pl.Int64(),
            "pident": pl.Float64(),
            "length": pl.Int64(),
            "qstart": pl.Int64(),
            "qend": pl.Int64(),
            "sstart": pl.Int64(),
            "send": pl.Int64(),
            "evalue": pl.Float64(),
            "bitscore": pl.Float64(),
        },
        required_numeric_cols=[
            "qlen",
            "pident",
            "length",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
        ],
    )
    if df.height == 0:
        return df

    _check_positive_coords(
        df,
        path,
        positive_cols=["qlen", "length", "sstart", "send"],
        qstart_col="qstart",
        qend_col="qend",
    )
    _check_nonnegative_cols(df, path, cols=["pident", "evalue", "bitscore"])
    return df.rename({"qlen": "qlen_aa"}).with_columns(
        (pl.col("length") / pl.col("qlen_aa")).clip(upper_bound=1.0).alias("qcov")
    )


def read_cdd_hits(path: Path) -> pl.DataFrame:
    """Read and strictly validate 8-column CDD rpsblast outfmt 6 hits."""
    df = _read_outfmt6_strict(
        path,
        tool_label="CDD rpsblast",
        expected_cols=CDD_OUTFMT6_COLS,
        empty_schema=CDD_SCHEMA,
        numeric_types={
            "qstart": pl.Int64(),
            "qend": pl.Int64(),
            "evalue": pl.Float64(),
            "bitscore": pl.Float64(),
            "pident": pl.Float64(),
        },
        required_numeric_cols=["qstart", "qend", "evalue", "bitscore", "pident"],
    )
    if df.height == 0:
        return df

    _check_positive_coords(df, path, qstart_col="qstart", qend_col="qend")
    _check_nonnegative_cols(df, path, cols=["evalue", "bitscore", "pident"])
    return df


def read_univec_hits(path: Path) -> pl.DataFrame:
    """Read UniVec_Core hits (12-col standard, 13-col DIAMOND, or 14-col BLAST outfmt 6)."""
    if not path.exists():
        raise FileNotFoundError(f"UniVec file not found: {path}")
    if path.stat().st_size == 0:
        return _empty_df(UNIVEC_SCHEMA)

    col_map: dict[int, list[str]] = {
        12: UNIVEC_COLS,
        13: DIAMOND_OUTFMT6_COLS,
        14: BLAST_OUTFMT6_COLS,
    }
    first_fields: list[str] | None = None
    first_blank_line: int | None = None
    is_header = False
    expected_len = 0

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            stripped = raw_line.rstrip("\r\n")
            if stripped == "":
                if first_fields is not None:
                    raise SchemaValidationError(
                        f"UniVec outfmt 6 schema mismatch in {path} at line {line_no}: "
                        f"unexpected blank line (expected {expected_len} columns)"
                    )
                if first_blank_line is None:
                    first_blank_line = line_no
                continue
            if first_blank_line is not None:
                raise SchemaValidationError(
                    f"UniVec outfmt 6 schema mismatch in {path} at line {first_blank_line}: "
                    f"unexpected leading blank line"
                )
            fields = stripped.split("\t")
            if first_fields is None:
                first_fields = fields
                is_header = fields[0] == "qseqid"
                if is_header:
                    missing = [col for col in UNIVEC_REQUIRED_COLS if col not in fields]
                    if missing:
                        raise SchemaValidationError(
                            f"UniVec header missing required columns in {path}: {missing}"
                        )
                    expected_len = len(fields)
                else:
                    if len(fields) not in col_map:
                        raise SchemaValidationError(
                            f"UniVec outfmt 6 schema mismatch in {path} at line {line_no}: "
                            f"expected 12, 13, or 14 columns, got {len(fields)}"
                        )
                    expected_len = len(fields)
            elif len(fields) != expected_len:
                raise SchemaValidationError(
                    f"UniVec outfmt 6 schema mismatch in {path} at line {line_no}: "
                    f"expected {expected_len} columns, got {len(fields)}"
                )

    if first_fields is None:
        return _empty_df(UNIVEC_SCHEMA)

    if is_header:
        df = _read_raw_tsv(path, has_header=True)
    else:
        df = _read_raw_tsv(path, has_header=False, new_columns=col_map[expected_len])

    if df.height == 0:
        return _empty_df(UNIVEC_SCHEMA)

    numeric_types: dict[str, pl.DataType] = {
        "pident": pl.Float64(),
        "length": pl.Int64(),
        "qstart": pl.Int64(),
        "qend": pl.Int64(),
        "evalue": pl.Float64(),
        "bitscore": pl.Float64(),
    }
    if "qlen" in df.columns:
        numeric_types["qlen"] = pl.Int64()
    if "sstart" in df.columns:
        numeric_types["sstart"] = pl.Int64()
    if "send" in df.columns:
        numeric_types["send"] = pl.Int64()

    casted = _cast_and_check_coercion(
        df,
        numeric_types,
        ["pident", "length", "qstart", "qend", "evalue", "bitscore"],
        path,
    )
    univec_pos_cols = ["length"]
    for opt_pos in ("qlen", "sstart", "send"):
        if opt_pos in casted.columns:
            univec_pos_cols.append(opt_pos)
    _check_positive_coords(
        casted, path, positive_cols=univec_pos_cols, qstart_col="qstart", qend_col="qend"
    )
    _check_nonnegative_cols(casted, path, cols=["pident", "evalue", "bitscore"])
    return casted


def _read_named_tsv_or_parquet(
    path: Path,
    *,
    required_cols: Sequence[str],
    empty_schema: Mapping[str, pl.DataType],
    numeric_types: Mapping[str, pl.DataType],
    required_numeric_cols: Sequence[str],
    boolean_cols: Sequence[str] = (),
    column_aliases: Mapping[str, str] | None = None,
) -> pl.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Evidence file not found: {path}")
    if path.stat().st_size == 0:
        return _empty_df(empty_schema)

    if path.suffix.lower() == ".parquet":
        try:
            df = pl.read_parquet(path)
        except (PolarsError, OSError, ValueError) as exc:
            raise SchemaValidationError(f"Failed reading Parquet {path}: {exc}") from exc
    else:
        header_fields = _scan_named_tsv_header(path)
        if header_fields is None:
            return _empty_df(empty_schema)
        df = _read_raw_tsv(path, has_header=True)

    if column_aliases:
        rename_map = {
            src: dst
            for src, dst in column_aliases.items()
            if src in df.columns and dst not in df.columns
        }
        if rename_map:
            df = df.rename(rename_map)

    missing = [col for col in required_cols if col not in df.columns]
    if missing:
        raise SchemaValidationError(
            f"Missing required columns in {path}: {missing}. Found: {df.columns}"
        )

    if df.height == 0:
        full_schema = dict(empty_schema)
        for col in df.columns:
            if col not in full_schema:
                full_schema[col] = pl.Utf8()
        return _empty_df(full_schema)

    casted = _cast_and_check_coercion(df, numeric_types, required_numeric_cols, path)

    bool_exprs: list[pl.Expr] = []
    for col in boolean_cols:
        if col not in casted.columns:
            continue
        if casted.schema[col] == pl.Boolean:
            continue
        bool_exprs.append(
            pl.col(col)
            .cast(pl.Utf8)
            .str.strip_chars()
            .str.to_lowercase()
            .is_in(["true", "1", "yes", "y"])
            .alias(col)
        )
    if bool_exprs:
        casted = casted.with_columns(bool_exprs)

    return casted


def read_orf_map(path: Path) -> pl.DataFrame:
    """Read and validate 10-column ORF map TSV or Parquet."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=ORF_MAP_COLS,
        empty_schema=ORF_MAP_SCHEMA,
        numeric_types={
            "orf_number": pl.Int64(),
            "start": pl.Int64(),
            "end": pl.Int64(),
            "nt_length": pl.Int64(),
            "aa_length_est": pl.Int64(),
            "score": pl.Float64(),
            "internal_stop_count": pl.Int64(),
        },
        required_numeric_cols=["orf_number", "start", "end", "nt_length", "aa_length_est"],
        boolean_cols=["retained_for_diamond", "has_internal_stop"],
    )
    if df.height > 0:
        _check_positive_coords(
            df,
            path,
            positive_cols=["nt_length", "aa_length_est"],
            qstart_col="start",
            qend_col="end",
        )
    return df


def read_contaminant_blocklist(path: Path) -> pl.DataFrame:
    """Read contaminant accession blocklist TSV."""
    return _read_named_tsv_or_parquet(
        path,
        required_cols=CONTAMINANT_BLOCKLIST_COLS,
        empty_schema={"accession": pl.Utf8(), "reason": pl.Utf8()},
        numeric_types={"taxid": pl.Int64()},
        required_numeric_cols=[],
    )


def read_repeat_screen(path: Path) -> pl.DataFrame:
    """Read RepeatMasker/Dfam host repeat screen TSV."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=REPEAT_SCREEN_COLS,
        empty_schema={
            "contig_id": pl.Utf8(),
            "repeat_name": pl.Utf8(),
            "repeat_family": pl.Utf8(),
            "pident": pl.Float64(),
            "aligned_bp": pl.Int64(),
            "coverage_pct": pl.Float64(),
        },
        numeric_types={
            "pident": pl.Float64(),
            "aligned_bp": pl.Int64(),
            "coverage_pct": pl.Float64(),
        },
        required_numeric_cols=["pident", "aligned_bp", "coverage_pct"],
    )
    if df.height > 0:
        _check_nonnegative_cols(df, path, cols=["pident", "aligned_bp", "coverage_pct"])
    return df


def read_rdna_tags(path: Path) -> pl.DataFrame:
    """Read rDNA/rRNA marker tag TSV."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=RDNA_TAG_COLS,
        empty_schema={
            "contig_id": pl.Utf8(),
            "marker_type": pl.Utf8(),
            "aligned_bp": pl.Int64(),
            "contig_cov_frac": pl.Float64(),
            "pident": pl.Float64(),
        },
        numeric_types={
            "aligned_bp": pl.Int64(),
            "contig_cov_frac": pl.Float64(),
            "pident": pl.Float64(),
        },
        required_numeric_cols=["aligned_bp", "contig_cov_frac", "pident"],
        boolean_cols=["is_full_length"],
    )
    if df.height > 0:
        _check_nonnegative_cols(df, path, cols=["aligned_bp", "contig_cov_frac", "pident"])
    return df


def read_amrfinder(path: Path) -> pl.DataFrame:
    """Read NCBI AMRFinderPlus TSV (standard NCBI headers or normalized snake_case)."""
    return _read_named_tsv_or_parquet(
        path,
        required_cols=AMRFINDER_CANONICAL_REQUIRED_COLS,
        empty_schema={
            "contig_id": pl.Utf8(),
            "gene_symbol": pl.Utf8(),
            "sequence_name": pl.Utf8(),
            "class": pl.Utf8(),
            "subclass": pl.Utf8(),
        },
        numeric_types={"cov_pct": pl.Float64(), "pident": pl.Float64()},
        required_numeric_cols=[],
        column_aliases=AMRFINDER_ALIAS_MAP,
    )


def read_metacoxi_coverage(path: Path) -> pl.DataFrame:
    """Read 11-column BBMap pileup.sh MetaCOXI coverage TSV (normalizing #ID -> ID)."""
    return _read_named_tsv_or_parquet(
        path,
        required_cols=METACOXI_COVERAGE_NORMALIZED_COLS,
        empty_schema=METACOXI_COVERAGE_SCHEMA,
        numeric_types={
            "Avg_fold": pl.Float64(),
            "Length": pl.Int64(),
            "Ref_GC": pl.Float64(),
            "Covered_percent": pl.Float64(),
            "Covered_bases": pl.Int64(),
            "Plus_reads": pl.Int64(),
            "Minus_reads": pl.Int64(),
            "Read_GC": pl.Float64(),
            "Median_fold": pl.Float64(),
            "Std_Dev": pl.Float64(),
        },
        required_numeric_cols=[
            "Avg_fold",
            "Length",
            "Covered_percent",
            "Covered_bases",
            "Plus_reads",
            "Minus_reads",
        ],
        column_aliases={"#ID": "ID"},
    )


def read_metacoxi_metadata(path: Path) -> pl.DataFrame:
    """Read MetaCOXI_Taxonomy_Metadata.tsv strictly by named column headers."""
    empty_schema: dict[str, pl.DataType] = {
        "Accession": pl.Utf8(),
        "Sequence_Length": pl.Int64(),
        "Kingdom": pl.Utf8(),
        "Kingdom_Taxid": pl.Int64(),
        "Phylum": pl.Utf8(),
        "Phylum_Taxid": pl.Int64(),
        "Class": pl.Utf8(),
        "Class_Taxid": pl.Int64(),
        "Order": pl.Utf8(),
        "Order_Taxid": pl.Int64(),
        "Family": pl.Utf8(),
        "Family_Taxid": pl.Int64(),
        "Genus": pl.Utf8(),
        "Genus_Taxid": pl.Int64(),
        "Species": pl.Utf8(),
        "Species_Taxid": pl.Int64(),
        "MitochondrialGeneticCode": pl.Int64(),
        "host": pl.Utf8(),
    }
    return _read_named_tsv_or_parquet(
        path,
        required_cols=METACOXI_METADATA_REQUIRED_COLS,
        empty_schema=empty_schema,
        numeric_types={
            "Sequence_Length": pl.Int64(),
            "Kingdom_Taxid": pl.Int64(),
            "Phylum_Taxid": pl.Int64(),
            "Class_Taxid": pl.Int64(),
            "Order_Taxid": pl.Int64(),
            "Family_Taxid": pl.Int64(),
            "Genus_Taxid": pl.Int64(),
            "Species_Taxid": pl.Int64(),
            "MitochondrialGeneticCode": pl.Int64(),
        },
        required_numeric_cols=["Sequence_Length", "Species_Taxid", "MitochondrialGeneticCode"],
    )


def read_abundance(path: Path) -> pl.DataFrame:
    """Read per-contig abundance TSV or Parquet."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=ABUNDANCE_COLS,
        empty_schema={
            "contig_id": pl.Utf8(),
            "contig_len_bp": pl.Int64(),
            "mapped_reads": pl.Int64(),
            "rpm_total_reads": pl.Float64(),
            "tpm_nonhost": pl.Float64(),
            "mean_depth": pl.Float64(),
            "median_depth": pl.Float64(),
            "coverage_breadth_pct": pl.Float64(),
        },
        numeric_types={
            "contig_len_bp": pl.Int64(),
            "mapped_reads": pl.Int64(),
            "rpm_total_reads": pl.Float64(),
            "tpm_nonhost": pl.Float64(),
            "mean_depth": pl.Float64(),
            "median_depth": pl.Float64(),
            "coverage_breadth_pct": pl.Float64(),
        },
        required_numeric_cols=[
            "contig_len_bp",
            "mapped_reads",
            "rpm_total_reads",
            "tpm_nonhost",
            "mean_depth",
            "median_depth",
            "coverage_breadth_pct",
        ],
    )
    if df.height > 0:
        _check_positive_coords(df, path, positive_cols=["contig_len_bp"])
        _check_nonnegative_cols(
            df,
            path,
            cols=[
                "mapped_reads",
                "rpm_total_reads",
                "tpm_nonhost",
                "mean_depth",
                "median_depth",
                "coverage_breadth_pct",
            ],
        )
    return df


def read_per_base_coverage(path: Path) -> pl.DataFrame:
    """Read per-window/base coverage TSV or Parquet."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=PER_BASE_COVERAGE_COLS,
        empty_schema={
            "contig_id": pl.Utf8(),
            "start": pl.Int64(),
            "end": pl.Int64(),
            "median_depth": pl.Float64(),
            "spanning_pairs": pl.Int64(),
        },
        numeric_types={
            "start": pl.Int64(),
            "end": pl.Int64(),
            "median_depth": pl.Float64(),
            "spanning_pairs": pl.Int64(),
        },
        required_numeric_cols=["start", "end", "median_depth", "spanning_pairs"],
    )
    if df.height > 0:
        _check_positive_coords(df, path, qstart_col="start", qend_col="end")
        _check_nonnegative_cols(df, path, cols=["median_depth", "spanning_pairs"])
    return df


def read_unassembled_evidence(path: Path) -> pl.DataFrame:
    """Read unassembled read-level evidence TSV or Parquet."""
    df = _read_named_tsv_or_parquet(
        path,
        required_cols=UNASSEMBLED_COLS,
        empty_schema={
            "sample_id": pl.Utf8(),
            "taxid": pl.Int64(),
            "scientific_name": pl.Utf8(),
            "read_pairs": pl.Int64(),
            "distinct_kmer_positions": pl.Int64(),
            "read_dispersion_kmer_bins": pl.Int64(),
            "verified_by_alignment": pl.Boolean(),
            "best_hit_taxid": pl.Int64(),
            "best_pident": pl.Float64(),
            "rpm_total_reads": pl.Float64(),
        },
        numeric_types={
            "taxid": pl.Int64(),
            "read_pairs": pl.Int64(),
            "distinct_kmer_positions": pl.Int64(),
            "read_dispersion_kmer_bins": pl.Int64(),
            "best_hit_taxid": pl.Int64(),
            "best_pident": pl.Float64(),
            "rpm_total_reads": pl.Float64(),
        },
        required_numeric_cols=[
            "taxid",
            "read_pairs",
            "distinct_kmer_positions",
            "read_dispersion_kmer_bins",
            "best_hit_taxid",
            "best_pident",
            "rpm_total_reads",
        ],
        boolean_cols=["verified_by_alignment"],
    )
    if df.height > 0:
        _check_nonnegative_cols(
            df,
            path,
            cols=[
                "read_pairs",
                "distinct_kmer_positions",
                "read_dispersion_kmer_bins",
                "best_pident",
                "rpm_total_reads",
            ],
        )
    return df


def normalize_empty_schema(schema: Mapping[str, pl.DataType]) -> pl.DataFrame:
    """Return an empty Polars DataFrame with explicit typed schema."""
    return _empty_df(schema)
