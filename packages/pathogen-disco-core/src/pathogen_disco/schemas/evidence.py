"""Fail-loud Polars tabular evidence schemas, readers, and validators."""

from __future__ import annotations

import gzip
import io
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import polars as pl
from polars.exceptions import PolarsError

logger = logging.getLogger(__name__)


class SchemaValidationError(ValueError):
    """Raised on tabular/Parquet schema, header, column-count, or coercion errors."""


@dataclass(slots=True)
class TsvIngestStats:
    """Telemetry captured during resilient single-pass TSV ingestion."""

    repaired_rows: int = 0
    truncated_rows: int = 0
    padded_rows: int = 0
    utf8_lossy_detected: bool = False
    utf8_lossy_cells: int = 0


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

UNASSEMBLED_OPTIONAL_COLS: list[str] = [
    "reads_sampled_for_verify",
    "reads_aligned",
    "reads_taxon_confirmed",
    "verified_fraction",
    "best_hit_evalue",
    "is_tier1_alert",
]

UNASSEMBLED_EVIDENCE_SCHEMA: dict[str, pl.DataType] = {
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
    "reads_sampled_for_verify": pl.Int64(),
    "reads_aligned": pl.Int64(),
    "reads_taxon_confirmed": pl.Int64(),
    "verified_fraction": pl.Float64(),
    "best_hit_evalue": pl.Float64(),
    "is_tier1_alert": pl.Boolean(),
}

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


_NON_FINITE_NUM_TOKENS: frozenset[str] = frozenset({"na", "nan", "inf", "-inf", "+inf"})


def _empty_df(schema: Mapping[str, pl.DataType]) -> pl.DataFrame:
    return pl.DataFrame(schema=dict(schema))


def _is_valid_numeric_token(token: str, expected_type: type[int] | type[float]) -> bool:
    cleaned = token.strip()
    if cleaned.lower() in _NON_FINITE_NUM_TOKENS:
        return True
    try:
        if expected_type is int:
            int(cleaned)
        else:
            float(cleaned)
    except ValueError:
        return False
    return True


def _row_matches_numeric_indices(
    fields: Sequence[str],
    numeric_field_indices: Mapping[int, type[int] | type[float]],
) -> bool:
    for idx, expected_type in numeric_field_indices.items():
        if idx < len(fields) and not _is_valid_numeric_token(fields[idx], expected_type):
            return False
    return True


def _try_repair_external_row(
    fields: list[str],
    *,
    expected_len: int,
    stitle_col_idx: int,
    numeric_field_indices: Mapping[int, type[int] | type[float]],
) -> list[str] | None:
    extra = len(fields) - expected_len
    if extra <= 0 or stitle_col_idx < 0 or stitle_col_idx >= expected_len:
        return None
    repaired_stitle = " ".join(fields[stitle_col_idx : stitle_col_idx + 1 + extra])
    repaired = [
        *fields[:stitle_col_idx],
        repaired_stitle,
        *fields[stitle_col_idx + 1 + extra :],
    ]
    if len(repaired) != expected_len:
        return None
    if not _row_matches_numeric_indices(repaired, numeric_field_indices):
        return None
    return repaired


def _read_tsv_resilient(
    path: Path,
    *,
    expected_cols: Sequence[str] | None = None,
    allowed_col_counts: Mapping[int, Sequence[str]] | None = None,
    required_cols: Sequence[str] | None = None,
    empty_schema: Mapping[str, pl.DataType],
    column_aliases: Mapping[str, str] | None = None,
    has_header_hint: bool | None = None,
    header_sentinel_col0: str | None = "qseqid",
    stitle_col_idx: int | None = None,
    numeric_field_indices: Mapping[int, type[int] | type[float]] | None = None,
    tolerant_external: bool = False,
    truncate_ragged_lines: bool = False,
    tool_label: str = "TSV",
    check_expected_header_exact: bool = False,
) -> tuple[pl.DataFrame, TsvIngestStats]:
    stats = TsvIngestStats()
    if not path.exists():
        raise FileNotFoundError(f"Evidence file not found: {path}")
    if path.stat().st_size == 0:
        return _empty_df(empty_schema), stats

    num_validators: Mapping[int, type[int] | type[float]] = numeric_field_indices or {}

    is_gz = path.suffix.lower() == ".gz"

    if truncate_ragged_lines:
        header_fields: list[str] | None = None
        first_blank_line: int | None = None
        if is_gz:
            try:
                with gzip.open(path, "rb") as gz_fh:
                    raw_gz = gz_fh.read()
            except (OSError, EOFError) as exc:
                raise SchemaValidationError(f"Failed reading gzipped TSV {path}: {exc}") from exc
            if len(raw_gz) == 0:
                return _empty_df(empty_schema), stats
            handle_ctx: io.TextIOWrapper = io.TextIOWrapper(
                io.BytesIO(raw_gz), encoding="utf-8-sig", errors="replace"
            )
            ragged_csv_source: Path | io.BytesIO = io.BytesIO(raw_gz)
        else:
            handle_ctx = path.open("r", encoding="utf-8-sig", errors="replace")
            ragged_csv_source = path
        with handle_ctx as handle:
            for line_no, raw_line in enumerate(handle, start=1):
                stripped = raw_line.rstrip("\r\n")
                if stripped == "":
                    if first_blank_line is None:
                        first_blank_line = line_no
                    continue
                if first_blank_line is not None:
                    raise SchemaValidationError(
                        f"{tool_label} schema mismatch in {path} at line {first_blank_line}: "
                        "unexpected leading blank line"
                    )
                header_fields = stripped.split("\t")
                break
        if header_fields is None:
            return _empty_df(empty_schema), stats

        aliased_header = (
            [column_aliases.get(col, col) for col in header_fields]
            if column_aliases
            else header_fields
        )
        if required_cols is not None:
            missing = [col for col in required_cols if col not in aliased_header]
            if missing:
                raise SchemaValidationError(
                    f"Missing required columns in {path}: {missing}. Found: {aliased_header}"
                )
        try:
            df = pl.read_csv(
                ragged_csv_source,
                separator="\t",
                has_header=True,
                infer_schema_length=0,
                quote_char=None,
                encoding="utf8-lossy",
                truncate_ragged_lines=True,
            )
        except (PolarsError, OSError, ValueError) as exc:
            raise SchemaValidationError(f"Failed reading TSV {path}: {exc}") from exc
        if column_aliases:
            rename_map = {
                src: dst
                for src, dst in column_aliases.items()
                if src in df.columns and dst not in df.columns
            }
            if rename_map:
                df = df.rename(rename_map)
        return df, stats

    if is_gz:
        try:
            with gzip.open(path, "rb") as gz_fh:
                raw = gz_fh.read()
        except (OSError, EOFError) as exc:
            raise SchemaValidationError(f"Failed reading gzipped TSV {path}: {exc}") from exc
    else:
        raw = path.read_bytes()
    if len(raw) == 0:
        return _empty_df(empty_schema), stats
    if raw.startswith(b"\xef\xbb\xbf"):
        raw = raw[3:]
    if len(raw) == 0:
        return _empty_df(empty_schema), stats

    try:
        raw.decode("utf-8")
    except UnicodeDecodeError:
        stats.utf8_lossy_detected = True

    raw_lines = raw.splitlines()
    first_nonempty_idx: int | None = None
    first_blank_line = None
    is_header = False
    expected_len = 0
    new_columns: list[str] | None = None
    active_stitle_idx = stitle_col_idx
    repaired_lines: list[bytes] = []
    need_rebuild = False

    for line_no, raw_ln in enumerate(raw_lines, start=1):
        if raw_ln == b"":
            if first_nonempty_idx is not None:
                raise SchemaValidationError(
                    f"{tool_label} schema mismatch in {path} at line {line_no}: "
                    f"unexpected blank line (expected {expected_len} columns)"
                )
            if first_blank_line is None:
                first_blank_line = line_no
            continue

        if first_blank_line is not None:
            raise SchemaValidationError(
                f"{tool_label} schema mismatch in {path} at line {first_blank_line}: "
                f"unexpected leading blank line"
            )

        if first_nonempty_idx is None:
            first_nonempty_idx = line_no
            first_text = raw_ln.decode("utf-8", errors="replace")
            if "\ufffd" in first_text and stats.utf8_lossy_detected:
                stats.utf8_lossy_cells += sum(
                    1 for cell in first_text.split("\t") if "\ufffd" in cell
                )
            first_fields = first_text.split("\t")

            if has_header_hint is True:
                is_header = True
            elif has_header_hint is False:
                is_header = False
            elif header_sentinel_col0 is not None:
                is_header = first_fields[0] == header_sentinel_col0
            else:
                is_header = True

            if is_header:
                if expected_cols is not None:
                    expected_len = len(expected_cols)
                    if check_expected_header_exact and first_fields != list(expected_cols):
                        raise SchemaValidationError(
                            f"{tool_label} header mismatch in {path}: "
                            f"expected {list(expected_cols)}, got {first_fields}"
                        )
                elif required_cols is not None:
                    aliased = (
                        [column_aliases.get(col, col) for col in first_fields]
                        if column_aliases
                        else first_fields
                    )
                    missing = [col for col in required_cols if col not in aliased]
                    if missing:
                        raise SchemaValidationError(
                            f"Missing required columns in {path}: {missing}. Found: {aliased}"
                        )
                    expected_len = len(first_fields)
                    if active_stitle_idx is None and "stitle" in aliased:
                        active_stitle_idx = aliased.index("stitle")
                else:
                    expected_len = len(first_fields)
                repaired_lines.append(raw_ln)
                continue

            # Headerless first line
            if expected_cols is not None:
                expected_len = len(expected_cols)
                new_columns = list(expected_cols)
            elif allowed_col_counts is not None:
                n_fields = len(first_fields)
                allowed_str = ", ".join(str(k) for k in sorted(allowed_col_counts))
                if n_fields in allowed_col_counts and (
                    not tolerant_external
                    or not num_validators
                    or _row_matches_numeric_indices(first_fields, num_validators)
                ):
                    expected_len = n_fields
                    new_columns = list(allowed_col_counts[expected_len])
                    if "stitle" in new_columns:
                        active_stitle_idx = new_columns.index("stitle")
                elif tolerant_external:
                    repaired_match: tuple[int, list[str], int, list[str]] | None = None
                    for cand_len in sorted(
                        (k for k in allowed_col_counts if k < n_fields), reverse=True
                    ):
                        cand_cols = allowed_col_counts[cand_len]
                        if "stitle" in cand_cols:
                            cand_stitle_idx = list(cand_cols).index("stitle")
                        elif active_stitle_idx is not None and active_stitle_idx < cand_len:
                            cand_stitle_idx = active_stitle_idx
                        else:
                            continue
                        repaired_row = _try_repair_external_row(
                            first_fields,
                            expected_len=cand_len,
                            stitle_col_idx=cand_stitle_idx,
                            numeric_field_indices=num_validators,
                        )
                        if repaired_row is not None:
                            repaired_match = (
                                cand_len,
                                list(cand_cols),
                                cand_stitle_idx,
                                repaired_row,
                            )
                            break
                    if repaired_match is not None:
                        expected_len, new_columns, active_stitle_idx, repaired_row = repaired_match
                        stats.repaired_rows += 1
                        need_rebuild = True
                        repaired_lines.append("\t".join(repaired_row).encode("utf-8"))
                        continue
                    if n_fields in allowed_col_counts:
                        expected_len = n_fields
                        new_columns = list(allowed_col_counts[expected_len])
                        if "stitle" in new_columns:
                            active_stitle_idx = new_columns.index("stitle")
                    else:
                        raise SchemaValidationError(
                            f"{tool_label} schema mismatch in {path} at line {line_no}: "
                            f"expected {allowed_str} columns, got {n_fields}"
                        )
                else:
                    raise SchemaValidationError(
                        f"{tool_label} schema mismatch in {path} at line {line_no}: "
                        f"expected {allowed_str} columns, got {n_fields}"
                    )
            else:
                expected_len = len(first_fields)

            if len(first_fields) < expected_len:
                raise SchemaValidationError(
                    f"{tool_label} schema mismatch in {path} at line {line_no}: "
                    f"expected {expected_len} columns, got {len(first_fields)}"
                )
            if len(first_fields) > expected_len:
                if tolerant_external and active_stitle_idx is not None:
                    repaired = _try_repair_external_row(
                        first_fields,
                        expected_len=expected_len,
                        stitle_col_idx=active_stitle_idx,
                        numeric_field_indices=num_validators,
                    )
                    if repaired is None:
                        raise SchemaValidationError(
                            f"{tool_label} schema mismatch in {path} at line {line_no}: "
                            f"expected {expected_len} columns, got {len(first_fields)}"
                        )
                    stats.repaired_rows += 1
                    need_rebuild = True
                    repaired_lines.append("\t".join(repaired).encode("utf-8"))
                else:
                    raise SchemaValidationError(
                        f"{tool_label} schema mismatch in {path} at line {line_no}: "
                        f"expected {expected_len} columns, got {len(first_fields)}"
                    )
            else:
                repaired_lines.append(raw_ln)
            continue

        expected_tabs = expected_len - 1
        tabs = raw_ln.count(b"\t")
        if tabs == expected_tabs:
            repaired_lines.append(raw_ln)
            continue

        got_cols = tabs + 1
        if tabs < expected_tabs:
            raise SchemaValidationError(
                f"{tool_label} schema mismatch in {path} at line {line_no}: "
                f"expected {expected_len} columns, got {got_cols}"
            )

        if tolerant_external and active_stitle_idx is not None:
            line_text = raw_ln.decode("utf-8", errors="replace")
            fields = line_text.split("\t")
            repaired = _try_repair_external_row(
                fields,
                expected_len=expected_len,
                stitle_col_idx=active_stitle_idx,
                numeric_field_indices=num_validators,
            )
            if repaired is None:
                raise SchemaValidationError(
                    f"{tool_label} schema mismatch in {path} at line {line_no}: "
                    f"expected {expected_len} columns, got {got_cols}"
                )
            stats.repaired_rows += 1
            need_rebuild = True
            repaired_lines.append("\t".join(repaired).encode("utf-8"))
        else:
            raise SchemaValidationError(
                f"{tool_label} schema mismatch in {path} at line {line_no}: "
                f"expected {expected_len} columns, got {got_cols}"
            )

    if first_nonempty_idx is None:
        return _empty_df(empty_schema), stats

    if stats.utf8_lossy_detected and stats.utf8_lossy_cells == 0:
        for ln in repaired_lines:
            try:
                ln.decode("utf-8")
            except UnicodeDecodeError:
                text_ln = ln.decode("utf-8", errors="replace")
                stats.utf8_lossy_cells += sum(1 for cell in text_ln.split("\t") if "\ufffd" in cell)

    if stats.repaired_rows > 0 or stats.utf8_lossy_detected:
        logger.warning(
            "%s TSV ingestion resilience applied to %s: repaired_rows=%d, utf8_lossy=%s, utf8_lossy_cells=%d",
            tool_label,
            path,
            stats.repaired_rows,
            stats.utf8_lossy_detected,
            stats.utf8_lossy_cells,
        )

    csv_source = b"\n".join(repaired_lines) + b"\n" if need_rebuild else raw
    try:
        df = pl.read_csv(
            csv_source,
            separator="\t",
            has_header=is_header,
            new_columns=new_columns if not is_header else None,
            infer_schema_length=0,
            quote_char=None,
            encoding="utf8-lossy",
            truncate_ragged_lines=False,
        )
    except (PolarsError, OSError, ValueError) as exc:
        raise SchemaValidationError(f"Failed reading TSV {path}: {exc}") from exc

    if column_aliases:
        rename_map = {
            src: dst
            for src, dst in column_aliases.items()
            if src in df.columns and dst not in df.columns
        }
        if rename_map:
            df = df.rename(rename_map)

    return df, stats


_OPTIONAL_MISSING_SENTINELS: tuple[str, ...] = (
    "",
    "na",
    "n/a",
    "nan",
    "none",
    "null",
    "-",
)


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
    pre_nonempty_masks: dict[str, pl.Expr] = {}
    required_set = set(required_numeric_cols)
    for col, dtype in numeric_types.items():
        if col not in df.columns:
            continue
        if col not in required_set and df.schema[col] == pl.Utf8:
            stripped = pl.col(col).str.strip_chars()
            is_missing_sentinel = stripped.str.to_lowercase().is_in(_OPTIONAL_MISSING_SENTINELS)
            pre_nonempty_masks[col] = pl.col(col).is_not_null() & (~is_missing_sentinel)
            cast_exprs.append(
                pl.when(is_missing_sentinel)
                .then(None)
                .otherwise(stripped)
                .cast(dtype, strict=False)
                .alias(col)
            )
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
    for col, nonempty_expr in pre_nonempty_masks.items():
        if col in required_set or col not in casted.columns:
            continue
        bad_opt = int(df.select((nonempty_expr & casted[col].is_null()).sum()).item())
        if bad_opt > 0:
            logger.warning(
                "Coerced %d non-empty unparseable value(s) to null in optional numeric column '%s' of %s",
                bad_opt,
                col,
                path,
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
    stitle_col_idx: int | None = None,
    numeric_field_indices: Mapping[int, type[int] | type[float]] | None = None,
    tolerant_external: bool = False,
) -> pl.DataFrame:
    df, _ = _read_tsv_resilient(
        path,
        expected_cols=expected_cols,
        empty_schema=empty_schema,
        has_header_hint=None,
        header_sentinel_col0="qseqid",
        stitle_col_idx=stitle_col_idx,
        numeric_field_indices=numeric_field_indices,
        tolerant_external=tolerant_external,
        truncate_ragged_lines=False,
        tool_label=f"{tool_label} outfmt 6",
        check_expected_header_exact=True,
    )
    if df.height == 0:
        return _empty_df(empty_schema)

    return _cast_and_check_coercion(df, numeric_types, required_numeric_cols, path)


def read_blast_hits(path: Path) -> pl.DataFrame:
    """Read and strictly validate 14-column BLASTn outfmt 6 hits (TSV or Parquet)."""
    numeric_types: dict[str, pl.DataType] = {
        "qlen": pl.Int64(),
        "pident": pl.Float64(),
        "length": pl.Int64(),
        "qstart": pl.Int64(),
        "qend": pl.Int64(),
        "sstart": pl.Int64(),
        "send": pl.Int64(),
        "evalue": pl.Float64(),
        "bitscore": pl.Float64(),
    }
    required_numeric = [
        "qlen",
        "pident",
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
    ]
    if path.suffix.lower() == ".parquet":
        df = _read_named_tsv_or_parquet(
            path,
            required_cols=BLAST_OUTFMT6_COLS,
            empty_schema=BLAST_SCHEMA,
            numeric_types={**numeric_types, "qcov": pl.Float64()},
            required_numeric_cols=required_numeric,
        )
    else:
        df = _read_outfmt6_strict(
            path,
            tool_label="BLASTn",
            expected_cols=BLAST_OUTFMT6_COLS,
            empty_schema=BLAST_SCHEMA,
            numeric_types=numeric_types,
            required_numeric_cols=required_numeric,
            stitle_col_idx=3,
            numeric_field_indices={
                1: int,
                4: float,
                5: int,
                6: int,
                7: int,
                8: int,
                9: int,
                10: float,
                11: float,
            },
            tolerant_external=True,
        )
    if df.height == 0:
        return _empty_df(BLAST_SCHEMA)

    _check_positive_coords(
        df,
        path,
        positive_cols=["qlen", "length", "sstart", "send"],
        qstart_col="qstart",
        qend_col="qend",
    )
    _check_nonnegative_cols(df, path, cols=["pident", "evalue", "bitscore"])
    if "qcov" not in df.columns:
        df = df.with_columns((pl.col("length") / pl.col("qlen")).clip(upper_bound=1.0).alias("qcov"))
    return df


def read_diamond_hits(path: Path) -> pl.DataFrame:
    """Read and strictly validate 13-column DIAMOND outfmt 6 hits (TSV or Parquet), using qlen_aa."""
    if path.suffix.lower() == ".parquet":
        df = _read_named_tsv_or_parquet(
            path,
            required_cols=[c if c != "qlen" else "qlen_aa" for c in DIAMOND_OUTFMT6_COLS],
            empty_schema=DIAMOND_SCHEMA,
            numeric_types={
                "qlen_aa": pl.Int64(),
                "pident": pl.Float64(),
                "length": pl.Int64(),
                "qstart": pl.Int64(),
                "qend": pl.Int64(),
                "sstart": pl.Int64(),
                "send": pl.Int64(),
                "evalue": pl.Float64(),
                "bitscore": pl.Float64(),
                "qcov": pl.Float64(),
            },
            required_numeric_cols=[
                "qlen_aa",
                "pident",
                "length",
                "qstart",
                "qend",
                "sstart",
                "send",
                "evalue",
                "bitscore",
            ],
            column_aliases={"qlen": "qlen_aa"},
        )
        if df.height == 0:
            return _empty_df(DIAMOND_SCHEMA)
        _check_positive_coords(
            df,
            path,
            positive_cols=["qlen_aa", "length", "sstart", "send"],
            qstart_col="qstart",
            qend_col="qend",
        )
        _check_nonnegative_cols(df, path, cols=["pident", "evalue", "bitscore"])
        if "qcov" not in df.columns:
            df = df.with_columns(
                (pl.col("length") / pl.col("qlen_aa")).clip(upper_bound=1.0).alias("qcov")
            )
        return df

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
        stitle_col_idx=3,
        numeric_field_indices={
            1: int,
            4: float,
            5: int,
            6: int,
            7: int,
            8: int,
            9: int,
            10: float,
            11: float,
        },
        tolerant_external=True,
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
    """Read and strictly validate 8-column CDD rpsblast outfmt 6 hits (TSV or Parquet)."""
    numeric_types: dict[str, pl.DataType] = {
        "qstart": pl.Int64(),
        "qend": pl.Int64(),
        "evalue": pl.Float64(),
        "bitscore": pl.Float64(),
        "pident": pl.Float64(),
    }
    required_numeric = ["qstart", "qend", "evalue", "bitscore", "pident"]
    if path.suffix.lower() == ".parquet":
        df = _read_named_tsv_or_parquet(
            path,
            required_cols=CDD_OUTFMT6_COLS,
            empty_schema=CDD_SCHEMA,
            numeric_types=numeric_types,
            required_numeric_cols=required_numeric,
        )
    else:
        df = _read_outfmt6_strict(
            path,
            tool_label="CDD rpsblast",
            expected_cols=CDD_OUTFMT6_COLS,
            empty_schema=CDD_SCHEMA,
            numeric_types=numeric_types,
            required_numeric_cols=required_numeric,
            stitle_col_idx=4,
            numeric_field_indices={
                1: int,
                2: int,
                5: float,
                6: float,
                7: float,
            },
            tolerant_external=True,
        )
    if df.height == 0:
        return _empty_df(CDD_SCHEMA)

    _check_positive_coords(df, path, qstart_col="qstart", qend_col="qend")
    _check_nonnegative_cols(df, path, cols=["evalue", "bitscore", "pident"])
    return df


def read_univec_hits(path: Path) -> pl.DataFrame:
    """Read UniVec_Core hits (12-col standard, 13-col DIAMOND, or 14-col BLAST outfmt 6)."""
    if not path.exists():
        raise FileNotFoundError(f"UniVec file not found: {path}")
    col_map: dict[int, list[str]] = {
        12: UNIVEC_COLS,
        13: DIAMOND_OUTFMT6_COLS,
        14: BLAST_OUTFMT6_COLS,
    }
    df, _ = _read_tsv_resilient(
        path,
        allowed_col_counts=col_map,
        required_cols=UNIVEC_REQUIRED_COLS,
        empty_schema=UNIVEC_SCHEMA,
        has_header_hint=None,
        header_sentinel_col0="qseqid",
        stitle_col_idx=3,
        numeric_field_indices={
            1: int,
            4: float,
            5: int,
            6: int,
            7: int,
            8: int,
            9: int,
            10: float,
            11: float,
        },
        tolerant_external=True,
        truncate_ragged_lines=False,
        tool_label="UniVec outfmt 6",
    )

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
    truncate_ragged_lines: bool = False,
    optional_required_numeric_cols: Sequence[str] = (),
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
    else:
        df, _ = _read_tsv_resilient(
            path,
            required_cols=required_cols,
            empty_schema=empty_schema,
            column_aliases=column_aliases,
            has_header_hint=True,
            header_sentinel_col0=None,
            tolerant_external=False,
            truncate_ragged_lines=truncate_ragged_lines,
            tool_label="TSV",
        )

    if df.height == 0:
        full_schema = dict(empty_schema)
        for col in df.columns:
            if col not in full_schema:
                full_schema[col] = pl.Utf8()
        return _empty_df(full_schema)

    effective_required_numeric = list(required_numeric_cols)
    for opt_col in optional_required_numeric_cols:
        if opt_col in df.columns and opt_col not in effective_required_numeric:
            effective_required_numeric.append(opt_col)

    casted = _cast_and_check_coercion(df, numeric_types, effective_required_numeric, path)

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
        required_numeric_cols=[],
        truncate_ragged_lines=True,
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
        empty_schema=UNASSEMBLED_EVIDENCE_SCHEMA,
        numeric_types={
            "taxid": pl.Int64(),
            "read_pairs": pl.Int64(),
            "distinct_kmer_positions": pl.Int64(),
            "read_dispersion_kmer_bins": pl.Int64(),
            "best_hit_taxid": pl.Int64(),
            "best_pident": pl.Float64(),
            "rpm_total_reads": pl.Float64(),
            "reads_sampled_for_verify": pl.Int64(),
            "reads_aligned": pl.Int64(),
            "reads_taxon_confirmed": pl.Int64(),
            "verified_fraction": pl.Float64(),
            "best_hit_evalue": pl.Float64(),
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
        optional_required_numeric_cols=[
            "reads_sampled_for_verify",
            "reads_aligned",
            "reads_taxon_confirmed",
            "verified_fraction",
        ],
        boolean_cols=["verified_by_alignment", "is_tier1_alert"],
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
                "reads_sampled_for_verify",
                "reads_aligned",
                "reads_taxon_confirmed",
                "verified_fraction",
                "best_hit_evalue",
            ],
        )
        if "verified_fraction" in df.columns:
            bad_frac = df.filter(
                pl.col("verified_fraction").is_not_null()
                & (pl.col("verified_fraction") > 1.0 + 1e-9)
            ).height
            if bad_frac > 0:
                raise SchemaValidationError(
                    f"Range invariant violation in {path}: 'verified_fraction' must be <= 1.0 ({bad_frac} rows)"
                )
    return df


def normalize_empty_schema(schema: Mapping[str, pl.DataType]) -> pl.DataFrame:
    """Return an empty Polars DataFrame with explicit typed schema."""
    return _empty_df(schema)
