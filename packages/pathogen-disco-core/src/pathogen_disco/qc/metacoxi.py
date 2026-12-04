"""MetaCOXI host & wildlife COI profiling module (M2)."""

from __future__ import annotations

import logging
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl
from polars.exceptions import PolarsError

from pathogen_disco.schemas.config import RunConfig, RunMode
from pathogen_disco.schemas.evidence import (
    METACOXI_METADATA_REQUIRED_COLS,
    SchemaValidationError,
    read_metacoxi_coverage,
)

logger = logging.getLogger(__name__)

METACOXI_SUMMARY_COLS: list[str] = [
    "sample_id",
    "species_taxid",
    "species_name",
    "phylum",
    "class_name",
    "n_accessions",
    "total_reads",
    "plus_reads",
    "minus_reads",
    "avg_fold_sum",
    "max_covered_pct",
    "max_covered_bases",
    "coi_fraction",
    "is_declared_host",
    "is_parasite_or_vector",
]

METACOXI_SUMMARY_SCHEMA: dict[str, pl.DataType] = {
    "sample_id": pl.Utf8(),
    "species_taxid": pl.Int64(),
    "species_name": pl.Utf8(),
    "phylum": pl.Utf8(),
    "class_name": pl.Utf8(),
    "n_accessions": pl.Int64(),
    "total_reads": pl.Int64(),
    "plus_reads": pl.Int64(),
    "minus_reads": pl.Int64(),
    "avg_fold_sum": pl.Float64(),
    "max_covered_pct": pl.Float64(),
    "max_covered_bases": pl.Int64(),
    "coi_fraction": pl.Float64(),
    "is_declared_host": pl.Boolean(),
    "is_parasite_or_vector": pl.Boolean(),
}

PARASITE_VECTOR_PHYLA: frozenset[str] = frozenset({"arthropoda", "nematoda", "platyhelminthes"})

VERTEBRATE_CLASSES: frozenset[str] = frozenset(
    {
        "mammalia",
        "aves",
        "reptilia",
        "amphibia",
        "actinopterygii",
        "chondrichthyes",
        "sarcopterygii",
        "myxini",
        "hyperoartia",
        "lepidosauria",
        "testudines",
        "crocodylia",
        "coelacanthiformes",
    }
)

NON_VERTEBRATE_CHORDATE_CLASSES: frozenset[str] = frozenset(
    {"ascidiacea", "thaliacea", "appendicularia", "leptocardii"}
)

_BUILTIN_CONTAMINATED_COI_ACCESSIONS: frozenset[str] = frozenset(
    {
        "MH776981",
        "MH776982",
        "MH776983",
        "MH776984",
        "MH776985",
        "MH776986",
        "MH776987",
        "MH776988",
        "JQ350477",
        "KM578799",
        "KM578800",
        "KM578802",
        "KM578803",
        "MH894360",
        "EF576928",
        "KR102520",
        "HNDSA001-19.COI-5P",
        "HNDS001-18.COI-5P",
    }
)

_ACC_VERSION_RE = re.compile(r"\.\d+$")


def _normalize_coi_accession(acc: str) -> str:
    return _ACC_VERSION_RE.sub("", acc.strip().upper())


def _load_coi_blocklist(coi_blocklist_path: Path | None) -> frozenset[str]:
    blocked = set(_BUILTIN_CONTAMINATED_COI_ACCESSIONS)
    if coi_blocklist_path is not None and coi_blocklist_path.is_file():
        for raw_line in coi_blocklist_path.read_text(encoding="utf-8-sig").splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            token = line.split("\t")[0].split()[0]
            if token.lower() in {"accession", "acc", "id"}:
                continue
            norm = _normalize_coi_accession(token)
            if norm:
                blocked.add(norm)
    return frozenset(blocked)


@dataclass
class _SelfContainedTaxIndex:
    """Self-contained TaxDump + COI-slice lookup (independent of M3 consensus.taxdump)."""

    merged: dict[int, int]
    deleted: set[int]
    names: dict[int, str]
    nodes: dict[int, tuple[int, str]]
    slice_lineage: dict[int, tuple[str, str]]

    def resolve_taxid(self, taxid: int | None) -> tuple[int | None, str]:
        if taxid is None or taxid <= 0:
            return None, "missing_or_zero"
        current = taxid
        visited: set[int] = set()
        redirected = False
        while current in self.merged:
            if current in visited:
                return None, "cycle"
            visited.add(current)
            nxt = self.merged[current]
            if nxt == current:
                break
            current = nxt
            redirected = True
        if current in self.deleted:
            return None, "deleted"
        return current, ("merged" if redirected else "active")

    def lineage_phylum_class(self, taxid: int | None) -> tuple[str, str]:
        if taxid is None:
            return "", ""
        if taxid in self.slice_lineage:
            return self.slice_lineage[taxid]
        phylum = ""
        class_name = ""
        current = taxid
        visited: set[int] = set()
        while current in self.nodes and current not in visited:
            visited.add(current)
            parent_id, rank = self.nodes[current]
            rank_l = rank.lower()
            if rank_l == "phylum" and not phylum:
                phylum = self.names.get(current, "")
            elif rank_l == "class" and not class_name:
                class_name = self.names.get(current, "")
            if parent_id == current:
                break
            current = parent_id
        return phylum, class_name


def _parse_dmp_fields(line: str) -> list[str]:
    stripped = line.rstrip("\r\n")
    if stripped.endswith("\t|"):
        stripped = stripped[:-2]
    elif stripped.endswith("|"):
        stripped = stripped[:-1]
    return [part.strip() for part in stripped.split("\t|\t")]


def _load_tax_index(
    taxdump_dir: Path | None,
    coi_taxid_slice: Path | None,
) -> _SelfContainedTaxIndex:
    merged: dict[int, int] = {}
    deleted: set[int] = set()
    names: dict[int, str] = {}
    nodes: dict[int, tuple[int, str]] = {}
    slice_lineage: dict[int, tuple[str, str]] = {}

    if taxdump_dir is not None:
        if not taxdump_dir.exists():
            raise FileNotFoundError(f"TaxDump directory not found: {taxdump_dir}")
        merged_path = taxdump_dir / "merged.dmp"
        if merged_path.is_file():
            with merged_path.open("r", encoding="utf-8", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
                        merged[int(fields[0])] = int(fields[1])

        delnodes_path = taxdump_dir / "delnodes.dmp"
        if delnodes_path.is_file():
            with delnodes_path.open("r", encoding="utf-8", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if fields and fields[0].isdigit():
                        deleted.add(int(fields[0]))

        names_path = taxdump_dir / "names.dmp"
        if names_path.is_file():
            with names_path.open("r", encoding="utf-8", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if (
                        len(fields) >= 4
                        and fields[0].isdigit()
                        and fields[3].lower() == "scientific name"
                    ):
                        names[int(fields[0])] = fields[1]

        nodes_path = taxdump_dir / "nodes.dmp"
        if nodes_path.is_file():
            with nodes_path.open("r", encoding="utf-8", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if len(fields) >= 3 and fields[0].isdigit() and fields[1].isdigit():
                        nodes[int(fields[0])] = (int(fields[1]), fields[2])

    if coi_taxid_slice is not None:
        if not coi_taxid_slice.exists():
            raise FileNotFoundError(f"COI taxid slice not found: {coi_taxid_slice}")
        if not coi_taxid_slice.is_file():
            raise SchemaValidationError(f"COI taxid slice is not a regular file: {coi_taxid_slice}")
        if coi_taxid_slice.stat().st_size > 0:
            try:
                if coi_taxid_slice.suffix.lower() == ".parquet":
                    slice_df = pl.read_parquet(coi_taxid_slice)
                else:
                    slice_df = pl.read_csv(
                        coi_taxid_slice,
                        separator="\t",
                        infer_schema_length=0,
                        quote_char=None,
                        encoding="utf8-lossy",
                        truncate_ragged_lines=True,
                    )
            except (PolarsError, OSError, ValueError) as exc:
                raise SchemaValidationError(
                    f"Failed reading COI taxid slice {coi_taxid_slice}: {exc}"
                ) from exc
            for row in slice_df.to_dicts():
                row_l = {k.lower(): v for k, v in row.items()}
                old_raw = row_l.get("old_taxid")
                new_raw = (
                    row_l.get("new_taxid") or row_l.get("merged_to") or row_l.get("resolved_taxid")
                )
                taxid_raw = row_l.get("taxid") or row_l.get("species_taxid")
                if (
                    old_raw is not None
                    and str(old_raw).strip().isdigit()
                    and new_raw is not None
                    and str(new_raw).strip().isdigit()
                ):
                    merged[int(str(old_raw).strip())] = int(str(new_raw).strip())
                if taxid_raw is not None and str(taxid_raw).strip().isdigit():
                    tid = int(str(taxid_raw).strip())
                    if (
                        new_raw is not None
                        and str(new_raw).strip().isdigit()
                        and int(str(new_raw).strip()) != tid
                    ):
                        merged[tid] = int(str(new_raw).strip())
                    status_val = str(row_l.get("status") or "").strip().lower()
                    is_del_val = str(row_l.get("is_deleted") or "").strip().lower()
                    if status_val == "deleted" or is_del_val in {"true", "1", "yes"}:
                        deleted.add(tid)
                    sci_name = str(
                        row_l.get("scientific_name") or row_l.get("species") or ""
                    ).strip()
                    if sci_name and tid not in names:
                        names[tid] = sci_name
                    phylum_val = str(row_l.get("phylum") or "").strip()
                    class_val = str(row_l.get("class") or row_l.get("class_name") or "").strip()
                    if phylum_val or class_val:
                        slice_lineage[tid] = (phylum_val, class_val)

    return _SelfContainedTaxIndex(
        merged=merged,
        deleted=deleted,
        names=names,
        nodes=nodes,
        slice_lineage=slice_lineage,
    )


def _normalize_host_label(label: str | None) -> str | None:
    if label is None:
        return None
    cleaned = " ".join(label.replace("_", " ").strip().lower().split())
    return cleaned if cleaned else None


def _classify_lineage(phylum: str, class_name: str) -> tuple[bool, bool]:
    phylum_l = phylum.strip().lower()
    class_l = class_name.strip().lower()
    is_parasite_or_vector = phylum_l in PARASITE_VECTOR_PHYLA
    if is_parasite_or_vector:
        return False, True
    is_vertebrate = class_l in VERTEBRATE_CLASSES or (
        phylum_l == "chordata" and class_l not in NON_VERTEBRATE_CHORDATE_CLASSES
    )
    return is_vertebrate, False


def _dedup_flags(flags: list[str]) -> list[str]:
    seen: set[str] = set()
    result: list[str] = []
    for flag in flags:
        if flag not in seen:
            seen.add(flag)
            result.append(flag)
    return result


_MISSING_VALUE_SENTINELS: frozenset[str] = frozenset({"", "na", "n/a", "nan", "none", "null", "-"})

_METACOXI_FALLBACK_TAXID_COLS: tuple[str, ...] = (
    "Genus_Taxid",
    "Family_Taxid",
    "Order_Taxid",
    "Class_Taxid",
    "Phylum_Taxid",
    "Kingdom_Taxid",
)

_METACOXI_FALLBACK_NAME_COLS: tuple[str, ...] = (
    "Genus",
    "Family",
    "Order",
    "Class",
    "Phylum",
    "Kingdom",
)

_METACOXI_PROJECTED_COLS: list[str] = [
    "Accession",
    "Species_Taxid",
    *_METACOXI_FALLBACK_TAXID_COLS,
    "Species",
    *_METACOXI_FALLBACK_NAME_COLS,
]


def _clean_optional_text(raw: Any) -> str:
    if raw is None:
        return ""
    cleaned = str(raw).strip()
    if cleaned.lower() in _MISSING_VALUE_SENTINELS:
        return ""
    return cleaned


def _parse_optional_taxid(raw: Any, *, col_name: str, path: Path) -> int | None:
    if raw is None or isinstance(raw, bool):
        return None
    if isinstance(raw, int):
        return raw if raw > 0 else None
    if isinstance(raw, float):
        if not math.isfinite(raw):
            return None
        if raw.is_integer():
            val = int(raw)
            return val if val > 0 else None
        raise SchemaValidationError(f"Invalid {col_name} in {path}: {raw!r}")
    cleaned = str(raw).strip()
    if cleaned.lower() in _MISSING_VALUE_SENTINELS:
        return None
    try:
        val = int(cleaned)
    except ValueError as exc:
        raise SchemaValidationError(f"Invalid {col_name} in {path}: {raw!r}") from exc
    return val if val > 0 else None


def _validate_metacoxi_metadata_header(path: Path) -> bool:
    if not path.exists():
        raise FileNotFoundError(f"Evidence file not found: {path}")
    if not path.is_file():
        raise SchemaValidationError(f"MetaCOXI metadata path is not a regular file: {path}")
    if path.stat().st_size == 0:
        return False
    header_fields: list[str] | None = None
    first_blank_line: int | None = None
    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            stripped = raw_line.rstrip("\r\n")
            if stripped == "":
                if first_blank_line is None:
                    first_blank_line = line_no
                continue
            if first_blank_line is not None:
                raise SchemaValidationError(
                    f"MetaCOXI metadata schema mismatch in {path} at line {first_blank_line}: "
                    "unexpected leading blank line"
                )
            header_fields = stripped.split("\t")
            break
    if header_fields is None:
        return False
    missing = [col for col in METACOXI_METADATA_REQUIRED_COLS if col not in header_fields]
    if missing:
        raise SchemaValidationError(
            f"Missing required columns in {path}: {missing}. Found: {header_fields}"
        )
    return True


def _scan_metacoxi_metadata_for_accessions(
    path: Path,
    target_accessions: Sequence[str],
) -> pl.DataFrame:
    empty_projected = pl.DataFrame(schema={col: pl.Utf8() for col in _METACOXI_PROJECTED_COLS})
    if not target_accessions:
        return empty_projected
    try:
        if path.suffix.lower() == ".parquet":
            lf = pl.scan_parquet(path)
        else:
            lf = pl.scan_csv(
                path,
                separator="\t",
                has_header=True,
                infer_schema_length=0,
                quote_char=None,
                encoding="utf8-lossy",
                truncate_ragged_lines=True,
            )
        return (
            lf.select(_METACOXI_PROJECTED_COLS)
            .filter(pl.col("Accession").is_in(list(target_accessions)))
            .collect()
        )
    except (PolarsError, OSError, ValueError) as exc:
        raise SchemaValidationError(f"Failed scanning MetaCOXI metadata {path}: {exc}") from exc


def profile_metacoxi(
    sample_id: str,
    mode: RunMode,
    metacoxi_pileup: Path,
    metacoxi_metadata: Path,
    declared_host_taxid: int | None = None,
    declared_host_name: str | None = None,
    taxdump_dir: Path | None = None,
    coi_taxid_slice: Path | None = None,
    config: RunConfig | None = None,
    is_negative_control: bool = False,
    is_positive_control: bool = False,
    coi_blocklist_path: Path | None = None,
) -> tuple[pl.DataFrame, dict[str, Any]]:
    """Profile MetaCOXI alignment coverage against named-header taxonomy metadata (M2)."""
    cfg = config or RunConfig(mode=mode)

    has_meta_rows = _validate_metacoxi_metadata_header(metacoxi_metadata)
    cov_df = read_metacoxi_coverage(metacoxi_pileup)

    empty_df = pl.DataFrame(schema=METACOXI_SUMMARY_SCHEMA)
    empty_meta: dict[str, Any] = {
        "host_coi_top_taxid": None,
        "host_coi_top_name": None,
        "host_coi_fraction": 0.0,
        "host_coi_concordant": None,
        "coi_status": "COI_NO_SIGNAL",
        "species_table": {},
        "qc_flags": [],
    }

    if cov_df.height == 0:
        if taxdump_dir is not None and not taxdump_dir.exists():
            raise FileNotFoundError(f"TaxDump directory not found: {taxdump_dir}")
        if coi_taxid_slice is not None and not coi_taxid_slice.exists():
            raise FileNotFoundError(f"COI taxid slice not found: {coi_taxid_slice}")
        return empty_df, empty_meta

    required_cov_cols = (
        "Plus_reads",
        "Minus_reads",
        "Length",
        "Covered_percent",
        "Covered_bases",
        "Avg_fold",
    )
    invalid_cov_cols: list[str] = []
    for col in required_cov_cols:
        if cov_df.schema[col] in (pl.Float64, pl.Float32):
            invalid_count = int(
                cov_df.select(
                    (
                        pl.col(col).is_null()
                        | pl.col(col).is_nan().fill_null(False)
                        | pl.col(col).is_infinite().fill_null(False)
                    ).sum()
                ).item()
            )
        else:
            invalid_count = cov_df[col].null_count()
        if invalid_count > 0:
            invalid_cov_cols.append(col)
    if invalid_cov_cols:
        raise SchemaValidationError(
            f"Null or non-finite values in required metacoxi_pileup columns "
            f"{invalid_cov_cols} of {metacoxi_pileup}"
        )

    neg_cov_cols = [
        col
        for col in required_cov_cols
        if bool(cov_df.select((pl.col(col) < 0).fill_null(False).any()).item())
    ]
    if neg_cov_cols:
        raise SchemaValidationError(
            f"Negative values in required metacoxi_pileup columns "
            f"{neg_cov_cols} of {metacoxi_pileup}"
        )

    blocked_accessions = _load_coi_blocklist(coi_blocklist_path)
    filtered = (
        cov_df.with_columns(
            (pl.col("Plus_reads") + pl.col("Minus_reads")).alias("total_reads"),
            pl.col("ID")
            .cast(pl.Utf8)
            .str.strip_chars()
            .str.to_uppercase()
            .str.replace(r"\.\d+$", "")
            .alias("_norm_id"),
        )
        .filter(
            ~pl.col("_norm_id").is_in(list(blocked_accessions))
            & (pl.col("total_reads") > 0)
            & (pl.col("Covered_percent") >= cfg.metacoxi_min_cov_pct)
            & (pl.col("Covered_bases") >= cfg.metacoxi_min_cov_bases)
        )
        .drop("_norm_id")
    )

    if filtered.height == 0:
        if taxdump_dir is not None and not taxdump_dir.exists():
            raise FileNotFoundError(f"TaxDump directory not found: {taxdump_dir}")
        if coi_taxid_slice is not None and not coi_taxid_slice.exists():
            raise FileNotFoundError(f"COI taxid slice not found: {coi_taxid_slice}")
        return empty_df, empty_meta

    tax_index = _load_tax_index(taxdump_dir, coi_taxid_slice)
    resolved_declared_taxid, _ = tax_index.resolve_taxid(declared_host_taxid)
    if resolved_declared_taxid is None and declared_host_taxid is not None:
        resolved_declared_taxid = declared_host_taxid
    norm_declared_name = _normalize_host_label(declared_host_name)

    target_accessions = filtered["ID"].drop_nulls().cast(pl.Utf8).unique().to_list()
    if has_meta_rows and target_accessions:
        meta_df = _scan_metacoxi_metadata_for_accessions(metacoxi_metadata, target_accessions)
    else:
        meta_df = pl.DataFrame(schema={col: pl.Utf8() for col in _METACOXI_PROJECTED_COLS})

    meta_unique = meta_df.unique(subset=["Accession"], keep="first", maintain_order=True)
    joined = filtered.join(meta_unique, left_on="ID", right_on="Accession", how="left")

    grouped: dict[tuple[int | None, str], dict[str, Any]] = {}
    qc_flags: list[str] = []
    null_species_taxid_rows = 0
    fallback_rank_taxid_rows = 0
    skipped_no_taxid_rows = 0
    utf8_lossy_rows = 0
    unmatched_accessions = 0

    for row in joined.to_dicts():
        acc = str(row["ID"])
        species_tid = _parse_optional_taxid(
            row.get("Species_Taxid"),
            col_name="Species_Taxid",
            path=metacoxi_metadata,
        )
        higher_tids: dict[str, int | None] = {
            col: _parse_optional_taxid(row.get(col), col_name=col, path=metacoxi_metadata)
            for col in _METACOXI_FALLBACK_TAXID_COLS
        }

        raw_tid = species_tid
        if species_tid is None:
            null_species_taxid_rows += 1
            for col in _METACOXI_FALLBACK_TAXID_COLS:
                cand_tid = higher_tids[col]
                if cand_tid is not None:
                    raw_tid = cand_tid
                    fallback_rank_taxid_rows += 1
                    break

        if (
            row.get("Species") is None
            and row.get("Phylum") is None
            and row.get("Class") is None
            and raw_tid is None
        ):
            unmatched_accessions += 1
        if any("\ufffd" in str(row.get(c) or "") for c in ("Species", "Phylum", "Class")):
            utf8_lossy_rows += 1

        if raw_tid is None:
            skipped_no_taxid_rows += 1
            continue

        resolved_tid, res_status = tax_index.resolve_taxid(raw_tid)

        raw_species = _clean_optional_text(row.get("Species"))
        fallback_rank_name = ""
        if not raw_species:
            for name_col in _METACOXI_FALLBACK_NAME_COLS:
                cand_name = _clean_optional_text(row.get(name_col))
                if cand_name:
                    fallback_rank_name = cand_name
                    break

        if resolved_tid is not None:
            canonical_species = tax_index.names.get(resolved_tid, "").strip()
            species_name = canonical_species or raw_species or fallback_rank_name or acc
        else:
            species_name = raw_species or fallback_rank_name or acc

        phylum = _clean_optional_text(row.get("Phylum"))
        class_name = _clean_optional_text(row.get("Class"))
        if (not phylum or not class_name) and resolved_tid is not None:
            td_phylum, td_class = tax_index.lineage_phylum_class(resolved_tid)
            if not phylum:
                phylum = td_phylum
            if not class_name:
                class_name = td_class

        is_vert, is_para = _classify_lineage(phylum, class_name)
        is_decl = bool(
            (resolved_declared_taxid is not None and resolved_tid == resolved_declared_taxid)
            or (
                norm_declared_name is not None
                and (
                    _normalize_host_label(species_name) == norm_declared_name
                    or (raw_species and _normalize_host_label(raw_species) == norm_declared_name)
                )
            )
        )

        key = (resolved_tid, species_name)
        raw_plus = row.get("Plus_reads")
        raw_minus = row.get("Minus_reads")
        raw_total = row.get("total_reads")
        raw_avg_fold = row.get("Avg_fold")
        raw_cov_pct = row.get("Covered_percent")
        raw_cov_bases = row.get("Covered_bases")
        if (
            raw_plus is None
            or raw_minus is None
            or raw_total is None
            or raw_avg_fold is None
            or raw_cov_pct is None
            or raw_cov_bases is None
        ):
            raise SchemaValidationError(
                f"Null numeric values in metacoxi_pileup row for {acc!r} of {metacoxi_pileup}"
            )
        plus_reads = int(raw_plus)
        minus_reads = int(raw_minus)
        total_reads = int(raw_total)
        avg_fold = float(raw_avg_fold)
        cov_pct = float(raw_cov_pct)
        cov_bases = int(raw_cov_bases)
        if not (math.isfinite(avg_fold) and math.isfinite(cov_pct)):
            raise SchemaValidationError(
                f"Non-finite Avg_fold/Covered_percent in metacoxi_pileup row for "
                f"{acc!r} of {metacoxi_pileup}"
            )

        if key not in grouped:
            grouped[key] = {
                "sample_id": sample_id,
                "species_taxid": resolved_tid,
                "species_name": species_name,
                "phylum": phylum,
                "class_name": class_name,
                "n_accessions": 1,
                "total_reads": total_reads,
                "plus_reads": plus_reads,
                "minus_reads": minus_reads,
                "avg_fold_sum": avg_fold,
                "max_covered_pct": cov_pct,
                "max_covered_bases": cov_bases,
                "is_declared_host": is_decl,
                "is_parasite_or_vector": is_para,
                "_is_vertebrate": is_vert,
                "_has_deleted_taxid": res_status == "deleted",
            }
        else:
            agg = grouped[key]
            agg["n_accessions"] += 1
            agg["total_reads"] += total_reads
            agg["plus_reads"] += plus_reads
            agg["minus_reads"] += minus_reads
            agg["avg_fold_sum"] += avg_fold
            agg["max_covered_pct"] = max(agg["max_covered_pct"], cov_pct)
            agg["max_covered_bases"] = max(agg["max_covered_bases"], cov_bases)
            agg["is_declared_host"] = agg["is_declared_host"] or is_decl
            agg["is_parasite_or_vector"] = agg["is_parasite_or_vector"] or is_para
            agg["_is_vertebrate"] = agg["_is_vertebrate"] or is_vert
            agg["_has_deleted_taxid"] = agg["_has_deleted_taxid"] or (res_status == "deleted")

    if (
        null_species_taxid_rows > 0
        or fallback_rank_taxid_rows > 0
        or skipped_no_taxid_rows > 0
        or utf8_lossy_rows > 0
        or unmatched_accessions > 0
    ):
        logger.warning(
            "MetaCOXI profiling telemetry for %s (%s): matched_rows=%d, null_species_taxid_rows=%d, "
            "fallback_rank_taxid_rows=%d, skipped_no_taxid_rows=%d, utf8_lossy_rows=%d, unmatched_accessions=%d",
            sample_id,
            metacoxi_metadata,
            joined.height,
            null_species_taxid_rows,
            fallback_rank_taxid_rows,
            skipped_no_taxid_rows,
            utf8_lossy_rows,
            unmatched_accessions,
        )

    records = [r for r in grouped.values() if int(r["total_reads"]) >= cfg.metacoxi_min_reads]
    if any(r.get("_has_deleted_taxid") for r in records):
        qc_flags.append("COI_DELETED_TAXID")
    if not records:
        return empty_df, {**empty_meta, "qc_flags": _dedup_flags(qc_flags)}
    total_all_reads = sum(int(r["total_reads"]) for r in records)
    total_all_fold = sum(float(r["avg_fold_sum"]) for r in records)

    for rec in records:
        if total_all_reads > 0:
            rec["coi_fraction"] = round(int(rec["total_reads"]) / total_all_reads, 6)
        elif total_all_fold > 0:
            rec["coi_fraction"] = round(float(rec["avg_fold_sum"]) / total_all_fold, 6)
        else:
            rec["coi_fraction"] = 0.0

    records.sort(
        key=lambda r: (
            -int(r["total_reads"]),
            -float(r["avg_fold_sum"]),
            r["species_taxid"] is None,
            int(r["species_taxid"]) if r["species_taxid"] is not None else 0,
            str(r["species_name"]),
        )
    )

    parasite_reads = sum(int(r["total_reads"]) for r in records if r["is_parasite_or_vector"])
    parasite_frac = (parasite_reads / total_all_reads) if total_all_reads > 0 else 0.0
    if parasite_frac >= cfg.coi_parasite_signal_min_frac:
        coi_status = "COI_PARASITE_OR_VECTOR_SIGNAL"
        qc_flags.append("COI_PARASITE_OR_VECTOR_SIGNAL")
    else:
        coi_status = "COI_SIGNAL"

    vert_rows = [r for r in records if r["_is_vertebrate"]]
    vert_total = sum(int(r["total_reads"]) for r in vert_rows)
    host_coi_concordant: bool | None
    if (
        is_negative_control
        or is_positive_control
        or vert_total == 0
        or (resolved_declared_taxid is None and norm_declared_name is None)
    ):
        host_coi_concordant = None
    else:
        declared_vert_reads = sum(int(r["total_reads"]) for r in vert_rows if r["is_declared_host"])
        declared_vert_frac = declared_vert_reads / vert_total
        foreign_vert_frac = 1.0 - declared_vert_frac
        top_vert = vert_rows[0]
        top_vert_frac = int(top_vert["total_reads"]) / vert_total

        if mode == RunMode.WILDLIFE:
            if (
                declared_vert_frac < cfg.pooled_coi_declared_max
                and foreign_vert_frac >= cfg.pooled_coi_foreign_vert_min
            ):
                host_coi_concordant = False
                qc_flags.append("HOST_COI_MISMATCH")
            else:
                host_coi_concordant = True
        else:
            if declared_vert_reads == 0 or (
                not top_vert["is_declared_host"] and top_vert_frac >= cfg.single_coi_swap_min
            ):
                host_coi_concordant = False
                qc_flags.append("HOST_COI_MISMATCH")
            else:
                host_coi_concordant = True

    top_row = vert_rows[0] if vert_rows else records[0]
    species_table: dict[str, Any] = {}
    clean_rows: list[dict[str, Any]] = []
    for rec in records:
        species_table[str(rec["species_name"])] = {
            "taxid": rec["species_taxid"],
            "phylum": rec["phylum"],
            "class_name": rec["class_name"],
            "total_reads": rec["total_reads"],
            "avg_fold_sum": round(float(rec["avg_fold_sum"]), 4),
            "fraction": rec["coi_fraction"],
            "is_declared_host": rec["is_declared_host"],
            "is_parasite_or_vector": rec["is_parasite_or_vector"],
        }
        clean_rows.append({col: rec[col] for col in METACOXI_SUMMARY_COLS})

    summary_df = pl.DataFrame(clean_rows, schema=METACOXI_SUMMARY_SCHEMA)
    meta_out: dict[str, Any] = {
        "host_coi_top_taxid": top_row["species_taxid"],
        "host_coi_top_name": top_row["species_name"],
        "host_coi_fraction": top_row["coi_fraction"],
        "host_coi_concordant": host_coi_concordant,
        "coi_status": coi_status,
        "species_table": species_table,
        "qc_flags": _dedup_flags(qc_flags),
    }
    return summary_df, meta_out


__all__ = ["METACOXI_SUMMARY_COLS", "METACOXI_SUMMARY_SCHEMA", "profile_metacoxi"]
