"""Fast evidence query CLI backend across BLASTn, DIAMOND, and CDD hits (M3a)."""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import polars as pl

from pathogen_disco.consensus.cdd_resolver import parse_cdd_stitle
from pathogen_disco.consensus.lca import infer_parent_contig
from pathogen_disco.schemas.evidence import (
    read_blast_hits,
    read_cdd_hits,
    read_diamond_hits,
    read_orf_map,
)

QUERY_HITS_COLS: tuple[str, ...] = (
    "db",
    "contig_id",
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
    "qcov",
    "staxids",
    "sskingdoms",
)

ALLOWED_DBS: tuple[str, ...] = ("blastn", "blastp", "blastx", "cdd")
ALLOWED_FORMATS: frozenset[str] = frozenset({"table", "json", "tsv"})
_SPLIT_SUFFIX_RE = re.compile(r"__split_\d+_\d+$")
_STAXID_SPLIT_RE = re.compile(r"[;,]")


def _validate_existing_file(path: Path, label: str) -> None:
    if not path.exists():
        raise FileNotFoundError(f"{label} file not found: {path}")
    if not path.is_file():
        raise ValueError(f"{label} path is not a file: {path}")


def _parse_db_selection(db: Sequence[str] | None) -> tuple[str, ...]:
    if not db:
        return ALLOWED_DBS
    tokens: list[str] = []
    for raw in db:
        for part in str(raw).split(","):
            tok = part.strip().lower()
            if tok:
                tokens.append(tok)
    if not tokens:
        return ALLOWED_DBS
    allowed_set = set(ALLOWED_DBS) | {"all"}
    for tok in tokens:
        if tok not in allowed_set:
            raise ValueError(
                f"Invalid --db value {tok!r}; expected one of all, blastn, blastp, blastx, cdd."
            )
    if "all" in tokens:
        return ALLOWED_DBS
    selected = set(tokens)
    return tuple(d for d in ALLOWED_DBS if d in selected)


def _discover_stem_files(search_dirs: Sequence[Path], stem: str) -> list[Path]:
    exts = (".parquet", ".tsv.gz", ".tsv")
    for directory in search_dirs:
        if not directory.is_dir():
            continue
        selected_by_prefix: dict[str, Path] = {}
        for ext in exts:
            exact = directory / f"{stem}{ext}"
            candidates: list[Path] = []
            if exact.is_file():
                candidates.append(exact)
            candidates.extend(sorted(p for p in directory.glob(f"*.{stem}{ext}") if p.is_file()))
            for cand in candidates:
                name = cand.name
                if name == f"{stem}{ext}":
                    prefix = ""
                elif name.endswith(f".{stem}{ext}"):
                    prefix = name[: -(len(stem) + len(ext) + 1)]
                else:
                    prefix = name
                if prefix not in selected_by_prefix:
                    selected_by_prefix[prefix] = cand
        if selected_by_prefix:
            return [selected_by_prefix[k] for k in sorted(selected_by_prefix)]
    return []


def _load_orf_mappings(
    orf_map_paths: Sequence[Path],
) -> tuple[dict[str, str], dict[str, set[str]]]:
    orf_to_contig: dict[str, str] = {}
    contig_to_orfs: dict[str, set[str]] = {}
    prodigal_counts: dict[str, int] = {}
    prodigal_candidates: list[tuple[str, str]] = []

    for path in orf_map_paths:
        df = pl.read_parquet(path) if path.suffix.lower() == ".parquet" else read_orf_map(path)
        if df.height == 0:
            continue
        for row in df.iter_rows(named=True):
            oid = str(row.get("orf_id") or "").strip()
            pcid = str(row.get("parent_contig") or "").strip()
            pid = str(row.get("prodigal_id") or "").strip()
            if pcid:
                contig_to_orfs.setdefault(pcid, set())
                if oid:
                    orf_to_contig[oid] = pcid
                    contig_to_orfs[pcid].add(oid)
            if pid and pcid:
                prodigal_counts[pid] = prodigal_counts.get(pid, 0) + 1
                prodigal_candidates.append((pid, pcid))

    for pid, pcid in prodigal_candidates:
        if prodigal_counts.get(pid, 0) == 1 and pid not in orf_to_contig:
            orf_to_contig[pid] = pcid
            contig_to_orfs.setdefault(pcid, set()).add(pid)

    return orf_to_contig, contig_to_orfs


def _read_contig_calls_rows(path: Path) -> list[dict[str, Any]]:
    wanted_cols = [
        "contig_id",
        "split_parent_contig_id",
        "final_taxid",
        "final_name",
        "ictv_binomial",
        "subgenus",
    ]
    if path.suffix.lower() == ".parquet":
        lf = pl.scan_parquet(path)
        schema_names = set(lf.collect_schema().names())
        cols = [c for c in wanted_cols if c in schema_names]
        if not cols:
            return []
        return lf.select(cols).collect().to_dicts()

    csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            lines = [ln for ln in fh.read().splitlines() if ln.strip() != ""]
    else:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            lines = [ln for ln in fh.read().splitlines() if ln.strip() != ""]
    if not lines:
        return []
    reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
    if not reader.fieldnames:
        return []
    rows: list[dict[str, Any]] = []
    for raw in reader:
        row: dict[str, Any] = {}
        for col in wanted_cols:
            if col in raw:
                val = raw[col]
                if col == "final_taxid":
                    sval = (val or "").strip() if isinstance(val, str) else ""
                    if sval == "" or sval.upper() in {"NA", "NONE", "NULL"}:
                        row[col] = None
                    else:
                        try:
                            row[col] = int(sval)
                        except ValueError:
                            row[col] = None
                else:
                    sval = (val or "").strip() if isinstance(val, str) else ""
                    row[col] = (
                        None if sval == "" or sval.upper() in {"NA", "NONE", "NULL"} else sval
                    )
        rows.append(row)
    return rows


def _staxids_contains(staxids_val: Any, target_taxid: int) -> bool:
    if staxids_val is None:
        return False
    target_str = str(target_taxid)
    return any(tok.strip() == target_str for tok in _STAXID_SPLIT_RE.split(str(staxids_val)))


def _sanitize_finite_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        fval = float(val)
    except (TypeError, ValueError):
        return None
    return fval if math.isfinite(fval) else None


def _sanitize_opt_int(val: Any) -> int | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        return int(val)
    except (TypeError, ValueError):
        return None


def _enrich_cdd_stitle(sseqid: str, stitle: str | None) -> str:
    _pssm_id, acc, short_name, desc = parse_cdd_stitle(sseqid, stitle)
    label = f"{acc}|{short_name}" if short_name and short_name.lower() != acc.lower() else acc
    return f"{label}: {desc}" if desc else label


def _resolve_parent_contig(
    qseqid: str,
    *,
    db_name: str,
    orf_to_contig: dict[str, str],
    known_contigs: set[str],
) -> str:
    if db_name == "blastn":
        return qseqid
    if db_name in {"blastp", "cdd"}:
        if qseqid in orf_to_contig:
            return orf_to_contig[qseqid]
        if qseqid in known_contigs:
            return qseqid
    return infer_parent_contig(qseqid, orf_to_contig)


def _scan_evidence_file(
    path: Path,
    *,
    db_name: str,
    target_contigs: set[str] | None,
    target_orf_ids: set[str],
    orf_to_contig: dict[str, str],
    known_contigs: set[str],
    staxid_filter: int | None = None,
) -> list[dict[str, Any]]:
    is_parquet = path.suffix.lower() == ".parquet"
    if is_parquet:
        lf = pl.scan_parquet(path)
        if target_contigs is not None:
            if not target_contigs:
                return []
            sorted_contigs = sorted(target_contigs)
            if db_name == "blastn":
                lf = lf.filter(pl.col("qseqid").cast(pl.Utf8).is_in(sorted_contigs))
            elif db_name == "blastx":
                blastx_qids = sorted(target_contigs | {f"{c}_0" for c in target_contigs})
                lf = lf.filter(pl.col("qseqid").cast(pl.Utf8).is_in(blastx_qids))
            else:
                direct_qids = sorted(target_contigs | target_orf_ids)
                other_known = sorted(known_contigs - target_contigs)
                prefix_expr = (
                    pl.col("qseqid").cast(pl.Utf8).str.replace(r"_\d+$", "").is_in(sorted_contigs)
                )
                if other_known:
                    prefix_expr = (~pl.col("qseqid").cast(pl.Utf8).is_in(other_known)) & prefix_expr
                lf = lf.filter(pl.col("qseqid").cast(pl.Utf8).is_in(direct_qids) | prefix_expr)
        if staxid_filter is not None and db_name != "cdd":
            pattern = rf"(?:^|[;,])\s*{staxid_filter}\s*(?:[;,]|$)"
            lf = lf.filter(pl.col("staxids").cast(pl.Utf8).fill_null("").str.contains(pattern))
        df = lf.collect()
    else:
        if db_name == "blastn":
            df = read_blast_hits(path)
        elif db_name in {"blastp", "blastx"}:
            df = read_diamond_hits(path)
        else:
            df = read_cdd_hits(path)

    if df.height == 0:
        return []

    rows_out: list[dict[str, Any]] = []
    for raw in df.iter_rows(named=True):
        qseqid = str(raw.get("qseqid") or "").strip()
        if not qseqid:
            continue
        parent_contig = _resolve_parent_contig(
            qseqid,
            db_name=db_name,
            orf_to_contig=orf_to_contig,
            known_contigs=known_contigs,
        )
        if target_contigs is not None and parent_contig not in target_contigs:
            continue
        if (
            staxid_filter is not None
            and db_name != "cdd"
            and not _staxids_contains(raw.get("staxids"), staxid_filter)
        ):
            continue

        sseqid = str(raw.get("sseqid") or "").strip()
        raw_stitle = str(raw.get("stitle") or "").strip()
        stitle = _enrich_cdd_stitle(sseqid, raw_stitle) if db_name == "cdd" else raw_stitle

        if db_name == "blastn":
            qlen_val = _sanitize_opt_int(raw.get("qlen"))
        elif db_name in {"blastp", "blastx"}:
            qlen_val = _sanitize_opt_int(raw.get("qlen_aa"))
        else:
            qlen_val = None

        rows_out.append(
            {
                "db": db_name,
                "contig_id": parent_contig,
                "qseqid": qseqid,
                "qlen": qlen_val,
                "sseqid": sseqid,
                "stitle": stitle,
                "pident": _sanitize_finite_float(raw.get("pident")),
                "length": _sanitize_opt_int(raw.get("length")),
                "qstart": _sanitize_opt_int(raw.get("qstart")),
                "qend": _sanitize_opt_int(raw.get("qend")),
                "sstart": _sanitize_opt_int(raw.get("sstart")),
                "send": _sanitize_opt_int(raw.get("send")),
                "evalue": _sanitize_finite_float(raw.get("evalue")),
                "bitscore": _sanitize_finite_float(raw.get("bitscore")),
                "qcov": _sanitize_finite_float(raw.get("qcov")),
                "staxids": (
                    str(raw.get("staxids")).strip()
                    if raw.get("staxids") is not None and str(raw.get("staxids")).strip()
                    else None
                ),
                "sskingdoms": (
                    str(raw.get("sskingdoms")).strip()
                    if raw.get("sskingdoms") is not None and str(raw.get("sskingdoms")).strip()
                    else None
                ),
            }
        )
    return rows_out


def _format_table(rows: Sequence[dict[str, Any]]) -> str:
    if not rows:
        return "No matching alignment hits found.\n"

    headers = (
        "db",
        "contig_id",
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "qrange",
        "evalue",
        "bitscore",
        "stitle",
    )
    formatted_rows: list[dict[str, str]] = []
    for r in rows:
        stitle_full = str(r.get("stitle") or "")
        stitle_disp = stitle_full if len(stitle_full) <= 60 else stitle_full[:57] + "..."
        qstart = r.get("qstart")
        qend = r.get("qend")
        qrange = f"{qstart}-{qend}" if qstart is not None and qend is not None else "-"
        pident = r.get("pident")
        evalue = r.get("evalue")
        bitscore = r.get("bitscore")
        formatted_rows.append(
            {
                "db": str(r.get("db") or ""),
                "contig_id": str(r.get("contig_id") or ""),
                "qseqid": str(r.get("qseqid") or ""),
                "sseqid": str(r.get("sseqid") or ""),
                "pident": f"{pident:.2f}" if isinstance(pident, float) else "-",
                "length": str(r["length"]) if r.get("length") is not None else "-",
                "qrange": qrange,
                "evalue": f"{evalue:.2e}" if isinstance(evalue, float) else "-",
                "bitscore": f"{bitscore:.1f}" if isinstance(bitscore, float) else "-",
                "stitle": stitle_disp,
            }
        )

    widths = {h: max(len(h), *(len(fr[h]) for fr in formatted_rows)) for h in headers}
    right_align = {"pident", "length", "evalue", "bitscore"}

    def _fmt_line(vals: dict[str, str]) -> str:
        parts = [
            vals[h].rjust(widths[h]) if h in right_align else vals[h].ljust(widths[h])
            for h in headers
        ]
        return "  ".join(parts)

    lines = [
        _fmt_line({h: h for h in headers}),
        "  ".join("-" * widths[h] for h in headers),
        *(_fmt_line(fr) for fr in formatted_rows),
    ]
    return "\n".join(lines) + "\n"


def _format_tsv(rows: Sequence[dict[str, Any]]) -> str:
    lines = ["\t".join(QUERY_HITS_COLS)]
    for r in rows:
        cells: list[str] = []
        for col in QUERY_HITS_COLS:
            val = r.get(col)
            if val is None:
                cells.append("")
            elif isinstance(val, str):
                cells.append(val.replace("\t", " ").replace("\r", " ").replace("\n", " "))
            else:
                cells.append(str(val))
        lines.append("\t".join(cells))
    return "\n".join(lines) + "\n"


def query_hits(
    *,
    contigs: Sequence[str] = (),
    taxon: str | None = None,
    taxid: int | None = None,
    evidence_dir: Path | None = None,
    blastn_paths: Sequence[Path] = (),
    blastp_paths: Sequence[Path] = (),
    blastx_paths: Sequence[Path] = (),
    cdd_paths: Sequence[Path] = (),
    contig_calls_path: Path | None = None,
    orf_map_path: Path | None = None,
    db: Sequence[str] | None = None,
    output_format: str = "table",
    limit: int = 50,
) -> tuple[list[dict[str, Any]], str]:
    """Query alignment evidence hits and return ``(rows, rendered_output)``."""
    if limit < 0:
        raise ValueError(f"--limit must be >= 0, got {limit}")
    fmt = output_format.strip().lower()
    if fmt not in ALLOWED_FORMATS:
        raise ValueError(f"Invalid --format {output_format!r}; expected one of table, json, tsv.")
    selected_dbs = _parse_db_selection(db)

    cleaned_contigs = [c.strip() for c in contigs if c and c.strip()]
    cleaned_taxon = taxon.strip() if taxon and taxon.strip() else None
    if not cleaned_contigs and cleaned_taxon is None and taxid is None:
        raise ValueError("At least one filter (--contig, --taxon, or --taxid) is required.")

    for p in blastn_paths:
        _validate_existing_file(p, "blastn")
    for p in blastp_paths:
        _validate_existing_file(p, "blastp")
    for p in blastx_paths:
        _validate_existing_file(p, "blastx")
    for p in cdd_paths:
        _validate_existing_file(p, "cdd")
    if contig_calls_path is not None:
        _validate_existing_file(contig_calls_path, "contig-calls")
    if orf_map_path is not None:
        _validate_existing_file(orf_map_path, "orf-map")
    if evidence_dir is not None:
        if not evidence_dir.exists():
            raise FileNotFoundError(f"Evidence directory not found: {evidence_dir}")
        if not evidence_dir.is_dir():
            raise ValueError(f"Evidence path is not a directory: {evidence_dir}")

    db_files: dict[str, list[Path]] = {
        "blastn": list(blastn_paths),
        "blastp": list(blastp_paths),
        "blastx": list(blastx_paths),
        "cdd": list(cdd_paths),
    }
    cc_files: list[Path] = [contig_calls_path] if contig_calls_path is not None else []
    orf_files: list[Path] = [orf_map_path] if orf_map_path is not None else []

    if evidence_dir is not None:
        ev_dirs = [evidence_dir, evidence_dir / "evidence"]
        if not db_files["blastn"]:
            db_files["blastn"] = _discover_stem_files(ev_dirs, "blastn_core_nt")
        if not db_files["blastp"]:
            db_files["blastp"] = _discover_stem_files(ev_dirs, "diamond_blastp")
        if not db_files["blastx"]:
            db_files["blastx"] = _discover_stem_files(ev_dirs, "diamond_blastx")
        if not db_files["cdd"]:
            db_files["cdd"] = _discover_stem_files(ev_dirs, "rpsblast_cdd")
        if not cc_files:
            cc_files = _discover_stem_files(
                [evidence_dir, evidence_dir / "consensus", evidence_dir.parent / "consensus"],
                "contig_calls",
            )
        if not orf_files:
            orf_files = _discover_stem_files(
                [
                    evidence_dir,
                    evidence_dir / "sequences",
                    evidence_dir.parent / "sequences",
                    evidence_dir / "consensus",
                    evidence_dir.parent / "consensus",
                ],
                "orf_map",
            )

    if cleaned_taxon is not None and not cc_files:
        raise ValueError(
            "--taxon requires --contig-calls or an --evidence-dir containing contig_calls."
        )

    total_selected_files = sum(len(db_files[d]) for d in selected_dbs)
    if total_selected_files == 0:
        raise FileNotFoundError("No evidence alignment files provided or discovered.")

    orf_to_contig, contig_to_orfs = _load_orf_mappings(orf_files)
    known_contigs: set[str] = set(contig_to_orfs)
    cc_rows: list[dict[str, Any]] = []
    split_to_parent: dict[str, str] = {}
    for cc_path in cc_files:
        loaded_cc = _read_contig_calls_rows(cc_path)
        cc_rows.extend(loaded_cc)
        for row in loaded_cc:
            cid = str(row.get("contig_id") or "").strip()
            parent = str(row.get("split_parent_contig_id") or "").strip()
            if cid:
                known_contigs.add(cid)
            if parent:
                known_contigs.add(parent)
            if cid and parent:
                split_to_parent[cid] = parent

    filter_sets: list[set[str]] = []

    if cleaned_contigs:
        contig_set: set[str] = set()
        for c in cleaned_contigs:
            contig_set.add(c)
            if c in split_to_parent:
                contig_set.add(split_to_parent[c])
            else:
                stripped = _SPLIT_SUFFIX_RE.sub("", c)
                if stripped:
                    contig_set.add(stripped)
        filter_sets.append(contig_set)

    if cleaned_taxon is not None:
        needle = cleaned_taxon.lower()
        taxon_set: set[str] = set()
        for row in cc_rows:
            cid = str(row.get("contig_id") or "").strip()
            if not cid:
                continue
            parent = str(row.get("split_parent_contig_id") or "").strip()
            fields = (
                str(row.get("final_name") or ""),
                str(row.get("ictv_binomial") or ""),
                str(row.get("subgenus") or ""),
            )
            if any(needle in f.lower() for f in fields if f):
                taxon_set.add(parent or cid)
        filter_sets.append(taxon_set)

    use_staxid_fallback = False
    if taxid is not None:
        taxid_set: set[str] = set()
        for row in cc_rows:
            cid = str(row.get("contig_id") or "").strip()
            if not cid:
                continue
            if row.get("final_taxid") == taxid:
                parent = str(row.get("split_parent_contig_id") or "").strip()
                taxid_set.add(parent or cid)
        if taxid_set:
            filter_sets.append(taxid_set)
        else:
            use_staxid_fallback = True

    target_contigs: set[str] | None = None
    if filter_sets:
        target_contigs = set(filter_sets[0])
        for s in filter_sets[1:]:
            target_contigs &= s

    target_orf_ids: set[str] = set()
    if target_contigs:
        known_contigs.update(target_contigs)
        for cid in target_contigs:
            target_orf_ids.update(contig_to_orfs.get(cid, set()))

    all_hits: list[dict[str, Any]] = []
    if use_staxid_fallback and taxid is not None:
        matched_contigs: set[str] = set()
        for db_name in selected_dbs:
            if db_name == "cdd":
                continue
            for path in db_files[db_name]:
                hits = _scan_evidence_file(
                    path,
                    db_name=db_name,
                    target_contigs=target_contigs,
                    target_orf_ids=target_orf_ids,
                    orf_to_contig=orf_to_contig,
                    known_contigs=known_contigs,
                    staxid_filter=taxid,
                )
                for h in hits:
                    matched_contigs.add(str(h["contig_id"]))
                all_hits.extend(hits)
        if "cdd" in selected_dbs and matched_contigs:
            cdd_targets = (
                matched_contigs & target_contigs if target_contigs is not None else matched_contigs
            )
            cdd_orf_ids: set[str] = set()
            for cid in cdd_targets:
                cdd_orf_ids.update(contig_to_orfs.get(cid, set()))
            for path in db_files["cdd"]:
                all_hits.extend(
                    _scan_evidence_file(
                        path,
                        db_name="cdd",
                        target_contigs=cdd_targets,
                        target_orf_ids=cdd_orf_ids,
                        orf_to_contig=orf_to_contig,
                        known_contigs=known_contigs,
                    )
                )
    else:
        for db_name in selected_dbs:
            for path in db_files[db_name]:
                all_hits.extend(
                    _scan_evidence_file(
                        path,
                        db_name=db_name,
                        target_contigs=target_contigs,
                        target_orf_ids=target_orf_ids,
                        orf_to_contig=orf_to_contig,
                        known_contigs=known_contigs,
                    )
                )

    all_hits.sort(
        key=lambda r: (
            -float(r["bitscore"] if r.get("bitscore") is not None else 0.0),
            float(r["evalue"] if r.get("evalue") is not None else 0.0),
            -float(r["pident"] if r.get("pident") is not None else 0.0),
            str(r["db"]),
            str(r["qseqid"]),
            str(r["sseqid"]),
            int(r["qstart"] if r.get("qstart") is not None else 0),
            int(r["qend"] if r.get("qend") is not None else 0),
        )
    )
    if limit > 0:
        all_hits = all_hits[:limit]

    if fmt == "json":
        rendered = json.dumps(all_hits, indent=2, allow_nan=False) + "\n"
    elif fmt == "tsv":
        rendered = _format_tsv(all_hits)
    else:
        rendered = _format_table(all_hits)
    return all_hits, rendered


__all__ = ["ALLOWED_DBS", "ALLOWED_FORMATS", "QUERY_HITS_COLS", "query_hits"]
