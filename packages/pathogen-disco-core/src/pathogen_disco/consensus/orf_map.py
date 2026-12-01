"""ORF map generation from Pyrodigal/Prodigal/TransDecoder/MetaEuk outputs (M2)."""

from __future__ import annotations

import csv
import gzip
import io
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl

from pathogen_disco.schemas.evidence import (
    ORF_MAP_COLS,
    ORF_MAP_OPTIONAL_COLS,
    ORF_MAP_SCHEMA,
    SchemaValidationError,
)

ORF_MAP_FULL_COLS: list[str] = [*ORF_MAP_COLS, *ORF_MAP_OPTIONAL_COLS]

ORF_MAP_FULL_SCHEMA: dict[str, pl.DataType] = {
    **ORF_MAP_SCHEMA,
    "caller": pl.Utf8(),
    "score": pl.Float64(),
    "has_internal_stop": pl.Boolean(),
    "internal_stop_count": pl.Int64(),
}

_CALLER_PRIORITY: dict[str, int] = {
    "metaeuk": 2,
    "transdecoder": 2,
    "pyrodigal": 1,
    "prodigal": 1,
}

_PRODIGAL_ID_RE = re.compile(r"(?:^|;)ID=([^;]+)")


@dataclass
class _ORFCandidate:
    prodigal_id: str
    parent_contig: str
    start: int
    end: int
    strand: str
    nt_length: int
    caller: str
    score: float
    exons: tuple[tuple[int, int], ...]
    internal_stop_count: int = 0


@dataclass(frozen=True)
class _FaaRecord:
    header_id: str
    parent_contig_guess: str
    start: int | None
    end: int | None
    strand: str | None
    attr_id: str | None
    internal_stop_count: int


def _read_contig_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current_id: str | None = None
    current_len = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_no, raw_line in enumerate(fh, start=1):
            stripped = raw_line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if current_id is not None:
                    lengths[current_id] = current_len
                header_body = stripped[1:].strip()
                if not header_body:
                    raise SchemaValidationError(f"Empty FASTA header in {path} at line {line_no}")
                current_id = header_body.split()[0]
                current_len = 0
            else:
                if current_id is None:
                    raise SchemaValidationError(
                        f"Malformed FASTA in {path} at line {line_no}: sequence before '>' header"
                    )
                current_len += len(stripped)

    if current_id is not None:
        lengths[current_id] = current_len
    return lengths


def _parse_gff3_attrs(attrs_raw: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for token in attrs_raw.strip().split(";"):
        token = token.strip()
        if not token or "=" not in token:
            continue
        key, val = token.split("=", 1)
        parsed[key.strip()] = val.strip()
    return parsed


def _normalize_caller(source: str, default_caller: str) -> str:
    src = source.strip().lower()
    if "metaeuk" in src:
        return "metaeuk"
    if "transdecoder" in src:
        return "transdecoder"
    if "pyrodigal" in src:
        return "pyrodigal"
    if "prodigal" in src:
        return "prodigal"
    return default_caller


def _parse_gff3(path: Path, default_caller: str) -> list[_ORFCandidate]:
    single_records: list[_ORFCandidate] = []
    spliced_groups: dict[tuple[str, str, str, str], list[tuple[int, int, float, str]]] = {}

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_no, raw_line in enumerate(fh, start=1):
            stripped = raw_line.rstrip("\r\n")
            if not stripped.strip():
                continue
            if stripped.startswith("##FASTA"):
                break
            if stripped.startswith("#"):
                continue

            fields = stripped.split("\t")
            if len(fields) != 9:
                raise SchemaValidationError(
                    f"GFF3 schema mismatch in {path} at line {line_no}: "
                    f"expected 9 columns, got {len(fields)}"
                )

            seqid, source, ftype, start_s, end_s, score_s, strand, _phase, attrs_s = fields
            seqid = seqid.strip()
            if not seqid:
                raise SchemaValidationError(f"Empty seqid in {path} at line {line_no}")

            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError as exc:
                raise SchemaValidationError(
                    f"Invalid GFF3 coordinates in {path} at line {line_no}: "
                    f"start={start_s!r}, end={end_s!r}"
                ) from exc

            if start < 1 or end < start:
                raise SchemaValidationError(
                    f"Invalid GFF3 coordinate invariant in {path} at line {line_no}: "
                    f"start={start}, end={end}"
                )

            if ftype.strip().lower() != "cds":
                continue

            strand_clean = strand.strip()
            if strand_clean not in {"+", "-"}:
                raise SchemaValidationError(
                    f"Invalid GFF3 CDS strand in {path} at line {line_no}: {strand!r}"
                )

            score_clean = score_s.strip()
            if score_clean == ".":
                score = 0.0
            else:
                try:
                    score = float(score_clean)
                except ValueError as exc:
                    raise SchemaValidationError(
                        f"Invalid GFF3 score in {path} at line {line_no}: {score_s!r}"
                    ) from exc
                if not math.isfinite(score):
                    raise SchemaValidationError(
                        f"Non-finite GFF3 score in {path} at line {line_no}: {score_s!r}"
                    )

            attrs = _parse_gff3_attrs(attrs_s)
            caller = _normalize_caller(source, default_caller)
            feat_id = attrs.get("ID", "").strip()
            raw_parent = attrs.get("Parent", "").strip()
            parent_id = raw_parent.split(",")[0].strip() if raw_parent else ""

            if caller in {"transdecoder", "metaeuk"} and parent_id:
                key = (caller, seqid, strand_clean, parent_id)
                spliced_groups.setdefault(key, []).append((start, end, score, feat_id))
            else:
                raw_id = feat_id or f"{seqid}_{line_no}"
                single_records.append(
                    _ORFCandidate(
                        prodigal_id=raw_id,
                        parent_contig=seqid,
                        start=start,
                        end=end,
                        strand=strand_clean,
                        nt_length=end - start + 1,
                        caller=caller,
                        score=score,
                        exons=((start, end),),
                    )
                )

    for (caller, seqid, strand_clean, parent_id), exons in spliced_groups.items():
        exons_sorted = sorted(exons, key=lambda x: (x[0], x[1]))
        merged_spans: list[tuple[int, int]] = []
        for s, e, _sc, _fid in exons_sorted:
            if merged_spans and s <= merged_spans[-1][1]:
                prev_s, prev_e = merged_spans[-1]
                merged_spans[-1] = (prev_s, max(prev_e, e))
            else:
                merged_spans.append((s, e))

        nt_length = sum(e - s + 1 for s, e in merged_spans)
        span_start = merged_spans[0][0]
        span_end = merged_spans[-1][1]
        best_score = max(x[2] for x in exons_sorted)
        first_id = exons_sorted[0][3]
        raw_id = first_id if (len(exons_sorted) == 1 and first_id) else parent_id
        single_records.append(
            _ORFCandidate(
                prodigal_id=raw_id,
                parent_contig=seqid,
                start=span_start,
                end=span_end,
                strand=strand_clean,
                nt_length=nt_length,
                caller=caller,
                score=best_score,
                exons=tuple(merged_spans),
            )
        )

    return single_records


def _count_internal_stops(aa_seq: str) -> int:
    cleaned = aa_seq.strip().upper()
    if cleaned.endswith("*"):
        cleaned = cleaned[:-1]
    return cleaned.count("*")


def _parse_prodigal_faa(path: Path) -> list[_FaaRecord]:
    records: list[_FaaRecord] = []
    current_header: str | None = None
    seq_chunks: list[str] = []

    def _flush() -> None:
        if current_header is None:
            return
        parts = current_header.split(None, 1)
        header_id = parts[0]
        comment = parts[1].strip() if len(parts) > 1 else ""
        parent_guess = re.sub(r"_\d+$", "", header_id)

        start: int | None = None
        end: int | None = None
        strand: str | None = None
        attr_id: str | None = None

        if "#" in comment:
            hash_fields = [f.strip() for f in comment.split("#") if f.strip()]
            if len(hash_fields) >= 3:
                try:
                    start = int(hash_fields[0])
                    end = int(hash_fields[1])
                except ValueError:
                    start = None
                    end = None
                raw_strand = hash_fields[2]
                if raw_strand in {"1", "+"}:
                    strand = "+"
                elif raw_strand in {"-1", "-"}:
                    strand = "-"
            if len(hash_fields) >= 4:
                m = _PRODIGAL_ID_RE.search(hash_fields[3])
                if m:
                    attr_id = m.group(1).strip()

        aa_seq = "".join(seq_chunks)
        records.append(
            _FaaRecord(
                header_id=header_id,
                parent_contig_guess=parent_guess,
                start=start,
                end=end,
                strand=strand,
                attr_id=attr_id,
                internal_stop_count=_count_internal_stops(aa_seq),
            )
        )

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_no, raw_line in enumerate(fh, start=1):
            stripped = raw_line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                _flush()
                header_body = stripped[1:].strip()
                if not header_body:
                    raise SchemaValidationError(f"Empty FAA header in {path} at line {line_no}")
                current_header = header_body
                seq_chunks = []
            else:
                if current_header is None:
                    raise SchemaValidationError(
                        f"Malformed FAA in {path} at line {line_no}: sequence before '>' header"
                    )
                seq_chunks.append(stripped)
    _flush()
    return records


def _annotate_internal_stops(
    candidates: list[_ORFCandidate],
    faa_records: list[_FaaRecord],
) -> None:
    if not candidates or not faa_records:
        return

    by_coord: dict[tuple[str, int, int, str], int] = {}
    by_id_coord: dict[tuple[str, int, int, str], int] = {}
    by_attr_id: dict[str, int] = {}
    by_header_id: dict[str, int] = {}

    for rec in faa_records:
        if rec.start is not None and rec.end is not None and rec.strand is not None:
            by_coord[(rec.parent_contig_guess, rec.start, rec.end, rec.strand)] = (
                rec.internal_stop_count
            )
            if rec.attr_id:
                by_id_coord[(rec.attr_id, rec.start, rec.end, rec.strand)] = rec.internal_stop_count
        if rec.attr_id:
            by_attr_id[rec.attr_id] = rec.internal_stop_count
        by_header_id[rec.header_id] = rec.internal_stop_count

    for cand in candidates:
        coord_key = (cand.parent_contig, cand.start, cand.end, cand.strand)
        id_coord_key = (cand.prodigal_id, cand.start, cand.end, cand.strand)
        if coord_key in by_coord:
            cand.internal_stop_count = by_coord[coord_key]
        elif id_coord_key in by_id_coord:
            cand.internal_stop_count = by_id_coord[id_coord_key]
        elif cand.prodigal_id in by_attr_id:
            cand.internal_stop_count = by_attr_id[cand.prodigal_id]
        elif cand.prodigal_id in by_header_id:
            cand.internal_stop_count = by_header_id[cand.prodigal_id]


def _exons_overlap_bp(
    exons_a: tuple[tuple[int, int], ...],
    exons_b: tuple[tuple[int, int], ...],
) -> int:
    overlap = 0
    for sa, ea in exons_a:
        for sb, eb in exons_b:
            if ea < sb or eb < sa:
                continue
            overlap += min(ea, eb) - max(sa, sb) + 1
    return overlap


def _dedup_same_strand(
    candidates: list[_ORFCandidate],
    overlap_dedup_frac: float,
) -> list[_ORFCandidate]:
    partitions: dict[tuple[str, str], list[_ORFCandidate]] = {}
    for cand in candidates:
        partitions.setdefault((cand.parent_contig, cand.strand), []).append(cand)

    kept_all: list[_ORFCandidate] = []
    for part in partitions.values():
        part.sort(
            key=lambda c: (
                -_CALLER_PRIORITY.get(c.caller, 1),
                -c.score,
                -c.nt_length,
                c.start,
                c.end,
                c.prodigal_id,
            )
        )
        kept_part: list[_ORFCandidate] = []
        for cand in part:
            is_dup = False
            for existing in kept_part:
                ov_bp = _exons_overlap_bp(cand.exons, existing.exons)
                min_len = min(cand.nt_length, existing.nt_length)
                if min_len > 0 and (ov_bp / min_len) >= overlap_dedup_frac:
                    is_dup = True
                    break
            if not is_dup:
                kept_part.append(cand)
        kept_all.extend(kept_part)

    return kept_all


def run_build_orf_map(
    sample_id: str,
    contigs: Path | None = None,
    prodigal_gff: Path | None = None,
    pyrodigal_gff: Path | None = None,
    prodigal_faa: Path | None = None,
    transdecoder_gff: Path | None = None,
    metaeuk_gff: Path | None = None,
    min_aa_len: int = 30,
    overlap_dedup_frac: float = 0.50,
    out_parquet: Path | None = None,
    out_tsv: Path | None = None,
) -> pl.DataFrame:
    """Build 10-column orf_map.parquet with >= 50% same-strand CDS deduplication (M2)."""
    _ = sample_id
    if min_aa_len < 1:
        raise SchemaValidationError(f"min_aa_len must be >= 1, got {min_aa_len}")
    if not (0.0 < overlap_dedup_frac <= 1.0):
        raise SchemaValidationError(
            f"overlap_dedup_frac must be in (0.0, 1.0], got {overlap_dedup_frac}"
        )

    for input_path in (
        contigs,
        prodigal_gff,
        pyrodigal_gff,
        prodigal_faa,
        transdecoder_gff,
        metaeuk_gff,
    ):
        if input_path is not None and not input_path.exists():
            raise FileNotFoundError(f"Input file not found: {input_path}")

    contig_lengths = _read_contig_lengths(contigs) if contigs is not None else None

    candidates: list[_ORFCandidate] = []
    gff_sources: list[tuple[Path | None, str]] = [
        (prodigal_gff, "prodigal"),
        (pyrodigal_gff, "pyrodigal"),
        (transdecoder_gff, "transdecoder"),
        (metaeuk_gff, "metaeuk"),
    ]
    has_any_gff = any(p is not None for p, _ in gff_sources)
    for gff_path, caller_name in gff_sources:
        if gff_path is not None:
            candidates.extend(_parse_gff3(gff_path, caller_name))

    faa_records = _parse_prodigal_faa(prodigal_faa) if prodigal_faa is not None else []
    if has_any_gff:
        _annotate_internal_stops(candidates, faa_records)
    elif faa_records:
        for rec in faa_records:
            if (
                rec.start is None
                or rec.end is None
                or rec.strand is None
                or rec.start < 1
                or rec.end < rec.start
            ):
                raise SchemaValidationError(
                    f"Prodigal FAA header lacks valid '# start # end # strand' coordinates: {rec.header_id!r}"
                )
            candidates.append(
                _ORFCandidate(
                    prodigal_id=rec.attr_id or rec.header_id,
                    parent_contig=rec.parent_contig_guess,
                    start=rec.start,
                    end=rec.end,
                    strand=rec.strand,
                    nt_length=rec.end - rec.start + 1,
                    caller="prodigal",
                    score=0.0,
                    exons=((rec.start, rec.end),),
                    internal_stop_count=rec.internal_stop_count,
                )
            )

    if contig_lengths is not None:
        for cand in candidates:
            if cand.parent_contig not in contig_lengths:
                raise SchemaValidationError(
                    f"ORF parent_contig {cand.parent_contig!r} not found in contigs FASTA {contigs}"
                )
            contig_len = contig_lengths[cand.parent_contig]
            if cand.end > contig_len:
                raise SchemaValidationError(
                    f"ORF coordinate end={cand.end} exceeds contig {cand.parent_contig!r} "
                    f"length ({contig_len} bp) in {contigs}"
                )

    candidates = [cand for cand in candidates if cand.nt_length >= 3]
    deduped = _dedup_same_strand(candidates, overlap_dedup_frac)
    deduped.sort(key=lambda c: (c.parent_contig, c.start, c.end, c.strand, c.prodigal_id))

    contig_counters: dict[str, int] = {}
    rows: list[dict[str, Any]] = []
    for cand in deduped:
        orf_num = contig_counters.get(cand.parent_contig, 0) + 1
        contig_counters[cand.parent_contig] = orf_num
        aa_len_est = cand.nt_length // 3
        retained = aa_len_est >= min_aa_len
        rows.append(
            {
                "orf_id": f"{cand.parent_contig}_{orf_num}",
                "prodigal_id": cand.prodigal_id,
                "parent_contig": cand.parent_contig,
                "orf_number": orf_num,
                "start": cand.start,
                "end": cand.end,
                "strand": cand.strand,
                "nt_length": cand.nt_length,
                "aa_length_est": aa_len_est,
                "retained_for_diamond": retained,
                "caller": cand.caller,
                "score": float(cand.score),
                "has_internal_stop": cand.internal_stop_count > 0,
                "internal_stop_count": cand.internal_stop_count,
            }
        )

    df = (
        pl.DataFrame(rows, schema=ORF_MAP_FULL_SCHEMA)
        if rows
        else pl.DataFrame(schema=ORF_MAP_FULL_SCHEMA)
    )

    if out_parquet is not None:
        out_parquet.parent.mkdir(parents=True, exist_ok=True)
        df.write_parquet(out_parquet, compression="zstd", compression_level=6)

    if out_tsv is not None:
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        buf = io.StringIO()
        writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
        writer.writerow(ORF_MAP_FULL_COLS)
        for row in rows:
            writer.writerow(
                [
                    row["orf_id"],
                    row["prodigal_id"],
                    row["parent_contig"],
                    row["orf_number"],
                    row["start"],
                    row["end"],
                    row["strand"],
                    row["nt_length"],
                    row["aa_length_est"],
                    "yes" if row["retained_for_diamond"] else "no",
                    row["caller"],
                    row["score"],
                    "true" if row["has_internal_stop"] else "false",
                    row["internal_stop_count"],
                ]
            )
        if out_tsv.suffix.lower() == ".gz":
            out_tsv.write_bytes(gzip.compress(buf.getvalue().encode("utf-8"), mtime=0))
        else:
            out_tsv.write_text(buf.getvalue(), encoding="utf-8")

    return df


__all__ = ["ORF_MAP_FULL_COLS", "ORF_MAP_FULL_SCHEMA", "run_build_orf_map"]
