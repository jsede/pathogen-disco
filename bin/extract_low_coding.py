#!/usr/bin/env python3
"""Emit retained ORFs (orfs_aa.fa, optional orfs_nt.fna[.gz]) and low-coding/0-ORF contigs."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import re
from pathlib import Path
from typing import Any

_ID_ATTR_RE = re.compile(r"(?:^|;)ID=([^;]+)")


def _parse_fasta_stream(fh: io.TextIOBase | gzip.GzipFile | Any) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    header = ""
    seq_parts: list[str] = []
    for raw in fh:
        line = str(raw).strip()
        if not line:
            continue
        if line.startswith(">"):
            if header:
                rec_id = header.split()[0]
                records.append((rec_id, header, "".join(seq_parts)))
            header = line[1:].strip()
            seq_parts = []
        else:
            seq_parts.append(line)
    if header:
        rec_id = header.split()[0]
        records.append((rec_id, header, "".join(seq_parts)))
    return records


def _read_fasta_records(path: Path) -> list[tuple[str, str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return _parse_fasta_stream(fh)
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return _parse_fasta_stream(fh)


def _index_orf_fasta(
    path: Path,
    *,
    strip_stop: bool,
) -> tuple[dict[str, str], dict[tuple[str, int, int, str], str]]:
    by_id: dict[str, str] = {}
    by_coord: dict[tuple[str, int, int, str], str] = {}
    for rec_id, full_header, seq in _read_fasta_records(path):
        clean_seq = seq.rstrip("*") if strip_stop else seq
        by_id[rec_id] = clean_seq
        m = _ID_ATTR_RE.search(full_header)
        if m:
            by_id[m.group(1).strip()] = clean_seq
        parts = [p.strip() for p in full_header.split("#")]
        if len(parts) >= 4:
            try:
                st = int(parts[1])
                en = int(parts[2])
                strand = "+" if parts[3] in {"1", "+"} else "-"
                parent_guess = rec_id.rsplit("_", 1)[0] if "_" in rec_id else rec_id
                by_coord[(parent_guess, st, en, strand)] = clean_seq
            except ValueError:
                pass
    return by_id, by_coord


def _write_wrapped_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() == ".gz":
        with (
            path.open("wb") as raw_fh,
            gzip.GzipFile(fileobj=raw_fh, mode="wb", mtime=0) as gz_fh,
            io.TextIOWrapper(gz_fh, encoding="utf-8", newline="\n") as fh,
        ):
            for rec_id, seq in records:
                fh.write(f">{rec_id}\n")
                for pos in range(0, len(seq), 80):
                    fh.write(seq[pos : pos + 80] + "\n")
    else:
        with path.open("w", encoding="utf-8", newline="\n") as fh:
            for rec_id, seq in records:
                fh.write(f">{rec_id}\n")
                for pos in range(0, len(seq), 80):
                    fh.write(seq[pos : pos + 80] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract retained ORFs and low-coding contigs")
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--orf-map", required=True, help="orf_map.tsv[.gz] path")
    parser.add_argument("--faa", required=True, help="pyrodigal.faa[.gz] path")
    parser.add_argument(
        "--fna", default=None, help="Optional pyrodigal.fna[.gz] nucleotide ORF FASTA path"
    )
    parser.add_argument("--coding-frac-thresh", type=float, default=0.40)
    parser.add_argument("--out-orfs-aa", required=True)
    parser.add_argument(
        "--out-orfs-nt",
        default=None,
        help="Optional output FASTA (.fna or .fna.gz) for retained nucleotide ORFs",
    )
    parser.add_argument("--out-low-coding", required=True)
    args = parser.parse_args()

    if args.out_orfs_nt and not args.fna:
        parser.error("--out-orfs-nt requires --fna")

    contigs = _read_fasta_records(Path(args.contigs))
    faa_by_id, faa_by_coord = _index_orf_fasta(Path(args.faa), strip_stop=True)
    fna_by_id: dict[str, str] = {}
    fna_by_coord: dict[tuple[str, int, int, str], str] = {}
    if args.out_orfs_nt and args.fna:
        fna_by_id, fna_by_coord = _index_orf_fasta(Path(args.fna), strip_stop=False)

    coding_intervals: dict[str, list[tuple[int, int]]] = {}
    retained_orfs: list[tuple[str, str]] = []
    retained_orfs_nt: list[tuple[str, str]] = []

    orf_map_path = Path(args.orf_map)
    if orf_map_path.exists() and orf_map_path.stat().st_size > 0:
        if orf_map_path.suffix.lower() == ".gz":
            with gzip.open(orf_map_path, "rt", encoding="utf-8", newline="") as fh:
                orf_rows = list(csv.DictReader(fh, delimiter="\t"))
        else:
            with orf_map_path.open("r", encoding="utf-8", newline="") as fh:
                orf_rows = list(csv.DictReader(fh, delimiter="\t"))
        for row in orf_rows:
            orf_id = (row.get("orf_id") or "").strip()
            prodigal_id = (row.get("prodigal_id") or "").strip()
            parent_contig = (row.get("parent_contig") or "").strip()
            start = int(row.get("start") or 0)
            end = int(row.get("end") or 0)
            strand = (row.get("strand") or "+").strip()
            retained_raw = (row.get("retained_for_diamond") or "").strip().lower()
            retained = retained_raw in {"yes", "true", "1"}

            if parent_contig and start > 0 and end >= start:
                coding_intervals.setdefault(parent_contig, []).append((start, end))

            if retained and orf_id:
                aa_seq = (
                    faa_by_id.get(prodigal_id)
                    or faa_by_id.get(orf_id)
                    or faa_by_coord.get((parent_contig, start, end, strand))
                )
                if aa_seq:
                    retained_orfs.append((orf_id, aa_seq))
                    if args.out_orfs_nt:
                        nt_seq = (
                            fna_by_id.get(prodigal_id)
                            or fna_by_id.get(orf_id)
                            or fna_by_coord.get((parent_contig, start, end, strand))
                        )
                        if nt_seq:
                            retained_orfs_nt.append((orf_id, nt_seq))

    _write_wrapped_fasta(Path(args.out_orfs_aa), retained_orfs)
    if args.out_orfs_nt:
        _write_wrapped_fasta(Path(args.out_orfs_nt), retained_orfs_nt)

    low_coding_contigs: list[tuple[str, str]] = []
    for cid, _hdr, nt_seq in contigs:
        clen = len(nt_seq)
        if clen <= 0:
            continue
        ivs = sorted(coding_intervals.get(cid, []))
        if not ivs:
            low_coding_contigs.append((cid, nt_seq))
            continue
        merged_bp = 0
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                merged_bp += cur_e - cur_s + 1
                cur_s, cur_e = s, e
        merged_bp += cur_e - cur_s + 1
        if (merged_bp / float(clen)) < args.coding_frac_thresh:
            low_coding_contigs.append((cid, nt_seq))

    _write_wrapped_fasta(Path(args.out_low_coding), low_coding_contigs)


if __name__ == "__main__":
    main()
