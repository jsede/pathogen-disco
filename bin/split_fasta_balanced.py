#!/usr/bin/env python3
"""Deterministic total-bp-balanced LPT FASTA splitter for adaptive scatter-gather."""

from __future__ import annotations

import argparse
import hashlib
import heapq
import math
import sys
from pathlib import Path

_FASTA_SUFFIXES: tuple[str, ...] = (".fasta", ".fa", ".faa", ".fna")


def _strip_fasta_suffixes(name: str) -> str:
    cleaned = Path(name).name.strip()
    changed = True
    while changed and cleaned:
        changed = False
        lower = cleaned.lower()
        for suffix in _FASTA_SUFFIXES:
            if lower.endswith(suffix):
                cleaned = cleaned[: -len(suffix)]
                changed = True
                break
    return cleaned or "chunk"


def _normalize_ext(raw_ext: str) -> str:
    stripped = raw_ext.strip()
    if not stripped:
        raise ValueError("--ext cannot be empty")
    ext = stripped if stripped.startswith(".") else f".{stripped}"
    if len(ext) <= 1 or "/" in ext or "\\" in ext or ext == "..":
        raise ValueError(f"Invalid --ext value: {raw_ext!r}")
    return ext


def _read_fasta_records(path: Path) -> list[tuple[str, list[str], int, str, int]]:
    if not path.exists() or path.stat().st_size == 0:
        return []

    records: list[tuple[str, list[str], int, str, int]] = []
    header: str | None = None
    seq_lines: list[str] = []

    def _flush(orig_idx: int) -> None:
        if header is None:
            return
        seq_upper = "".join(line.strip() for line in seq_lines).upper()
        seq_len = len(seq_upper)
        seq_sha = hashlib.sha256(seq_upper.encode("ascii", errors="replace")).hexdigest()
        records.append((header, list(seq_lines), seq_len, seq_sha, orig_idx))

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(">"):
                if header is not None:
                    _flush(len(records))
                header = line
                seq_lines = []
            elif header is not None:
                seq_lines.append(line)
        if header is not None:
            _flush(len(records))

    return records


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Split a FASTA file into deterministic bp-balanced LPT chunks."
    )
    parser.add_argument("--in-fasta", required=True, help="Input FASTA file path")
    parser.add_argument("--out-dir", required=True, help="Output directory for FASTA chunks")
    parser.add_argument("--prefix", default=None, help="Optional output filename prefix")
    parser.add_argument("--ext", default=".fa", help="Output chunk extension (default: .fa)")
    parser.add_argument(
        "--target-bp", type=int, default=None, help="Target total bases/residues per chunk (> 0)"
    )
    parser.add_argument(
        "--target-records", type=int, default=None, help="Target sequence records per chunk (> 0)"
    )
    parser.add_argument(
        "--min-chunks", type=int, default=1, help="Minimum chunks for non-empty input"
    )
    parser.add_argument("--max-chunks", type=int, default=12, help="Maximum chunks")
    args = parser.parse_args(argv)

    if args.target_bp is None and args.target_records is None:
        parser.error("At least one of --target-bp or --target-records is required.")
    if args.target_bp is not None and args.target_bp <= 0:
        parser.error("--target-bp must be > 0.")
    if args.target_records is not None and args.target_records <= 0:
        parser.error("--target-records must be > 0.")
    if args.min_chunks < 1:
        parser.error("--min-chunks must be >= 1.")
    if args.max_chunks < args.min_chunks:
        parser.error("--max-chunks must be >= --min-chunks.")

    try:
        args.ext = _normalize_ext(args.ext)
    except ValueError as exc:
        parser.error(str(exc))

    return args


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    in_fasta = Path(args.in_fasta)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = _read_fasta_records(in_fasta)
    if not records:
        empty_path = out_dir / f"empty.part_001{args.ext}"
        empty_path.write_bytes(b"")
        return 0

    raw_prefix = args.prefix if args.prefix is not None else in_fasta.name
    clean_prefix = _strip_fasta_suffixes(raw_prefix)

    n_records = len(records)
    total_bp = sum(rec[2] for rec in records)
    k_bp = math.ceil(total_bp / args.target_bp) if args.target_bp is not None else 1
    k_rec = math.ceil(n_records / args.target_records) if args.target_records is not None else 1
    k_raw = max(1, k_bp, k_rec)
    k = min(n_records, max(args.min_chunks, min(args.max_chunks, k_raw)))

    # Deterministic LPT sorting: longest sequence first, then sha256, header, original index.
    sorted_records = sorted(
        records,
        key=lambda rec: (-rec[2], rec[3], rec[0], rec[4]),
    )

    bins: list[list[tuple[str, list[str], int, str, int]]] = [[] for _ in range(k)]
    heap: list[tuple[int, int, int]] = [(0, 0, bin_idx) for bin_idx in range(k)]
    heapq.heapify(heap)

    for rec in sorted_records:
        bin_total_bp, bin_count, bin_idx = heapq.heappop(heap)
        bins[bin_idx].append(rec)
        heapq.heappush(heap, (bin_total_bp + rec[2], bin_count + 1, bin_idx))

    width = max(3, len(str(k)))
    for bin_idx, bucket in enumerate(bins, start=1):
        out_path = out_dir / f"{clean_prefix}.part_{bin_idx:0{width}d}{args.ext}"
        with out_path.open("w", encoding="utf-8", newline="\n") as handle:
            for hdr, seq_lines, _seq_len, _seq_sha, _orig_idx in bucket:
                handle.write(f"{hdr}\n")
                for seq_line in seq_lines:
                    handle.write(f"{seq_line}\n")

    return 0


if __name__ == "__main__":
    sys.exit(main())
