#!/usr/bin/env python3
"""Compute ABUNDANCE_COLS and PER_BASE_COVERAGE_COLS TSVs with tpm_nonhost=0.0 in DNA mode."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from pathlib import Path

ABUNDANCE_HEADER = [
    "contig_id",
    "contig_len_bp",
    "mapped_reads",
    "rpm_total_reads",
    "tpm_nonhost",
    "mean_depth",
    "median_depth",
    "coverage_breadth_pct",
]

PER_BASE_COV_HEADER = [
    "contig_id",
    "start",
    "end",
    "median_depth",
    "spanning_pairs",
]


def _read_contig_lengths(path: Path) -> list[tuple[str, int]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    out: list[tuple[str, int]] = []
    cid: str | None = None
    clen = 0
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cid is not None and clen > 0:
                    out.append((cid, clen))
                cid = s[1:].split()[0]
                clen = 0
            else:
                clen += len(s)
        if cid is not None and clen > 0:
            out.append((cid, clen))
    return out


def _safe_float(raw: str | None) -> float:
    if raw is None:
        return 0.0
    s = raw.strip()
    if not s:
        return 0.0
    try:
        val = float(s)
    except ValueError:
        return 0.0
    if not math.isfinite(val):
        return 0.0
    return val


def _read_salmon_tpm(path: Path) -> dict[str, tuple[float, float]]:
    if not path.exists() or path.stat().st_size == 0:
        return {}
    res: dict[str, tuple[float, float]] = {}
    with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = (row.get("Name") or "").strip()
            if not name:
                continue
            tpm = _safe_float(row.get("TPM"))
            num_reads = _safe_float(row.get("NumReads"))
            res[name] = (tpm, num_reads)
    return res


def _read_idxstats(path: Path) -> dict[str, int]:
    if not path.exists() or path.stat().st_size == 0:
        return {}
    counts: dict[str, int] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 3 and parts[0] != "*":
                counts[parts[0]] = int(parts[2])
    return counts


def _median_from_counts(depth_counts: dict[int, int], total: int) -> float:
    if total <= 0:
        return 0.0
    if total % 2 == 1:
        target1 = target2 = total // 2
    else:
        target1 = total // 2 - 1
        target2 = total // 2
    val1: int | None = None
    val2: int | None = None
    cumulative = 0
    for depth_val, count in sorted(depth_counts.items()):
        cumulative += count
        if val1 is None and cumulative > target1:
            val1 = depth_val
        if val2 is None and cumulative > target2:
            val2 = depth_val
            break
    if val1 is None or val2 is None:
        return 0.0
    return (val1 + val2) / 2.0


def _stream_depth_and_write_coverage(
    path: Path,
    cov_writer: csv.writer,
    win: int = 100,
) -> dict[str, tuple[float, float, float]]:
    if not path.exists() or path.stat().st_size == 0:
        return {}

    depth_stats: dict[str, tuple[float, float, float]] = {}
    finalized: set[str] = set()
    cur_cid: str | None = None
    n_bases = 0
    sum_depth = 0
    covered = 0
    depth_counts: dict[int, int] = {}
    win_buf: list[int] = []
    win_start = 1

    def flush_contig() -> None:
        if cur_cid is None or n_bases == 0:
            return
        if win_buf:
            w_med = float(statistics.median(win_buf))
            cov_writer.writerow(
                [
                    cur_cid,
                    win_start,
                    win_start + len(win_buf) - 1,
                    round(w_med, 4),
                    int(round(w_med / 2.0)),
                ]
            )
        mean_d = sum_depth / float(n_bases)
        med_d = _median_from_counts(depth_counts, n_bases)
        breadth = (covered / float(n_bases)) * 100.0
        depth_stats[cur_cid] = (mean_d, med_d, breadth)
        finalized.add(cur_cid)

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            stripped = raw_line.rstrip("\r\n")
            if not stripped:
                continue
            parts = stripped.split("\t")
            if len(parts) < 3 or not parts[0]:
                continue
            cid = parts[0]
            d = int(parts[2])
            if cid != cur_cid:
                if cid in finalized:
                    raise ValueError(f"depth.tsv is not grouped by contig for '{cid}'")
                flush_contig()
                cur_cid = cid
                n_bases = 0
                sum_depth = 0
                covered = 0
                depth_counts = {}
                win_buf = []
                win_start = 1

            n_bases += 1
            sum_depth += d
            if d > 0:
                covered += 1
            depth_counts[d] = depth_counts.get(d, 0) + 1
            win_buf.append(d)
            if len(win_buf) == win:
                w_med = float(statistics.median(win_buf))
                cov_writer.writerow(
                    [
                        cur_cid,
                        win_start,
                        win_start + win - 1,
                        round(w_med, 4),
                        int(round(w_med / 2.0)),
                    ]
                )
                win_start += win
                win_buf.clear()

    flush_contig()
    return depth_stats


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute abundance and per-base coverage TSVs")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--input-type", choices=["rna", "dna"], required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--raw-read-pairs", type=int, default=1000)
    parser.add_argument("--idxstats", default="")
    parser.add_argument("--depth", default="")
    parser.add_argument("--salmon-quant", default="")
    parser.add_argument("--stub", action="store_true")
    parser.add_argument("--out-abundance", required=True)
    parser.add_argument("--out-coverage", required=True)
    args = parser.parse_args()

    contigs = _read_contig_lengths(Path(args.contigs))
    total_reads = max(1, args.raw_read_pairs * 2)

    abundance_rows: list[list[object]] = []

    with Path(args.out_coverage).open("w", encoding="utf-8", newline="") as cov_fh:
        cov_writer = csv.writer(cov_fh, delimiter="\t", lineterminator="\n")
        cov_writer.writerow(PER_BASE_COV_HEADER)

        if args.stub:
            for idx, (cid, clen) in enumerate(contigs, start=1):
                mapped = max(20, 120 // idx)
                rpm = round((mapped / float(total_reads)) * 1_000_000.0, 4)
                tpm = 0.0 if args.input_type == "dna" else round(10000.0 / idx, 4)
                mean_d = round((mapped * 150.0) / float(clen), 4)
                med_d = round(mean_d * 0.95, 4)
                breadth = 98.5 if idx == 1 else 92.0
                abundance_rows.append([cid, clen, mapped, rpm, tpm, mean_d, med_d, breadth])

                win_size = min(200, clen)
                pos = 1
                while pos <= clen:
                    end = min(clen, pos + win_size - 1)
                    cov_writer.writerow([cid, pos, end, med_d, max(1, mapped // 10)])
                    pos = end + 1
        else:
            idx_map = _read_idxstats(Path(args.idxstats)) if args.idxstats else {}
            depth_stats = (
                _stream_depth_and_write_coverage(Path(args.depth), cov_writer, win=100)
                if args.depth
                else {}
            )
            salmon_map = (
                _read_salmon_tpm(Path(args.salmon_quant))
                if args.input_type == "rna" and args.salmon_quant
                else {}
            )

            for cid, clen in contigs:
                mapped = idx_map.get(cid, 0)
                if mapped == 0 and cid in salmon_map:
                    num_reads = salmon_map[cid][1]
                    mapped = max(0, int(round(num_reads))) if math.isfinite(num_reads) else 0
                rpm = (mapped / float(total_reads)) * 1_000_000.0
                if args.input_type == "dna":
                    tpm = 0.0
                else:
                    tpm = salmon_map.get(cid, (0.0, 0.0))[0]
                    if not math.isfinite(tpm) or tpm < 0.0:
                        tpm = 0.0

                mean_d, med_d, breadth = depth_stats.get(cid, (0.0, 0.0, 0.0))

                abundance_rows.append(
                    [
                        cid,
                        clen,
                        mapped,
                        round(rpm, 6),
                        round(tpm, 6),
                        round(mean_d, 6),
                        round(med_d, 6),
                        round(breadth, 4),
                    ]
                )

                if cid not in depth_stats:
                    cov_writer.writerow([cid, 1, clen, 0.0, 0])

    with Path(args.out_abundance).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(ABUNDANCE_HEADER)
        writer.writerows(abundance_rows)


if __name__ == "__main__":
    main()
