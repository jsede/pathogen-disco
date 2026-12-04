#!/usr/bin/env python3
"""Filter name-collated host BAM by CIGAR aligned fraction and edit distance (NM) rate."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_PILEUP_HEADER = (
    "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\t"
    "Plus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev\n"
)
_COMPACT_THRESHOLD = 200_000


def _parse_cigar_with_intervals(
    cigar: str, pos0: int, seq_len: int
) -> tuple[int, int, list[tuple[int, int]]]:
    """Return (aligned_bp, spliced_n, ref_intervals) for M/=/X operations."""
    if cigar == "*" or seq_len <= 0:
        return 0, seq_len, []
    # Fast path for common ungapped alignments (e.g. "150M")
    if cigar[-1] == "M" and cigar[:-1].isdigit():
        length = int(cigar[:-1])
        intervals = [(pos0, pos0 + length)] if pos0 >= 0 and length > 0 else []
        return length, 0, intervals

    aligned_bases = 0
    spliced_n = 0
    intervals: list[tuple[int, int]] = []
    cursor = pos0
    cur_start: int | None = None
    cur_end: int = pos0
    track_coords = pos0 >= 0

    for match in _CIGAR_RE.finditer(cigar):
        count = int(match.group(1))
        op = match.group(2)
        if op in {"M", "=", "X"}:
            aligned_bases += count
            if track_coords and count > 0:
                if cur_start is None:
                    cur_start = cursor
                    cur_end = cursor + count
                elif cursor == cur_end:
                    cur_end += count
                else:
                    intervals.append((cur_start, cur_end))
                    cur_start = cursor
                    cur_end = cursor + count
                cursor += count
        elif op == "N":
            spliced_n += count
            if track_coords:
                if cur_start is not None:
                    intervals.append((cur_start, cur_end))
                    cur_start = None
                cursor += count
        elif op == "D" and track_coords:
            if cur_start is not None:
                intervals.append((cur_start, cur_end))
                cur_start = None
            cursor += count

    if track_coords and cur_start is not None:
        intervals.append((cur_start, cur_end))
    return aligned_bases, spliced_n, intervals


def _merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if len(intervals) <= 1:
        return intervals
    intervals.sort()
    merged: list[tuple[int, int]] = []
    cur_s, cur_e = intervals[0]
    for s, e in intervals[1:]:
        if s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            merged.append((cur_s, cur_e))
            cur_s, cur_e = s, e
    merged.append((cur_s, cur_e))
    return merged


def _extract_nm(tags: list[str]) -> int | None:
    for tag in tags:
        if tag.startswith("NM:i:"):
            try:
                return int(tag[5:])
            except ValueError:
                return None
    return None


def _passes_host_filter(
    flag: int,
    seq_len: int,
    aligned_bp: int,
    spliced_n: int,
    tags: list[str],
    min_aligned_frac: float,
    max_nm_rate: float,
    allow_spliced: bool,
) -> bool:
    if flag & 0x4:
        return False
    if seq_len <= 0:
        return False
    if allow_spliced and spliced_n > 0:
        min_frac = max(0.50, min_aligned_frac - 0.10)
    else:
        min_frac = min_aligned_frac
    aligned_frac = aligned_bp / float(seq_len)
    if aligned_frac < min_frac:
        return False
    nm = _extract_nm(tags)
    return not (nm is not None and aligned_bp > 0 and (nm / float(aligned_bp)) > max_nm_rate)


def _is_host_aligned(
    flag: int,
    cigar: str,
    seq: str,
    tags: list[str],
    min_aligned_frac: float,
    max_nm_rate: float,
    allow_spliced: bool,
) -> bool:
    if flag & 0x4:
        return False
    seq_len = len(seq) if seq != "*" else 0
    if seq_len <= 0:
        return False
    aligned_bp, spliced_n, _ = _parse_cigar_with_intervals(cigar, -1, seq_len)
    return _passes_host_filter(
        flag, seq_len, aligned_bp, spliced_n, tags, min_aligned_frac, max_nm_rate, allow_spliced
    )


def _write_pileup_tsv(
    out_path: str,
    sq_order: list[str],
    sq_lengths: dict[str, int],
    plus_reads: dict[str, int],
    minus_reads: dict[str, int],
    aligned_bases_sum: dict[str, int],
    gc_bases: dict[str, int],
    acgt_bases: dict[str, int],
    intervals_by_ref: dict[str, list[tuple[int, int]]],
) -> None:
    seen = set(sq_order)
    extra_refs = [
        r
        for r in sorted(set(plus_reads) | set(minus_reads) | set(intervals_by_ref))
        if r not in seen
    ]
    all_refs = sq_order + extra_refs

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        fh.write(_PILEUP_HEADER)
        for rname in all_refs:
            ref_len = sq_lengths.get(rname, 0)
            p_cnt = plus_reads.get(rname, 0)
            m_cnt = minus_reads.get(rname, 0)
            aln_sum = aligned_bases_sum.get(rname, 0)
            ivs = intervals_by_ref.get(rname)
            if ivs:
                merged = _merge_intervals(ivs)
                covered_bases = sum(e - s for s, e in merged)
            else:
                covered_bases = 0
            avg_fold = (aln_sum / float(ref_len)) if ref_len > 0 else 0.0
            covered_pct = (covered_bases / float(ref_len) * 100.0) if ref_len > 0 else 0.0
            acgt = acgt_bases.get(rname, 0)
            read_gc = (gc_bases.get(rname, 0) / float(acgt)) if acgt > 0 else 0.0
            fh.write(
                f"{rname}\t{avg_fold:.4f}\t{ref_len}\t0.0000\t"
                f"{covered_pct:.4f}\t{covered_bases}\t{p_cnt}\t{m_cnt}\t"
                f"{read_gc:.4f}\t0\t0.00\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser(description="Filter collated host SAM/BAM alignments")
    parser.add_argument("--in-bam", required=True)
    parser.add_argument("--mode", choices=["rna", "dna"], required=True)
    parser.add_argument("--out-host-bam", default=None)
    parser.add_argument("--out-nonhost-bam", required=True)
    parser.add_argument("--out-pileup", default=None)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    min_frac = 0.65 if args.mode == "rna" else 0.70
    max_nm_rate = 0.08
    allow_spliced = args.mode == "rna"
    want_pileup = bool(args.out_pileup)

    in_proc = subprocess.Popen(
        ["samtools", "view", "-h", "-@", str(args.threads), args.in_bam],
        stdout=subprocess.PIPE,
        text=True,
    )
    host_proc: subprocess.Popen[str] | None = None
    if args.out_host_bam:
        host_proc = subprocess.Popen(
            ["samtools", "view", "-bS", "-@", str(args.threads), "-o", args.out_host_bam, "-"],
            stdin=subprocess.PIPE,
            text=True,
        )
    nonhost_proc = subprocess.Popen(
        ["samtools", "view", "-bS", "-@", str(args.threads), "-o", args.out_nonhost_bam, "-"],
        stdin=subprocess.PIPE,
        text=True,
    )

    assert in_proc.stdout is not None
    if host_proc is not None:
        assert host_proc.stdin is not None
    assert nonhost_proc.stdin is not None

    sq_order: list[str] = []
    sq_lengths: dict[str, int] = {}
    plus_reads: dict[str, int] = {}
    minus_reads: dict[str, int] = {}
    aligned_bases_sum: dict[str, int] = {}
    gc_bases: dict[str, int] = {}
    acgt_bases: dict[str, int] = {}
    intervals_by_ref: dict[str, list[tuple[int, int]]] = {}
    compact_thresholds: dict[str, int] = {}

    try:
        for line in in_proc.stdout:
            if line.startswith("@"):
                if host_proc is not None and host_proc.stdin is not None:
                    host_proc.stdin.write(line)
                nonhost_proc.stdin.write(line)
                if want_pileup and line.startswith("@SQ\t"):
                    sn: str | None = None
                    ln_val: int | None = None
                    for tok in line.rstrip("\r\n").split("\t")[1:]:
                        if tok.startswith("SN:"):
                            sn = tok[3:]
                        elif tok.startswith("LN:"):
                            try:
                                ln_val = int(tok[3:])
                            except ValueError:
                                ln_val = None
                    if sn is not None and ln_val is not None:
                        if sn not in sq_lengths:
                            sq_order.append(sn)
                        sq_lengths[sn] = ln_val
                continue

            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            rname = fields[2]
            pos0 = int(fields[3]) - 1 if want_pileup else -1
            cigar = fields[5]
            seq = fields[9]
            tags = fields[11:]

            if flag & 0x4:
                nonhost_proc.stdin.write(line)
                continue
            seq_len = len(seq) if seq != "*" else 0
            if seq_len <= 0:
                nonhost_proc.stdin.write(line)
                continue

            aligned_bp, spliced_n, ivs = _parse_cigar_with_intervals(cigar, pos0, seq_len)
            if _passes_host_filter(
                flag, seq_len, aligned_bp, spliced_n, tags, min_frac, max_nm_rate, allow_spliced
            ):
                if host_proc is not None and host_proc.stdin is not None:
                    host_proc.stdin.write(line)
                if want_pileup and rname != "*":
                    if flag & 0x10:
                        minus_reads[rname] = minus_reads.get(rname, 0) + 1
                    else:
                        plus_reads[rname] = plus_reads.get(rname, 0) + 1
                    aligned_bases_sum[rname] = aligned_bases_sum.get(rname, 0) + aligned_bp
                    gc_bases[rname] = (
                        gc_bases.get(rname, 0)
                        + seq.count("G")
                        + seq.count("C")
                        + seq.count("g")
                        + seq.count("c")
                    )
                    acgt_bases[rname] = (
                        acgt_bases.get(rname, 0)
                        + seq.count("A")
                        + seq.count("C")
                        + seq.count("G")
                        + seq.count("T")
                        + seq.count("a")
                        + seq.count("c")
                        + seq.count("g")
                        + seq.count("t")
                    )
                    ref_len = sq_lengths.get(rname, 0)
                    if ivs:
                        ref_ivs = intervals_by_ref.setdefault(rname, [])
                        for s, e in ivs:
                            if ref_len > 0:
                                s_c = max(s, 0)
                                e_c = min(e, ref_len)
                                if e_c > s_c:
                                    ref_ivs.append((s_c, e_c))
                            elif e > s:
                                ref_ivs.append((s, e))
                        if len(ref_ivs) >= compact_thresholds.get(rname, _COMPACT_THRESHOLD):
                            merged = _merge_intervals(ref_ivs)
                            intervals_by_ref[rname] = merged
                            compact_thresholds[rname] = len(merged) + max(
                                _COMPACT_THRESHOLD, len(merged)
                            )
            else:
                nonhost_proc.stdin.write(line)
    finally:
        in_proc.stdout.close()
        if host_proc is not None and host_proc.stdin is not None:
            host_proc.stdin.close()
        nonhost_proc.stdin.close()

    rc_in = in_proc.wait()
    rc_host = host_proc.wait() if host_proc is not None else 0
    rc_nonhost = nonhost_proc.wait()
    if rc_in != 0 or rc_host != 0 or rc_nonhost != 0:
        sys.exit(1)

    if args.out_pileup:
        _write_pileup_tsv(
            args.out_pileup,
            sq_order,
            sq_lengths,
            plus_reads,
            minus_reads,
            aligned_bases_sum,
            gc_bases,
            acgt_bases,
            intervals_by_ref,
        )


if __name__ == "__main__":
    main()
