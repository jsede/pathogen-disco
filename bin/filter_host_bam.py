#!/usr/bin/env python3
"""Filter name-collated host BAM by CIGAR aligned fraction and edit distance (NM) rate."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path
from typing import Optional

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _cigar_stats(cigar: str, seq_len: int) -> tuple[int, int]:
    if cigar == "*" or seq_len <= 0:
        return 0, seq_len
    aligned_bases = 0
    spliced_n = 0
    for count_s, op in _CIGAR_RE.findall(cigar):
        count = int(count_s)
        if op in {"M", "=", "X"}:
            aligned_bases += count
        elif op == "N":
            spliced_n += count
    return aligned_bases, spliced_n


def _extract_nm(tags: list[str]) -> Optional[int]:
    for tag in tags:
        if tag.startswith("NM:i:"):
            try:
                return int(tag[5:])
            except ValueError:
                return None
    return None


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
    aligned_bp, spliced_n = _cigar_stats(cigar, seq_len)
    if allow_spliced and spliced_n > 0:
        min_frac = max(0.50, min_aligned_frac - 0.10)
    else:
        min_frac = min_aligned_frac
    aligned_frac = aligned_bp / float(seq_len)
    if aligned_frac < min_frac:
        return False
    nm = _extract_nm(tags)
    if nm is not None and aligned_bp > 0:
        if (nm / float(aligned_bp)) > max_nm_rate:
            return False
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description="Filter collated host SAM/BAM alignments")
    parser.add_argument("--in-bam", required=True)
    parser.add_argument("--mode", choices=["rna", "dna"], required=True)
    parser.add_argument("--out-host-bam", required=True)
    parser.add_argument("--out-nonhost-bam", required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    min_frac = 0.65 if args.mode == "rna" else 0.70
    max_nm_rate = 0.08
    allow_spliced = args.mode == "rna"

    in_proc = subprocess.Popen(
        ["samtools", "view", "-h", "-@", str(args.threads), args.in_bam],
        stdout=subprocess.PIPE,
        text=True,
    )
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
    assert host_proc.stdin is not None
    assert nonhost_proc.stdin is not None

    try:
        for line in in_proc.stdout:
            if line.startswith("@"):
                host_proc.stdin.write(line)
                nonhost_proc.stdin.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            cigar = fields[5]
            seq = fields[9]
            tags = fields[11:]
            if _is_host_aligned(flag, cigar, seq, tags, min_frac, max_nm_rate, allow_spliced):
                host_proc.stdin.write(line)
            else:
                nonhost_proc.stdin.write(line)
    finally:
        in_proc.stdout.close()
        host_proc.stdin.close()
        nonhost_proc.stdin.close()

    rc_in = in_proc.wait()
    rc_host = host_proc.wait()
    rc_nonhost = nonhost_proc.wait()
    if rc_in != 0 or rc_host != 0 or rc_nonhost != 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
