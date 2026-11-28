#!/usr/bin/env python3
"""Filter contigs by minimum length, sort deterministically by (-len, sha256(seq)), and rename."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path


def _read_fasta(path: Path) -> list[str]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    seqs: list[str] = []
    buf: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if buf:
                    seqs.append("".join(buf).upper())
                    buf = []
            else:
                buf.append(line)
        if buf:
            seqs.append("".join(buf).upper())
    return seqs


def main() -> None:
    parser = argparse.ArgumentParser(description="Canonicalize assembled contigs")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--min-len", type=int, required=True)
    parser.add_argument("--in-fasta", required=True)
    parser.add_argument("--out-fasta", required=True)
    parser.add_argument("--out-count", required=True)
    args = parser.parse_args()

    raw_seqs = _read_fasta(Path(args.in_fasta))
    kept = [s for s in raw_seqs if len(s) >= args.min_len]
    kept.sort(key=lambda s: (-len(s), hashlib.sha256(s.encode("ascii", errors="replace")).hexdigest()))

    out_fa = Path(args.out_fasta)
    out_cnt = Path(args.out_count)

    if not kept:
        out_fa.write_text("", encoding="utf-8")
        out_cnt.write_text("0\n", encoding="utf-8")
        return

    with out_fa.open("w", encoding="utf-8") as fh:
        for idx, seq in enumerate(kept, start=1):
            fh.write(f">{args.sample_id}__contig_{idx}\n")
            for pos in range(0, len(seq), 80):
                fh.write(seq[pos : pos + 80] + "\n")

    out_cnt.write_text(f"{len(kept)}\n", encoding="utf-8")


if __name__ == "__main__":
    main()
