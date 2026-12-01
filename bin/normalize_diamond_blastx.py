#!/usr/bin/env python3
"""Normalize DIAMOND blastx -F 15 13-col output to AA coordinates, qstart<=qend, and <contig>_0 qseqid."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

DIAMOND_COLS = [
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalize DIAMOND blastx -F 15 output")
    parser.add_argument("--in", dest="in_tsv", required=True)
    parser.add_argument("--out", dest="out_tsv", required=True)
    args = parser.parse_args()

    in_path = Path(args.in_tsv)
    out_path = Path(args.out_tsv)

    if not in_path.exists() or in_path.stat().st_size == 0:
        out_path.write_text("\t".join(DIAMOND_COLS) + "\n", encoding="utf-8")
        return

    skipped_short = 0
    skipped_invalid = 0
    rejoined_rows = 0

    with (
        in_path.open("r", encoding="utf-8-sig", errors="replace") as in_fh,
        out_path.open("w", encoding="utf-8", newline="\n") as out_fh,
    ):
        out_fh.write("\t".join(DIAMOND_COLS) + "\n")
        for idx, raw_line in enumerate(in_fh):
            stripped = raw_line.rstrip("\r\n")
            if not stripped.strip():
                continue
            parts = stripped.split("\t")
            if idx == 0 and parts[0].strip() == "qseqid":
                continue
            if len(parts) < 13:
                skipped_short += 1
                continue

            if len(parts) > 13:
                extra = len(parts) - 13
                stitle_raw = " ".join(parts[3 : 4 + extra])
                tail = parts[4 + extra :]
                rejoined_rows += 1
            else:
                stitle_raw = parts[3]
                tail = parts[4:]

            stitle = stitle_raw.replace("\t", " ").replace("\r", " ").replace("\n", " ")
            qseqid = parts[0].strip()
            try:
                qlen_nt = int(parts[1])
                qs = int(tail[2])
                qe = int(tail[3])
            except ValueError:
                skipped_invalid += 1
                continue

            qlen_aa = max(1, qlen_nt // 3)
            nt_start = min(qs, qe)
            nt_end = max(qs, qe)
            qstart_aa = max(1, min(qlen_aa, (nt_start - 1) // 3 + 1))
            qend_aa = max(qstart_aa, min(qlen_aa, (nt_end - 1) // 3 + 1))
            norm_qseqid = f"{qseqid}_0"
            out_fh.write(
                "\t".join(
                    [
                        norm_qseqid,
                        str(qlen_aa),
                        parts[2],
                        stitle,
                        tail[0],
                        tail[1],
                        str(qstart_aa),
                        str(qend_aa),
                        tail[4],
                        tail[5],
                        tail[6],
                        tail[7],
                        tail[8],
                    ]
                )
                + "\n"
            )

    if skipped_short or skipped_invalid or rejoined_rows:
        print(
            f"[normalize_diamond_blastx] rejoined_stitle_rows={rejoined_rows} "
            f"skipped_short={skipped_short} skipped_invalid={skipped_invalid}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
