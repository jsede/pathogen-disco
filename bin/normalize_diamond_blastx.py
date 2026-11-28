#!/usr/bin/env python3
"""Normalize DIAMOND blastx -F 15 13-col output to AA coordinates, qstart<=qend, and <contig>_0 qseqid."""

from __future__ import annotations

import argparse
import csv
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

    norm_rows: list[list[object]] = []
    with in_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for idx, row in enumerate(reader):
            if not row:
                continue
            if idx == 0 and row[0].strip() == "qseqid":
                continue
            if len(row) < 13:
                continue
            qseqid = row[0].strip()
            qlen_nt = int(row[1])
            qlen_aa = max(1, qlen_nt // 3)
            qs = int(row[6])
            qe = int(row[7])
            nt_start = min(qs, qe)
            nt_end = max(qs, qe)
            qstart_aa = max(1, min(qlen_aa, (nt_start - 1) // 3 + 1))
            qend_aa = max(qstart_aa, min(qlen_aa, (nt_end - 1) // 3 + 1))
            norm_qseqid = f"{qseqid}_0"
            norm_rows.append(
                [
                    norm_qseqid,
                    qlen_aa,
                    row[2],
                    row[3],
                    row[4],
                    row[5],
                    qstart_aa,
                    qend_aa,
                    row[8],
                    row[9],
                    row[10],
                    row[11],
                    row[12],
                ]
            )

    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(DIAMOND_COLS)
        writer.writerows(norm_rows)


if __name__ == "__main__":
    main()
