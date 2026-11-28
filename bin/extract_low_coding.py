#!/usr/bin/env python3
"""Emit retained ORFs (orfs_aa.fa) and low-coding/0-ORF contigs (low_coding_contigs.fa)."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

_ID_ATTR_RE = re.compile(r"(?:^|;)ID=([^;]+)")


def _read_fasta_records(path: Path) -> list[tuple[str, str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    records: list[tuple[str, str, str]] = []
    header = ""
    seq_parts: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract retained ORFs and low-coding contigs")
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--orf-map", required=True, help="orf_map.tsv path")
    parser.add_argument("--faa", required=True, help="pyrodigal.faa path")
    parser.add_argument("--coding-frac-thresh", type=float, default=0.40)
    parser.add_argument("--out-orfs-aa", required=True)
    parser.add_argument("--out-low-coding", required=True)
    args = parser.parse_args()

    contigs = _read_fasta_records(Path(args.contigs))
    faa_records = _read_fasta_records(Path(args.faa))

    # Index FAA records by header ID, ID= attribute, and (parent_contig, start, end, strand)
    faa_by_id: dict[str, str] = {}
    faa_by_coord: dict[tuple[str, int, int, str], str] = {}
    for rec_id, full_header, seq in faa_records:
        clean_seq = seq.rstrip("*")
        faa_by_id[rec_id] = clean_seq
        m = _ID_ATTR_RE.search(full_header)
        if m:
            faa_by_id[m.group(1).strip()] = clean_seq
        parts = [p.strip() for p in full_header.split("#")]
        if len(parts) >= 4:
            try:
                st = int(parts[1])
                en = int(parts[2])
                strand = "+" if parts[3] in {"1", "+"} else "-"
                parent_guess = rec_id.rsplit("_", 1)[0] if "_" in rec_id else rec_id
                faa_by_coord[(parent_guess, st, en, strand)] = clean_seq
            except ValueError:
                pass

    coding_intervals: dict[str, list[tuple[int, int]]] = {}
    retained_orfs: list[tuple[str, str]] = []

    orf_map_path = Path(args.orf_map)
    if orf_map_path.exists() and orf_map_path.stat().st_size > 0:
        with orf_map_path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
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

    with Path(args.out_orfs_aa).open("w", encoding="utf-8") as fh:
        for orf_id, aa_seq in retained_orfs:
            fh.write(f">{orf_id}\n")
            for pos in range(0, len(aa_seq), 80):
                fh.write(aa_seq[pos : pos + 80] + "\n")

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

    with Path(args.out_low_coding).open("w", encoding="utf-8") as fh:
        for cid, nt_seq in low_coding_contigs:
            fh.write(f">{cid}\n")
            for pos in range(0, len(nt_seq), 80):
                fh.write(nt_seq[pos : pos + 80] + "\n")


if __name__ == "__main__":
    main()
