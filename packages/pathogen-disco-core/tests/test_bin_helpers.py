"""Unit/subprocess tests for M1a hardened bin/ ingestion helpers."""

from __future__ import annotations

import gzip
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

import pytest

from pathogen_disco.schemas import read_abundance, read_diamond_hits, read_per_base_coverage

REPO_ROOT = Path(__file__).resolve().parents[3]
BIN_DIR = REPO_ROOT / "bin"


def test_normalize_diamond_blastx_resilient_streaming(tmp_path: Path) -> None:
    """bin/normalize_diamond_blastx.py handles unmatched quotes, Latin-1, stray tabs in stitle, reverse coords, and empty input."""
    script = BIN_DIR / "normalize_diamond_blastx.py"

    # 1. Empty input -> header-only 13-col TSV
    empty_in = tmp_path / "empty.tsv"
    empty_in.write_text("", encoding="utf-8")
    empty_out = tmp_path / "empty_norm.tsv"
    proc_empty = subprocess.run(
        [sys.executable, str(script), "--in", str(empty_in), "--out", str(empty_out)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc_empty.returncode == 0
    assert read_diamond_hits(empty_out).height == 0

    # 2. Unmatched quote + Latin-1 byte + embedded tab in stitle + reverse strand + qlen < 3
    raw_in = tmp_path / "raw_dmnd.tsv"
    raw_in.write_bytes(
        b"qseqid\tqlen\tsseqid\tstitle\tpident\tlength\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids\n"
        b'k141_1\t300\tYP_1\tRdRp "unmatched\tprotein \xe9\t88.5\t90\t290\t20\t10\t100\t1e-30\t220.0\t11072\n'
        b"k141_2\t2\tYP_2\tshort contig\t99.0\t1\t1\t2\t1\t2\t1e-5\t40.0\t11072\n"
    )
    norm_out = tmp_path / "norm.tsv"
    proc = subprocess.run(
        [sys.executable, str(script), "--in", str(raw_in), "--out", str(norm_out)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.returncode == 0
    df = read_diamond_hits(norm_out)
    assert df.height == 2
    assert df["qseqid"].to_list() == ["k141_1_0", "k141_2_0"]
    assert df["qlen_aa"].to_list() == [100, 1]
    assert df["stitle"][0] == 'RdRp "unmatched protein \ufffd'
    assert df["qstart"][0] == 7
    assert df["qend"][0] == 97

    # 3. UTF-8 BOM on headerless and headered inputs neither leaks into qseqid nor breaks header detection
    bom_headerless = tmp_path / "bom_headerless.tsv"
    bom_headerless.write_bytes(
        b"\xef\xbb\xbf"
        + b"contig_1\t300\tYP_1\tRdRp\t90.0\t90\t1\t90\t1\t30\t1e-20\t150.0\t11072\n"
    )
    bom_hl_out = tmp_path / "bom_hl_out.tsv"
    proc_hl = subprocess.run(
        [sys.executable, str(script), "--in", str(bom_headerless), "--out", str(bom_hl_out)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc_hl.stderr == ""
    df_hl = read_diamond_hits(bom_hl_out)
    assert df_hl["qseqid"].to_list() == ["contig_1_0"]

    bom_headered = tmp_path / "bom_headered.tsv"
    bom_headered.write_bytes(
        b"\xef\xbb\xbf"
        + b"qseqid\tqlen\tsseqid\tstitle\tpident\tlength\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids\n"
        + b"contig_2\t300\tYP_2\tRdRp\t95.0\t95\t1\t95\t1\t32\t1e-25\t180.0\t11072\n"
    )
    bom_hd_out = tmp_path / "bom_hd_out.tsv"
    proc_hd = subprocess.run(
        [sys.executable, str(script), "--in", str(bom_headered), "--out", str(bom_hd_out)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc_hd.stderr == ""
    df_hd = read_diamond_hits(bom_hd_out)
    assert df_hd["qseqid"].to_list() == ["contig_2_0"]


def test_compute_abundance_streaming_exact_stats_and_coverage(tmp_path: Path) -> None:
    """bin/compute_abundance.py streaming depth.tsv matches exact mean, median, breadth, and 100-bp windows."""
    script = BIN_DIR / "compute_abundance.py"
    contigs_fa = tmp_path / "contigs.fa"
    contigs_fa.write_text(
        f">c1\n{'A' * 250}\n>c2\n{'C' * 4}\n>c3_missing_depth\n{'G' * 50}\n",
        encoding="utf-8",
    )

    # c1: 250 bases (even count, 2 full 100bp windows + 1 50bp tail)
    c1_depths = ([10] * 100) + ([20] * 100) + ([0] * 25) + ([30] * 25)
    # c2: 4 bases (even count [1, 2, 10, 20] -> median = 6.0), placed BEFORE c1 in depth.tsv
    c2_depths = [1, 2, 10, 20]

    depth_tsv = tmp_path / "depth.tsv"
    depth_lines: list[str] = []
    for pos, d in enumerate(c2_depths, start=1):
        depth_lines.append(f"c2\t{pos}\t{d}")
    for pos, d in enumerate(c1_depths, start=1):
        depth_lines.append(f"c1\t{pos}\t{d}")
    depth_tsv.write_text("\n".join(depth_lines) + "\n", encoding="utf-8")

    idxstats = tmp_path / "idxstats.tsv"
    idxstats.write_bytes(b"c1\t250\t120\t0\nc2\t4\t8\t0\n*\t0\t0\t0\n")

    salmon_quant = tmp_path / "quant.sf"
    salmon_quant.write_bytes(
        b"Name\tLength\tEffectiveLength\tTPM\tNumReads\nc1\t250\t200\t1500.5\t120\nc2\t4\t4\t10.25\t8\n"
    )

    out_ab = tmp_path / "abundance.tsv"
    out_cov = tmp_path / "per_base_coverage.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--input-type",
            "rna",
            "--contigs",
            str(contigs_fa),
            "--raw-read-pairs",
            "1000",
            "--idxstats",
            str(idxstats),
            "--depth",
            str(depth_tsv),
            "--salmon-quant",
            str(salmon_quant),
            "--out-abundance",
            str(out_ab),
            "--out-coverage",
            str(out_cov),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    ab_df = read_abundance(out_ab)
    assert ab_df["contig_id"].to_list() == ["c1", "c2", "c3_missing_depth"]
    assert ab_df["mean_depth"][0] == pytest.approx(sum(c1_depths) / len(c1_depths))
    assert ab_df["median_depth"][0] == pytest.approx(statistics.median(c1_depths))
    assert ab_df["coverage_breadth_pct"][0] == pytest.approx(
        (sum(1 for d in c1_depths if d > 0) / len(c1_depths)) * 100.0
    )
    assert ab_df["mean_depth"][1] == pytest.approx(sum(c2_depths) / len(c2_depths))
    assert ab_df["median_depth"][1] == pytest.approx(statistics.median(c2_depths))
    assert ab_df["coverage_breadth_pct"][1] == pytest.approx(100.0)
    assert ab_df["mean_depth"][2] == pytest.approx(0.0)

    cov_df = read_per_base_coverage(out_cov)
    c1_cov = cov_df.filter(cov_df["contig_id"] == "c1")
    assert c1_cov.height == 3
    assert c1_cov["start"].to_list() == [1, 101, 201]
    assert c1_cov["end"].to_list() == [100, 200, 250]
    assert c1_cov["median_depth"].to_list() == [10.0, 20.0, 15.0]
    assert cov_df.filter(cov_df["contig_id"] == "c3_missing_depth").height == 1

    # Non-contiguous interleaved depth.tsv fails loudly
    bad_depth = tmp_path / "bad_depth.tsv"
    bad_depth.write_text("c1\t1\t5\nc2\t1\t2\nc1\t2\t5\n", encoding="utf-8")
    proc_bad = subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--input-type",
            "dna",
            "--contigs",
            str(contigs_fa),
            "--depth",
            str(bad_depth),
            "--out-abundance",
            str(tmp_path / "bad_ab.tsv"),
            "--out-coverage",
            str(tmp_path / "bad_cov.tsv"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_bad.returncode != 0
    assert "not grouped by contig" in proc_bad.stderr


def test_prepare_preflight_inputs_bom_taxid_9402_and_unknown_taxid(tmp_path: Path) -> None:
    """bin/prepare_preflight_inputs.py strips BOM, resolves 9402->Pteropus_alecto, and preserves unknown taxid."""
    script = BIN_DIR / "prepare_preflight_inputs.py"
    fq1 = tmp_path / "S1_R1.fastq.gz"
    fq2 = tmp_path / "S1_R2.fastq.gz"
    fq1.write_bytes(b"stub")
    fq2.write_bytes(b"stub")

    bom_sheet = tmp_path / "samplesheet_bom.csv"
    bom_sheet.write_bytes(
        b"\xef\xbb\xbf"
        + (
            "sample_id,fastq_1,fastq_2,declared_host_name,declared_host_taxid\n"
            f"S_BAT,{fq1},{fq2},,9402\n"
            f"S_UNK,{fq1},{fq2},,99999\n"
            f"S_SPACE,{fq1},{fq2},Pteropus alecto,\n"
        ).encode()
    )

    out_sheet = tmp_path / "resolved.csv"
    out_meta = tmp_path / "samples_meta.json"
    out_sr = tmp_path / "site_root.txt"
    out_host = tmp_path / "host.txt"

    subprocess.run(
        [
            sys.executable,
            str(script),
            "--samplesheet",
            str(bom_sheet),
            "--manifest",
            str(REPO_ROOT / "mini_manifest.yaml"),
            "--launch-dir",
            str(tmp_path),
            "--project-dir",
            str(REPO_ROOT),
            "--samplesheet-dir",
            str(tmp_path),
            "--manifest-dir",
            str(REPO_ROOT),
            "--out-samplesheet",
            str(out_sheet),
            "--out-samples-meta",
            str(out_meta),
            "--out-site-root",
            str(out_sr),
            "--out-host",
            str(out_host),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    by_sid = {row["sample_id"]: row for row in meta}
    assert by_sid["S_BAT"]["declared_host_name"] == "Pteropus_alecto"
    assert by_sid["S_UNK"]["declared_host_name"] == ""
    assert by_sid["S_UNK"]["declared_host_taxid"] == 99999
    assert by_sid["S_SPACE"]["declared_host_name"] == "Pteropus_alecto"


def test_extract_low_coding_fna_nt_orfs_plain_and_gz(tmp_path: Path) -> None:
    """bin/extract_low_coding.py supports --fna/--out-orfs-nt (plain & deterministic .gz), keeps +x, fails loud without --fna."""
    script = BIN_DIR / "extract_low_coding.py"
    assert os.access(script, os.X_OK)

    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">ctg_1\n" + ("ATG" * 40) + ("A" * 20) + "\n>ctg_2\n" + ("G" * 100) + "\n")

    orf_map = tmp_path / "orf_map.tsv"
    orf_map.write_text(
        "orf_id\tprodigal_id\tparent_contig\torf_number\tstart\tend\tstrand\tnt_length\taa_length_est\tretained_for_diamond\n"
        "ctg_1_1\tctg_1_1\tctg_1\t1\t1\t120\t+\t120\t40\tyes\n"
        "ctg_1_2\tctg_1_2\tctg_1\t2\t121\t138\t+\t18\t6\tno\n",
        encoding="utf-8",
    )

    faa = tmp_path / "pyrodigal.faa"
    faa.write_text(
        ">ctg_1_1 # 1 # 120 # 1 # ID=1_1\n" + ("M" * 39) + "*\n"
        ">ctg_1_2 # 121 # 138 # 1 # ID=1_2\nMMMMMM*\n",
        encoding="utf-8",
    )
    fna = tmp_path / "pyrodigal.fna"
    nt_seq_1 = ("ATG" * 39) + "TAA"
    fna.write_text(
        f">ctg_1_1 # 1 # 120 # 1 # ID=1_1\n{nt_seq_1}\n"
        ">ctg_1_2 # 121 # 138 # 1 # ID=1_2\n" + ("ATG" * 5) + "TGA\n",
        encoding="utf-8",
    )

    # 1. Plain .fna + .fna.gz output
    out_aa = tmp_path / "orfs_aa.fa"
    out_nt = tmp_path / "orfs_nt.fna"
    out_nt_gz = tmp_path / "orfs_nt.fna.gz"
    out_lc = tmp_path / "low_coding.fa"

    subprocess.run(
        [
            sys.executable,
            str(script),
            "--contigs",
            str(contigs),
            "--orf-map",
            str(orf_map),
            "--faa",
            str(faa),
            "--fna",
            str(fna),
            "--out-orfs-aa",
            str(out_aa),
            "--out-orfs-nt",
            str(out_nt),
            "--out-low-coding",
            str(out_lc),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert out_aa.read_text(encoding="utf-8") == f">ctg_1_1\n{'M' * 39}\n"
    assert out_nt.read_text(encoding="utf-8") == f">ctg_1_1\n{nt_seq_1[:80]}\n{nt_seq_1[80:]}\n"
    assert ">ctg_2\n" in out_lc.read_text(encoding="utf-8")
    assert ">ctg_1\n" not in out_lc.read_text(encoding="utf-8")

    # Gzipped outputs (including gzipped inputs)
    contigs_gz = tmp_path / "contigs.fa.gz"
    orf_map_gz = tmp_path / "orf_map.tsv.gz"
    faa_gz = tmp_path / "pyrodigal.faa.gz"
    fna_gz = tmp_path / "pyrodigal.fna.gz"
    contigs_gz.write_bytes(gzip.compress(contigs.read_bytes(), mtime=0))
    orf_map_gz.write_bytes(gzip.compress(orf_map.read_bytes(), mtime=0))
    faa_gz.write_bytes(gzip.compress(faa.read_bytes(), mtime=0))
    fna_gz.write_bytes(gzip.compress(fna.read_bytes(), mtime=0))
    out_aa_gz = tmp_path / "orfs_aa2.fa.gz"
    out_lc_gz = tmp_path / "lc2.fa.gz"

    subprocess.run(
        [
            sys.executable,
            str(script),
            "--contigs",
            str(contigs_gz),
            "--orf-map",
            str(orf_map_gz),
            "--faa",
            str(faa_gz),
            "--fna",
            str(fna_gz),
            "--out-orfs-aa",
            str(out_aa_gz),
            "--out-orfs-nt",
            str(out_nt_gz),
            "--out-low-coding",
            str(out_lc_gz),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert gzip.decompress(out_aa_gz.read_bytes()).decode("utf-8") == out_aa.read_text(
        encoding="utf-8"
    )
    assert gzip.decompress(out_nt_gz.read_bytes()).decode("utf-8") == out_nt.read_text(
        encoding="utf-8"
    )
    assert gzip.decompress(out_lc_gz.read_bytes()).decode("utf-8") == out_lc.read_text(
        encoding="utf-8"
    )

    # 2. 0-ORF empty input produces valid gzip stream
    empty_map = tmp_path / "empty_orf_map.tsv"
    empty_map.write_text(
        "orf_id\tprodigal_id\tparent_contig\torf_number\tstart\tend\tstrand\tnt_length\taa_length_est\tretained_for_diamond\n",
        encoding="utf-8",
    )
    empty_nt_gz = tmp_path / "empty_orfs_nt.fna.gz"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--contigs",
            str(contigs),
            "--orf-map",
            str(empty_map),
            "--faa",
            str(tmp_path / "empty.faa"),
            "--fna",
            str(tmp_path / "empty.fna"),
            "--out-orfs-aa",
            str(tmp_path / "empty_aa.fa"),
            "--out-orfs-nt",
            str(empty_nt_gz),
            "--out-low-coding",
            str(tmp_path / "empty_lc.fa"),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert gzip.decompress(empty_nt_gz.read_bytes()) == b""

    # 3. Backward-compatible without --fna
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--contigs",
            str(contigs),
            "--orf-map",
            str(orf_map),
            "--faa",
            str(faa),
            "--out-orfs-aa",
            str(tmp_path / "compat_aa.fa"),
            "--out-low-coding",
            str(tmp_path / "compat_lc.fa"),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    # 4. Fail-loud when --out-orfs-nt given without --fna
    bad_proc = subprocess.run(
        [
            sys.executable,
            str(script),
            "--contigs",
            str(contigs),
            "--orf-map",
            str(orf_map),
            "--faa",
            str(faa),
            "--out-orfs-aa",
            str(tmp_path / "bad_aa.fa"),
            "--out-orfs-nt",
            str(tmp_path / "bad_nt.fna"),
            "--out-low-coding",
            str(tmp_path / "bad_lc.fa"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode != 0
    assert "--out-orfs-nt requires --fna" in bad_proc.stderr
