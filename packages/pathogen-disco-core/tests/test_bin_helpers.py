"""Unit/subprocess tests for M1a hardened bin/ ingestion helpers."""

from __future__ import annotations

import csv
import gzip
import json
import os
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

import pytest

from pathogen_disco.qc.sex_check import evaluate_sex_check
from pathogen_disco.schemas import (
    METACOXI_COVERAGE_COLS,
    InputType,
    read_abundance,
    read_diamond_hits,
    read_metacoxi_coverage,
    read_per_base_coverage,
)
from pathogen_disco.schemas.manifest import HostSpec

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


def _write_exec(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)


def test_verify_unassembled_species_unique_top_band_and_tier1_gate(tmp_path: Path) -> None:
    """verify_unassembled.py passes -max_target_seqs 100, rejects cellular congener ties, preserves conspecific strains, enforces >=3/0.50/3 Tier-1 gate, and narrows Phenuiviridae."""
    from tests.e2e.conftest import write_taxdump

    from pathogen_disco.schemas import read_unassembled_evidence

    verify_script = BIN_DIR / "verify_unassembled.py"
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (1980418, 2559587, "family"),  # Phenuiviridae
            (11584, 1980418, "genus"),  # Phlebovirus
            (11585, 11584, "species"),  # RVFV
            (2733257, 1980418, "genus"),  # Coguvirus
            (2034157, 2733257, "species"),  # Watermelon crinkle leaf-associated virus 2
            (2731341, 10239, "realm"),
            (10292, 2731341, "family"),
            (10358, 10292, "genus"),
            (3050295, 10358, "species"),  # HCMV
            (10359, 3050295, "strain"),  # HHV-5 strain
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (543, 2, "family"),
            (632, 543, "species"),  # Yersinia pestis
            (1345708, 543, "species"),  # Yersinia kristensenii
            (615, 543, "species"),  # Serratia marcescens
            (487, 2, "species"),  # Neisseria meningitidis
            (1639, 2, "species"),  # Listeria monocytogenes
            (169963, 1639, "strain"),
            (393133, 1639, "strain"),
            (1642, 2, "species"),  # Listeria innocua
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (1980418, "Phenuiviridae", "scientific name"),
            (11584, "Phlebovirus", "scientific name"),
            (11585, "Rift Valley fever phlebovirus", "scientific name"),
            (2733257, "Coguvirus", "scientific name"),
            (2034157, "Watermelon crinkle leaf-associated virus 2", "scientific name"),
            (2731341, "Duplodnaviria", "scientific name"),
            (10292, "Orthoherpesviridae", "scientific name"),
            (10358, "Cytomegalovirus", "scientific name"),
            (3050295, "Cytomegalovirus humanbeta5", "scientific name"),
            (10359, "Human betaherpesvirus 5", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (543, "Enterobacteriaceae", "scientific name"),
            (632, "Yersinia pestis", "scientific name"),
            (1345708, "Yersinia kristensenii", "scientific name"),
            (615, "Serratia marcescens", "scientific name"),
            (487, "Neisseria meningitidis", "scientific name"),
            (1639, "Listeria monocytogenes", "scientific name"),
            (169963, "Listeria monocytogenes EGD-e", "scientific name"),
            (393133, "Listeria monocytogenes FSL R2-561", "scientific name"),
            (1642, "Listeria innocua", "scientific name"),
        ],
    )

    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")

    cand_tsv = tmp_path / "cand.tsv"
    cand_tsv.write_text(
        "\n".join(
            [
                "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\tmean_k2_conf\tpriority_tier\tis_tier1_candidate",
                "632\tYersinia pestis\t10\t200\t5\t10.0\t5\t0.9\t1\ttrue",
                "1639\tListeria monocytogenes\t10\t200\t4\t10.0\t4\t0.9\t1\ttrue",
                "487\tNeisseria meningitidis\t2\t40\t2\t2.0\t2\t0.9\t1\ttrue",
                "3050295\tCytomegalovirus humanbeta5\t10\t200\t4\t10.0\t4\t0.9\t1\tfalse",
                "2034157\tWatermelon crinkle leaf-associated virus 2\t5\t100\t4\t5.0\t4\t0.9\t1\tfalse",
                "11585\tRift Valley fever phlebovirus\t5\t100\t4\t5.0\t4\t0.9\t1\ttrue",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    fa_lines: list[str] = []
    for i in range(5):
        fa_lines.extend([f">yp_{i}|k2_taxid=632|k2_conf=0.90", "ACGT" * 20])
    for i in range(4):
        fa_lines.extend([f">lm_{i}|k2_taxid=1639|k2_conf=0.90", "TGCA" * 20])
    for i in range(2):
        fa_lines.extend([f">nm_{i}|k2_taxid=487|k2_conf=0.90", "AACC" * 20])
    for i in range(4):
        fa_lines.extend([f">hcmv_{i}|k2_taxid=3050295|k2_conf=0.90", "GGTT" * 20])
    for i in range(4):
        fa_lines.extend([f">cogu_{i}|k2_taxid=2034157|k2_conf=0.90", "CCGG" * 20])
    for i in range(4):
        fa_lines.extend([f">rvf_{i}|k2_taxid=11585|k2_conf=0.90", "ATCG" * 20])
    cand_fa = tmp_path / "cand.fa"
    cand_fa.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    blast_args_log = tmp_path / "blast_args.txt"
    _write_exec(
        mock_bin / "blastn",
        f"""#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
Path({str(blast_args_log)!r}).write_text(" ".join(args), encoding="utf-8")
for i in range(5):
    qid = f"yp_{{i}}|k2_taxid=632|k2_conf=0.90"
    if i < 3:
        print(f"{{qid}}\\t632\\t99.0\\t1e-30\\t140.0")
        print(f"{{qid}}\\t615\\t98.5\\t1e-29\\t139.0")
    else:
        print(f"{{qid}}\\t632;1345708\\t99.0\\t1e-30\\t140.0")
for i in range(4):
    qid = f"lm_{{i}}|k2_taxid=1639|k2_conf=0.90"
    print(f"{{qid}}\\t169963\\t100.0\\t1e-30\\t140.0")
    print(f"{{qid}}\\t393133\\t100.0\\t1e-30\\t140.0")
    print(f"{{qid}}\\t1642\\t92.0\\t1e-20\\t120.0")
for i in range(2):
    qid = f"nm_{{i}}|k2_taxid=487|k2_conf=0.90"
    print(f"{{qid}}\\t487\\t100.0\\t1e-30\\t140.0")
for i in range(4):
    qid = f"hcmv_{{i}}|k2_taxid=3050295|k2_conf=0.90"
    print(f"{{qid}}\\t10359\\t100.0\\t1e-30\\t140.0")
for i in range(4):
    qid = f"cogu_{{i}}|k2_taxid=2034157|k2_conf=0.90"
    print(f"{{qid}}\\t2034157\\t100.0\\t1e-30\\t140.0")
for i in range(4):
    qid = f"rvf_{{i}}|k2_taxid=11585|k2_conf=0.90"
    print(f"{{qid}}\\t11585\\t100.0\\t1e-30\\t140.0")
""",
    )

    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"
    out_tsv = tmp_path / "ev.tsv"
    subprocess.run(
        [
            sys.executable,
            str(verify_script),
            "--sample-id",
            "S_R4",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_dir / "core_nt"),
            "--out",
            str(out_tsv),
        ],
        env=env,
        check=True,
    )

    logged_args = blast_args_log.read_text(encoding="utf-8")
    assert "-max_target_seqs 100" in logged_args

    df = read_unassembled_evidence(out_tsv)
    by_tid = {int(r["taxid"]): r for r in df.iter_rows(named=True)}

    # Y. pestis congener/multi-taxid ties rejected
    assert by_tid[632]["reads_aligned"] == 5
    assert by_tid[632]["reads_taxon_confirmed"] == 0
    assert by_tid[632]["verified_by_alignment"] is False
    assert by_tid[632]["is_tier1_alert"] is False

    # L. monocytogenes conspecific strain ties preserved + Tier-1 confirmed
    assert by_tid[1639]["reads_taxon_confirmed"] == 4
    assert by_tid[1639]["verified_fraction"] == pytest.approx(1.0)
    assert by_tid[1639]["is_tier1_alert"] is True

    # 2-read / 2-bin N. meningitidis verified_by_alignment=True, but is_tier1_alert=False
    assert by_tid[487]["verified_by_alignment"] is True
    assert by_tid[487]["reads_taxon_confirmed"] == 2
    assert by_tid[487]["is_tier1_alert"] is False

    # HCMV confirmed, non-Tier-1
    assert by_tid[3050295]["verified_by_alignment"] is True
    assert by_tid[3050295]["reads_taxon_confirmed"] == 4
    assert by_tid[3050295]["is_tier1_alert"] is False

    # Phenuiviridae narrowed: Coguvirus is NOT Tier-1, Phlebovirus IS Tier-1
    assert by_tid[2034157]["verified_by_alignment"] is True
    assert by_tid[2034157]["is_tier1_alert"] is False
    assert by_tid[11585]["verified_by_alignment"] is True
    assert by_tid[11585]["is_tier1_alert"] is True


def test_verify_unassembled_synthetic_construct_tie_and_strict_best_guard(tmp_path: Path) -> None:
    """Synthetic/artificial taxids (32630/81077/28384 & descendants) do not disqualify viral ties, but strictly-best synthetic hits never promote."""
    from tests.e2e.conftest import write_taxdump

    from pathogen_disco.schemas import read_unassembled_evidence

    verify_script = BIN_DIR / "verify_unassembled.py"
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2731341, 10239, "realm"),
            (10292, 2731341, "family"),
            (10358, 10292, "genus"),
            (3050295, 10358, "species"),  # HCMV
            (10359, 3050295, "strain"),  # HHV-5 strain
            (28384, 1, "no rank"),  # other sequences
            (81077, 28384, "no rank"),  # artificial sequences
            (32630, 81077, "species"),  # synthetic construct
            (999001, 32630, "no rank"),  # synthetic BAC descendant
            (999002, 81077, "no rank"),  # artificial descendant
            (999003, 28384, "no rank"),  # other-sequences vector descendant
            (131567, 1, "cellular root"),
            (9606, 131567, "species"),  # Homo sapiens
            (1639, 131567, "species"),  # Listeria monocytogenes
            (1642, 131567, "species"),  # Listeria innocua
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2731341, "Duplodnaviria", "scientific name"),
            (10292, "Orthoherpesviridae", "scientific name"),
            (10358, "Cytomegalovirus", "scientific name"),
            (3050295, "Cytomegalovirus humanbeta5", "scientific name"),
            (10359, "Human betaherpesvirus 5", "scientific name"),
            (28384, "other sequences", "scientific name"),
            (81077, "artificial sequences", "scientific name"),
            (32630, "synthetic construct", "scientific name"),
            (999001, "HCMV BAC synthetic clone", "scientific name"),
            (999002, "artificial cloning vector", "scientific name"),
            (999003, "unclassified vector sequence", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (9606, "Homo sapiens", "scientific name"),
            (1639, "Listeria monocytogenes", "scientific name"),
            (1642, "Listeria innocua", "scientific name"),
        ],
    )

    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")

    # 3050295 has 9 sampled reads:
    #   r0: tied 10359 (185.0) + 32630 (185.0)                     -> PASS (1)
    #   r1: multi-taxid 10359;32630 (185.0)                        -> PASS (2)
    #   r2: tied 10359 (185.0) + 999001 (descendant of 32630)      -> PASS (3)
    #   r3: tied 10359 (185.0) + 999002 (descendant of 81077)      -> PASS (4)
    #   r4: tied 10359 (185.0) + 999003 (descendant of 28384)      -> PASS (5)
    #   r5: strictly-best 32630 ONLY (200.0)                       -> REJECT
    #   r6: strictly-best 32630 (200.0) > 10359 (170.0, <top_band) -> REJECT
    #   r7: strictly-best 32630 (200.0) > 10359 (199.0, in band)   -> REJECT
    #   r8: tied 10359 (185.0) + genuine cellular 9606 (185.0)     -> REJECT
    # 1639 has 2 sampled reads:
    #   l0: tied 1639 (185.0) + 32630 (185.0)                      -> PASS (1)
    #   l1: tied 1639 (185.0) + 1642 congener (185.0)              -> REJECT
    cand_tsv = tmp_path / "cand.tsv"
    cand_tsv.write_text(
        "\n".join(
            [
                "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\tmean_k2_conf\tpriority_tier\tis_tier1_candidate",
                "3050295\tCytomegalovirus humanbeta5\t10\t200\t8\t10.0\t9\t0.9\t1\tfalse",
                "1639\tListeria monocytogenes\t5\t100\t4\t5.0\t2\t0.9\t1\ttrue",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    fa_lines: list[str] = []
    for i in range(9):
        fa_lines.extend([f">hcmv_{i}|k2_taxid=3050295|k2_conf=0.90", "ACGT" * 25])
    for i in range(2):
        fa_lines.extend([f">lm_{i}|k2_taxid=1639|k2_conf=0.90", "TGCA" * 25])
    cand_fa = tmp_path / "cand.fa"
    cand_fa.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    _write_exec(
        mock_bin / "blastn",
        """#!/usr/bin/env python3
print("hcmv_0|k2_taxid=3050295|k2_conf=0.90\\t10359\\t100.0\\t1e-40\\t185.0")
print("hcmv_0|k2_taxid=3050295|k2_conf=0.90\\t32630\\t100.0\\t1e-40\\t185.0")
print("hcmv_1|k2_taxid=3050295|k2_conf=0.90\\t10359;32630\\t100.0\\t1e-40\\t185.0")
print("hcmv_2|k2_taxid=3050295|k2_conf=0.90\\t10359\\t100.0\\t1e-40\\t185.0")
print("hcmv_2|k2_taxid=3050295|k2_conf=0.90\\t999001\\t100.0\\t1e-40\\t185.0")
print("hcmv_3|k2_taxid=3050295|k2_conf=0.90\\t10359\\t100.0\\t1e-40\\t185.0")
print("hcmv_3|k2_taxid=3050295|k2_conf=0.90\\t999002\\t100.0\\t1e-40\\t185.0")
print("hcmv_4|k2_taxid=3050295|k2_conf=0.90\\t10359\\t100.0\\t1e-40\\t185.0")
print("hcmv_4|k2_taxid=3050295|k2_conf=0.90\\t999003\\t100.0\\t1e-40\\t185.0")
print("hcmv_5|k2_taxid=3050295|k2_conf=0.90\\t32630\\t100.0\\t1e-45\\t200.0")
print("hcmv_6|k2_taxid=3050295|k2_conf=0.90\\t32630\\t100.0\\t1e-45\\t200.0")
print("hcmv_6|k2_taxid=3050295|k2_conf=0.90\\t10359\\t94.0\\t1e-35\\t170.0")
print("hcmv_7|k2_taxid=3050295|k2_conf=0.90\\t32630\\t100.0\\t1e-45\\t200.0")
print("hcmv_7|k2_taxid=3050295|k2_conf=0.90\\t10359\\t99.5\\t1e-44\\t199.0")
print("hcmv_8|k2_taxid=3050295|k2_conf=0.90\\t10359\\t100.0\\t1e-40\\t185.0")
print("hcmv_8|k2_taxid=3050295|k2_conf=0.90\\t9606\\t100.0\\t1e-40\\t185.0")
print("lm_0|k2_taxid=1639|k2_conf=0.90\\t1639\\t100.0\\t1e-40\\t185.0")
print("lm_0|k2_taxid=1639|k2_conf=0.90\\t32630\\t100.0\\t1e-40\\t185.0")
print("lm_1|k2_taxid=1639|k2_conf=0.90\\t1639\\t100.0\\t1e-40\\t185.0")
print("lm_1|k2_taxid=1639|k2_conf=0.90\\t1642\\t100.0\\t1e-40\\t185.0")
""",
    )

    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"
    out_tsv = tmp_path / "ev_synth.tsv"
    subprocess.run(
        [
            sys.executable,
            str(verify_script),
            "--sample-id",
            "S_SYNTH",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_dir / "core_nt"),
            "--out",
            str(out_tsv),
        ],
        env=env,
        check=True,
    )

    df = read_unassembled_evidence(out_tsv)
    by_tid = {int(r["taxid"]): r for r in df.iter_rows(named=True)}

    # Exactly 5/9 HCMV reads pass (r0..r4); r5..r7 (strictly-best 32630) and r8 (9606 cellular tie) rejected
    assert by_tid[3050295]["reads_aligned"] == 9
    assert by_tid[3050295]["reads_taxon_confirmed"] == 5
    assert by_tid[3050295]["verified_by_alignment"] is True
    assert by_tid[3050295]["verified_fraction"] == pytest.approx(5 / 9, abs=1e-4)

    # Exactly 1/2 L. monocytogenes reads pass (l0 tied with 32630 passes; l1 tied with 1642 rejected)
    assert by_tid[1639]["reads_aligned"] == 2
    assert by_tid[1639]["reads_taxon_confirmed"] == 1
    assert by_tid[1639]["verified_by_alignment"] is True


def test_select_unasm_verify_reads_nonviral_tier1_floor(tmp_path: Path) -> None:
    """select_unasm_verify_reads.py enforces --min-tier1-floor for non-viral watchlist taxa before viral flood."""
    from tests.e2e.conftest import write_taxdump

    select_script = BIN_DIR / "select_unasm_verify_reads.py"

    nodes = [
        (1, 1, "no rank"),
        (10239, 1, "acellular root"),
        (131567, 1, "cellular root"),
        (2, 131567, "domain"),
        (4751, 131567, "kingdom"),
        (199306, 4751, "species"),  # Coccidioides posadasii
        (1491, 2, "species"),  # Clostridium botulinum
    ]
    names = [
        (1, "root", "scientific name"),
        (10239, "Viruses", "scientific name"),
        (131567, "cellular organisms", "scientific name"),
        (2, "Bacteria", "scientific name"),
        (4751, "Fungi", "scientific name"),
        (199306, "Coccidioides posadasii", "scientific name"),
        (1491, "Clostridium botulinum", "scientific name"),
    ]
    phage_tids = list(range(900001, 900061))
    for ptid in phage_tids:
        nodes.append((ptid, 10239, "species"))
        names.append((ptid, f"Phage_{ptid}", "scientific name"))
    td = write_taxdump(tmp_path / "td", nodes=nodes, names=names)

    bases = ["A", "C", "G", "T"]
    r1_lines: list[str] = []
    k2_out_lines: list[str] = []
    k2_rep_lines: list[str] = [
        "10.0\t40\t40\tS\t199306\t  Coccidioides posadasii",
        "5.0\t15\t15\tS\t1491\t  Clostridium botulinum",
    ]

    def _seq_for(idx: int) -> str:
        # deterministic unique 80bp sequence per index via LCG
        out = []
        state = (idx + 1) * 2654435761 + 0x9E3779B9
        for _ in range(80):
            state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
            out.append(bases[(state >> 16) & 3])
        return "".join(out)

    read_idx = 0
    for i in range(40):
        rid = f"coc_{i}"
        seq = _seq_for(read_idx)
        read_idx += 1
        r1_lines.append(f"@{rid}\n{seq}\n+\n{'I' * 80}")
        k2_out_lines.append(f"C\t{rid}\t199306\t80\t199306:20")
    for i in range(15):
        rid = f"cbot_{i}"
        seq = _seq_for(read_idx)
        read_idx += 1
        r1_lines.append(f"@{rid}\n{seq}\n+\n{'I' * 80}")
        k2_out_lines.append(f"C\t{rid}\t1491\t80\t1491:20")
    for ptid in phage_tids:
        k2_rep_lines.append(f"1.0\t10\t10\tS\t{ptid}\t  Phage_{ptid}")
        for i in range(10):
            rid = f"ph_{ptid}_{i}"
            seq = _seq_for(read_idx)
            read_idx += 1
            r1_lines.append(f"@{rid}\n{seq}\n+\n{'I' * 80}")
            k2_out_lines.append(f"C\t{rid}\t{ptid}\t80\t{ptid}:20")

    r1_fq = tmp_path / "r1.fastq"
    r1_fq.write_text("\n".join(r1_lines) + "\n", encoding="utf-8")
    k2_out = tmp_path / "k2_out.tsv"
    k2_out.write_text("\n".join(k2_out_lines) + "\n", encoding="utf-8")
    k2_rep = tmp_path / "k2_rep.tsv"
    k2_rep.write_text("\n".join(k2_rep_lines) + "\n", encoding="utf-8")

    out_tsv = tmp_path / "cand.tsv"
    out_fa = tmp_path / "cand.fa"
    subprocess.run(
        [
            sys.executable,
            str(select_script),
            "--k2-out",
            str(k2_out),
            "--k2-report",
            str(k2_rep),
            "--r1",
            str(r1_fq),
            "--taxdump-dir",
            str(td),
            "--max-reads",
            "100",
            "--min-tier1-floor",
            "25",
            "--out-tsv",
            str(out_tsv),
            "--out-fa",
            str(out_fa),
        ],
        check=True,
    )

    lines = out_tsv.read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split("\t")
    rows = {
        int(row["taxid"]): row
        for row in (dict(zip(hdr, ln.split("\t"), strict=True)) for ln in lines[1:])
    }
    assert int(rows[199306]["reads_sampled_for_verify"]) >= 25
    assert int(rows[1491]["reads_sampled_for_verify"]) == 15


def test_filter_host_bam_streaming_pileup_parity(tmp_path: Path) -> None:
    """P2 #15: filter_host_bam.py --out-pileup emits all @SQ contigs, merged Covered_bases, and <1e-4 X/A & Y/A parity."""
    samtools = shutil.which("samtools")
    assert samtools is not None, "samtools is required for test_filter_host_bam_streaming_pileup_parity"
    script = BIN_DIR / "filter_host_bam.py"

    # Synthetic SAM with @SQ headers (including zero-read autosome NC_060926.1)
    # 1. NC_060925.1 (autosome, LN=10000):
    #    - r_auto_1 (+): pos 101, 100M, 50A+50C, NM:i:0 -> [100, 200) (100 aligned bp, 50 GC)
    #    - r_auto_2 (-): pos 151, 50M2I30M10D20M, 102G, NM:i:2 -> [150,200), [200,230), D@230..240, [240,260)
    #      merged Covered_bases = |[100,230)| + |[240,260)| = 130 + 20 = 150 (NOT 200 sum, NOT 160 with D!)
    #      Plus_reads=1, Minus_reads=1, Avg_fold=200/10000=0.02, Covered_percent=1.5, Read_GC=152/202
    #    - rejected: unmapped (flag=4), high NM (NM:i:20 -> 0.20 > 0.08), low aligned frac (38M112S -> 0.253 < 0.70)
    # 2. NC_060926.1 (autosome, LN=10000): 0 reads (must still be emitted for sex_check autosomal_len_bp!)
    # 3. NC_060947.1 (chrX, LN=10000): 2 reads (+ and -), 100M each -> Plus=1, Minus=1, Covered_bases=200
    # 4. NC_060948.1 (chrY, LN=10000): 1 read (+), 100M -> Plus=1, Minus=0, Covered_bases=100
    # 5. NC_012920.1 (mito, LN=1000): 1 read (+), 80=20X -> Plus=1, Minus=0, Covered_bases=100
    sam_lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:NC_060925.1\tLN:10000",
        "@SQ\tSN:NC_060926.1\tLN:10000",
        "@SQ\tSN:NC_060947.1\tLN:10000",
        "@SQ\tSN:NC_060948.1\tLN:10000",
        "@SQ\tSN:NC_012920.1\tLN:1000",
        f"r_auto_1\t0\tNC_060925.1\t101\t60\t100M\t*\t0\t0\t{'A' * 50}{'C' * 50}\t{'I' * 100}\tNM:i:0",
        f"r_auto_2\t16\tNC_060925.1\t151\t60\t50M2I30M10D20M\t*\t0\t0\t{'G' * 102}\t{'I' * 102}\tNM:i:2",
        f"r_rej_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * 100}\t{'I' * 100}",
        f"r_rej_nm\t0\tNC_060925.1\t501\t60\t100M\t*\t0\t0\t{'A' * 100}\t{'I' * 100}\tNM:i:20",
        f"r_rej_short\t0\tNC_060925.1\t601\t60\t38M112S\t*\t0\t0\t{'A' * 150}\t{'I' * 150}\tNM:i:0",
        f"r_chrx_1\t0\tNC_060947.1\t1\t60\t100M\t*\t0\t0\t{'A' * 100}\t{'I' * 100}\tNM:i:0",
        f"r_chrx_2\t16\tNC_060947.1\t501\t60\t100M\t*\t0\t0\t{'T' * 100}\t{'I' * 100}\tNM:i:0",
        f"r_chry_1\t0\tNC_060948.1\t1\t60\t100M\t*\t0\t0\t{'C' * 100}\t{'I' * 100}\tNM:i:0",
        f"r_mito_1\t0\tNC_012920.1\t1\t60\t80=20X\t*\t0\t0\t{'C' * 100}\t{'I' * 100}\tNM:i:2",
    ]
    sam_path = tmp_path / "host_collated.sam"
    sam_path.write_text("\n".join(sam_lines) + "\n", encoding="utf-8")
    in_bam = tmp_path / "host_collated.bam"
    subprocess.run([samtools, "view", "-bS", "-o", str(in_bam), str(sam_path)], check=True)

    # Run 1: with --out-host-bam AND --out-pileup
    host_bam = tmp_path / "out_host.bam"
    nonhost_bam_1 = tmp_path / "out_nonhost_1.bam"
    pileup_1 = tmp_path / "out_1.pileup.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-bam",
            str(in_bam),
            "--mode",
            "dna",
            "--out-host-bam",
            str(host_bam),
            "--out-nonhost-bam",
            str(nonhost_bam_1),
            "--out-pileup",
            str(pileup_1),
            "--threads",
            "1",
        ],
        check=True,
    )

    # Run 2: WITHOUT --out-host-bam (streaming pileup only)
    nonhost_bam_2 = tmp_path / "out_nonhost_2.bam"
    pileup_2 = tmp_path / "out_2.pileup.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-bam",
            str(in_bam),
            "--mode",
            "dna",
            "--out-nonhost-bam",
            str(nonhost_bam_2),
            "--out-pileup",
            str(pileup_2),
            "--threads",
            "1",
        ],
        check=True,
    )

    assert pileup_1.read_text(encoding="utf-8") == pileup_2.read_text(encoding="utf-8")
    raw_lines = pileup_2.read_text(encoding="utf-8").splitlines()
    assert raw_lines[0].split("\t") == METACOXI_COVERAGE_COLS

    df = read_metacoxi_coverage(pileup_2)
    assert df["ID"].to_list() == [
        "NC_060925.1",
        "NC_060926.1",
        "NC_060947.1",
        "NC_060948.1",
        "NC_012920.1",
    ]
    by_id = {row["ID"]: row for row in df.to_dicts()}

    auto1 = by_id["NC_060925.1"]
    assert auto1["Length"] == 10000
    assert auto1["Plus_reads"] == 1
    assert auto1["Minus_reads"] == 1
    assert auto1["Covered_bases"] == 150
    assert auto1["Avg_fold"] == pytest.approx(0.02, abs=1e-4)
    assert auto1["Covered_percent"] == pytest.approx(1.5, abs=1e-4)
    assert auto1["Read_GC"] == pytest.approx(152 / 202, abs=1e-4)

    auto2 = by_id["NC_060926.1"]
    assert auto2["Length"] == 10000
    assert auto2["Plus_reads"] == 0
    assert auto2["Minus_reads"] == 0
    assert auto2["Covered_bases"] == 0
    assert auto2["Avg_fold"] == pytest.approx(0.0)
    assert auto2["Covered_percent"] == pytest.approx(0.0)

    # Confirm BAM routing: 6 host reads in out_host.bam, 3 rejected reads in out_nonhost_2.bam
    host_qnames = subprocess.run(
        [samtools, "view", str(host_bam)], capture_output=True, text=True, check=True
    ).stdout.splitlines()
    nonhost_qnames = subprocess.run(
        [samtools, "view", str(nonhost_bam_2)], capture_output=True, text=True, check=True
    ).stdout.splitlines()
    assert len(host_qnames) == 6
    assert {ln.split("\t")[0] for ln in nonhost_qnames} == {"r_rej_unmapped", "r_rej_nm", "r_rej_short"}

    # Parity check against analytical pileup.sh reference TSV via evaluate_sex_check
    ref_pileup = tmp_path / "ref_pileup_sh.tsv"
    with ref_pileup.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(METACOXI_COVERAGE_COLS)
        w.writerow(["NC_060925.1", 0.02, 10000, 0.0, 1.5, 150, 1, 1, 152 / 202, 0, 0.0])
        w.writerow(["NC_060926.1", 0.0, 10000, 0.0, 0.0, 0, 0, 0, 0.0, 0, 0.0])
        w.writerow(["NC_060947.1", 0.02, 10000, 0.0, 2.0, 200, 1, 1, 0.0, 0, 0.0])
        w.writerow(["NC_060948.1", 0.01, 10000, 0.0, 1.0, 100, 1, 0, 1.0, 0, 0.0])
        w.writerow(["NC_012920.1", 0.1, 1000, 0.0, 10.0, 100, 1, 0, 1.0, 0, 0.0])

    host_spec = HostSpec(
        host_taxid=9606,
        assembly="T2T-CHM13v2.0",
        accession="GCF_009914755.1",
        fcs_screened=True,
        hostile_masked_bowtie2_prefix="/db/Homo_sapiens",
        expected_host_class="Mammalia",
        sex_system="XY",
        chrX="NC_060947.1",
        chrY="NC_060948.1",
        mito="NC_012920.1",
        chrX_nonpar_len_bp=10000,
        chrY_nonpar_len_bp=10000,
        autosomal_length_bp=None,
        sex_check_supported=True,
    )
    from pathogen_disco.schemas.config import RunConfig

    sex_cfg = RunConfig(input_type=InputType.DNA, sex_min_autosomal_reads=1, sex_min_xy_reads=1)
    stream_df, _ = evaluate_sex_check("S_STREAM", InputType.DNA, host_spec, pileup_2, config=sex_cfg)
    ref_df, _ = evaluate_sex_check("S_REF", InputType.DNA, host_spec, ref_pileup, config=sex_cfg)

    assert stream_df["autosomal_reads"].item() == 2
    assert stream_df["autosomal_depth"].item() == pytest.approx(ref_df["autosomal_depth"].item(), abs=1e-6)
    assert abs(stream_df["x_autosome_ratio"].item() - ref_df["x_autosome_ratio"].item()) < 1e-4
    assert abs(stream_df["y_autosome_ratio"].item() - ref_df["y_autosome_ratio"].item()) < 1e-4

    # Empty-alignment BAM: header-only @SQ contigs still emitted with 0 counts
    empty_sam = tmp_path / "empty.sam"
    empty_sam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:NC_060925.1\tLN:5000\n@SQ\tSN:NC_060947.1\tLN:2000\n",
        encoding="utf-8",
    )
    empty_bam = tmp_path / "empty.bam"
    subprocess.run([samtools, "view", "-bS", "-o", str(empty_bam), str(empty_sam)], check=True)
    empty_pileup = tmp_path / "empty.pileup.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-bam",
            str(empty_bam),
            "--mode",
            "dna",
            "--out-nonhost-bam",
            str(tmp_path / "empty_nonhost.bam"),
            "--out-pileup",
            str(empty_pileup),
        ],
        check=True,
    )
    empty_df = read_metacoxi_coverage(empty_pileup)
    assert empty_df["ID"].to_list() == ["NC_060925.1", "NC_060947.1"]
    assert empty_df["Covered_bases"].to_list() == [0, 0]
    assert empty_df["Plus_reads"].to_list() == [0, 0]

    # --mode rna spliced N case: 30M500N30M (60/100=0.60 -> accepted in rna, rejected in dna; N excluded from Covered_bases)
    rna_sam = tmp_path / "rna.sam"
    rna_sam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:NC_060925.1\tLN:5000\n"
        f"r_spliced\t0\tNC_060925.1\t101\t60\t30M500N30M40S\t*\t0\t0\t{'A' * 100}\t{'I' * 100}\tNM:i:0\n",
        encoding="utf-8",
    )
    rna_bam = tmp_path / "rna.bam"
    subprocess.run([samtools, "view", "-bS", "-o", str(rna_bam), str(rna_sam)], check=True)

    rna_pileup = tmp_path / "rna.pileup.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-bam",
            str(rna_bam),
            "--mode",
            "rna",
            "--out-nonhost-bam",
            str(tmp_path / "rna_nonhost.bam"),
            "--out-pileup",
            str(rna_pileup),
        ],
        check=True,
    )
    rna_df = read_metacoxi_coverage(rna_pileup)
    assert rna_df["Plus_reads"].to_list() == [1]
    assert rna_df["Covered_bases"].to_list() == [60]

    dna_spliced_pileup = tmp_path / "dna_spliced.pileup.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-bam",
            str(rna_bam),
            "--mode",
            "dna",
            "--out-nonhost-bam",
            str(tmp_path / "dna_spliced_nonhost.bam"),
            "--out-pileup",
            str(dna_spliced_pileup),
        ],
        check=True,
    )
    dna_spliced_df = read_metacoxi_coverage(dna_spliced_pileup)
    assert dna_spliced_df["Plus_reads"].to_list() == [0]
    assert dna_spliced_df["Covered_bases"].to_list() == [0]


