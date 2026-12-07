"""Unit and integration tests for M1b bin/ scalability scripts and staging fallback."""

from __future__ import annotations

import gzip
import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest
from tests.e2e.conftest import write_taxdump

from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.schemas import read_unassembled_evidence, read_univec_hits
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.reports import EvidenceBasis, QuarantineStatus

REPO_ROOT = Path(__file__).resolve().parents[3]
BIN_DIR = REPO_ROOT / "bin"
STUB_TAXDUMP_DIR = REPO_ROOT / "tests" / "fixtures" / "stub" / "dbs" / "taxdump"


def _write_executable(path: Path, body: str) -> Path:
    path.write_text(body, encoding="utf-8")
    path.chmod(0o755)
    return path


def _parse_fasta(path: Path) -> list[tuple[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    records: list[tuple[str, str]] = []
    hdr: str | None = None
    seq_parts: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(seq_parts)))
            hdr = line[1:]
            seq_parts = []
        else:
            seq_parts.append(line)
    if hdr is not None:
        records.append((hdr, "".join(seq_parts)))
    return records


def _write_fastq(path: Path, reads: list[tuple[str, str]], *, gzipped: bool) -> Path:
    lines: list[str] = []
    for rid, seq in reads:
        qual = "I" * len(seq)
        lines.append(f"@{rid}\n{seq}\n+\n{qual}\n")
    payload = "".join(lines)
    if gzipped:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(payload)
    else:
        path.write_text(payload, encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# Permissions & Retired Script
# ---------------------------------------------------------------------------


def test_m1b_script_permissions_and_retired_verify_sh() -> None:
    """All M1b bin/ scripts have 0755 permissions and legacy verify_unassembled.sh is retired."""
    expected_scripts = [
        "run_univec_screen.sh",
        "split_fasta_balanced.py",
        "select_unasm_verify_reads.py",
        "verify_unassembled.py",
    ]
    for name in expected_scripts:
        script_path = BIN_DIR / name
        assert script_path.is_file(), f"Missing M1b script: {script_path}"
        mode = stat.S_IMODE(script_path.stat().st_mode)
        assert mode == 0o755, f"Expected 0755 mode for {script_path}, got {oct(mode)}"

    assert not (BIN_DIR / "verify_unassembled.sh").exists()


# ---------------------------------------------------------------------------
# 1. bin/run_univec_screen.sh
# ---------------------------------------------------------------------------


def test_run_univec_screen_syntax_and_staging_fallback(tmp_path: Path) -> None:
    """run_univec_screen.sh passes bash -n, falls back to NXF_TASK_WORKDIR, and sets TMPDIR."""
    script = BIN_DIR / "run_univec_screen.sh"
    subprocess.run(["bash", "-n", str(script)], check=True)

    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">c1\n" + ("ACGT" * 25) + "\n", encoding="utf-8")

    univec_dir = tmp_path / "univec_src"
    univec_dir.mkdir()
    (univec_dir / "UniVec_Core.nhr").write_text("nhr", encoding="utf-8")
    (univec_dir / "UniVec_Core.nin").write_text("nin", encoding="utf-8")
    univec_prefix = univec_dir / "UniVec_Core"

    # Mock blastn and check_jobfs_headroom.sh on PATH (independent of host free disk space)
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    headroom_log = tmp_path / "headroom.log"
    _write_executable(
        mock_bin / "check_jobfs_headroom.sh",
        f'#!/usr/bin/env bash\nprintf "%s\\n" "$*" > "{headroom_log}"\n',
    )
    capture_log = tmp_path / "blastn_env.log"
    _write_executable(
        mock_bin / "blastn",
        f"""#!/usr/bin/env bash
set -euo pipefail
DB_ARG=""
while [ $# -gt 0 ]; do
    case "$1" in
        -db) DB_ARG="$2"; shift 2 ;;
        *) shift 1 ;;
    esac
done
printf "TMPDIR=%s\\nDB=%s\\n" "${{TMPDIR:-}}" "${{DB_ARG}}" > "{capture_log}"
printf "c1\\t100\\tuv1\\tVector pUC19\\t99.0\\t90\\t1\\t90\\t1\\t90\\t1e-20\\t150.0\\n"
""",
    )

    nxf_workdir = tmp_path / "nxf_work"
    out_tsv = tmp_path / "out.univec.tsv"
    env = os.environ.copy()
    env.pop("PBS_JOBFS", None)
    env["NXF_TASK_WORKDIR"] = str(nxf_workdir)
    env["PATH"] = f"{mock_bin}:{BIN_DIR}:{env.get('PATH', '')}"

    subprocess.run(
        [
            "bash",
            str(script),
            "--contigs",
            str(contigs),
            "--univec-prefix",
            str(univec_prefix),
            "--threads",
            "2",
            "--out",
            str(out_tsv),
        ],
        env=env,
        check=True,
    )

    recorded = dict(
        line.split("=", 1) for line in capture_log.read_text(encoding="utf-8").splitlines()
    )
    assert recorded["TMPDIR"] == str(nxf_workdir)
    assert recorded["DB"] == str(nxf_workdir / "univec" / "UniVec_Core")
    assert headroom_log.read_text(encoding="utf-8").strip() == f"{nxf_workdir} {univec_dir} 5"
    assert (nxf_workdir / "univec" / "UniVec_Core.nhr").is_file()
    df = read_univec_hits(out_tsv)
    assert df.height == 1
    assert df["qseqid"].to_list() == ["c1"]

    # --stub and empty contigs exit 0 with header-only 12-col TSV
    stub_tsv = tmp_path / "stub.univec.tsv"
    subprocess.run(
        [
            "bash",
            str(script),
            "--contigs",
            str(contigs),
            "--out",
            str(stub_tsv),
            "--stub",
        ],
        env=env,
        check=True,
    )
    assert read_univec_hits(stub_tsv).height == 0

    empty_contigs = tmp_path / "empty.fa"
    empty_contigs.write_bytes(b"")
    empty_tsv = tmp_path / "empty.univec.tsv"
    subprocess.run(
        [
            "bash",
            str(script),
            "--contigs",
            str(empty_contigs),
            "--univec-prefix",
            str(univec_prefix),
            "--out",
            str(empty_tsv),
        ],
        env=env,
        check=True,
    )
    assert read_univec_hits(empty_tsv).height == 0


# ---------------------------------------------------------------------------
# 2. bin/split_fasta_balanced.py
# ---------------------------------------------------------------------------


def test_split_fasta_balanced_lpt_determinism_and_suffixes(tmp_path: Path) -> None:
    """split_fasta_balanced.py balances total bp via deterministic LPT and avoids .fa.fa."""
    script = BIN_DIR / "split_fasta_balanced.py"

    # Skewed contigs + equal-length contigs with different bases to test deterministic sha256 tie-break
    records_in = [
        ("c_huge_1", "A" * 10000),
        ("c_huge_2", "C" * 9000),
        ("c_med_1", "G" * 5000),
        ("c_med_2", "T" * 5000),
        ("c_eq_b", "T" * 2000),
        ("c_eq_a", "A" * 2000),
        ("c_small_1", "A" * 1000),
        ("c_small_2", "C" * 1000),
        ("c_small_3", "G" * 1000),
        ("c_small_4", "T" * 1000),
    ]
    in_fa = tmp_path / "Sample1.contigs.FASTA"
    in_fa.write_text("".join(f">{h}\n{s}\n" for h, s in records_in), encoding="utf-8")

    out1 = tmp_path / "out1"
    out2 = tmp_path / "out2"
    for out_dir in (out1, out2):
        subprocess.run(
            [
                sys.executable,
                str(script),
                "--in-fasta",
                str(in_fa),
                "--out-dir",
                str(out_dir),
                "--target-bp",
                "13000",
                "--min-chunks",
                "1",
                "--max-chunks",
                "12",
                "--ext",
                ".fa",
            ],
            check=True,
        )

    chunks1 = sorted(out1.iterdir())
    chunks2 = sorted(out2.iterdir())
    assert [p.name for p in chunks1] == [
        "Sample1.contigs.part_001.fa",
        "Sample1.contigs.part_002.fa",
        "Sample1.contigs.part_003.fa",
    ]
    assert [p.name for p in chunks1] == [p.name for p in chunks2]
    for p1, p2 in zip(chunks1, chunks2, strict=True):
        assert p1.read_bytes() == p2.read_bytes()
        assert ".fa.fa" not in p1.name

    # Total bp balance check: total 37000 bp across 3 chunks (~12333 bp ideal)
    chunk_bps = [sum(len(seq) for _, seq in _parse_fasta(p)) for p in chunks1]
    assert sum(chunk_bps) == sum(len(s) for _, s in records_in)
    assert max(chunk_bps) - min(chunk_bps) <= 2000

    # Missing both --target-bp and --target-records fails cleanly
    proc_missing_target = subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-fasta",
            str(in_fa),
            "--out-dir",
            str(tmp_path / "out_err"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_missing_target.returncode != 0

    # All records preserved 1:1
    out_records = [rec for p in chunks1 for rec in _parse_fasta(p)]
    assert sorted(out_records) == sorted(records_in)

    # Double suffix stripping on .faa -> never .faa.fa or .fa.fa
    faa_in = tmp_path / "S1.pyrodigal.faa"
    faa_in.write_text(">orf1\nMVKVGVNG\n>orf2\nMAKT\n", encoding="utf-8")
    out_faa = tmp_path / "out_faa"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-fasta",
            str(faa_in),
            "--out-dir",
            str(out_faa),
            "--prefix",
            "S1.orfs.fa.faa",
            "--target-records",
            "1",
            "--min-chunks",
            "1",
            "--max-chunks",
            "2",
            "--ext",
            "faa",
        ],
        check=True,
    )
    assert [p.name for p in sorted(out_faa.iterdir())] == [
        "S1.orfs.part_001.faa",
        "S1.orfs.part_002.faa",
    ]


def test_split_fasta_balanced_clamping_tiny_and_empty_inputs(tmp_path: Path) -> None:
    """split_fasta_balanced.py clamps 1..N chunks cleanly and emits empty.part_001 on 0-byte input."""
    script = BIN_DIR / "split_fasta_balanced.py"

    # Empty 0-byte input -> empty.part_001.fa (0 bytes)
    empty_fa = tmp_path / "empty.fa"
    empty_fa.write_bytes(b"")
    out_empty = tmp_path / "out_empty"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-fasta",
            str(empty_fa),
            "--out-dir",
            str(out_empty),
            "--target-bp",
            "1200000",
            "--min-chunks",
            "2",
            "--max-chunks",
            "12",
        ],
        check=True,
    )
    empty_files = list(out_empty.iterdir())
    assert [p.name for p in empty_files] == ["empty.part_001.fa"]
    assert empty_files[0].stat().st_size == 0

    # Tiny input: 1 sequence with --min-chunks 3 -> must clamp to 1 chunk (no empty bins)
    tiny_fa = tmp_path / "tiny.fna"
    tiny_fa.write_text(">only_one\nACGTACGT\n", encoding="utf-8")
    out_tiny = tmp_path / "out_tiny"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--in-fasta",
            str(tiny_fa),
            "--out-dir",
            str(out_tiny),
            "--target-records",
            "1",
            "--min-chunks",
            "3",
            "--max-chunks",
            "12",
        ],
        check=True,
    )
    tiny_files = list(out_tiny.iterdir())
    assert [p.name for p in tiny_files] == ["tiny.part_001.fa"]
    assert _parse_fasta(tiny_files[0]) == [("only_one", "ACGTACGT")]

    # Max chunks clamp across scatter targets (e.g., max-chunks 3, 2)
    many_fa = tmp_path / "many.fa"
    many_fa.write_text("".join(f">r{i}\n{'ACGT' * 10}\n" for i in range(20)), encoding="utf-8")
    for max_c in (2, 3, 12):
        out_c = tmp_path / f"out_max_{max_c}"
        subprocess.run(
            [
                sys.executable,
                str(script),
                "--in-fasta",
                str(many_fa),
                "--out-dir",
                str(out_c),
                "--target-records",
                "1",
                "--min-chunks",
                "1",
                "--max-chunks",
                str(max_c),
            ],
            check=True,
        )
        assert len(list(out_c.iterdir())) == max_c


# ---------------------------------------------------------------------------
# 3. bin/select_unasm_verify_reads.py
# ---------------------------------------------------------------------------


def test_select_unasm_verify_reads_col5_dispersion_and_caps(tmp_path: Path) -> None:
    """select_unasm_verify_reads.py computes real col-5 conf & dispersion, tiers, and caps."""
    script = BIN_DIR / "select_unasm_verify_reads.py"

    # Build a synthetic TaxDump with viral species + strain, bacteria, fungi, host
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (2697049, 2559587, "species"),
            (2697050, 2697049, "strain"),  # sub-species strain under 2697049
            (11072, 2559587, "species"),  # JEV (Tier 1 virus, 1 read pair)
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),  # E. coli (Tier 2 bacterium)
            (573, 2, "species"),  # K. pneumoniae (below min_read_pairs=3 -> excluded)
            (2759, 131567, "domain"),
            (4751, 2759, "kingdom"),
            (5476, 4751, "species"),  # C. albicans (Tier 2 fungi)
            (33208, 2759, "kingdom"),
            (9606, 33208, "species"),  # Homo sapiens (Tier 3 host)
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (2697049, "Severe acute respiratory syndrome coronavirus 2", "scientific name"),
            (2697050, "SARS-CoV-2 strain X", "scientific name"),
            (11072, "Japanese encephalitis virus", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (573, "Klebsiella pneumoniae", "scientific name"),
            (2759, "Eukaryota", "scientific name"),
            (4751, "Fungi", "scientific name"),
            (5476, "Candida albicans", "scientific name"),
            (33208, "Metazoa", "scientific name"),
            (9606, "Homo sapiens", "scientific name"),
        ],
    )

    # Distinct 120-bp non-overlapping sequences for dispersed viral reads
    base_bases = [
        "ACGTTGCATGCAACGTACGTAGCTAGCTAGCATGCATCGATCGATCGATCGTAGCTAGCATCGATCGTAGCTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCGATCGATCGTAGC",
        "TTGGCCAATTGGCCAATGCCGGATCCGATAGCATGCCTAGGCATGCGATCGTATTGGCCATGCATGCATGGCCAATTGGCCATAGCGATCGATGCTAGCTGACTGACTGACTGACTGACT",
        "CCCGGGTTTAAACCCGGGTTTAAAGCGATCGATGCTAGCATCGATCGTAGCTGACTGATCGATGCTAGCTGACTGATCGTAGCTGATCGATGCTAGCTGACTGATCGTAGCTAGCTGACT",
        "GAGAGAATTCGAGAGAATTCGATATCGAATTCGATATCGGATCCGAATTCGATATCGGATCCGAATTCAAGCTTGGATCCGATATCGGATCCAAGCTTGGATCCGATATCGAATTCGGAT",
    ]
    clonal_seq = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    clonal_snp = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAC"

    reads_r1: list[tuple[str, str]] = []
    k2_out_lines: list[str] = []

    # 3 dispersed SARS-CoV-2 reads (1 assigned to strain 2697050 -> must roll up to 2697049!)
    # Check A:N exclusion: 2697049:9 2697050:3 |:| 2697049:6 A:50 0:2 -> taxon=18, total=20 -> conf=0.90
    for idx in range(3):
        rid = f"v_sars_{idx}"
        reads_r1.append((f"{rid}/1 comment", base_bases[idx]))
        assigned = 2697050 if idx == 0 else 2697049
        k2_out_lines.append(
            f"C\t{rid}\t{assigned}\t120|120\t2697049:9 2697050:3 |:| 2697049:6 A:50 0:2"
        )

    # 1 dispersed JEV read (min_tier1_read_pairs=1 must retain it!)
    reads_r1.append(("v_jev_0/1", base_bases[3]))
    k2_out_lines.append("C\tv_jev_0\t11072\t120|120\t11072:15 0:5")

    # 10 clonal E. coli reads (9 identical + 1 single-SNP variant) -> bins == 1, ratio < 2.0
    for idx in range(10):
        rid = f"b_ecoli_{idx}"
        seq = clonal_snp if idx == 9 else clonal_seq
        reads_r1.append((f"{rid}/1", seq))
        k2_out_lines.append(f"C\t{rid}\t562\t120|120\t562:10 0:10")

    # 2 K. pneumoniae reads (Tier 2 with < min_read_pairs=3 -> must be excluded)
    for idx in range(2):
        rid = f"b_kp_{idx}"
        reads_r1.append((f"{rid}/1", base_bases[idx]))
        k2_out_lines.append(f"C\t{rid}\t573\t120|120\t573:20")

    # 4 dispersed C. albicans reads (Tier 2, cap=2) -> only 2 kept
    for idx in range(4):
        rid = f"f_cand_{idx}"
        # Reverse order confidences so sorting (-k2_conf, -len, sha256) picks idx=3, 2
        conf_kmers = 10 + idx * 3
        reads_r1.append((f"{rid}/1", base_bases[idx]))
        k2_out_lines.append(f"C\t{rid}\t5476\t120|120\t5476:{conf_kmers} 0:{30 - conf_kmers}")

    # 4 dispersed H. sapiens reads (Tier 3, cap=1)
    for idx in range(4):
        rid = f"h_hsap_{idx}"
        reads_r1.append((f"{rid}/1", base_bases[idx]))
        k2_out_lines.append(f"C\t{rid}\t9606\t120|120\t9606:15 0:5")

    # 1 unclassified read
    reads_r1.append(("unclass_0/1", clonal_seq))
    k2_out_lines.append("U\tunclass_0\t0\t120|120\t0:100")

    # Shuffle k2_out order vs R1 order to confirm order independence
    k2_out_path = tmp_path / "k2_out.tsv"
    k2_out_path.write_text("\n".join(reversed(k2_out_lines)) + "\n", encoding="utf-8")

    k2_report_path = tmp_path / "k2_report.tsv"
    k2_report_path.write_text(
        "\n".join(
            [
                "10.00\t3\t2\tS\t2697049\t  Severe acute respiratory syndrome coronavirus 2",
                "1.00\t1\t1\tS\t11072\t  Japanese encephalitis virus",
                "40.00\t10\t10\tS\t562\t  Escherichia coli",
                "8.00\t2\t2\tS\t573\t  Klebsiella pneumoniae",
                "16.00\t4\t4\tS\t5476\t  Candida albicans",
                "16.00\t4\t4\tS\t9606\t  Homo sapiens",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    r1_gz = _write_fastq(tmp_path / "unasm_R1.fastq.gz", reads_r1, gzipped=True)
    out_tsv = tmp_path / "S1_unasm_candidates.tsv"
    out_fa = tmp_path / "S1_unasm_candidates.fa"

    subprocess.run(
        [
            sys.executable,
            str(script),
            "--k2-out",
            str(k2_out_path),
            "--k2-report",
            str(k2_report_path),
            "--r1",
            str(r1_gz),
            "--taxdump-dir",
            str(td),
            "--total-read-pairs",
            "1000",
            "--min-read-pairs",
            "3",
            "--min-tier1-read-pairs",
            "1",
            "--tier1-cap",
            "100",
            "--tier2-cap",
            "2",
            "--tier3-cap",
            "1",
            "--max-reads",
            "10",
            "--out-tsv",
            str(out_tsv),
            "--out-fa",
            str(out_fa),
        ],
        check=True,
    )

    tsv_lines = out_tsv.read_text(encoding="utf-8").splitlines()
    header = tsv_lines[0].split("\t")
    assert header == [
        "taxid",
        "scientific_name",
        "read_pairs",
        "distinct_kmer_positions",
        "read_dispersion_kmer_bins",
        "rpm_total_reads",
        "reads_sampled_for_verify",
        "mean_k2_conf",
        "priority_tier",
        "is_tier1_candidate",
    ]
    rows_by_tid: dict[int, dict[str, str]] = {}
    for line in tsv_lines[1:]:
        cols = line.split("\t")
        row = dict(zip(header, cols, strict=True))
        rows_by_tid[int(row["taxid"])] = row

    # K. pneumoniae (2 pairs, Tier 2) excluded; JEV (1 pair, Tier 1) kept
    assert 573 not in rows_by_tid
    assert 11072 in rows_by_tid
    assert rows_by_tid[11072]["is_tier1_candidate"] == "true"
    assert rows_by_tid[11072]["priority_tier"] == "1"

    # SARS-CoV-2: k2_conf = 18/20 = 0.90, dispersed (bins == 3)
    assert rows_by_tid[2697049]["read_dispersion_kmer_bins"] == "3"
    assert float(rows_by_tid[2697049]["mean_k2_conf"]) == pytest.approx(0.90)
    assert rows_by_tid[2697049]["reads_sampled_for_verify"] == "3"

    # E. coli clonal stack: bins == 1, distinct_kmer_positions / read_pairs < 2.0, deduplicated to 2 reads
    ecoli = rows_by_tid[562]
    assert int(ecoli["read_dispersion_kmer_bins"]) == 1
    assert int(ecoli["distinct_kmer_positions"]) / int(ecoli["read_pairs"]) < 2.0
    assert int(ecoli["reads_sampled_for_verify"]) == 2
    assert ecoli["priority_tier"] == "2"

    # Tier caps enforced: C. albicans capped at 2 (top confidences f_cand_3, f_cand_2), H. sapiens at 1
    assert rows_by_tid[5476]["reads_sampled_for_verify"] == "2"
    assert rows_by_tid[9606]["reads_sampled_for_verify"] == "1"

    fa_records = _parse_fasta(out_fa)
    assert len(fa_records) == 3 + 1 + 2 + 2 + 1
    sars_hdrs = [h for h, _ in fa_records if "|k2_taxid=2697049|" in h]
    assert len(sars_hdrs) == 3
    assert all(h.endswith("|k2_conf=0.90") for h in sars_hdrs)
    cand_hdrs = [h.split("|")[0] for h, _ in fa_records if "|k2_taxid=5476|" in h]
    assert cand_hdrs == ["f_cand_3", "f_cand_2"]

    # Global --max-reads ceiling prioritizes Tier 1 first (e.g. max-reads=4 keeps all 4 Tier-1 reads!)
    out_tsv_cap = tmp_path / "cap_candidates.tsv"
    out_fa_cap = tmp_path / "cap_candidates.fa"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--k2-out",
            str(k2_out_path),
            "--k2-report",
            str(k2_report_path),
            "--r1",
            str(r1_gz),
            "--taxdump-dir",
            str(td),
            "--max-reads",
            "4",
            "--out-tsv",
            str(out_tsv_cap),
            "--out-fa",
            str(out_fa_cap),
        ],
        check=True,
    )
    cap_fa = _parse_fasta(out_fa_cap)
    assert len(cap_fa) == 4
    assert all("|k2_taxid=2697049|" in h or "|k2_taxid=11072|" in h for h, _ in cap_fa)


def test_select_unasm_verify_reads_empty_and_unclassified(tmp_path: Path) -> None:
    """select_unasm_verify_reads.py emits header-only TSV and 0-byte FASTA when empty/unclassified."""
    script = BIN_DIR / "select_unasm_verify_reads.py"
    k2_out = tmp_path / "k2_out.tsv"
    k2_out.write_text("U\tr1\t0\t150\t0:120\n", encoding="utf-8")
    k2_rep = tmp_path / "k2_report.tsv"
    k2_rep.write_text("100.0\t1\t1\tU\t0\tunclassified\n", encoding="utf-8")
    r1 = _write_fastq(tmp_path / "r1.fastq", [("r1", "ACGT" * 25)], gzipped=False)
    out_tsv = tmp_path / "empty_cand.tsv"
    out_fa = tmp_path / "empty_cand.fa"

    subprocess.run(
        [
            sys.executable,
            str(script),
            "--k2-out",
            str(k2_out),
            "--k2-report",
            str(k2_rep),
            "--r1",
            str(r1),
            "--out-tsv",
            str(out_tsv),
            "--out-fa",
            str(out_fa),
        ],
        check=True,
    )
    lines = out_tsv.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    assert lines[0].startswith("taxid\t")
    assert out_fa.stat().st_size == 0


# ---------------------------------------------------------------------------
# 4. bin/verify_unassembled.py + Core Schema / Consensus Integration
# ---------------------------------------------------------------------------


def test_verify_unassembled_stages_taxdump_fallback_and_consensus(tmp_path: Path) -> None:
    """verify_unassembled.py enforces dc-megablast & gated diamond fallbacks, TaxDump LCA, and schema."""
    script = BIN_DIR / "verify_unassembled.py"

    # Extend stub taxdump with a strain node under SARS-CoV-2 (2697049) so strain-vs-species is tested
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (11118, 2559587, "family"),
            (694002, 11118, "genus"),
            (2697049, 694002, "species"),
            (2697050, 2697049, "strain"),
            (11050, 2559587, "family"),
            (3044782, 11050, "genus"),
            (11072, 3044782, "species"),
            (10847, 10239, "species"),
            (3047779, 2559587, "species"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (1280, 2, "species"),
            (2759, 131567, "domain"),
            (33208, 2759, "kingdom"),
            (9606, 33208, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (694002, "Betacoronavirus", "scientific name"),
            (2697049, "Severe acute respiratory syndrome coronavirus 2", "scientific name"),
            (2697050, "SARS-CoV-2 strain Alpha", "scientific name"),
            (11050, "Flaviviridae", "scientific name"),
            (3044782, "Orthoflavivirus", "scientific name"),
            (11072, "Japanese encephalitis virus", "scientific name"),
            (10847, "Enterobacteria phage phiX174", "scientific name"),
            (3047779, "Cucumber green mottle mosaic virus", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (1280, "Staphylococcus aureus", "scientific name"),
            (2759, "Eukaryota", "scientific name"),
            (33208, "Metazoa", "scientific name"),
            (9606, "Homo sapiens", "scientific name"),
        ],
        merged=[(999999, 2697049)],
    )

    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")
    nt_prefix = nt_dir / "core_nt"

    viral_nt_dir = tmp_path / "viral_nt"
    viral_nt_dir.mkdir()
    (viral_nt_dir / "viral_nt.nal").write_text("TITLE viral_nt\n", encoding="utf-8")
    viral_nt_prefix = viral_nt_dir / "viral_nt"

    dmnd_db = tmp_path / "nr.dmnd"
    dmnd_db.write_bytes(b"DMND")

    # Candidates:
    # 1. 2697049 (SARS-CoV-2, Watchlist Tier 1, 2 dispersed reads):
    #    - r_sars_1 hits via megablast with merged+multi staxids "9606;999999" (confirm!)
    #    - r_sars_2 misses megablast, hits via dc-megablast with strain 2697050 ONLY when viral_nt is configured
    # 2. 11072 (JEV, Watchlist Tier 1, 1 dispersed read):
    #    - r_jev_1 misses megablast AND dc-megablast, hits via diamond blastx ONLY when fallback=true
    # 3. 3047779 (Cucumber virus, non-watchlist virus, 4 dispersed reads across 2 bins):
    #    - r_cuc_1 misses megablast, hits via dc-megablast when enabled; is_tier1_alert MUST stay false!
    # 4. 10847 (phiX174, non-watchlist virus, 1 dispersed read):
    #    - r_fp_1 hits Human 9606 in megablast (FP: reads_aligned=1, reads_taxon_confirmed=0!)
    # 5. 1280 (S. aureus, Tier 2 clonal stack, 1 read):
    #    - r_clonal_1 misses megablast -> MUST NOT be sent to dc-megablast or diamond!
    cand_tsv = tmp_path / "S1_unasm_candidates.tsv"
    cand_tsv.write_text(
        "\n".join(
            [
                "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\tmean_k2_conf\tpriority_tier\tis_tier1_candidate",
                "2697049\tSevere acute respiratory syndrome coronavirus 2\t4\t80\t4\t40.0\t4\t0.9000\t1\ttrue",
                "11072\tJapanese encephalitis virus\t1\t20\t2\t10.0\t1\t0.8500\t1\ttrue",
                "3047779\tCucumber green mottle mosaic virus\t4\t80\t2\t40.0\t1\t0.8200\t1\ttrue",
                "10847\tEnterobacteria phage phiX174\t1\t20\t2\t10.0\t1\t0.8000\t1\ttrue",
                "1280\tStaphylococcus aureus\t5\t8\t1\t50.0\t1\t0.7000\t2\tfalse",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    cand_fa = tmp_path / "S1_unasm_candidates.fa"
    cand_fa.write_text(
        "\n".join(
            [
                ">r_sars_1|k2_taxid=2697049|k2_conf=0.90",
                "ACGT" * 20,
                ">r_sars_1b|k2_taxid=2697049|k2_conf=0.89",
                "ACGA" * 20,
                ">r_sars_1c|k2_taxid=2697049|k2_conf=0.89",
                "ACGC" * 20,
                ">r_sars_2|k2_taxid=2697049|k2_conf=0.88",
                "TGCA" * 20,
                ">r_jev_1|k2_taxid=11072|k2_conf=0.85",
                "AACC" * 20,
                ">r_cuc_1|k2_taxid=3047779|k2_conf=0.82",
                "CCGG" * 20,
                ">r_fp_1|k2_taxid=10847|k2_conf=0.80",
                "GGTT" * 20,
                ">r_clonal_1|k2_taxid=1280|k2_conf=0.70",
                "AAAA" * 20,
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    invocations_log = tmp_path / "invocations.log"

    _write_executable(
        mock_bin / "blastn",
        f"""#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
task = args[args.index("-task") + 1]
db = Path(args[args.index("-db") + 1]).name
query = Path(args[args.index("-query") + 1]).read_text(encoding="utf-8")
qids = [line[1:].strip().split()[0] for line in query.splitlines() if line.startswith(">")]
with open({str(invocations_log)!r}, "a", encoding="utf-8") as log:
    log.write(f"blastn:{{task}}:{{db}}:" + ",".join(qids) + "\\n")

if task == "megablast":
    print("r_sars_1|k2_taxid=2697049|k2_conf=0.90\\t9606;999999\\t99.5\\t1e-30\\t145.0")
    print("r_sars_1b|k2_taxid=2697049|k2_conf=0.89\\t2697049\\t99.5\\t1e-30\\t145.0")
    print("r_sars_1c|k2_taxid=2697049|k2_conf=0.89\\t2697049\\t99.5\\t1e-30\\t145.0")
    print("r_fp_1|k2_taxid=10847|k2_conf=0.80\\t9606\\t98.0\\t1e-20\\t110.0")
elif task == "dc-megablast":
    assert "r_sars_1|k2_taxid=2697049|k2_conf=0.90" not in qids
    assert "r_fp_1|k2_taxid=10847|k2_conf=0.80" not in qids
    assert "r_clonal_1|k2_taxid=1280|k2_conf=0.70" not in qids
    if "r_sars_2|k2_taxid=2697049|k2_conf=0.88" in qids:
        print("r_sars_2|k2_taxid=2697049|k2_conf=0.88\\t2697050\\t91.2\\t2e-18\\t98.0")
    if "r_cuc_1|k2_taxid=3047779|k2_conf=0.82" in qids:
        print("r_cuc_1|k2_taxid=3047779|k2_conf=0.82\\t3047779\\t90.5\\t1e-16\\t92.0")
""",
    )
    _write_executable(
        mock_bin / "diamond",
        f"""#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
query = Path(args[args.index("--query") + 1]).read_text(encoding="utf-8")
qids = [line[1:].strip().split()[0] for line in query.splitlines() if line.startswith(">")]
with open({str(invocations_log)!r}, "a", encoding="utf-8") as log:
    log.write("diamond:" + ",".join(qids) + "\\n")
assert qids == ["r_jev_1|k2_taxid=11072|k2_conf=0.85"]
print("r_jev_1|k2_taxid=11072|k2_conf=0.85\\t11072\\t88.0\\t5e-14\\t82.0")
""",
    )

    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"

    # Run A (P0 default): full core_nt with dc_megablast=false & dmnd_fallback=false -> ONLY megablast runs
    out_default = tmp_path / "S1.default.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_prefix),
            "--dmnd-db",
            str(dmnd_db),
            "--threads",
            "2",
            "--out",
            str(out_default),
        ],
        env=env,
        check=True,
    )
    log_a = invocations_log.read_text(encoding="utf-8").splitlines()
    assert len(log_a) == 1
    assert log_a[0].startswith("blastn:megablast:core_nt:")
    df_a = read_unassembled_evidence(out_default)
    by_tid_a = {int(r["taxid"]): r for r in df_a.iter_rows(named=True)}
    assert by_tid_a[2697049]["verified_by_alignment"] is True
    assert by_tid_a[2697049]["reads_taxon_confirmed"] == 3
    assert by_tid_a[2697049]["is_tier1_alert"] is True
    assert by_tid_a[11072]["verified_by_alignment"] is False
    assert by_tid_a[11072]["best_hit_evalue"] is None
    assert by_tid_a[3047779]["verified_by_alignment"] is False
    assert by_tid_a[3047779]["is_tier1_alert"] is False
    # phiX174 FP hit: aligned=1, confirmed=0, unverified!
    assert by_tid_a[10847]["reads_aligned"] == 1
    assert by_tid_a[10847]["reads_taxon_confirmed"] == 0
    assert by_tid_a[10847]["verified_by_alignment"] is False
    assert by_tid_a[10847]["best_hit_taxid"] == 0
    assert by_tid_a[10847]["best_pident"] == 0.0
    assert by_tid_a[10847]["is_tier1_alert"] is False

    # Run B: opt-in --unasm_verify_dc_megablast true on full core_nt enforces strict taxon gate
    # (0 megablast hits AND >=3 pairs across >=2 bins -> ONLY 3047779 qualifies, NOT 2697049 or 11072!)
    invocations_log.unlink()
    out_strict_dc = tmp_path / "S1.strict_dc.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_prefix),
            "--unasm_verify_dc_megablast",
            "true",
            "--threads",
            "2",
            "--out",
            str(out_strict_dc),
        ],
        env=env,
        check=True,
    )
    log_b = invocations_log.read_text(encoding="utf-8").splitlines()
    assert len(log_b) == 2
    assert log_b[1] == "blastn:dc-megablast:core_nt:r_cuc_1|k2_taxid=3047779|k2_conf=0.82"
    df_b = read_unassembled_evidence(out_strict_dc)
    by_tid_b = {int(r["taxid"]): r for r in df_b.iter_rows(named=True)}
    assert by_tid_b[3047779]["verified_by_alignment"] is True
    # Non-watchlist virus is Stage-2 eligible yet NEVER marked is_tier1_alert=true!
    assert by_tid_b[3047779]["is_tier1_alert"] is False

    # Run C: compact --viral-nt-prefix auto-runs dc-megablast + --unasm_verify_dmnd_fallback true rescues JEV
    invocations_log.unlink()
    out_with_dmnd = tmp_path / "S1.with_dmnd.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_prefix),
            "--viral-nt-prefix",
            str(viral_nt_prefix),
            "--dmnd-db",
            str(dmnd_db),
            "--unasm_verify_dmnd_fallback",
            "true",
            "--threads",
            "2",
            "--out",
            str(out_with_dmnd),
        ],
        env=env,
        check=True,
    )
    log_c = invocations_log.read_text(encoding="utf-8").splitlines()
    assert len(log_c) == 3
    assert (
        log_c[1]
        == "blastn:dc-megablast:viral_nt:r_sars_2|k2_taxid=2697049|k2_conf=0.88,r_jev_1|k2_taxid=11072|k2_conf=0.85,r_cuc_1|k2_taxid=3047779|k2_conf=0.82"
    )
    assert log_c[2] == "diamond:r_jev_1|k2_taxid=11072|k2_conf=0.85"

    df_c = read_unassembled_evidence(out_with_dmnd)
    by_tid_c = {int(r["taxid"]): r for r in df_c.iter_rows(named=True)}
    assert by_tid_c[2697049]["reads_taxon_confirmed"] == 4
    assert by_tid_c[2697049]["verified_fraction"] == pytest.approx(1.0)
    assert by_tid_c[2697049]["is_tier1_alert"] is True
    assert by_tid_c[11072]["verified_by_alignment"] is True
    assert by_tid_c[11072]["best_hit_taxid"] == 11072
    assert by_tid_c[11072]["best_hit_evalue"] == pytest.approx(5e-14)
    assert by_tid_c[11072]["is_tier1_alert"] is False
    assert by_tid_c[3047779]["verified_by_alignment"] is True
    assert by_tid_c[3047779]["is_tier1_alert"] is False

    # End-to-end ingestion into run_consensus()
    cfg = RunConfig(
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
    )
    _contigs, calls, _status = run_consensus(
        sample_id="S1",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=td,
        config=cfg,
        unassembled_path=out_with_dmnd,
    )
    calls_by_tid = {c.taxid: c for c in calls}
    assert calls_by_tid[2697049].quarantine_status == QuarantineStatus.CLEAN
    assert calls_by_tid[2697049].evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
    assert calls_by_tid[2697049].is_tier1_alert is True
    assert "HIGH_CONSEQUENCE_TRACE_ALERT" in calls_by_tid[2697049].warnings

    assert calls_by_tid[11072].quarantine_status == QuarantineStatus.CLEAN
    assert calls_by_tid[11072].evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
    assert calls_by_tid[11072].is_tier1_alert is True

    # BLASTn-disproved unverified Kraken2 ghost (10847) is quarantined with 0 attributed reads/RPM
    assert calls_by_tid[10847].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert calls_by_tid[10847].evidence_basis == EvidenceBasis.READ_ONLY_KMER
    assert calls_by_tid[10847].is_tier1_alert is False
    assert calls_by_tid[10847].total_reads_attributed == 0
    assert calls_by_tid[10847].rpm_total_reads == 0.0

    assert calls_by_tid[1280].quarantine_status == QuarantineStatus.CLONAL_STACK_ARTIFACT
    assert calls_by_tid[1280].total_reads_attributed == 0
    assert calls_by_tid[1280].rpm_total_reads == 0.0

    # --stub and empty candidates TSV
    out_stub = tmp_path / "S1.stub.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--out",
            str(out_stub),
            "--stub",
        ],
        check=True,
    )
    df_stub = read_unassembled_evidence(out_stub)
    assert df_stub.height == 5
    assert all(df_stub["verified_by_alignment"].to_list())

    empty_tsv = tmp_path / "empty_cand.tsv"
    empty_tsv.write_text(
        "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\n",
        encoding="utf-8",
    )
    empty_fa = tmp_path / "empty_cand.fa"
    empty_fa.write_bytes(b"")
    out_empty = tmp_path / "S1.empty.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(empty_tsv),
            "--candidates-fa",
            str(empty_fa),
            "--out",
            str(out_empty),
        ],
        check=True,
    )
    assert read_unassembled_evidence(out_empty).height == 0


def test_verify_unassembled_exit_propagation_no_swallowed_oom(tmp_path: Path) -> None:
    """verify_unassembled.py propagates non-zero / OOM (137) exit codes loudly."""
    script = BIN_DIR / "verify_unassembled.py"
    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")
    dmnd_db = tmp_path / "nr.dmnd"
    dmnd_db.write_bytes(b"DMND")

    cand_tsv = tmp_path / "cand.tsv"
    cand_tsv.write_text(
        "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\n"
        "2697049\tSARS-CoV-2\t1\t20\t2\t10.0\n",
        encoding="utf-8",
    )
    cand_fa = tmp_path / "cand.fa"
    cand_fa.write_text(">r1|k2_taxid=2697049|k2_conf=0.90\nACGTACGTACGTACGT\n", encoding="utf-8")

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    _write_executable(mock_bin / "blastn", "#!/usr/bin/env bash\nexit 137\n")
    _write_executable(mock_bin / "diamond", "#!/usr/bin/env bash\nexit 42\n")

    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"

    proc_oom = subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(STUB_TAXDUMP_DIR),
            "--nt-prefix",
            str(nt_dir / "core_nt"),
            "--out",
            str(tmp_path / "oom.tsv"),
        ],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_oom.returncode == 137

    # Also test diamond failure when BLAST db is absent and dmnd fallback is enabled
    proc_dmnd = subprocess.run(
        [
            sys.executable,
            str(script),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(STUB_TAXDUMP_DIR),
            "--dmnd-db",
            str(dmnd_db),
            "--unasm_verify_dmnd_fallback",
            "true",
            "--out",
            str(tmp_path / "dmnd_err.tsv"),
        ],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_dmnd.returncode == 42


def test_select_and_verify_chained_waterfill_and_watchlist(tmp_path: Path) -> None:
    """Chained select_unasm_verify_reads -> verify_unassembled honors watchlist, demotion, and water-filling."""
    select_script = BIN_DIR / "select_unasm_verify_reads.py"
    verify_script = BIN_DIR / "verify_unassembled.py"

    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),  # E. coli (Tier 2 unless demoted)
            (573, 2, "species"),  # K. pneumoniae (Tier 2)
            (1280, 2, "species"),  # S. aureus (Tier 2)
            (487, 2, "species"),  # N. meningitidis (or custom watchlist)
        ],
        names=[
            (1, "root", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (573, "Klebsiella pneumoniae", "scientific name"),
            (1280, "Staphylococcus aureus", "scientific name"),
            (487, "Neisseria meningitidis", "scientific name"),
        ],
    )

    watchlist = tmp_path / "watchlist.txt"
    watchlist.write_text("# custom watchlist\n487\n", encoding="utf-8")
    commensals = tmp_path / "commensals.txt"
    commensals.write_text("taxid\n562\n", encoding="utf-8")

    seqs = [
        "ACGTTGCATGCAACGTACGTAGCTAGCTAGCATGCATCGATCGATCGATCGTAGCTAGCATCGATCGTAGCTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCGATCGATCGTAGC",
        "TTGGCCAATTGGCCAATGCCGGATCCGATAGCATGCCTAGGCATGCGATCGTATTGGCCATGCATGCATGGCCAATTGGCCATAGCGATCGATGCTAGCTGACTGACTGACTGACTGACT",
        "CCCGGGTTTAAACCCGGGTTTAAAGCGATCGATGCTAGCATCGATCGTAGCTGACTGATCGATGCTAGCTGACTGATCGTAGCTGATCGATGCTAGCTGACTGATCGTAGCTAGCTGACT",
        "GAGAGAATTCGAGAGAATTCGATATCGAATTCGATATCGGATCCGAATTCGATATCGGATCCGAATTCAAGCTTGGATCCGATATCGGATCCAAGCTTGGATCCGATATCGAATTCGGAT",
    ]

    r1_reads: list[tuple[str, str]] = []
    k2_out_lines: list[str] = []

    # 1 watchlist pathogen read (487) -> Tier 1
    r1_reads.append(("w_1", seqs[0]))
    k2_out_lines.append("C\tw_1\t487\t120\t487:20")
    # 3 reads each for Tier 2 bacteria (573, 1280) and demoted Tier 3 bacterium (562)
    for tid, tag in ((573, "kp"), (1280, "sa"), (562, "ec")):
        for i in range(3):
            rid = f"{tag}_{i}"
            r1_reads.append((rid, seqs[i]))
            k2_out_lines.append(f"C\t{rid}\t{tid}\t120\t{tid}:20")

    r1_fq = _write_fastq(tmp_path / "r1.fastq", r1_reads, gzipped=False)
    k2_out = tmp_path / "k2_out.tsv"
    k2_out.write_text("\n".join(k2_out_lines) + "\n", encoding="utf-8")
    k2_rep = tmp_path / "k2_rep.tsv"
    k2_rep.write_text(
        "\n".join(
            [
                "10.0\t1\t1\tS\t487\t  Neisseria meningitidis",
                "30.0\t3\t3\tS\t573\t  Klebsiella pneumoniae",
                "30.0\t3\t3\tS\t1280\t  Staphylococcus aureus",
                "30.0\t3\t3\tS\t562\t  Escherichia coli",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    cand_tsv = tmp_path / "cand.tsv"
    cand_fa = tmp_path / "cand.fa"
    # Budget = 3 reads: 1 goes to Tier 1 (487), 2 remaining water-fill 1+1 across Tier 2 (573, 1280);
    # demoted Tier 3 (562) gets 0 reads under tight budget!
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
            "--tier1-watchlist",
            str(watchlist),
            "--commensal-taxids",
            str(commensals),
            "--max-reads",
            "3",
            "--out-tsv",
            str(cand_tsv),
            "--out-fa",
            str(cand_fa),
        ],
        check=True,
    )

    lines = cand_tsv.read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split("\t")
    rows = {
        int(row["taxid"]): row
        for row in (dict(zip(hdr, ln.split("\t"), strict=True)) for ln in lines[1:])
    }
    assert rows[487]["priority_tier"] == "1"
    assert rows[487]["reads_sampled_for_verify"] == "1"
    assert rows[573]["priority_tier"] == "2"
    assert rows[573]["reads_sampled_for_verify"] == "1"
    assert rows[1280]["priority_tier"] == "2"
    assert rows[1280]["reads_sampled_for_verify"] == "1"
    assert rows[562]["priority_tier"] == "3"
    assert rows[562]["reads_sampled_for_verify"] == "0"

    # Chain directly into verify_unassembled.py with mock blastn confirming 487 & 573
    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nhr").write_text("nhr", encoding="utf-8")
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    _write_executable(
        mock_bin / "blastn",
        """#!/usr/bin/env python3
import sys
from pathlib import Path
args = sys.argv[1:]
task = args[args.index("-task") + 1]
if task == "megablast":
    query = Path(args[args.index("-query") + 1]).read_text(encoding="utf-8")
    for line in query.splitlines():
        if line.startswith(">w_1|"):
            qid = line[1:].strip().split()[0]
            print(f"{qid}\\t487\\t99.0\\t1e-25\\t120.0")
        elif line.startswith(">kp_"):
            qid = line[1:].strip().split()[0]
            print(f"{qid}\\t573\\t99.0\\t1e-25\\t120.0")
""",
    )
    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"

    ev_tsv = tmp_path / "S2.unassembled_evidence.tsv"
    subprocess.run(
        [
            sys.executable,
            str(verify_script),
            "--sample-id",
            "S2",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_dir / "core_nt"),
            "--tier1-watchlist",
            str(watchlist),
            "--out",
            str(ev_tsv),
        ],
        env=env,
        check=True,
    )
    ev_df = read_unassembled_evidence(ev_tsv)
    ev_by_tid = {int(r["taxid"]): r for r in ev_df.iter_rows(named=True)}
    assert ev_by_tid[487]["is_tier1_alert"] is False
    assert ev_by_tid[487]["verified_by_alignment"] is True
    assert ev_by_tid[573]["is_tier1_alert"] is False
    assert ev_by_tid[573]["verified_by_alignment"] is True
    assert ev_by_tid[562]["reads_sampled_for_verify"] == 0
    assert ev_by_tid[562]["verified_fraction"] == 0.0

    _contigs, calls, _status = run_consensus(
        sample_id="S2",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=td,
        unassembled_path=ev_tsv,
    )
    calls_by_tid = {c.taxid: c for c in calls}
    assert calls_by_tid[487].quarantine_status == QuarantineStatus.CLONAL_STACK_ARTIFACT
    assert calls_by_tid[487].is_tier1_alert is False
    assert calls_by_tid[573].evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
    assert calls_by_tid[562].evidence_basis == EvidenceBasis.READ_ONLY_KMER
    assert calls_by_tid[562].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert calls_by_tid[562].total_reads_attributed == 0
    assert calls_by_tid[562].rpm_total_reads == 0.0
