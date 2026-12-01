"""Tier 5 white-box adversarial regression suite covering F-01 through F-13."""

from __future__ import annotations

import csv
import gzip
import json
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import polars as pl
import pytest
import yaml
from pydantic import ValidationError
from typer.testing import CliRunner

from pathogen_disco.accounting.gadi_su import parse_duration_sec, parse_mem_gb, run_accounting
from pathogen_disco.cli import app
from pathogen_disco.consensus.batch_qc import _load_batch_manifest, run_batch_qc
from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.consensus.orf_map import run_build_orf_map
from pathogen_disco.consensus.shadow_audit import run_shadow_audit
from pathogen_disco.consensus.taxdump import is_descendant_or_equal, load_taxdump, strict_lca
from pathogen_disco.preflight.checks import run_preflight
from pathogen_disco.qc import run_qc_host
from pathogen_disco.qc.metacoxi import profile_metacoxi
from pathogen_disco.qc.read_retention import evaluate_read_retention
from pathogen_disco.qc.sex_check import evaluate_sex_check
from pathogen_disco.reporting.exporter import run_report
from pathogen_disco.schemas.config import (
    BatchManifestRow,
    InputType,
    RunConfig,
    RunMode,
    SampleContext,
    SpecimenClass,
)
from pathogen_disco.schemas.evidence import (
    ABUNDANCE_COLS,
    BLAST_OUTFMT6_COLS,
    CDD_OUTFMT6_COLS,
    DIAMOND_OUTFMT6_COLS,
    ORF_MAP_COLS,
    PER_BASE_COVERAGE_COLS,
    RDNA_TAG_COLS,
    REPEAT_SCREEN_COLS,
    UNASSEMBLED_COLS,
    UNIVEC_COLS,
    SchemaValidationError,
    read_abundance,
    read_blast_hits,
    read_cdd_hits,
    read_diamond_hits,
    read_per_base_coverage,
    read_rdna_tags,
    read_repeat_screen,
    read_unassembled_evidence,
    read_univec_hits,
)
from pathogen_disco.schemas.manifest import HostSpec
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    EvidenceBasis,
    KingdomGroup,
    QCStatus,
    QuarantineStatus,
    TaxonSummaryCall,
)

_PILEUP_COLS = [
    "#ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
]


def _write_tsv(path: Path, headers: list[str], rows: list[list[Any]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(headers)
        for row in rows:
            writer.writerow(row)
    return path


def _write_taxdump(
    root: Path,
    *,
    nodes: list[tuple[int, int, str]],
    names: list[tuple[int, str, str]],
    merged: Sequence[tuple[int, int]] = (),
    delnodes: Sequence[int] = (),
) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    (root / "nodes.dmp").write_text(
        "".join(f"{tid}\t|\t{pid}\t|\t{rank}\t|\n" for tid, pid, rank in nodes),
        encoding="utf-8",
    )
    (root / "names.dmp").write_text(
        "".join(f"{tid}\t|\t{name}\t|\t\t|\t{cls}\t|\n" for tid, name, cls in names),
        encoding="utf-8",
    )
    (root / "merged.dmp").write_text(
        "".join(f"{old}\t|\t{new}\t|\n" for old, new in merged),
        encoding="utf-8",
    )
    (root / "delnodes.dmp").write_text(
        "".join(f"{tid}\t|\n" for tid in delnodes),
        encoding="utf-8",
    )
    return root


# ---------------------------------------------------------------------------
# F-01: Negative pileup / fastp / CLI retention counts
# ---------------------------------------------------------------------------


def test_qc_rejects_negative_pileup_and_fastp_metrics(tmp_path: Path) -> None:
    meta_tsv = _write_tsv(
        tmp_path / "meta.tsv",
        [
            "Accession",
            "Sequence_Length",
            "Kingdom",
            "Kingdom_Taxid",
            "Phylum",
            "Phylum_Taxid",
            "Class",
            "Class_Taxid",
            "Order",
            "Order_Taxid",
            "Family",
            "Family_Taxid",
            "Genus",
            "Genus_Taxid",
            "Species",
            "Species_Taxid",
            "MitochondrialGeneticCode",
            "host",
        ],
        [
            [
                "ACC_HUMAN",
                1500,
                "Metazoa",
                33208,
                "Chordata",
                7711,
                "Mammalia",
                40674,
                "Primates",
                9443,
                "Hominidae",
                9604,
                "Homo",
                9605,
                "Homo sapiens",
                9606,
                2,
                "human",
            ]
        ],
    )

    neg_plus = _write_tsv(
        tmp_path / "coi_neg_plus.tsv",
        _PILEUP_COLS,
        [["ACC_HUMAN", 10.0, 1500, 0.42, 80.0, 1200, -10, 100, 0.42, 10.0, 1.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        profile_metacoxi("S1", RunMode.CLINICAL, neg_plus, meta_tsv, declared_host_taxid=9606)

    neg_fold = _write_tsv(
        tmp_path / "coi_neg_fold.tsv",
        _PILEUP_COLS,
        [["ACC_HUMAN", -5.0, 1500, 0.42, 80.0, 1200, 50, 50, 0.42, 10.0, 1.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        profile_metacoxi("S1", RunMode.CLINICAL, neg_fold, meta_tsv, declared_host_taxid=9606)

    human_spec = HostSpec(
        host_taxid=9606,
        assembly="GRCh38",
        accession="GCF_000001405.40",
        hostile_masked_bowtie2_prefix="/tmp/human_masked",
        expected_host_class="Mammalia",
        sex_check_supported=True,
        sex_system="XY",
        chrX="NC_060947.1",
        chrY="NC_060948.1",
        chrX_nonpar_len_bp=150_000_000,
        chrY_nonpar_len_bp=25_000_000,
    )
    neg_sex_reads = _write_tsv(
        tmp_path / "sex_neg_reads.tsv",
        _PILEUP_COLS,
        [
            ["NC_060925.1", 20.0, 248_000_000, 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 10.0, 151_000_000, 0.40, 50.0, 30_000, 1000, 1000, 0.40, 10.0, 1.0],
            ["NC_060948.1", 5.0, 59_000_000, 0.40, 50.0, 15_000, -500, 0, 0.40, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        evaluate_sex_check("S1", InputType.DNA, human_spec, neg_sex_reads)

    neg_sex_len = _write_tsv(
        tmp_path / "sex_neg_len.tsv",
        _PILEUP_COLS,
        [
            ["NC_060925.1", 20.0, -100, 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 10.0, 151_000_000, 0.40, 50.0, 30_000, 1000, 1000, 0.40, 10.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        evaluate_sex_check("S1", InputType.DNA, human_spec, neg_sex_len)

    neg_fastp_reads = tmp_path / "fastp_neg_reads.json"
    neg_fastp_reads.write_text(
        json.dumps({"summary": {"after_filtering": {"total_reads": -500}}}),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="fastp"):
        evaluate_read_retention("S1", RunMode.CLINICAL, InputType.DNA, fastp_json=neg_fastp_reads)

    neg_fastp_polyx = tmp_path / "fastp_neg_polyx.json"
    neg_fastp_polyx.write_text(
        json.dumps(
            {
                "summary": {"after_filtering": {"total_reads": 1000}},
                "filtering_result": {"too_short_reads": -10},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="fastp"):
        evaluate_read_retention("S1", RunMode.CLINICAL, InputType.DNA, fastp_json=neg_fastp_polyx)

    with pytest.raises(SchemaValidationError, match="Negative"):
        evaluate_read_retention("S1", RunMode.CLINICAL, InputType.DNA, phix_removed=-1)

    with pytest.raises(ValidationError):
        QCStatus(sample_id="S1", phix_reads_removed=-1)


# ---------------------------------------------------------------------------
# F-02: Single corrupt/NaN/Inf/negative row in evidence TSVs fails loud
# ---------------------------------------------------------------------------


def test_evidence_single_bad_or_nan_row_fails_loud(tmp_path: Path) -> None:
    blast_bad_str = _write_tsv(
        tmp_path / "blast_50pct_bad.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg1",
                1000,
                "ACC_1",
                "Klebsiella",
                99.0,
                900,
                1,
                900,
                1,
                900,
                1e-100,
                1500.0,
                573,
                "Bacteria",
            ],
            [
                "ctg2",
                1000,
                "ACC_2",
                "Klebsiella",
                99.0,
                900,
                1,
                900,
                1,
                900,
                1e-100,
                "NOT_A_NUM",
                573,
                "Bacteria",
            ],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Numeric coercion failure"):
        read_blast_hits(blast_bad_str)

    blast_nan_pident = _write_tsv(
        tmp_path / "blast_50pct_nan.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg1",
                1000,
                "ACC_1",
                "Klebsiella",
                99.0,
                900,
                1,
                900,
                1,
                900,
                1e-100,
                1500.0,
                573,
                "Bacteria",
            ],
            [
                "ctg2",
                1000,
                "ACC_2",
                "Klebsiella",
                "NaN",
                900,
                1,
                900,
                1,
                900,
                1e-100,
                1500.0,
                573,
                "Bacteria",
            ],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Numeric coercion failure"):
        read_blast_hits(blast_nan_pident)

    abund_inf = _write_tsv(
        tmp_path / "abund_inf.tsv",
        [
            "contig_id",
            "contig_len_bp",
            "mapped_reads",
            "rpm_total_reads",
            "tpm_nonhost",
            "mean_depth",
            "median_depth",
            "coverage_breadth_pct",
        ],
        [
            ["ctg1", 1000, 100, 10.0, 100.0, 15.0, 15.0, 95.0],
            ["ctg2", 1000, 50, "Inf", "NaN", 5.0, 5.0, 80.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Numeric coercion failure"):
        read_abundance(abund_inf)

    abund_neg = _write_tsv(
        tmp_path / "abund_neg.tsv",
        [
            "contig_id",
            "contig_len_bp",
            "mapped_reads",
            "rpm_total_reads",
            "tpm_nonhost",
            "mean_depth",
            "median_depth",
            "coverage_breadth_pct",
        ],
        [
            ["ctg1", 1000, 100, 10.0, 100.0, 15.0, 15.0, 95.0],
            ["ctg2", 1000, -50, 10.0, 100.0, 5.0, 5.0, 80.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_abundance(abund_neg)

    abund_zero_len = _write_tsv(
        tmp_path / "abund_zero_len.tsv",
        [
            "contig_id",
            "contig_len_bp",
            "mapped_reads",
            "rpm_total_reads",
            "tpm_nonhost",
            "mean_depth",
            "median_depth",
            "coverage_breadth_pct",
        ],
        [["ctg1", 0, 100, 10.0, 100.0, 15.0, 15.0, 95.0]],
    )
    with pytest.raises(SchemaValidationError, match="contig_len_bp"):
        read_abundance(abund_zero_len)


# ---------------------------------------------------------------------------
# F-03: Sub-species strain without species node: corroboration & rRNA cap
# ---------------------------------------------------------------------------


def test_consensus_strain_without_species_corroboration_and_rrna_cap(tmp_path: Path) -> None:
    td = _write_taxdump(
        tmp_path / "td_strain",
        nodes=[
            (1, 1, "no rank"),
            (2, 1, "superkingdom"),
            (543, 2, "family"),
            (561, 543, "genus"),
            (511145, 561, "strain"),
        ],
        names=[
            (1, "root", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (543, "Enterobacteriaceae", "scientific name"),
            (561, "Escherichia", "scientific name"),
            (511145, "Escherichia coli str. K-12 substr. MG1655", "scientific name"),
        ],
    )
    blast_tsv = _write_tsv(
        tmp_path / "blast.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg_main",
                1500,
                "ACC_1",
                "E. coli K12",
                99.5,
                1400,
                1,
                1400,
                1,
                1400,
                0.0,
                2600.0,
                511145,
                "Bacteria",
            ],
            [
                "ctg_hk",
                1200,
                "ACC_2",
                "E. coli K12 dnaK",
                99.2,
                1100,
                1,
                1100,
                1,
                1100,
                0.0,
                2000.0,
                511145,
                "Bacteria",
            ],
            [
                "ctg_rrna",
                1500,
                "ACC_3",
                "E. coli K12 16S rRNA",
                99.0,
                1400,
                1,
                1400,
                1,
                1400,
                0.0,
                2500.0,
                511145,
                "Bacteria",
            ],
        ],
    )
    orf_tsv = _write_tsv(
        tmp_path / "orf_map.tsv",
        ORF_MAP_COLS,
        [
            ["ctg_hk_1", "1_1", "ctg_hk", 1, 1, 900, "+", 900, 300, True],
        ],
    )
    cdd_tsv = _write_tsv(
        tmp_path / "cdd.tsv",
        CDD_OUTFMT6_COLS,
        [["ctg_hk_1", 1, 280, "PFAM00012", "HSP70 conserved chaperone", 1e-80, 300.0, 95.0]],
    )
    rdna_tsv = _write_tsv(
        tmp_path / "rdna.tsv",
        ["contig_id", "marker_type", "aligned_bp", "contig_cov_frac", "pident", "is_full_length"],
        [["ctg_rrna", "16S", 1350, 0.90, 99.0, True]],
    )

    out_dir = tmp_path / "out"
    records, calls, status = run_consensus(
        sample_id="S_STRAIN",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=td,
        blast_paths=[blast_tsv],
        orf_map_path=orf_tsv,
        cdd_paths=[cdd_tsv],
        rdna_tags_path=rdna_tsv,
        out_dir=out_dir,
    )
    assert status == "COMPLETED"
    by_cid = {r.contig_id: r for r in records}
    assert by_cid["ctg_main"].final_taxid == 511145
    assert by_cid["ctg_main"].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    # ctg_hk must be corroborated at 511145 (strain) instead of capped to genus 561
    assert by_cid["ctg_hk"].final_taxid == 511145
    assert by_cid["ctg_hk"].is_conserved_housekeeping is False
    # ctg_rrna must be capped from strain (511145) up to genus (561)
    assert by_cid["ctg_rrna"].final_taxid == 561
    assert by_cid["ctg_rrna"].final_rank == "genus"
    assert any(c.taxid == 511145 for c in calls)


# ---------------------------------------------------------------------------
# F-04: build-orf-map -> consensus TransDecoder prodigal_id handoff
# ---------------------------------------------------------------------------


def test_build_orf_map_to_consensus_transdecoder_prodigal_id_handoff(tmp_path: Path) -> None:
    td = _write_taxdump(
        tmp_path / "td_orf",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (11072, 10239, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (11072, "Japanese encephalitis virus", "scientific name"),
        ],
    )
    td_gff = tmp_path / "transdecoder.gff3"
    td_gff.write_text(
        "##gff-version 3\nctg1\ttransdecoder\tCDS\t100\t999\t100.0\t+\t0\tID=cds.td1;Parent=m.1\n",
        encoding="utf-8",
    )
    orf_pq = tmp_path / "orf_map.parquet"
    orf_df = run_build_orf_map(
        sample_id="S_TD",
        transdecoder_gff=td_gff,
        min_aa_len=30,
        out_parquet=orf_pq,
    )
    assert orf_df.height == 1
    assert orf_df["orf_id"][0] == "ctg1_1"
    assert orf_df["prodigal_id"][0] == "cds.td1"

    dmnd_tsv = _write_tsv(
        tmp_path / "diamond.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            [
                "cds.td1",
                300,
                "NP_1",
                "RdRp polyprotein",
                88.0,
                280,
                1,
                280,
                1,
                280,
                1e-120,
                480.0,
                11072,
            ],
        ],
    )
    cdd_tsv = _write_tsv(
        tmp_path / "cdd.tsv",
        CDD_OUTFMT6_COLS,
        [["cds.td1", 10, 250, "PFAM00680", "Viral RdRp", 1e-60, 220.0, 82.0]],
    )
    records, calls, _ = run_consensus(
        sample_id="S_TD",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=td,
        diamond_paths=[dmnd_tsv],
        orf_map_path=orf_pq,
        cdd_paths=[cdd_tsv],
        out_dir=tmp_path / "consensus_td",
    )
    assert len(records) == 1
    assert records[0].contig_id == "ctg1"
    assert records[0].cdd_domains == ["PFAM00680"]
    assert len(calls) == 1
    assert calls[0].n_distinct_orfs == 1


# ---------------------------------------------------------------------------
# F-05: Preflight rejects directory placed at required_files path
# ---------------------------------------------------------------------------


def test_preflight_rejects_directory_as_required_file(tmp_path: Path) -> None:
    db_root = tmp_path / "dbs"
    taxdump_dir = db_root / "taxdump"
    taxdump_dir.mkdir(parents=True)
    # Place a directory where nodes.dmp file is expected
    (taxdump_dir / "nodes.dmp").mkdir()
    (taxdump_dir / "nodes.dmp" / "dummy").write_text("x", encoding="utf-8")
    for fname in ("names.dmp", "merged.dmp", "delnodes.dmp"):
        (taxdump_dir / fname).write_text("1\t|\t1\t|\n", encoding="utf-8")

    core_nt_dir = db_root / "core_nt"
    core_nt_dir.mkdir(parents=True)
    (core_nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")
    # Place a directory where required_files core_nt.00.nin is expected
    (core_nt_dir / "core_nt.00.nin").mkdir()
    (core_nt_dir / "core_nt.00.nin" / "dummy").write_text("x", encoding="utf-8")

    nr_file = db_root / "clustered_nr.dmnd"
    nr_file.write_bytes(b"DMND")
    cdd_dir = db_root / "cdd"
    cdd_dir.mkdir(parents=True)
    (cdd_dir / "cdd.rps").write_bytes(b"CDD")
    meta_tsv = db_root / "MetaCOXI_Taxonomy_Metadata.tsv"
    meta_tsv.write_text("Accession\tSpecies\n", encoding="utf-8")

    manifest_path = tmp_path / "manifest.yaml"
    manifest_path.write_text(
        yaml.safe_dump(
            {
                "schema_version": "2.0",
                "manifest_id": "dir_trap",
                "created_utc": "2026-11-27T00:00:00Z",
                "immutable": True,
                "site_root": str(db_root),
                "gadi_project": "on47",
                "required_gadi_storage": ["gdata/xb25", "gdata/on47"],
                "taxonomy": {
                    "ncbi_taxdump": {
                        "path": str(taxdump_dir),
                        "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                        "approx_size_gb": 0.498,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/on47"],
                    }
                },
                "databases": {
                    "blast_core_nt": {
                        "db_prefix": str(core_nt_dir / "core_nt"),
                        "path": str(core_nt_dir),
                        "required_files": ["core_nt.00.nin"],
                        "approx_size_gb": 2300.0,
                        "stage_to_jobfs_policy": "direct_gdata",
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                    "diamond_nr": {
                        "path": str(nr_file),
                        "approx_size_gb": 180.0,
                        "stage_to_jobfs_policy": "always",
                        "recommended_jobfs_gb": 300.0,
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                    "cdd_rpsblast": {
                        "db_prefix": str(cdd_dir / "cdd"),
                        "path": str(cdd_dir),
                        "approx_size_gb": 3.6,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/on47"],
                    },
                    "metacoxi": {
                        "taxonomy_tsv": str(meta_tsv),
                        "approx_size_gb": 0.2,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                },
            }
        ),
        encoding="utf-8",
    )

    r1 = tmp_path / "S1_R1.fastq.gz"
    r2 = tmp_path / "S1_R2.fastq.gz"
    for fq in (r1, r2):
        with gzip.open(fq, "wb") as gz:
            gz.write(b"@R1\nACGTACGT\n+\nIIIIIIII\n")

    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "sample_id,batch_id,flowcell_lane,i7_index,i5_index,fastq_1,fastq_2,mode,input_type,is_negative_control\n"
        f"S1,B1,L001,ATCACG,CGATGT,{r1},{r2},clinical,rna,false\n"
        f"NTC1,B1,L001,TTAGGC,TGACCA,{r1},{r2},clinical,rna,true\n",
        encoding="utf-8",
    )

    exit_code, report = run_preflight(
        samplesheet=sheet,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        gadi_storage_projects="gdata/xb25+gdata/on47",
        jobfs_budget_gb=400.0,
        out_report=tmp_path / "preflight_report.json",
        out_provenance=tmp_path / "provenance.json",
    )
    assert exit_code == 1
    checks = {c["name"]: c["status"] for c in report["checks"]}
    assert checks["manifest_and_jobfs"] == "FAIL"


# ---------------------------------------------------------------------------
# F-06: Batch manifest whitespace, malformed JSON, and 0-byte file
# ---------------------------------------------------------------------------


def test_batch_manifest_whitespace_malformed_json_and_empty_fail_loud(tmp_path: Path) -> None:
    padded_tsv = tmp_path / "padded.tsv"
    padded_tsv.write_text(
        "sample_id\tbatch_id\tis_negative_control\tstatus\n"
        " S1 \t B1 \tfalse\tCOMPLETED\n"
        "S_WS\t   \tfalse\tCOMPLETED\n",
        encoding="utf-8",
    )
    matched = _load_batch_manifest(padded_tsv, "B1")
    assert [r.sample_id for r in matched] == ["S1"]
    assert matched[0].batch_id == "B1"
    # Whitespace-only batch_id must normalize to None and never match "   "
    assert _load_batch_manifest(padded_tsv, "   ") == []

    bad_elem_json = tmp_path / "bad_elem.json"
    bad_elem_json.write_text(json.dumps(["not_a_dict", 123]), encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        _load_batch_manifest(bad_elem_json, "B1")

    bad_syntax_json = tmp_path / "bad_syntax.json"
    bad_syntax_json.write_text("{bad json", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        _load_batch_manifest(bad_syntax_json, "B1")

    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        _load_batch_manifest(empty_tsv, "B1")


# ---------------------------------------------------------------------------
# F-07: decontam non-finite concentration safety & schema rejection
# ---------------------------------------------------------------------------


def test_batch_qc_decontam_nonfinite_conc_safe(tmp_path: Path) -> None:
    for bad_val in (float("inf"), float("nan")):
        with pytest.raises(ValidationError):
            SampleContext(
                sample_id="S1",
                batch_id="B1",
                mode=RunMode.CLINICAL,
                input_type=InputType.DNA,
                input_dna_rna_ng_ul=bad_val,
                raw_read_pairs=1000,
                nonhost_read_pairs=500,
            )
        with pytest.raises(ValidationError):
            BatchManifestRow(sample_id="S1", input_dna_rna_ng_ul=bad_val)

    # Even if a SampleContext JSON with non-standard NaN/Infinity or model_construct slips in,
    # decontam must not crash with ValueError: math domain error.
    ctx_dir = tmp_path / "ctxs"
    tax_dir = tmp_path / "tax"
    ctx_dir.mkdir()
    tax_dir.mkdir()

    ctx_paths: list[Path] = []
    tax_paths: list[Path] = []
    for i in range(3):
        sid = f"NTC{i + 1}"
        cp = ctx_dir / f"{sid}.ctx.json"
        cp.write_text(
            SampleContext(
                sample_id=sid,
                batch_id="B1",
                mode=RunMode.CLINICAL,
                input_type=InputType.DNA,
                is_negative_control=True,
                raw_read_pairs=1000,
                nonhost_read_pairs=500,
            ).model_dump_json(),
            encoding="utf-8",
        )
        ctx_paths.append(cp)
        tp = tax_dir / f"{sid}.tax.json"
        tp.write_text(
            json.dumps(
                [
                    TaxonSummaryCall(
                        sample_id=sid,
                        taxid=562,
                        scientific_name="Escherichia coli",
                        rank="species",
                        kingdom_group=KingdomGroup.BACTERIA,
                        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                        rpm_total_reads=100.0,
                    ).model_dump(mode="json")
                ]
            ),
            encoding="utf-8",
        )
        tax_paths.append(tp)

    # 4 clinical samples; S4 has raw Infinity in input_dna_rna_ng_ul -> rejected by SampleContext validation
    # unless pre-constructed; test both JSON rejection and safe internal guard via non-finite JSON check.
    concs = [1.0, 5.0, 20.0, 50.0]
    for i, cval in enumerate(concs, start=1):
        sid = f"S{i}"
        cp = ctx_dir / f"{sid}.ctx.json"
        cp.write_text(
            SampleContext(
                sample_id=sid,
                batch_id="B1",
                mode=RunMode.CLINICAL,
                input_type=InputType.DNA,
                specimen_class=SpecimenClass.STERILE,
                input_dna_rna_ng_ul=cval,
                raw_read_pairs=1000,
                nonhost_read_pairs=500,
            ).model_dump_json(),
            encoding="utf-8",
        )
        ctx_paths.append(cp)
        tp = tax_dir / f"{sid}.tax.json"
        tp.write_text(
            json.dumps(
                [
                    TaxonSummaryCall(
                        sample_id=sid,
                        taxid=562,
                        scientific_name="Escherichia coli",
                        rank="species",
                        kingdom_group=KingdomGroup.BACTERIA,
                        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                        rpm_total_reads=50.0 / cval,
                    ).model_dump(mode="json")
                ]
            ),
            encoding="utf-8",
        )
        tax_paths.append(tp)

    # Inject Infinity directly into S4 ctx JSON to ensure SchemaValidationError (never math domain error)
    s4_payload = json.loads((ctx_dir / "S4.ctx.json").read_text(encoding="utf-8"))
    s4_payload["input_dna_rna_ng_ul"] = float("inf")
    (ctx_dir / "S4.ctx.json").write_text(json.dumps(s4_payload), encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        run_batch_qc(
            batch_id="B1",
            mode=RunMode.CLINICAL,
            taxon_summary_paths=tax_paths,
            sample_context_paths=ctx_paths,
            out_dir=tmp_path / "bqc_out",
        )


# ---------------------------------------------------------------------------
# F-08: Unassembled negative counts and duplicate clonal rows
# ---------------------------------------------------------------------------


def test_unassembled_negative_counts_and_duplicate_clonal_rows(tmp_path: Path) -> None:
    cols = [
        "sample_id",
        "taxid",
        "scientific_name",
        "read_pairs",
        "distinct_kmer_positions",
        "read_dispersion_kmer_bins",
        "verified_by_alignment",
        "best_hit_taxid",
        "best_pident",
        "rpm_total_reads",
    ]
    neg_unasm = _write_tsv(
        tmp_path / "neg_unasm.tsv",
        cols,
        [["S1", 562, "Escherichia coli", -5, 20, 3, True, 562, 99.0, 1.5]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_unassembled_evidence(neg_unasm)

    td = _write_taxdump(
        tmp_path / "td_unasm",
        nodes=[(1, 1, "no rank"), (2, 1, "superkingdom"), (562, 2, "species")],
        names=[
            (1, "root", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
        ],
    )
    dup_clonal = _write_tsv(
        tmp_path / "dup_clonal.tsv",
        cols,
        [
            ["S1", 562, "Escherichia coli", 3, 2, 1, True, 562, 99.0, 1.2],
            ["S1", 562, "Escherichia coli", 4, 2, 1, True, 562, 99.0, 1.6],
        ],
    )
    _, calls, _ = run_consensus(
        sample_id="S1",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=td,
        unassembled_path=dup_clonal,
        out_dir=tmp_path / "cons_unasm",
    )
    assert len(calls) == 1
    assert calls[0].quarantine_status == QuarantineStatus.CLONAL_STACK_ARTIFACT
    assert calls[0].unassembled_verified_reads == 7
    assert calls[0].total_reads_attributed == 7
    assert calls[0].rpm_total_reads == pytest.approx(2.8)


# ---------------------------------------------------------------------------
# F-09: Shadow audit 3-col top10 with NA first row & CLEAN + quarantined same taxid
# ---------------------------------------------------------------------------


def test_shadow_audit_top10_na_first_row_and_same_taxid_clean_plus_quarantined(
    tmp_path: Path,
) -> None:
    v1_sum = _write_tsv(
        tmp_path / "S1.pipeline-summary.tsv",
        ["contig_id", "tpm_tpm", "hit_source", "hit_staxid", "hit_s", "hit_name"],
        [
            ["ctg1", "100.0", "nt", "573", "Klebsiella pneumoniae", "Klebsiella pneumoniae"],
        ],
    )
    v1_top10 = tmp_path / "S1.pipeline-top10.tsv"
    v1_top10.write_text(
        "contig_id\ttpm\thit_name\n"
        "ctg1\tNA\tEscherichia coli\n"
        "ctg2\t500.0\tKlebsiella pneumoniae\n",
        encoding="utf-8",
    )
    v2_rep = tmp_path / "S1.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S1",
                "status": "COMPLETED",
                "n_contigs": 2,
                "calls": [
                    TaxonSummaryCall(
                        sample_id="S1",
                        taxid=573,
                        scientific_name="Klebsiella pneumoniae",
                        rank="species",
                        kingdom_group=KingdomGroup.BACTERIA,
                        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                        quarantine_status=QuarantineStatus.CLEAN,
                        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                        rpm_total_reads=200.0,
                    ).model_dump(mode="json")
                ],
                "quarantined_calls": [
                    TaxonSummaryCall(
                        sample_id="S1",
                        taxid=573,
                        scientific_name="Klebsiella pneumoniae",
                        rank="species",
                        kingdom_group=KingdomGroup.BACTERIA,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
                        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                        rpm_total_reads=10.0,
                    ).model_dump(mode="json")
                ],
            }
        ),
        encoding="utf-8",
    )
    res = run_shadow_audit(
        v1_summary_paths=[v1_sum, v1_top10],
        v2_report_paths=[v2_rep],
        sample_id="S1",
        out_dir=tmp_path / "shadow_out",
    )
    records = res["deltas"]
    statuses = {(r["delta_category"], r["v2_quarantine_status"]) for r in records}
    assert ("CONCORDANT", "CLEAN") in statuses
    assert ("QUARANTINED_CHIMERA", "CHIMERIC_SPLIT_QUARANTINE") in statuses


# ---------------------------------------------------------------------------
# F-10: TaxDump taxonomy_tsv hierarchy, cycles, and malformed .dmp IDs
# ---------------------------------------------------------------------------


def test_taxdump_taxonomy_tsv_hierarchy_cycles_and_malformed_dmp(tmp_path: Path) -> None:
    tax_tsv = _write_tsv(
        tmp_path / "taxonomy.tsv",
        ["taxid", "domain", "genus", "species"],
        [
            [562, "Bacteria", "Escherichia", "Escherichia coli"],
            [561, "Bacteria", "Escherichia", ""],
        ],
    )
    idx = load_taxdump(taxonomy_tsv=tax_tsv)
    assert is_descendant_or_equal(562, 561, idx) is True
    assert strict_lca([562, 561], idx) == 561

    td_bad_int = tmp_path / "td_bad_int"
    td_bad_int.mkdir()
    (td_bad_int / "nodes.dmp").write_text("abc\t|\t1\t|\tspecies\t|\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="Non-integer TaxID"):
        load_taxdump(taxdump_dir=td_bad_int)

    td_bad_del = tmp_path / "td_bad_del"
    td_bad_del.mkdir()
    (td_bad_del / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n", encoding="utf-8")
    (td_bad_del / "delnodes.dmp").write_text("not_an_int\t|\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="Non-integer TaxID"):
        load_taxdump(taxdump_dir=td_bad_del)

    td_cycle = _write_taxdump(
        tmp_path / "td_cycle",
        nodes=[(1, 1, "no rank"), (10, 20, "genus"), (20, 10, "family"), (30, 10, "species")],
        names=[
            (1, "root", "scientific name"),
            (10, "Tax10", "scientific name"),
            (20, "Tax20", "scientific name"),
            (30, "Tax30", "scientific name"),
        ],
    )
    with pytest.raises(SchemaValidationError, match="Cycle detected"):
        load_taxdump(taxdump_dir=td_cycle)


# ---------------------------------------------------------------------------
# F-11: All 8 CLI subcommands fail cleanly (exit_code=1, no raw tracebacks)
# ---------------------------------------------------------------------------


def test_cli_all_subcommands_fail_cleanly_without_tracebacks(tmp_path: Path) -> None:
    runner = CliRunner()
    bad_cfg = tmp_path / "bad_cfg.yaml"
    bad_cfg.write_text("mode: invalid_mode_value\n", encoding="utf-8")
    bad_yaml = tmp_path / "bad_syntax.yaml"
    bad_yaml.write_text("key: [unclosed\n", encoding="utf-8")
    missing = tmp_path / "does_not_exist.tsv"
    empty_tsv = tmp_path / "empty_bad.tsv"
    empty_tsv.write_text("", encoding="utf-8")
    bad_json = tmp_path / "bad.json"
    bad_json.write_text("{not valid json", encoding="utf-8")

    invocations: list[list[str]] = [
        [
            "preflight",
            "--samplesheet",
            str(missing),
            "--run-config",
            str(bad_cfg),
            "--out",
            str(tmp_path / "pf_report.json"),
            "--provenance-out",
            str(tmp_path / "pf_prov.json"),
        ],
        [
            "qc-host",
            "--sample-id",
            "S1",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host-spec",
            str(bad_yaml),
        ],
        ["build-orf-map", "--sample-id", "S1", "--prodigal-gff", str(missing)],
        [
            "consensus",
            "--sample-id",
            "S1",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--config",
            str(bad_cfg),
        ],
        ["batch-qc", "--batch-id", "B1", "--mode", "clinical", "--batch-manifest", str(empty_tsv)],
        ["report", "--taxon-summaries", str(bad_json), "--out-dir", str(tmp_path / "rep_out")],
        ["accounting", "--trace", str(empty_tsv), "--out-dir", str(tmp_path / "acct_out")],
        ["shadow-audit", "--v1-summary", str(empty_tsv), "--out-dir", str(tmp_path / "shad_out")],
    ]
    for args in invocations:
        result = runner.invoke(app, args)
        assert result.exit_code == 1, f"{args} returned {result.exit_code}: {result.output}"
        assert isinstance(result.exception, SystemExit), f"{args} leaked {result.exception!r}"
        assert result.output.strip() != "", f"{args} produced empty output"


# ---------------------------------------------------------------------------
# F-12: Reporting strips non-finite floats from TSVs and rejects bad n_contigs
# ---------------------------------------------------------------------------


def test_reporting_strips_nonfinite_floats_from_tsvs_and_bad_n_contigs(tmp_path: Path) -> None:
    tax_call = TaxonSummaryCall(
        sample_id="S_INF",
        taxid=562,
        scientific_name="Escherichia coli",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        rpm_total_reads=float("nan"),
        tpm_nonhost_sum=float("inf"),
        batch_ntc_ratio=float("-inf"),
    )
    qc = QCStatus(sample_id="S_INF", host_coi_fraction=float("inf"))

    tax_json = tmp_path / "S_INF.taxon.json"
    tax_json.write_text(
        json.dumps(
            {
                "sample_id": "S_INF",
                "status": "COMPLETED",
                "n_contigs": 1,
                "calls": [tax_call.model_dump(mode="python")],
            },
            allow_nan=True,
        ),
        encoding="utf-8",
    )
    qc_json = tmp_path / "S_INF.qc.json"
    qc_json.write_text(json.dumps(qc.model_dump(mode="python"), allow_nan=True), encoding="utf-8")

    artifacts = run_report(
        taxon_summary_paths=[tax_json],
        qc_status_paths=[qc_json],
        out_dir=tmp_path / "report_out",
    )
    org_tsv = artifacts["organism_summary_tsv"].read_text(encoding="utf-8")
    cohort_tsv = artifacts["cohort_summary_tsv"].read_text(encoding="utf-8")
    for text_blob in (org_tsv, cohort_tsv):
        tokens = {
            tok.strip().lower() for line in text_blob.splitlines()[1:] for tok in line.split("\t")
        }
        assert "nan" not in tokens
        assert "inf" not in tokens
        assert "-inf" not in tokens

    bad_n_contigs = tmp_path / "bad_n.taxon.json"
    bad_n_contigs.write_text(
        json.dumps({"sample_id": "S_BAD", "status": "COMPLETED", "n_contigs": "bad", "calls": []}),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="n_contigs"):
        run_report(taxon_summary_paths=[bad_n_contigs], out_dir=tmp_path / "rep_bad")


# ---------------------------------------------------------------------------
# F-13: Accounting rejects negative durations/memory and boolean ncpus
# ---------------------------------------------------------------------------


def test_accounting_rejects_negative_duration_mem_and_bool_ncpus(tmp_path: Path) -> None:
    with pytest.raises(SchemaValidationError, match="Negative duration"):
        parse_duration_sec("-01:00:00")
    with pytest.raises(SchemaValidationError, match="Negative duration"):
        parse_duration_sec("-10")
    with pytest.raises(SchemaValidationError, match="Negative memory"):
        parse_mem_gb(-100)

    trace = _write_tsv(
        tmp_path / "trace.txt",
        [
            "task_id",
            "native_id",
            "name",
            "status",
            "exit",
            "duration",
            "realtime",
            "%cpu",
            "peak_rss",
            "peak_vmem",
        ],
        [
            [
                "1",
                "901.gadi-pbs",
                "CONSENSUS (S1)",
                "COMPLETED",
                "0",
                "1h",
                "1h",
                "100%",
                "1 GB",
                "2 GB",
            ]
        ],
    )
    qstat_bool = tmp_path / "qstat_bool.json"
    qstat_bool.write_text(
        json.dumps(
            {
                "Jobs": {
                    "901.gadi-pbs": {
                        "queue": "normal",
                        "Resource_List": {"ncpus": True, "mem": "4GB", "walltime": "02:00:00"},
                        "resources_used": {
                            "cput": "01:00:00",
                            "walltime": "01:00:00",
                            "mem": "1GB",
                        },
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="ncpus"):
        run_accounting(
            trace_path=trace, qstat_json_paths=[qstat_bool], out_dir=tmp_path / "acct_bool"
        )

    qstat_neg = tmp_path / "qstat_neg.json"
    qstat_neg.write_text(
        json.dumps(
            {
                "Jobs": {
                    "901.gadi-pbs": {
                        "queue": "normal",
                        "Resource_List": {"ncpus": -2, "mem": "4GB", "walltime": "02:00:00"},
                        "resources_used": {
                            "cput": "01:00:00",
                            "walltime": "01:00:00",
                            "mem": "1GB",
                        },
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="ncpus"):
        run_accounting(
            trace_path=trace, qstat_json_paths=[qstat_neg], out_dir=tmp_path / "acct_neg"
        )


def _strict_json_loads(text: str) -> Any:
    def _reject_constant(token: str) -> Any:
        raise ValueError(f"Non-standard JSON constant: {token}")

    return json.loads(text, parse_constant=_reject_constant)


# ---------------------------------------------------------------------------
# G-01: batch_qc & qc_host reject/sanitize non-finite floats & enforce allow_nan=False
# ---------------------------------------------------------------------------


def test_batch_qc_rejects_or_sanitizes_nonfinite_floats_and_enforces_allow_nan(
    tmp_path: Path,
) -> None:
    ntc_tax = tmp_path / "NTC1.taxon_summary.json"
    ntc_tax.write_text(
        json.dumps(
            [
                TaxonSummaryCall(
                    sample_id="NTC1",
                    taxid=573,
                    scientific_name="Klebsiella pneumoniae",
                    rank="species",
                    kingdom_group=KingdomGroup.BACTERIA,
                    confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                    rpm_total_reads=1e-300,
                ).model_dump(mode="json")
            ]
        ),
        encoding="utf-8",
    )
    s1_tax = tmp_path / "S1.taxon_summary.json"
    s1_tax.write_text(
        json.dumps(
            [
                TaxonSummaryCall(
                    sample_id="S1",
                    taxid=573,
                    scientific_name="Klebsiella pneumoniae",
                    rank="species",
                    kingdom_group=KingdomGroup.BACTERIA,
                    confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                    evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                    rpm_total_reads=1e300,
                ).model_dump(mode="json")
            ]
        ),
        encoding="utf-8",
    )
    ntc_ctx = tmp_path / "NTC1.ctx.json"
    ntc_ctx.write_text(
        SampleContext(
            sample_id="NTC1",
            batch_id="B1",
            mode=RunMode.CLINICAL,
            input_type=InputType.DNA,
            is_negative_control=True,
            raw_read_pairs=1000,
            nonhost_read_pairs=500,
        ).model_dump_json(),
        encoding="utf-8",
    )
    s1_ctx = tmp_path / "S1.ctx.json"
    s1_ctx.write_text(
        SampleContext(
            sample_id="S1",
            batch_id="B1",
            mode=RunMode.CLINICAL,
            input_type=InputType.DNA,
            is_negative_control=False,
            raw_read_pairs=1000,
            nonhost_read_pairs=500,
        ).model_dump_json(),
        encoding="utf-8",
    )

    bad_qc = tmp_path / "S1.bad_host_qc.json"
    bad_qc.write_text(
        json.dumps(
            QCStatus(sample_id="S1", host_coi_fraction=float("inf")).model_dump(mode="python")
        ),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError):
        run_batch_qc(
            batch_id="B1",
            mode=RunMode.CLINICAL,
            taxon_summary_paths=[ntc_tax, s1_tax],
            qc_status_paths=[bad_qc],
            sample_context_paths=[ntc_ctx, s1_ctx],
            out_dir=tmp_path / "bqc_bad_qc",
        )

    good_qc = tmp_path / "S1.host_qc.json"
    good_qc.write_text(
        json.dumps(QCStatus(sample_id="S1", host_coi_fraction=0.95).model_dump(mode="json")),
        encoding="utf-8",
    )
    bqc_out = tmp_path / "bqc_overflow"
    calls, _, _ = run_batch_qc(
        batch_id="B1",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[ntc_tax, s1_tax],
        qc_status_paths=[good_qc],
        sample_context_paths=[ntc_ctx, s1_ctx],
        out_dir=bqc_out,
    )
    s1_call = next(c for c in calls if c.sample_id == "S1")
    assert s1_call.batch_ntc_ratio is not None
    assert math.isfinite(s1_call.batch_ntc_ratio)

    for json_name in (
        "batch_qc_summary.json",
        "S1.taxon_summary.json",
        "S1.host_qc.json",
        "NTC1.taxon_summary.json",
        "NTC1.host_qc.json",
    ):
        _strict_json_loads((bqc_out / json_name).read_text(encoding="utf-8"))

    qc_out_dir = tmp_path / "qc_host_out"
    run_qc_host(sample_id="S1", mode=RunMode.CLINICAL, input_type=InputType.DNA, out_dir=qc_out_dir)
    _strict_json_loads((qc_out_dir / "host_qc.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# G-02: Corrupt .parquet in batch-qc and qc-host raises SchemaValidationError / clean CLI exit 1
# ---------------------------------------------------------------------------


def test_cli_corrupt_parquet_in_batch_qc_and_qc_host_fails_cleanly(tmp_path: Path) -> None:
    bad_pq = tmp_path / "corrupt.parquet"
    bad_pq.write_bytes(b"NOT_A_VALID_PARQUET_FILE")

    with pytest.raises(SchemaValidationError):
        run_batch_qc(
            batch_id="B1",
            mode=RunMode.CLINICAL,
            taxon_summary_paths=[bad_pq],
            out_dir=tmp_path / "bqc_corrupt",
        )

    pileup = _write_tsv(
        tmp_path / "coi.tsv",
        _PILEUP_COLS,
        [["ACC_HUMAN", 10.0, 1500, 0.42, 80.0, 1200, 50, 50, 0.42, 10.0, 1.0]],
    )
    meta = _write_tsv(
        tmp_path / "meta.tsv",
        [
            "Accession",
            "Sequence_Length",
            "Kingdom",
            "Kingdom_Taxid",
            "Phylum",
            "Phylum_Taxid",
            "Class",
            "Class_Taxid",
            "Order",
            "Order_Taxid",
            "Family",
            "Family_Taxid",
            "Genus",
            "Genus_Taxid",
            "Species",
            "Species_Taxid",
            "MitochondrialGeneticCode",
            "host",
        ],
        [
            [
                "ACC_HUMAN",
                1500,
                "Metazoa",
                33208,
                "Chordata",
                7711,
                "Mammalia",
                40674,
                "Primates",
                9443,
                "Hominidae",
                9604,
                "Homo",
                9605,
                "Homo sapiens",
                9606,
                2,
                "human",
            ]
        ],
    )
    with pytest.raises(SchemaValidationError):
        profile_metacoxi(
            "S1",
            RunMode.CLINICAL,
            pileup,
            meta,
            declared_host_taxid=9606,
            coi_taxid_slice=bad_pq,
        )

    runner = CliRunner()
    res_bqc = runner.invoke(
        app,
        [
            "batch-qc",
            "--batch-id",
            "B1",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(bad_pq),
            "--out-dir",
            str(tmp_path / "cli_bqc_out"),
        ],
    )
    assert res_bqc.exit_code == 1
    assert isinstance(res_bqc.exception, SystemExit)
    assert res_bqc.output.strip() != ""

    res_qc = runner.invoke(
        app,
        [
            "qc-host",
            "--sample-id",
            "S1",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--metacoxi-pileup",
            str(pileup),
            "--metacoxi-metadata",
            str(meta),
            "--coi-taxid-slice",
            str(bad_pq),
            "--out-dir",
            str(tmp_path / "cli_qc_out"),
        ],
    )
    assert res_qc.exit_code == 1
    assert isinstance(res_qc.exception, SystemExit)
    assert res_qc.output.strip() != ""


# ---------------------------------------------------------------------------
# G-03: Preflight rejects non-finite or negative jobfs_budget_gb
# ---------------------------------------------------------------------------


def test_preflight_rejects_nonfinite_or_negative_jobfs_budget(tmp_path: Path) -> None:
    db_root = tmp_path / "dbs"
    taxdump_dir = db_root / "taxdump"
    taxdump_dir.mkdir(parents=True)
    for fname in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
        (taxdump_dir / fname).write_text("1\t|\t1\t|\n", encoding="utf-8")

    core_nt_dir = db_root / "core_nt"
    core_nt_dir.mkdir(parents=True)
    (core_nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")
    (core_nt_dir / "core_nt.00.nin").write_bytes(b"NIN")

    nr_file = db_root / "clustered_nr.dmnd"
    nr_file.write_bytes(b"DMND")
    cdd_dir = db_root / "cdd"
    cdd_dir.mkdir(parents=True)
    (cdd_dir / "cdd.rps").write_bytes(b"CDD")
    meta_tsv = db_root / "MetaCOXI_Taxonomy_Metadata.tsv"
    meta_tsv.write_text("Accession\tSpecies\n", encoding="utf-8")

    manifest_path = tmp_path / "manifest.yaml"
    manifest_path.write_text(
        yaml.safe_dump(
            {
                "schema_version": "2.0",
                "manifest_id": "jobfs_nan_test",
                "created_utc": "2026-11-27T00:00:00Z",
                "immutable": True,
                "site_root": str(db_root),
                "gadi_project": "on47",
                "required_gadi_storage": ["gdata/xb25", "gdata/on47"],
                "taxonomy": {
                    "ncbi_taxdump": {
                        "path": str(taxdump_dir),
                        "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                        "approx_size_gb": 0.498,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/on47"],
                    }
                },
                "databases": {
                    "blast_core_nt": {
                        "db_prefix": str(core_nt_dir / "core_nt"),
                        "path": str(core_nt_dir),
                        "required_files": ["core_nt.00.nin"],
                        "approx_size_gb": 2300.0,
                        "stage_to_jobfs_policy": "direct_gdata",
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                    "diamond_nr": {
                        "path": str(nr_file),
                        "approx_size_gb": 180.0,
                        "stage_to_jobfs_policy": "always",
                        "recommended_jobfs_gb": 300.0,
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                    "cdd_rpsblast": {
                        "db_prefix": str(cdd_dir / "cdd"),
                        "path": str(cdd_dir),
                        "approx_size_gb": 3.6,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/on47"],
                    },
                    "metacoxi": {
                        "taxonomy_tsv": str(meta_tsv),
                        "approx_size_gb": 0.2,
                        "stage_to_jobfs_policy": "always",
                        "required_gadi_storage": ["gdata/xb25"],
                    },
                },
            }
        ),
        encoding="utf-8",
    )

    r1 = tmp_path / "S1_R1.fastq.gz"
    r2 = tmp_path / "S1_R2.fastq.gz"
    for fq in (r1, r2):
        with gzip.open(fq, "wb") as gz:
            gz.write(b"@R1\nACGTACGT\n+\nIIIIIIII\n")

    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "sample_id,batch_id,flowcell_lane,i7_index,i5_index,fastq_1,fastq_2,mode,input_type,is_negative_control\n"
        f"S1,B1,L001,ATCACG,CGATGT,{r1},{r2},clinical,rna,false\n"
        f"NTC1,B1,L001,TTAGGC,TGACCA,{r1},{r2},clinical,rna,true\n",
        encoding="utf-8",
    )

    for idx, bad_budget in enumerate((float("nan"), float("inf"), float("-inf"), -10.0)):
        rep_path = tmp_path / f"pf_rep_{idx}.json"
        prov_path = tmp_path / f"pf_prov_{idx}.json"
        exit_code, report = run_preflight(
            samplesheet=sheet,
            manifest_path=manifest_path,
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            gadi_storage_projects="gdata/xb25+gdata/on47",
            jobfs_budget_gb=bad_budget,
            stage_core_nt_to_jobfs=True,
            out_report=rep_path,
            out_provenance=prov_path,
        )
        assert exit_code == 1
        checks = {c["name"]: c["status"] for c in report["checks"]}
        assert checks["manifest_and_jobfs"] == "FAIL"
        _strict_json_loads(rep_path.read_text(encoding="utf-8"))
        _strict_json_loads(prov_path.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# G-04: TaxDump omitted intermediate rank, combined taxdump_dir+tsv, taxid<=0, dir .dmp
# ---------------------------------------------------------------------------


def test_taxdump_taxonomy_tsv_omitted_rank_combined_taxdump_nonpos_and_dir_dmp(
    tmp_path: Path,
) -> None:
    tsv_omitted = _write_tsv(
        tmp_path / "tax_omitted.tsv",
        ["taxid", "domain", "family", "genus", "species"],
        [
            [562, "Bacteria", "Enterobacteriaceae", "Escherichia", "Escherichia coli"],
            [561, "Bacteria", "", "Escherichia", ""],
        ],
    )
    idx_omitted = load_taxdump(taxonomy_tsv=tsv_omitted)
    assert is_descendant_or_equal(562, 561, idx_omitted) is True
    assert strict_lca([562, 561], idx_omitted) == 561

    td = _write_taxdump(
        tmp_path / "td_base",
        nodes=[
            (1, 1, "no rank"),
            (2, 1, "superkingdom"),
            (543, 2, "family"),
            (561, 543, "genus"),
        ],
        names=[
            (1, "root", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (543, "Enterobacteriaceae", "scientific name"),
            (561, "Escherichia", "scientific name"),
        ],
    )
    tsv_ext = _write_tsv(
        tmp_path / "tax_ext.tsv",
        ["taxid", "domain", "genus", "species"],
        [[562, "Bacteria", "Escherichia", "Escherichia coli"]],
    )
    idx_comb = load_taxdump(taxdump_dir=td, taxonomy_tsv=tsv_ext)
    assert is_descendant_or_equal(562, 561, idx_comb) is True
    assert strict_lca([562, 561], idx_comb) == 561

    for bad_tid in (0, -5):
        tsv_nonpos = _write_tsv(
            tmp_path / f"tax_bad_{bad_tid}.tsv",
            ["taxid", "domain", "species"],
            [[bad_tid, "Bacteria", "Bad taxon"]],
        )
        with pytest.raises(SchemaValidationError):
            load_taxdump(taxonomy_tsv=tsv_nonpos)

    td_dir_dmp = tmp_path / "td_dir_dmp"
    td_dir_dmp.mkdir()
    (td_dir_dmp / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n", encoding="utf-8")
    (td_dir_dmp / "names.dmp").mkdir()
    with pytest.raises(SchemaValidationError):
        load_taxdump(taxdump_dir=td_dir_dmp)


# ---------------------------------------------------------------------------
# G-05: Evidence readers reject negative alignment, coverage, and marker metrics
# ---------------------------------------------------------------------------


def test_evidence_rejects_negative_alignment_coverage_and_marker_metrics(tmp_path: Path) -> None:
    neg_blast_eval = _write_tsv(
        tmp_path / "neg_blast_eval.tsv",
        BLAST_OUTFMT6_COLS,
        [["ctg1", 1000, "ACC", "Virus", 99.0, 900, 1, 900, 1, 900, -1.0, 1000.0, 11072, "Viruses"]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_blast_hits(neg_blast_eval)

    neg_blast_bits = _write_tsv(
        tmp_path / "neg_blast_bits.tsv",
        BLAST_OUTFMT6_COLS,
        [["ctg1", 1000, "ACC", "Virus", 99.0, 900, 1, 900, 1, 900, 1e-20, -50.0, 11072, "Viruses"]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_blast_hits(neg_blast_bits)

    neg_blast_pid = _write_tsv(
        tmp_path / "neg_blast_pid.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg1",
                1000,
                "ACC",
                "Virus",
                -50.0,
                900,
                1,
                900,
                1,
                900,
                1e-20,
                500.0,
                11072,
                "Viruses",
            ]
        ],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_blast_hits(neg_blast_pid)

    neg_dmnd = _write_tsv(
        tmp_path / "neg_dmnd.tsv",
        DIAMOND_OUTFMT6_COLS,
        [["ctg1_1", 300, "P1", "RdRp", 85.0, 250, 1, 250, 1, 250, -1e-5, 300.0, 11072]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_diamond_hits(neg_dmnd)

    neg_cdd = _write_tsv(
        tmp_path / "neg_cdd.tsv",
        CDD_OUTFMT6_COLS,
        [["ctg1_1", 1, 200, "PF00680", "RdRp", 1e-10, -20.0, 75.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_cdd_hits(neg_cdd)

    neg_univec = _write_tsv(
        tmp_path / "neg_univec.tsv",
        UNIVEC_COLS,
        [["ctg1", 500, "UV1", "Vector", -10.0, 200, 1, 200, 1, 200, 1e-20, 300.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_univec_hits(neg_univec)

    neg_cov = _write_tsv(
        tmp_path / "neg_cov.tsv",
        PER_BASE_COVERAGE_COLS,
        [["ctg1", 1, 500, -10.0, 5]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_per_base_coverage(neg_cov)

    neg_span = _write_tsv(
        tmp_path / "neg_span.tsv",
        PER_BASE_COVERAGE_COLS,
        [["ctg1", 1, 500, 10.0, -1]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_per_base_coverage(neg_span)

    neg_rdna = _write_tsv(
        tmp_path / "neg_rdna.tsv",
        RDNA_TAG_COLS,
        [["ctg1", "16S", -100, 0.5, 99.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_rdna_tags(neg_rdna)

    neg_repeat = _write_tsv(
        tmp_path / "neg_repeat.tsv",
        REPEAT_SCREEN_COLS,
        [["ctg1", "Alu", "SINE", 95.0, 100, -5.0]],
    )
    with pytest.raises(SchemaValidationError, match="Negative"):
        read_repeat_screen(neg_repeat)


# ---------------------------------------------------------------------------
# G-06: Raw prodigal_id collision & chimeric split daughter n_distinct_orfs
# ---------------------------------------------------------------------------


def test_consensus_raw_prodigal_id_collision_and_split_daughter_orf_count(
    tmp_path: Path,
) -> None:
    td = _write_taxdump(
        tmp_path / "td_g06",
        nodes=[
            (1, 1, "no rank"),
            (2, 1, "superkingdom"),
            (10239, 1, "superkingdom"),
            (562, 2, "species"),
            (11072, 10239, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (11072, "Japanese encephalitis virus", "scientific name"),
        ],
    )

    # Part A: dropped ORF prodigal_id collision must not alias onto ctg1
    orf_collision_pq = tmp_path / "orf_collision.parquet"
    pl.DataFrame(
        [
            {
                "orf_id": "ctg1_1",
                "prodigal_id": "cds.shared",
                "parent_contig": "ctg1",
                "orf_number": 1,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": True,
                "score": 200.0,
            },
            {
                "orf_id": "ctg2_1",
                "prodigal_id": "cds.shared",
                "parent_contig": "ctg2",
                "orf_number": 1,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": True,
                "score": 50.0,
            },
            {
                "orf_id": "ctg2_2",
                "prodigal_id": "cds.ctg2_best",
                "parent_contig": "ctg2",
                "orf_number": 2,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": True,
                "score": 250.0,
            },
        ]
    ).write_parquet(orf_collision_pq)

    blast_a = _write_tsv(
        tmp_path / "blast_a.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg1",
                1000,
                "B1",
                "Escherichia coli",
                99.0,
                900,
                1,
                900,
                1,
                900,
                1e-100,
                1600.0,
                562,
                "Bacteria",
            ],
        ],
    )
    dmnd_a = _write_tsv(
        tmp_path / "dmnd_a.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            ["cds.shared", 100, "V1", "JEV NS5", 90.0, 95, 1, 95, 1, 95, 1e-40, 220.0, 11072],
            ["ctg2_2", 100, "B2", "Escherichia coli", 98.0, 95, 1, 95, 1, 95, 1e-40, 220.0, 562],
        ],
    )
    recs_a, calls_a, _ = run_consensus(
        sample_id="S_COLL",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=td,
        blast_paths=[blast_a],
        diamond_paths=[dmnd_a],
        orf_map_path=orf_collision_pq,
        out_dir=tmp_path / "cons_coll",
    )
    assert all(r.contig_id != "cds.shared" for r in recs_a)
    assert all(c.taxid != 11072 for c in calls_a)

    # Part B: chimeric split daughters must count only ORFs in their segment window
    orf_split_pq = tmp_path / "orf_split.parquet"
    pl.DataFrame(
        [
            {
                "orf_id": "ctg1_1",
                "prodigal_id": "1",
                "parent_contig": "ctg1",
                "orf_number": 1,
                "start": 1,
                "end": 350,
                "strand": "+",
                "nt_length": 350,
                "aa_length_est": 116,
                "retained_for_diamond": True,
                "score": 150.0,
            },
            {
                "orf_id": "ctg1_2",
                "prodigal_id": "2",
                "parent_contig": "ctg1",
                "orf_number": 2,
                "start": 900,
                "end": 1250,
                "strand": "+",
                "nt_length": 350,
                "aa_length_est": 116,
                "retained_for_diamond": True,
                "score": 150.0,
            },
        ]
    ).write_parquet(orf_split_pq)

    blast_b = _write_tsv(
        tmp_path / "blast_b.tsv",
        BLAST_OUTFMT6_COLS,
        [
            [
                "ctg1",
                1400,
                "V_A",
                "JEV seg1",
                98.0,
                350,
                1,
                350,
                1,
                350,
                1e-80,
                600.0,
                11072,
                "Viruses",
            ],
            [
                "ctg1",
                1400,
                "B_MID",
                "E. coli mid",
                98.0,
                350,
                450,
                800,
                1,
                350,
                1e-80,
                600.0,
                562,
                "Bacteria",
            ],
            [
                "ctg1",
                1400,
                "V_B",
                "JEV seg2",
                98.0,
                350,
                900,
                1250,
                1,
                350,
                1e-80,
                600.0,
                11072,
                "Viruses",
            ],
        ],
    )
    dmnd_b = _write_tsv(
        tmp_path / "dmnd_b.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            [
                "ctg1_1",
                116,
                "V_P1",
                "JEV polyprotein",
                92.0,
                110,
                1,
                110,
                1,
                110,
                1e-40,
                220.0,
                11072,
            ],
            ["ctg1_2", 116, "V_P2", "JEV NS5", 92.0, 110, 1, 110, 1, 110, 1e-40, 220.0, 11072],
        ],
    )
    cfg_split = RunConfig(
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        enable_chimera_split_rescue=True,
    )
    _, calls_b, _ = run_consensus(
        sample_id="S_SPLIT",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=td,
        blast_paths=[blast_b],
        diamond_paths=[dmnd_b],
        orf_map_path=orf_split_pq,
        config=cfg_split,
        out_dir=tmp_path / "cons_split",
    )
    clean_by_tid = {c.taxid: c for c in calls_b if c.quarantine_status == QuarantineStatus.CLEAN}
    assert clean_by_tid[11072].n_contigs == 2
    assert clean_by_tid[11072].n_distinct_orfs <= 2
    assert clean_by_tid[11072].n_distinct_orfs == 2
    assert clean_by_tid[562].n_contigs == 1
    assert clean_by_tid[562].n_distinct_orfs == 0


# ---------------------------------------------------------------------------
# G-07: Shadow audit 3-col top10 with empty 3rd column on first data row
# ---------------------------------------------------------------------------


def test_shadow_audit_top10_empty_col3_first_row(tmp_path: Path) -> None:
    v1_sum = _write_tsv(
        tmp_path / "S1.pipeline-summary.tsv",
        ["contig_id", "tpm_tpm", "hit_source", "hit_staxid", "hit_s", "hit_name"],
        [["ctg2", "500.0", "nt", "573", "Klebsiella pneumoniae", "Klebsiella pneumoniae"]],
    )
    v1_top10 = tmp_path / "S1.pipeline-top10.tsv"
    v1_top10.write_text(
        "contig_id\ttpm\thit_name\nctg1\tNA\t\nctg2\t500.0\tKlebsiella pneumoniae\n",
        encoding="utf-8",
    )
    v2_rep = tmp_path / "S1.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S1",
                "status": "COMPLETED",
                "n_contigs": 1,
                "calls": [
                    TaxonSummaryCall(
                        sample_id="S1",
                        taxid=573,
                        scientific_name="Klebsiella pneumoniae",
                        rank="species",
                        kingdom_group=KingdomGroup.BACTERIA,
                        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                        quarantine_status=QuarantineStatus.CLEAN,
                        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                        rpm_total_reads=200.0,
                    ).model_dump(mode="json")
                ],
            }
        ),
        encoding="utf-8",
    )
    res = run_shadow_audit(
        v1_summary_paths=[v1_sum, v1_top10],
        v2_report_paths=[v2_rep],
        sample_id="S1",
        out_dir=tmp_path / "shadow_empty_col3",
    )
    assert res["total_deltas"] == 1
    assert res["deltas"][0]["delta_category"] == "CONCORDANT"
    assert res["deltas"][0]["v1_top10_included"] is True


# ---------------------------------------------------------------------------
# H-01: Parquet writers handle >100 rows with leading nulls & full round-trip
# ---------------------------------------------------------------------------


def test_consensus_parquet_writers_handle_more_than_100_rows_with_leading_nulls(
    tmp_path: Path,
) -> None:
    nodes: list[tuple[int, int, str]] = [
        (1, 1, "no rank"),
        (2, 1, "superkingdom"),
        (10239, 1, "superkingdom"),
        (562, 2, "species"),
        (2697049, 10239, "species"),
    ]
    names: list[tuple[int, str, str]] = [
        (1, "root", "scientific name"),
        (2, "Bacteria", "scientific name"),
        (10239, "Viruses", "scientific name"),
        (562, "Escherichia coli", "scientific name"),
        (2697049, "Severe acute respiratory syndrome-related coronavirus", "scientific name"),
    ]
    for tid in range(1001, 1106):
        nodes.append((tid, 2, "species"))
        names.append((tid, f"Bacterium sp. {tid}", "scientific name"))

    td = _write_taxdump(tmp_path / "td_h01", nodes=nodes, names=names)
    ictv_vmr = _write_tsv(
        tmp_path / "ictv_vmr.tsv",
        ["NCBI_TaxID", "Species"],
        [["2697049", "Betacoronavirus pandemicum"]],
    )

    blast_rows: list[list[Any]] = []
    for idx in range(1, 105):
        cid = f"ctg_{idx:03d}"
        blast_rows.append(
            [
                cid,
                1500,
                f"ACC_B_{idx:03d}",
                f"Escherichia coli strain {idx}",
                99.5,
                1400,
                1,
                1400,
                1,
                1400,
                0.0,
                2500.0,
                562,
                "Bacteria",
            ]
        )

    # Viral contig with ICTV binomial & abundance after >100 bacterial contigs
    blast_rows.append(
        [
            "ctg_900_virus",
            1500,
            "ACC_VIR_900",
            "SARS-related coronavirus isolate",
            99.0,
            1400,
            1,
            1400,
            1,
            1400,
            0.0,
            2400.0,
            2697049,
            "Viruses",
        ]
    )
    # Chimeric split contig after >100 normal contigs
    blast_rows.extend(
        [
            [
                "ctg_999_chimera",
                1400,
                "ACC_CHIM_V",
                "SARS-related coronavirus segment",
                98.0,
                350,
                1,
                350,
                1,
                350,
                1e-80,
                600.0,
                2697049,
                "Viruses",
            ],
            [
                "ctg_999_chimera",
                1400,
                "ACC_CHIM_B",
                "Escherichia coli segment",
                98.0,
                350,
                900,
                1250,
                1,
                350,
                1e-80,
                600.0,
                562,
                "Bacteria",
            ],
        ]
    )
    blast_tsv = _write_tsv(tmp_path / "blast_h01.tsv", BLAST_OUTFMT6_COLS, blast_rows)

    abund_tsv = _write_tsv(
        tmp_path / "abundance_h01.tsv",
        ABUNDANCE_COLS,
        [["ctg_900_virus", 1500, 120, 15.0, 50.0, 12.5, 12.0, 85.0]],
    )

    unassembled_rows: list[list[Any]] = [
        [
            "S_H01",
            tid,
            f"Bacterium sp. {tid}",
            10,
            100,
            4,
            True,
            tid,
            99.0,
            5.0,
        ]
        for tid in range(1001, 1106)
    ]
    unasm_tsv = _write_tsv(tmp_path / "unassembled_h01.tsv", UNASSEMBLED_COLS, unassembled_rows)

    cons_dir = tmp_path / "consensus_h01"
    cfg = RunConfig(
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        enable_chimera_split_rescue=True,
    )
    records, calls, status = run_consensus(
        sample_id="S_H01",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=td,
        ictv_vmr=ictv_vmr,
        blast_paths=[blast_tsv],
        abundance_path=abund_tsv,
        unassembled_path=unasm_tsv,
        config=cfg,
        out_dir=cons_dir,
    )
    assert status == "COMPLETED"
    assert len(records) >= 106
    assert len(calls) >= 107

    contig_pq = cons_dir / "contig_calls.parquet"
    taxon_pq = cons_dir / "taxon_summary.parquet"
    assert contig_pq.is_file()
    assert taxon_pq.is_file()

    contig_df = pl.read_parquet(contig_pq)
    taxon_df = pl.read_parquet(taxon_pq)
    assert contig_df.height == len(records)
    assert taxon_df.height == len(calls)
    assert pl.Null not in contig_df.schema.values()
    assert pl.Null not in taxon_df.schema.values()
    assert contig_df.schema["ictv_binomial"] == pl.Utf8
    assert contig_df.schema["split_parent_contig_id"] == pl.Utf8
    assert contig_df.schema["tpm_nonhost"] == pl.Float64
    assert contig_df.schema["mean_depth"] == pl.Float64
    assert contig_df.schema["host_autosomal_median_depth"] == pl.Float64
    assert contig_df.schema["final_taxid"] == pl.Int64
    assert taxon_df.schema["taxid"] == pl.Int64
    assert taxon_df.schema["tpm_nonhost_sum"] == pl.Float64
    assert taxon_df.schema["max_contig_coverage_breadth_pct"] == pl.Float64
    assert taxon_df.schema["ictv_binomial"] == pl.Utf8
    assert taxon_df.schema["donor_sample_id"] == pl.Utf8
    assert taxon_df.schema["batch_ntc_ratio"] == pl.Float64
    assert taxon_df.schema["batch_lane_max_ratio"] == pl.Float64

    assert contig_df.filter(pl.col("ictv_binomial") == "Betacoronavirus pandemicum").height >= 1
    assert contig_df.filter(pl.col("split_parent_contig_id") == "ctg_999_chimera").height >= 1
    viral_taxon_rows = taxon_df.filter(pl.col("taxid") == 2697049)
    assert viral_taxon_rows.height == 1
    assert viral_taxon_rows["tpm_nonhost_sum"][0] == pytest.approx(50.0)
    assert viral_taxon_rows["ictv_binomial"][0] == "Betacoronavirus pandemicum"

    # Empty run_consensus also preserves full non-Null Parquet schemas
    empty_dir = tmp_path / "consensus_empty"
    _, _, empty_status = run_consensus(
        sample_id="S_EMPTY",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=td,
        out_dir=empty_dir,
    )
    assert empty_status == "COMPLETED_NO_CONTIGS"
    assert pl.Null not in pl.read_parquet(empty_dir / "contig_calls.parquet").schema.values()
    assert pl.Null not in pl.read_parquet(empty_dir / "taxon_summary.parquet").schema.values()

    # Round-trip emitted Parquet files through run_batch_qc and run_report
    s1_qc = tmp_path / "S_H01.host_qc.json"
    s1_qc.write_text(QCStatus(sample_id="S_H01").model_dump_json(), encoding="utf-8")
    s1_ctx = tmp_path / "S_H01.ctx.json"
    s1_ctx.write_text(
        SampleContext(
            sample_id="S_H01",
            batch_id="B_H01",
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            specimen_class=SpecimenClass.STERILE,
            raw_read_pairs=10000,
            nonhost_read_pairs=5000,
        ).model_dump_json(),
        encoding="utf-8",
    )
    ntc_tax = tmp_path / "NTC_H01.taxon_summary.json"
    ntc_tax.write_text(json.dumps([]), encoding="utf-8")
    ntc_qc = tmp_path / "NTC_H01.host_qc.json"
    ntc_qc.write_text(QCStatus(sample_id="NTC_H01").model_dump_json(), encoding="utf-8")
    ntc_ctx = tmp_path / "NTC_H01.ctx.json"
    ntc_ctx.write_text(
        SampleContext(
            sample_id="NTC_H01",
            batch_id="B_H01",
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            is_negative_control=True,
            raw_read_pairs=1000,
            nonhost_read_pairs=100,
        ).model_dump_json(),
        encoding="utf-8",
    )

    batch_calls, _, batch_summary = run_batch_qc(
        batch_id="B_H01",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[taxon_pq, ntc_tax],
        qc_status_paths=[s1_qc, ntc_qc],
        sample_context_paths=[s1_ctx, ntc_ctx],
        out_dir=tmp_path / "batch_h01",
    )
    assert batch_summary["n_samples_completed"] == 2
    assert len(batch_calls) == len(calls)

    report_out = tmp_path / "report_h01"
    artifacts = run_report(
        taxon_summary_paths=[taxon_pq],
        contig_decision_paths=[contig_pq],
        qc_status_paths=[s1_qc],
        sample_context_paths=[s1_ctx],
        out_dir=report_out,
    )
    assert "provenance_json" not in artifacts
    assert not (report_out / "provenance.json").exists()
    assert not (report_out / "sample_report.json").exists()
    report_json = json.loads((report_out / "S_H01.sample_report.json").read_text(encoding="utf-8"))
    assert report_json["n_contigs"] == len(records)
    assert report_json["contig_decisions_mode"] == "featured"
    assert report_json["contig_decisions_total"] == len(records)
    assert len(report_json["contig_decisions"]) < len(records)
    assert any(d["contig_id"] == "ctg_900_virus" for d in report_json["contig_decisions"])
    assert len(report_json["calls"]) + len(report_json["quarantined_calls"]) == len(calls)
    assert any(c.get("ictv_binomial") == "Betacoronavirus pandemicum" for c in report_json["calls"])
