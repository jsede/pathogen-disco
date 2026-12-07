"""Comprehensive unit tests for pathogen_disco.qc (MetaCOXI, sex-check, read retention)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import polars as pl
import pytest
import yaml

from pathogen_disco.qc import run_qc_host
from pathogen_disco.qc.metacoxi import METACOXI_SUMMARY_COLS, profile_metacoxi
from pathogen_disco.qc.read_retention import (
    cigar_aligned_length,
    evaluate_read_retention,
    is_host_aligned_read,
    screen_spikeins_and_polyx,
    should_retain_read_pair,
    trim_poly_g_and_poly_x,
)
from pathogen_disco.qc.sex_check import SEX_CHECK_COLS, evaluate_sex_check
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode
from pathogen_disco.schemas.evidence import (
    METACOXI_COVERAGE_COLS,
    METACOXI_METADATA_ALL_COLS,
    SchemaValidationError,
)
from pathogen_disco.schemas.manifest import HostSpec


def _write_pileup(path: Path, rows: list[list[Any]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(METACOXI_COVERAGE_COLS)
        for row in rows:
            writer.writerow(row)
    return path


def _write_metacoxi_meta(
    path: Path,
    rows: list[dict[str, Any]],
    *,
    columns: list[str] | None = None,
) -> Path:
    cols = columns or list(METACOXI_METADATA_ALL_COLS)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            defaults: dict[str, Any] = {
                "Sequence_Length": 658,
                "Kingdom": "Metazoa",
                "Kingdom_Taxid": 33208,
                "Phylum": "Chordata",
                "Phylum_Taxid": 7711,
                "Class": "Mammalia",
                "Class_Taxid": 40674,
                "Order": "Primates",
                "Order_Taxid": 9443,
                "Family": "Hominidae",
                "Family_Taxid": 9604,
                "Genus": "Homo",
                "Genus_Taxid": 9605,
                "MitochondrialGeneticCode": 2,
                "host": "Homo sapiens",
            }
            merged = {**defaults, **row}
            writer.writerow({c: merged.get(c, "") for c in cols})
    return path


def _human_host_spec() -> HostSpec:
    return HostSpec(
        host_taxid=9606,
        assembly="T2T-CHM13v2.0",
        accession="GCF_009914755.1",
        fcs_screened=True,
        hostile_masked_bowtie2_prefix="/db/Homo_sapiens",
        expected_host_class="Mammalia",
        sex_system="XY",
        chrX="NC_060947.1",
        chrY="NC_060948.1",
        chrX_nonpar_len_bp=151_000_000,
        chrY_nonpar_len_bp=59_000_000,
        mito="NC_012920.1",
        sex_check_supported=True,
    )


def _anser_host_spec() -> HostSpec:
    return HostSpec(
        host_taxid=8843,
        assembly="bAnsAns1.hap1.1",
        accession="GCA_964211835.1",
        fcs_screened=False,
        hostile_masked_bowtie2_prefix="/db/Anser_anser",
        expected_host_class="Aves",
        sex_system="ZW",
        chrX="NC_ZW_Z.1",
        chrY="NC_ZW_W.1",
        chrX_nonpar_len_bp=82_000_000,
        chrY_nonpar_len_bp=18_000_000,
        sex_check_supported=True,
    )


def test_metacoxi_named_headers_strand_and_coverage_boundaries(tmp_path: Path) -> None:
    pileup = _write_pileup(
        tmp_path / "cov.tsv",
        [
            # Exact boundary: Plus+Minus = 0+10=10 (minus-only), Covered_percent=25.0, Covered_bases=150 -> KEPT
            ["COI_MINUS", 3.0, 658, 0.42, 25.0, 150, 0, 10, 0.42, 3.0, 0.5],
            # Fails read count: 5+4=9 < 10 -> DROPPED
            ["COI_LOW_READS", 5.0, 658, 0.42, 80.0, 500, 5, 4, 0.42, 5.0, 0.5],
            # Fails covered_percent: 24.9 < 25.0 -> DROPPED
            ["COI_LOW_PCT", 5.0, 658, 0.42, 24.9, 160, 10, 10, 0.42, 5.0, 0.5],
            # Fails covered_bases: 149 < 150 -> DROPPED
            ["COI_LOW_BASES", 5.0, 658, 0.42, 30.0, 149, 10, 10, 0.42, 5.0, 0.5],
        ],
    )
    meta_rows = [
        {"Accession": "COI_MINUS", "Species": "Homo sapiens", "Species_Taxid": 9606},
        {"Accession": "COI_LOW_READS", "Species": "Mus musculus", "Species_Taxid": 10090},
        {"Accession": "COI_LOW_PCT", "Species": "Rattus norvegicus", "Species_Taxid": 10116},
        {"Accession": "COI_LOW_BASES", "Species": "Sus scrofa", "Species_Taxid": 9823},
    ]
    meta_a = _write_metacoxi_meta(tmp_path / "meta_a.tsv", meta_rows)
    reordered = [*reversed(METACOXI_METADATA_ALL_COLS), "Extra_Col"]
    meta_b = _write_metacoxi_meta(tmp_path / "meta_b.tsv", meta_rows, columns=reordered)

    df_a, info_a = profile_metacoxi(
        "S1",
        RunMode.CLINICAL,
        pileup,
        meta_a,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    df_b, info_b = profile_metacoxi(
        "S1",
        RunMode.CLINICAL,
        pileup,
        meta_b,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert df_a.columns == METACOXI_SUMMARY_COLS
    assert df_a.height == 1
    assert df_a["species_name"].to_list() == ["Homo sapiens"]
    assert df_a.equals(df_b)
    assert info_a == info_b
    assert info_a["host_coi_concordant"] is True
    assert info_a["coi_status"] == "COI_SIGNAL"

    # Missing Species_Taxid header must raise SchemaValidationError
    bad_meta = _write_metacoxi_meta(
        tmp_path / "bad_meta.tsv",
        meta_rows,
        columns=[c for c in METACOXI_METADATA_ALL_COLS if c != "Species_Taxid"],
    )
    with pytest.raises(SchemaValidationError, match="Species_Taxid"):
        profile_metacoxi("S1", RunMode.CLINICAL, pileup, bad_meta)


def test_metacoxi_empty_taxdump_merged_cycle_deleted_and_slice(tmp_path: Path) -> None:
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {"Accession": "COI_OLD", "Species": "Pteropus alecto", "Species_Taxid": 999001},
            {"Accession": "COI_DEL", "Species": "Deleted species", "Species_Taxid": 888888},
            {"Accession": "COI_CYC", "Species": "Cyclic species", "Species_Taxid": 777001},
        ],
    )
    empty_pileup = _write_pileup(tmp_path / "empty.tsv", [])
    df_empty, info_empty = profile_metacoxi("S_EMPTY", RunMode.WILDLIFE, empty_pileup, meta)
    assert df_empty.height == 0
    assert df_empty.columns == METACOXI_SUMMARY_COLS
    assert info_empty["coi_status"] == "COI_NO_SIGNAL"
    assert info_empty["host_coi_concordant"] is None

    # Self-contained taxdump with merged redirect, cycle, and delnodes
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "merged.dmp").write_text(
        "999001\t|\t9402\t|\n777001\t|\t777002\t|\n777002\t|\t777001\t|\n",
        encoding="utf-8",
    )
    (taxdump / "delnodes.dmp").write_text("888888\t|\n", encoding="utf-8")

    pileup = _write_pileup(
        tmp_path / "cov.tsv",
        [
            ["COI_OLD", 30.0, 658, 0.42, 85.0, 560, 100, 100, 0.42, 30.0, 2.0],
            ["COI_DEL", 5.0, 658, 0.42, 50.0, 300, 10, 10, 0.42, 5.0, 1.0],
            ["COI_CYC", 5.0, 658, 0.42, 50.0, 300, 10, 10, 0.42, 5.0, 1.0],
        ],
    )
    df_td, info_td = profile_metacoxi(
        "S_TD",
        RunMode.WILDLIFE,
        pileup,
        meta,
        declared_host_taxid=9402,
        taxdump_dir=taxdump,
    )
    assert info_td["host_coi_top_taxid"] == 9402
    assert info_td["host_coi_concordant"] is True
    assert "COI_DELETED_TAXID" in info_td["qc_flags"]
    assert df_td.filter(pl.col("species_name") == "Deleted species")["species_taxid"].to_list() == [
        None
    ]
    assert df_td.filter(pl.col("species_name") == "Cyclic species")["species_taxid"].to_list() == [
        None
    ]

    # coi_taxid_slice TSV resolution without taxdump_dir
    slice_tsv = tmp_path / "coi_slice.tsv"
    slice_tsv.write_text(
        "old_taxid\tnew_taxid\tstatus\tscientific_name\tphylum\tclass\n"
        "999001\t9402\tactive\tPteropus alecto\tChordata\tMammalia\n",
        encoding="utf-8",
    )
    pileup_slice = _write_pileup(
        tmp_path / "cov_slice.tsv",
        [["COI_OLD", 30.0, 658, 0.42, 85.0, 560, 100, 100, 0.42, 30.0, 2.0]],
    )
    _, info_slice = profile_metacoxi(
        "S_SLICE",
        RunMode.WILDLIFE,
        pileup_slice,
        meta,
        declared_host_taxid=9402,
        coi_taxid_slice=slice_tsv,
    )
    assert info_slice["host_coi_top_taxid"] == 9402
    assert info_slice["host_coi_concordant"] is True


def test_metacoxi_clinical_swap_vs_pooled_wildlife_and_parasite(tmp_path: Path) -> None:
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {
                "Accession": "COI_9402",
                "Species": "Pteropus alecto",
                "Species_Taxid": 9402,
                "host": "Pteropus alecto",
            },
            {
                "Accession": "COI_9408",
                "Species": "Pteropus poliocephalus",
                "Species_Taxid": 9408,
                "host": "Pteropus poliocephalus",
            },
            {
                "Accession": "COI_9406",
                "Species": "Rousettus leschenaultii",
                "Species_Taxid": 9406,
                "host": "Rousettus leschenaultii",
            },
            {
                "Accession": "COI_9823",
                "Species": "Sus scrofa",
                "Species_Taxid": 9823,
                "host": "Sus scrofa",
            },
            {
                "Accession": "COI_TICK",
                "Phylum": "Arthropoda",
                "Class": "Arachnida",
                "Species": "Ixodes holocyclus",
                "Species_Taxid": 6945,
                "MitochondrialGeneticCode": 5,
            },
        ],
    )
    # Pooled wildlife (0.36/0.34/0.30) + tick (87 reads) -> concordant + COI_PARASITE_OR_VECTOR_SIGNAL
    pooled = _write_pileup(
        tmp_path / "pooled.tsv",
        [
            ["COI_9402", 40.0, 658, 0.42, 85.0, 560, 180, 180, 0.42, 38.0, 5.0],
            ["COI_9408", 38.0, 658, 0.42, 82.0, 540, 170, 170, 0.42, 36.0, 5.0],
            ["COI_9406", 34.0, 658, 0.42, 80.0, 520, 150, 150, 0.42, 32.0, 5.0],
            ["COI_TICK", 12.0, 658, 0.39, 60.0, 400, 44, 43, 0.40, 11.0, 3.0],
        ],
    )
    _, info_pooled = profile_metacoxi(
        "W_POOL", RunMode.WILDLIFE, pooled, meta, declared_host_taxid=9402
    )
    assert info_pooled["host_coi_concordant"] is True
    assert "HOST_COI_MISMATCH" not in info_pooled["qc_flags"]
    assert info_pooled["coi_status"] == "COI_PARASITE_OR_VECTOR_SIGNAL"

    # Clinical mode with 0.36 declared vs 0.64 foreign (single_coi_swap_min=0.50) -> HOST_COI_MISMATCH
    swap_clin = _write_pileup(
        tmp_path / "swap_clin.tsv",
        [
            ["COI_9823", 60.0, 658, 0.44, 88.0, 580, 320, 320, 0.44, 58.0, 5.0],
            ["COI_9402", 30.0, 658, 0.42, 85.0, 560, 180, 180, 0.42, 28.0, 5.0],
        ],
    )
    _, info_clin_swap = profile_metacoxi(
        "C_SWAP", RunMode.CLINICAL, swap_clin, meta, declared_host_taxid=9402
    )
    assert info_clin_swap["host_coi_concordant"] is False
    assert "HOST_COI_MISMATCH" in info_clin_swap["qc_flags"]

    # Wildlife swap: declared < 0.20 AND foreign >= 0.50 -> HOST_COI_MISMATCH
    swap_wild = _write_pileup(
        tmp_path / "swap_wild.tsv",
        [
            ["COI_9823", 150.0, 658, 0.44, 88.0, 580, 450, 440, 0.44, 148.0, 10.0],
            ["COI_9402", 13.0, 658, 0.42, 70.0, 450, 40, 38, 0.42, 12.0, 2.0],
        ],
    )
    _, info_wild_swap = profile_metacoxi(
        "W_SWAP", RunMode.WILDLIFE, swap_wild, meta, declared_host_taxid=9402
    )
    assert info_wild_swap["host_coi_concordant"] is False
    assert "HOST_COI_MISMATCH" in info_wild_swap["qc_flags"]


def test_sex_check_xy_zw_low_depth_unsupported_and_rna_advisory(tmp_path: Path) -> None:
    human = _human_host_spec()
    anser = _anser_host_spec()

    # XY Male & Female
    xy_male = _write_pileup(
        tmp_path / "xy_male.tsv",
        [
            ["NC_060925.1", 20.0, 248_000_000, 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 5.0, 151_000_000, 0.40, 50.0, 30_000, 2500, 2500, 0.40, 5.0, 1.0],
            ["NC_060948.1", 5.0, 59_000_000, 0.40, 50.0, 15_000, 1000, 950, 0.40, 5.0, 1.0],
        ],
    )
    df_m, info_m = evaluate_sex_check("S_M", InputType.DNA, human, xy_male, declared_sex="M")
    assert df_m.columns == SEX_CHECK_COLS
    assert df_m.height == 1
    assert info_m["called_sex"] == "Male"
    assert info_m["sex_concordant"] is True

    # DNA sex discordance
    _, info_disc = evaluate_sex_check("S_DISC", InputType.DNA, human, xy_male, declared_sex="F")
    assert info_disc["sex_concordant"] is False
    assert "SEX_DISCORDANCE" in info_disc["qc_flags"]

    # RNA advisory only (never SEX_DISCORDANCE)
    _, info_rna = evaluate_sex_check("S_RNA", InputType.RNA, human, xy_male, declared_sex="F")
    assert info_rna["genetic_sex_call"] == "RNA_EXPRESSION_SEX_MARKER_Male"
    assert info_rna["sex_concordant"] is None
    assert "SEX_DISCORDANCE" not in info_rna["qc_flags"]

    # ZW Anser: ZZ=Male, ZW=Female (W_depth/Z_depth = 4.01 > 2.50, no upper cap!)
    zw_female = _write_pileup(
        tmp_path / "zw_f.tsv",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82_000_000, 0.40, 50.0, 25_000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18_000_000, 0.40, 70.0, 15_000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )
    df_zw, info_zw = evaluate_sex_check("BIRD_F", InputType.DNA, anser, zw_female, declared_sex="F")
    assert df_zw["sex_system"].to_list() == ["ZW"]
    assert df_zw["called_sex"].to_list() == ["Female"]
    assert info_zw["called_sex"] == "Female"
    assert info_zw["sex_concordant"] is True

    # Low depth / 0-0 -> INDETERMINATE_LOW_DEPTH / Undetermined_Low_Depth (never Male)
    zero = _write_pileup(
        tmp_path / "zero.tsv",
        [
            ["NC_060925.1", 0.0, 248_000_000, 0.41, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060947.1", 0.0, 151_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060948.1", 0.0, 59_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )
    _, info_zero = evaluate_sex_check("S_ZERO", InputType.DNA, human, zero)
    assert info_zero["genetic_sex_call"] == "INDETERMINATE_LOW_DEPTH"
    assert info_zero["called_sex"] == "Undetermined_Low_Depth"

    # Unsupported host
    bat = HostSpec(
        host_taxid=9402,
        assembly="ASM32557v1",
        accession="GCF_000325575.1",
        hostile_masked_bowtie2_prefix="/db/bat",
        expected_host_class="Mammalia",
        sex_check_supported=False,
    )
    _, info_unsup = evaluate_sex_check("S_BAT", InputType.DNA, bat, zero)
    assert info_unsup["genetic_sex_call"] == "SEX_CHECK_UNSUPPORTED"


def test_read_retention_rna_vs_dna_and_omitted_rrna_stats(tmp_path: Path) -> None:
    stats_fail = tmp_path / "fail_rrna.json"
    stats_fail.write_text(
        json.dumps(
            {
                "post_complexity_pairs": 1_000_000,
                "sortmerna_rrna_pairs": 880_000,
                "nonrrna_pairs": 120_000,
                "other_rRNA_pct": 12.5,
            }
        ),
        encoding="utf-8",
    )
    qc_rna_fail = evaluate_read_retention(
        "S_RNA_FAIL", RunMode.CLINICAL, InputType.RNA, rrna_stats=stats_fail
    )
    assert qc_rna_fail.ribo_depletion_status == "FAIL"
    assert qc_rna_fail.ribo_depletion_qc_status == "FAIL_RIBO_DEPLETION"
    assert qc_rna_fail.can_certify_negative is False
    assert "RIBO_DEPLETION_FAILURE" in qc_rna_fail.qc_flags
    assert "INSUFFICIENT_NONRRNA_DEPTH" in qc_rna_fail.qc_flags
    assert "OTHER_RRNA_AUDIT_REQUIRED" in qc_rna_fail.qc_flags

    qc_dna = evaluate_read_retention(
        "S_DNA_BYPASS", RunMode.CLINICAL, InputType.DNA, rrna_stats=stats_fail
    )
    assert qc_dna.ribo_depletion_status == "NOT_APPLICABLE"
    assert qc_dna.ribo_depletion_qc_status == "NOT_APPLICABLE_DNA"
    assert qc_dna.rrna_reads_discarded == 0
    assert qc_dna.can_certify_negative is True
    assert "RIBO_DEPLETION_FAILURE" not in qc_dna.qc_flags

    # RNA omitting --rrna-stats must NOT emit false INSUFFICIENT_NONRRNA_DEPTH or NOT_APPLICABLE_DNA
    fastp_low = tmp_path / "fastp_low.json"
    fastp_low.write_text(
        json.dumps(
            {
                "summary": {
                    "before_filtering": {"total_reads": 240},
                    "after_filtering": {"total_reads": 220},
                }
            }
        ),
        encoding="utf-8",
    )
    qc_rna_no_stats = evaluate_read_retention(
        "S_RNA_NO_RRNA",
        RunMode.CLINICAL,
        InputType.RNA,
        fastp_json=fastp_low,
        phix_removed=20,
        ercc_removed=10,
    )
    assert qc_rna_no_stats.ribo_depletion_status == "NOT_RUN"
    assert qc_rna_no_stats.ribo_depletion_qc_status == "NOT_RUN"
    assert "INSUFFICIENT_NONRRNA_DEPTH" not in qc_rna_no_stats.qc_flags
    assert qc_rna_no_stats.can_certify_negative is True

    # Wildlife depth floor 500K vs WARN 55%
    stats_warn = tmp_path / "warn_rrna.json"
    stats_warn.write_text(
        json.dumps(
            {
                "post_complexity_pairs": 1_200_000,
                "rrna_pairs": 660_000,
                "nonrrna_pairs": 540_000,
                "other_rRNA_pct": 1.0,
            }
        ),
        encoding="utf-8",
    )
    qc_wild_warn = evaluate_read_retention(
        "W_WARN",
        RunMode.WILDLIFE,
        InputType.RNA,
        rrna_stats=stats_warn,
        human_handler_reads_rpm=125.0,
    )
    assert qc_wild_warn.ribo_depletion_status == "WARN"
    assert qc_wild_warn.ribo_depletion_qc_status == "PARTIAL_RIBO_DEPLETION_WARN"
    assert "INSUFFICIENT_NONRRNA_DEPTH" not in qc_wild_warn.qc_flags
    assert "HUMAN_HANDLER_CONTAMINATION" in qc_wild_warn.qc_flags


def test_tradeoff3_cigar_host_retention_fm_b3_and_spikein_fm_c3() -> None:
    cfg = RunConfig()
    assert cigar_aligned_length("38M112S") == 38
    assert cigar_aligned_length("150M") == 150
    assert is_host_aligned_read("150M", 150, 0, input_type=InputType.RNA, config=cfg) is True
    assert is_host_aligned_read("38M112S", 150, 0, input_type=InputType.RNA, config=cfg) is False
    # DNA requires >= 0.70, RNA >= 0.65
    assert is_host_aligned_read("100M50S", 150, 0, input_type=InputType.DNA, config=cfg) is False
    assert is_host_aligned_read("100M50S", 150, 0, input_type=InputType.RNA, config=cfg) is True

    # FM-B3: 10 T. gondii TUB1 (38M112S + 1 HPRC hit group) retained, 50 H. sapiens ACTB (150M) depleted
    assert (
        should_retain_read_pair(
            "38M112S",
            150,
            0,
            "*",
            150,
            0,
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            hprc_hit_groups=1,
            hprc_confidence=0.30,
            config=cfg,
        )
        is True
    )
    assert (
        should_retain_read_pair(
            "150M",
            150,
            0,
            "150M",
            150,
            0,
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            hprc_hit_groups=5,
            hprc_confidence=0.40,
            config=cfg,
        )
        is False
    )
    # HPRC skipped in wildlife mode even with >= 3 hit groups
    assert (
        should_retain_read_pair(
            "*",
            150,
            0,
            "*",
            150,
            0,
            mode=RunMode.WILDLIFE,
            input_type=InputType.RNA,
            hprc_hit_groups=4,
            hprc_confidence=0.50,
            config=cfg,
        )
        is True
    )

    # FM-C3: 20 PhiX, 10 ERCC, 10 poly-G (35bp + 115G), 10 JEV
    prefix_35 = "ACGTACGTAC" * 3 + "ACGTA"
    assert trim_poly_g_and_poly_x(prefix_35 + "G" * 115, min_poly_len=10) == prefix_35
    pairs: list[dict[str, Any]] = []
    valid_seq = "ACGTACGTAC" * 15
    for i in range(20):
        pairs.append(
            {
                "read_id": f"phix_{i}",
                "r1_seq": valid_seq,
                "r2_seq": valid_seq,
                "spikein_target": "PhiX174",
                "spikein_pident": 99.5,
                "spikein_qcov": 1.0,
            }
        )
    for i in range(10):
        pairs.append(
            {
                "read_id": f"ercc_{i}",
                "r1_seq": valid_seq,
                "r2_seq": valid_seq,
                "spikein_target": "ERCC-00002",
                "spikein_pident": 99.0,
                "spikein_qcov": 0.95,
            }
        )
    for i in range(10):
        pairs.append(
            {
                "read_id": f"polyg_{i}",
                "r1_seq": ("ACGTACGTAC" * 3 + "ACGTN") + ("G" * 115),
                "r2_seq": valid_seq,
            }
        )
    for i in range(10):
        pairs.append({"read_id": f"jev_{i}", "r1_seq": valid_seq, "r2_seq": valid_seq})

    screened = screen_spikeins_and_polyx(pairs)
    assert screened["phix_reads_removed"] == 20
    assert screened["ercc_reads_removed"] == 10
    assert screened["polyx_length_dropped"] == 10
    assert len(screened["retained_pairs"]) == 10


def test_run_qc_host_manifest_lookup_and_outputs(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.yaml"
    manifest_data = {
        "schema_version": "2.0",
        "manifest_id": "unit_m",
        "created_utc": "2026-11-27T00:00:00Z",
        "taxonomy": {"ncbi_taxdump": {"path": str(tmp_path / "missing_taxdump")}},
        "databases": {},
        "hosts": {
            "Anser_anser": {
                "host_taxid": 8843,
                "assembly": "bAnsAns1",
                "accession": "GCA_964211835.1",
                "hostile_masked_bowtie2_prefix": "/db/anser",
                "expected_host_class": "Aves",
                "sex_system": "ZW",
                "chrX": "NC_ZW_Z.1",
                "chrY": "NC_ZW_W.1",
                "chrX_nonpar_len_bp": 82_000_000,
                "chrY_nonpar_len_bp": 18_000_000,
                "sex_check_supported": True,
            }
        },
    }
    manifest_path.write_text(yaml.safe_dump(manifest_data), encoding="utf-8")

    zw_pileup = _write_pileup(
        tmp_path / "zw.tsv",
        [
            ["NC_AUTO", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82_000_000, 0.40, 50.0, 25_000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18_000_000, 0.40, 70.0, 15_000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )
    out_dir = tmp_path / "qc_out"
    qc = run_qc_host(
        sample_id="BIRD_1",
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host_name="Anser_anser",
        manifest_path=manifest_path,
        host_pileup=zw_pileup,
        declared_sex="F",
        out_dir=out_dir,
    )
    assert qc.called_sex == "Female"
    assert qc.sex_concordant is True
    assert (out_dir / "host_qc.json").is_file()
    assert (out_dir / "metacoxi_summary.tsv").is_file()
    assert (out_dir / "sex_check.tsv").is_file()

    with pytest.raises(ValueError, match=r"not found in manifest\.hosts"):
        run_qc_host(
            sample_id="BAD_HOST",
            mode=RunMode.WILDLIFE,
            input_type=InputType.DNA,
            host_name="Unknown_species",
            manifest_path=manifest_path,
        )


def test_rrna_stats_2col_headered_empty_and_malformed(tmp_path: Path) -> None:
    # 1. 2-column headered TSV must NOT silently pass as a key-value map
    tsv_2col = tmp_path / "rrna_2col.tsv"
    tsv_2col.write_text(
        "post_complexity_pairs\trrna_pairs\n1000000\t850000\n",
        encoding="utf-8",
    )
    qc_2col = evaluate_read_retention(
        "S_2COL", RunMode.CLINICAL, InputType.RNA, rrna_stats=tsv_2col
    )
    assert qc_2col.ribo_depletion_status == "FAIL"
    assert qc_2col.rrna_reads_discarded == 850_000
    assert qc_2col.effective_nonrrna_read_pairs == 150_000
    assert qc_2col.rrna_total_pct == 85.0
    assert qc_2col.can_certify_negative is False
    assert "RIBO_DEPLETION_FAILURE" in qc_2col.qc_flags
    assert "INSUFFICIENT_NONRRNA_DEPTH" in qc_2col.qc_flags

    # 2. 2-column key-value TSV continues to parse accurately
    tsv_kv = tmp_path / "rrna_kv.tsv"
    tsv_kv.write_text(
        "post_complexity_pairs\t1000000\nrrna_pairs\t850000\n",
        encoding="utf-8",
    )
    qc_kv = evaluate_read_retention("S_KV", RunMode.CLINICAL, InputType.RNA, rrna_stats=tsv_kv)
    assert qc_kv.ribo_depletion_status == "FAIL"
    assert qc_kv.rrna_reads_discarded == 850_000

    # 3. Empty {} JSON and empty TSV in RNA mode behave identically to rrna_stats=None (NOT_RUN + fastp fallback)
    fastp_json = tmp_path / "fastp.json"
    fastp_json.write_text(
        json.dumps({"summary": {"after_filtering": {"total_reads": 3_000_000}}}),
        encoding="utf-8",
    )
    empty_json = tmp_path / "empty_rrna.json"
    empty_json.write_text("{}", encoding="utf-8")
    qc_empty_json = evaluate_read_retention(
        "S_EMPTY_JSON",
        RunMode.CLINICAL,
        InputType.RNA,
        fastp_json=fastp_json,
        rrna_stats=empty_json,
    )
    assert qc_empty_json.ribo_depletion_status == "NOT_RUN"
    assert qc_empty_json.ribo_depletion_qc_status == "NOT_RUN"
    assert qc_empty_json.effective_nonrrna_read_pairs == 1_500_000
    assert qc_empty_json.can_certify_negative is True

    empty_tsv = tmp_path / "empty_rrna.tsv"
    empty_tsv.write_text("", encoding="utf-8")
    qc_empty_tsv = evaluate_read_retention(
        "S_EMPTY_TSV",
        RunMode.CLINICAL,
        InputType.RNA,
        fastp_json=fastp_json,
        rrna_stats=empty_tsv,
    )
    assert qc_empty_tsv.ribo_depletion_status == "NOT_RUN"
    assert qc_empty_tsv.effective_nonrrna_read_pairs == 1_500_000

    # 4. Non-empty rrna_stats with no recognized numeric metric raises SchemaValidationError
    bad_json = tmp_path / "bad_rrna.json"
    bad_json.write_text(json.dumps({"unexpected_key": 123}), encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="no recognized numeric rRNA metric"):
        evaluate_read_retention("S_BAD_J", RunMode.CLINICAL, InputType.RNA, rrna_stats=bad_json)

    bad_tsv = tmp_path / "bad_rrna.tsv"
    bad_tsv.write_text("col_a\tcol_b\n1000\t2000\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="no recognized numeric rRNA metric"):
        evaluate_read_retention("S_BAD_T", RunMode.CLINICAL, InputType.RNA, rrna_stats=bad_tsv)

    non_numeric_tsv = tmp_path / "non_numeric_rrna.tsv"
    non_numeric_tsv.write_text("rrna_pairs\tnot_a_number\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="no recognized numeric rRNA metric"):
        evaluate_read_retention(
            "S_BAD_NUM", RunMode.CLINICAL, InputType.RNA, rrna_stats=non_numeric_tsv
        )


def test_sex_check_partial_na_raises_schema_validation_error(tmp_path: Path) -> None:
    human = _human_host_spec()
    # 1 of 3 rows has NA (33% <= 50%, so read_metacoxi_coverage allows it through with None)
    partial_na = _write_pileup(
        tmp_path / "partial_na.tsv",
        [
            ["NC_060925.1", 20.0, 248_000_000, 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 5.0, 151_000_000, 0.40, 50.0, 30_000, 2500, 2500, 0.40, 5.0, 1.0],
            ["NC_060948.1", 5.0, 59_000_000, 0.40, 50.0, 15_000, "NA", 950, 0.40, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-numeric"):
        evaluate_sex_check("S_NA_PLUS", InputType.DNA, human, partial_na)

    partial_na_len = _write_pileup(
        tmp_path / "partial_na_len.tsv",
        [
            ["NC_060925.1", 20.0, "NA", 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 5.0, 151_000_000, 0.40, 50.0, 30_000, 2500, 2500, 0.40, 5.0, 1.0],
            ["NC_060948.1", 5.0, 59_000_000, 0.40, 50.0, 15_000, 1000, 950, 0.40, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-numeric"):
        evaluate_sex_check("S_NA_LEN", InputType.DNA, human, partial_na_len)


def test_read_len_zero_and_phix_description_matching() -> None:
    cfg = RunConfig()
    # Explicit read_len <= 0 must return False immediately rather than falling back to query_len
    assert is_host_aligned_read("150M", 0, 0, input_type=InputType.DNA, config=cfg) is False
    assert is_host_aligned_read("150M", -5, 0, input_type=InputType.RNA, config=cfg) is False
    # read_len=None still falls back to query_len
    assert is_host_aligned_read("150M", None, 0, input_type=InputType.DNA, config=cfg) is True

    valid_seq = "ACGTACGTAC" * 15
    screened = screen_spikeins_and_polyx(
        [
            {
                "read_id": "phix_desc",
                "r1_seq": valid_seq,
                "r2_seq": valid_seq,
                "spikein_target": "NC_001422.1 Enterobacteria phage phiX174",
                "spikein_pident": 99.0,
                "spikein_qcov": 1.0,
            },
            {
                "read_id": "phix_prefix",
                "r1_seq": valid_seq,
                "r2_seq": valid_seq,
                "spikein_target": "PhiX_control_contig",
                "spikein_pident": 99.0,
                "spikein_qcov": 1.0,
            },
            {
                "read_id": "keep_sample",
                "r1_seq": valid_seq,
                "r2_seq": valid_seq,
            },
        ]
    )
    assert screened["phix_reads_removed"] == 2
    assert [p["read_id"] for p in screened["retained_pairs"]] == ["keep_sample"]


def test_metacoxi_merged_synonym_collapse_and_unique_order(tmp_path: Path) -> None:
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "merged.dmp").write_text("999001\t|\t9402\t|\n", encoding="utf-8")
    (taxdump / "names.dmp").write_text(
        "9402\t|\tPteropus alecto\t|\t\t|\tscientific name\t|\n",
        encoding="utf-8",
    )

    # Include duplicate Accession rows to verify maintain_order=True keeps first
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {"Accession": "COI_SYN", "Species": "Pteropus gouldii", "Species_Taxid": 999001},
            {"Accession": "COI_SYN", "Species": "Wrong duplicate", "Species_Taxid": 999999},
            {"Accession": "COI_CAN", "Species": "Pteropus alecto", "Species_Taxid": 9402},
        ],
    )
    pileup = _write_pileup(
        tmp_path / "cov.tsv",
        [
            ["COI_SYN", 20.0, 658, 0.42, 85.0, 560, 60, 60, 0.42, 20.0, 1.0],
            ["COI_CAN", 25.0, 658, 0.42, 85.0, 560, 80, 80, 0.42, 25.0, 1.0],
        ],
    )
    df, info = profile_metacoxi(
        "S_MERGE",
        RunMode.WILDLIFE,
        pileup,
        meta,
        declared_host_taxid=9402,
        taxdump_dir=taxdump,
    )
    assert df.height == 1
    assert df["species_taxid"].to_list() == [9402]
    assert df["species_name"].to_list() == ["Pteropus alecto"]
    assert df["n_accessions"].to_list() == [2]
    assert df["total_reads"].to_list() == [280]
    assert list(info["species_table"].keys()) == ["Pteropus alecto"]
    assert info["host_coi_concordant"] is True


def test_metacoxi_partial_na_or_nonfinite_raises_schema_validation_error(tmp_path: Path) -> None:
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {"Accession": "A1", "Species": "Homo sapiens", "Species_Taxid": 9606},
            {"Accession": "A2", "Species": "Mus musculus", "Species_Taxid": 10090},
            {"Accession": "A3", "Species": "Sus scrofa", "Species_Taxid": 9823},
        ],
    )
    # 1 of 3 rows has Avg_fold=NA (<= 50%, so read_metacoxi_coverage leaves None)
    na_avg_fold = _write_pileup(
        tmp_path / "na_avg_fold.tsv",
        [
            ["A1", "NA", 658, 0.4, 80.0, 500, 50, 50, 0.4, 20.0, 1.0],
            ["A2", 10.0, 658, 0.4, 70.0, 450, 20, 20, 0.4, 10.0, 1.0],
            ["A3", 5.0, 658, 0.4, 60.0, 400, 10, 10, 0.4, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-finite"):
        profile_metacoxi("S_NA", RunMode.CLINICAL, na_avg_fold, meta, declared_host_taxid=9606)

    # Non-finite NaN/inf in Avg_fold or Covered_percent must also raise SchemaValidationError
    nan_avg_fold = _write_pileup(
        tmp_path / "nan_avg_fold.tsv",
        [
            ["A1", "NaN", 658, 0.4, 80.0, 500, 50, 50, 0.4, 20.0, 1.0],
            ["A2", 10.0, 658, 0.4, 70.0, 450, 20, 20, 0.4, 10.0, 1.0],
            ["A3", 5.0, 658, 0.4, 60.0, 400, 10, 10, 0.4, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-finite"):
        profile_metacoxi("S_NAN", RunMode.CLINICAL, nan_avg_fold, meta, declared_host_taxid=9606)

    inf_cov_pct = _write_pileup(
        tmp_path / "inf_cov_pct.tsv",
        [
            ["A1", 20.0, 658, 0.4, "inf", 500, 50, 50, 0.4, 20.0, 1.0],
            ["A2", 10.0, 658, 0.4, 70.0, 450, 20, 20, 0.4, 10.0, 1.0],
            ["A3", 5.0, 658, 0.4, 60.0, 400, 10, 10, 0.4, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-finite"):
        profile_metacoxi("S_INF", RunMode.CLINICAL, inf_cov_pct, meta, declared_host_taxid=9606)

    na_plus = _write_pileup(
        tmp_path / "na_plus.tsv",
        [
            ["A1", 20.0, 658, 0.4, 80.0, 500, "NA", 50, 0.4, 20.0, 1.0],
            ["A2", 10.0, 658, 0.4, 70.0, 450, 20, 20, 0.4, 10.0, 1.0],
            ["A3", 5.0, 658, 0.4, 60.0, 400, 10, 10, 0.4, 5.0, 1.0],
        ],
    )
    with pytest.raises(SchemaValidationError, match="Null or non-finite"):
        profile_metacoxi("S_PLUS", RunMode.CLINICAL, na_plus, meta, declared_host_taxid=9606)


def test_rrna_stats_negative_metrics_raise_schema_validation_error(tmp_path: Path) -> None:
    neg_pairs = tmp_path / "neg_pairs.json"
    neg_pairs.write_text(
        json.dumps({"post_complexity_pairs": 1_000_000, "rrna_pairs": -50}),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="Negative value"):
        evaluate_read_retention("S_NEG1", RunMode.CLINICAL, InputType.RNA, rrna_stats=neg_pairs)

    neg_pct = tmp_path / "neg_pct.tsv"
    neg_pct.write_text("rrna_total_pct\t-1.5\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="Negative value"):
        evaluate_read_retention("S_NEG2", RunMode.CLINICAL, InputType.RNA, rrna_stats=neg_pct)

    neg_nonhost = tmp_path / "neg_nonhost.json"
    neg_nonhost.write_text(
        json.dumps({"post_complexity_pairs": 1_000_000, "nonhost_pairs": -10}),
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="Negative value"):
        evaluate_read_retention("S_NEG3", RunMode.CLINICAL, InputType.RNA, rrna_stats=neg_nonhost)

    neg_dna = tmp_path / "neg_dna.json"
    neg_dna.write_text(json.dumps({"post_complexity_pairs": -100}), encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="Negative value"):
        evaluate_read_retention("S_NEG4", RunMode.CLINICAL, InputType.DNA, rrna_stats=neg_dna)


def test_metacoxi_m1a_streaming_ragged_latin1_null_taxid_and_pipe_names(tmp_path: Path) -> None:
    """M1a: 5-col MetaCOXI streaming tolerates ragged 37-col rows, Latin-1, null TaxIDs, and '|' in names.dmp."""
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "merged.dmp").write_text("999001\t|\t9402\t|\n", encoding="utf-8")
    (taxdump / "names.dmp").write_text(
        "9402\t|\tPteropus alecto | Black flying fox\t|\t\t|\tScientific Name\t|\n",
        encoding="utf-8",
    )

    # Include non-target rows with Latin-1 + 37 ragged columns + null Species_Taxid
    cols = [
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
        "country_address",
    ]
    header = "\t".join(cols)
    nontarget = (
        "COI_IGNORED\t\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tPrimates\t9443\t"
        "Hominidae\t9604\tHomo\t9605\tHomo sapiens\t\t\tHomo sapiens\tCaf\xe9" + ("\textra" * 18)
    )
    target = (
        "COI_BAT\t658\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tChiroptera\t9397\t"
        "Pteropodidae\t9400\tPteropus\t9401\tPteropus alecto\t999001\t2\tPteropus alecto\tAus"
    )
    target_null_tid = (
        "COI_NOTID\t\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tChiroptera\t9397\t"
        "Pteropodidae\t9400\tPteropus\t9401\tPteropus alecto\t\t\tPteropus alecto\tAus"
    )
    meta = tmp_path / "MetaCOXI_Taxonomy_Metadata.tsv"
    meta.write_bytes(
        header.encode("utf-8")
        + b"\n"
        + nontarget.encode("latin-1")
        + b"\n"
        + target.encode("utf-8")
        + b"\n"
        + target_null_tid.encode("utf-8")
        + b"\n"
    )

    pileup = _write_pileup(
        tmp_path / "pileup.tsv",
        [
            ["COI_BAT", 30.0, 658, 0.42, 85.0, 560, 100, 100, 0.42, 30.0, 2.0],
            ["COI_NOTID", 10.0, 658, 0.42, 60.0, 400, 20, 20, 0.42, 10.0, 1.0],
            ["COI_ZERO", 0.0, 658, 0.42, 0.0, 0, 0, 0, 0.42, 0.0, 0.0],
        ],
    )
    df, info = profile_metacoxi(
        "S_M1A",
        RunMode.WILDLIFE,
        pileup,
        meta,
        declared_host_taxid=9402,
        declared_host_name="Pteropus alecto",
        taxdump_dir=taxdump,
    )
    assert info["host_coi_top_taxid"] == 9402
    assert info["host_coi_top_name"] == "Pteropus alecto | Black flying fox"
    assert info["host_coi_concordant"] is True
    assert df.height == 2


def test_metacoxi_bold_na_sentinels_rank_fallback_and_all_na_skip(tmp_path: Path) -> None:
    """R3 hotfix: BOLD 'NA'/missing sentinels in Species_Taxid & *_Taxid fall back cleanly or skip all-NA rows."""
    from pathogen_disco.schemas.evidence import read_metacoxi_metadata

    meta = _write_metacoxi_meta(
        tmp_path / "MetaCOXI_Taxonomy_Metadata.tsv",
        [
            # Exact real Gadi BOLD row: Species_Taxid='NA', valid Genus_Taxid=695667
            {
                "Accession": "MHMYT216-13.COI-5P",
                "Sequence_Length": "NA",
                "Kingdom": "Metazoa",
                "Kingdom_Taxid": "33208",
                "Phylum": "Arthropoda",
                "Phylum_Taxid": "6656",
                "Class": "Insecta",
                "Class_Taxid": "50557",
                "Order": "Diptera",
                "Order_Taxid": "7147",
                "Family": "Mycetophilidae",
                "Family_Taxid": "29032",
                "Genus": "Itomia",
                "Genus_Taxid": "695667",
                "Species": "Itomia opisthographa",
                "Species_Taxid": "NA",
                "MitochondrialGeneticCode": "N/A",
                "host": "-",
            },
            # Higher-rank cascade: Species/Genus/Family all sentinels -> falls back to Order_Taxid=9443
            {
                "Accession": "BOLD_ORDER_FALLBACK",
                "Sequence_Length": "null",
                "Kingdom": "Metazoa",
                "Kingdom_Taxid": "33208",
                "Phylum": "Chordata",
                "Phylum_Taxid": "7711",
                "Class": "Mammalia",
                "Class_Taxid": "40674",
                "Order": "Primates",
                "Order_Taxid": "9443",
                "Family": "NA",
                "Family_Taxid": "NaN",
                "Genus": "None",
                "Genus_Taxid": "none",
                "Species": "-",
                "Species_Taxid": "n/a",
                "MitochondrialGeneticCode": "-",
                "host": "NA",
            },
            # All rank *_Taxid columns are missing-value sentinels -> cleanly skipped
            {
                "Accession": "BOLD_ALL_NA",
                "Sequence_Length": "NA",
                "Kingdom": "NA",
                "Kingdom_Taxid": "NA",
                "Phylum": "N/A",
                "Phylum_Taxid": "N/A",
                "Class": "None",
                "Class_Taxid": "NaN",
                "Order": "null",
                "Order_Taxid": "None",
                "Family": "-",
                "Family_Taxid": "null",
                "Genus": "",
                "Genus_Taxid": "-",
                "Species": "NA",
                "Species_Taxid": "NA",
                "MitochondrialGeneticCode": "NA",
                "host": "NA",
            },
        ],
    )

    # 1. read_metacoxi_metadata parses all NA sentinels cleanly as None
    mdf = read_metacoxi_metadata(meta)
    assert mdf.height == 3
    by_acc = {r["Accession"]: r for r in mdf.to_dicts()}
    assert by_acc["MHMYT216-13.COI-5P"]["Species_Taxid"] is None
    assert by_acc["MHMYT216-13.COI-5P"]["Genus_Taxid"] == 695667
    assert by_acc["MHMYT216-13.COI-5P"]["Sequence_Length"] is None
    assert by_acc["MHMYT216-13.COI-5P"]["MitochondrialGeneticCode"] is None
    assert by_acc["BOLD_ORDER_FALLBACK"]["Species_Taxid"] is None
    assert by_acc["BOLD_ORDER_FALLBACK"]["Genus_Taxid"] is None
    assert by_acc["BOLD_ORDER_FALLBACK"]["Family_Taxid"] is None
    assert by_acc["BOLD_ORDER_FALLBACK"]["Order_Taxid"] == 9443
    for col in (
        "Species_Taxid",
        "Genus_Taxid",
        "Family_Taxid",
        "Order_Taxid",
        "Class_Taxid",
        "Phylum_Taxid",
        "Kingdom_Taxid",
    ):
        assert by_acc["BOLD_ALL_NA"][col] is None

    # 2. profile_metacoxi falls back to Genus_Taxid=695667 / Order_Taxid=9443 and skips BOLD_ALL_NA
    pileup_mixed = _write_pileup(
        tmp_path / "pileup_mixed.tsv",
        [
            ["MHMYT216-13.COI-5P", 25.0, 658, 0.38, 80.0, 520, 60, 60, 0.38, 25.0, 2.0],
            ["BOLD_ORDER_FALLBACK", 12.0, 658, 0.41, 60.0, 400, 30, 30, 0.41, 12.0, 1.0],
            ["BOLD_ALL_NA", 10.0, 658, 0.40, 55.0, 360, 20, 20, 0.40, 10.0, 1.0],
        ],
    )
    df_mixed, info_mixed = profile_metacoxi(
        "ICU075_1_RNA",
        RunMode.CLINICAL,
        pileup_mixed,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert df_mixed.height == 2
    by_name = {r["species_name"]: r for r in df_mixed.to_dicts()}
    assert by_name["Itomia opisthographa"]["species_taxid"] == 695667
    assert by_name["Itomia opisthographa"]["is_parasite_or_vector"] is True
    assert by_name["Primates"]["species_taxid"] == 9443
    assert "BOLD_ALL_NA" not in info_mixed["species_table"]

    # 3. Pileup matching ONLY an all-'NA' taxid row cleanly returns empty COI_NO_SIGNAL without crashing
    pileup_only_na = _write_pileup(
        tmp_path / "pileup_only_na.tsv",
        [
            ["BOLD_ALL_NA", 10.0, 658, 0.40, 55.0, 360, 20, 20, 0.40, 10.0, 1.0],
        ],
    )
    df_na, info_na = profile_metacoxi(
        "Blank_1_DNA",
        RunMode.CLINICAL,
        pileup_only_na,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert df_na.height == 0
    assert info_na["coi_status"] == "COI_NO_SIGNAL"
    assert info_na["host_coi_top_taxid"] is None
    assert info_na["species_table"] == {}

    # 4. Truly corrupt non-sentinel Species_Taxid still fails loudly with SchemaValidationError
    bad_meta = _write_metacoxi_meta(
        tmp_path / "bad_tid.tsv",
        [{"Accession": "ACC_CORRUPT", "Species": "Homo sapiens", "Species_Taxid": "not_a_taxid"}],
    )
    pileup_bad = _write_pileup(
        tmp_path / "pileup_bad.tsv",
        [["ACC_CORRUPT", 20.0, 658, 0.42, 80.0, 520, 50, 50, 0.42, 20.0, 1.0]],
    )
    with pytest.raises(SchemaValidationError, match="Invalid Species_Taxid"):
        profile_metacoxi("S_BAD", RunMode.CLINICAL, pileup_bad, bad_meta)


def test_metacoxi_zero_human_reads_never_concordant(tmp_path: Path) -> None:
    """P1 #11: clinical/wildlife samples with vert_total > 0 and declared_vert_reads == 0 are NEVER concordant."""
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {
                "Accession": "COI_MOUSE",
                "Species": "Mus musculus",
                "Species_Taxid": 10090,
                "Genus": "Mus",
                "Genus_Taxid": 10088,
                "Family": "Muridae",
                "Family_Taxid": 10066,
                "Order": "Rodentia",
                "Order_Taxid": 9989,
                "host": "Mus musculus",
            },
            {
                "Accession": "COI_RAT",
                "Species": "Rattus norvegicus",
                "Species_Taxid": 10116,
                "Genus": "Rattus",
                "Genus_Taxid": 10114,
                "Family": "Muridae",
                "Family_Taxid": 10066,
                "Order": "Rodentia",
                "Order_Taxid": 9989,
                "host": "Rattus norvegicus",
            },
            {
                "Accession": "COI_PIG",
                "Species": "Sus scrofa",
                "Species_Taxid": 9823,
                "Genus": "Sus",
                "Genus_Taxid": 9822,
                "Family": "Suidae",
                "Family_Taxid": 9821,
                "Order": "Artiodactyla",
                "Order_Taxid": 91561,
                "host": "Sus scrofa",
            },
        ],
    )
    # 40% / 35% / 25% non-human vertebrates -> top_vert_frac=0.40 < 0.50, declared_vert_reads=0
    pileup = _write_pileup(
        tmp_path / "zero_human.tsv",
        [
            ["COI_MOUSE", 20.0, 658, 0.42, 80.0, 520, 20, 20, 0.42, 20.0, 1.0],
            ["COI_RAT", 18.0, 658, 0.42, 75.0, 490, 18, 17, 0.42, 18.0, 1.0],
            ["COI_PIG", 12.0, 658, 0.42, 60.0, 390, 13, 12, 0.42, 12.0, 1.0],
        ],
    )
    _, info_clin = profile_metacoxi(
        "C_ZERO_HUMAN",
        RunMode.CLINICAL,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert info_clin["host_coi_concordant"] is False
    assert "HOST_COI_MISMATCH" in info_clin["qc_flags"]

    _, info_wild = profile_metacoxi(
        "W_ZERO_HUMAN",
        RunMode.WILDLIFE,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert info_wild["host_coi_concordant"] is False
    assert "HOST_COI_MISMATCH" in info_wild["qc_flags"]


def test_metacoxi_species_pre_aggregation_before_min_reads(tmp_path: Path) -> None:
    """P1 #11: per-accession coverage gates stay pre-join; metacoxi_min_reads applies post-aggregation."""
    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {"Accession": f"HS_{i}", "Species": "Homo sapiens", "Species_Taxid": 9606}
            for i in range(5)
        ]
        + [
            {
                "Accession": "MM_9",
                "Species": "Mus musculus",
                "Species_Taxid": 10090,
                "Genus": "Mus",
                "Genus_Taxid": 10088,
                "host": "Mus musculus",
            }
        ],
    )
    pileup = _write_pileup(
        tmp_path / "split_haplotypes.tsv",
        [
            ["HS_0", 2.0, 658, 0.42, 30.0, 190, 2, 1, 0.42, 2.0, 0.5],
            ["HS_1", 2.0, 658, 0.42, 30.0, 190, 2, 1, 0.42, 2.0, 0.5],
            ["HS_2", 2.0, 658, 0.42, 30.0, 190, 2, 1, 0.42, 2.0, 0.5],
            ["HS_3", 2.0, 658, 0.42, 30.0, 190, 2, 1, 0.42, 2.0, 0.5],
            # Fails Covered_bases (100 < 150) -> dropped per-accession despite 20 reads
            ["HS_4", 10.0, 658, 0.42, 30.0, 100, 10, 10, 0.42, 10.0, 0.5],
            # Single-accession non-host with 9 reads (< 10) -> dropped post-aggregation
            ["MM_9", 5.0, 658, 0.42, 80.0, 500, 5, 4, 0.42, 5.0, 0.5],
        ],
    )
    df, info = profile_metacoxi(
        "S_SPLIT_HAP",
        RunMode.CLINICAL,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert df.height == 1
    assert df["species_name"].to_list() == ["Homo sapiens"]
    assert df["total_reads"].to_list() == [12]
    assert df["n_accessions"].to_list() == [4]
    assert info["host_coi_concordant"] is True
    assert "Mus musculus" not in info["species_table"]


def test_metacoxi_control_skip_via_cli_and_python(tmp_path: Path) -> None:
    """P1 #11: negative & positive controls skip HOST_COI_MISMATCH and emit host_coi_concordant=None."""
    from typer.testing import CliRunner

    from pathogen_disco.cli import app

    meta = _write_metacoxi_meta(
        tmp_path / "meta.tsv",
        [
            {
                "Accession": "CTRL_FISH",
                "Species": "Salmo salar",
                "Species_Taxid": 8030,
                "Class": "Actinopterygii",
                "Class_Taxid": 7898,
                "Genus": "Salmo",
                "Genus_Taxid": 8028,
                "host": "Salmo salar",
            }
        ],
    )
    pileup = _write_pileup(
        tmp_path / "ctrl_cov.tsv",
        [["CTRL_FISH", 15.0, 658, 0.44, 80.0, 520, 10, 10, 0.44, 15.0, 1.0]],
    )
    _, info_ntc = profile_metacoxi(
        "Blank_1",
        RunMode.CLINICAL,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
        is_negative_control=True,
    )
    assert info_ntc["host_coi_concordant"] is None
    assert "HOST_COI_MISMATCH" not in info_ntc["qc_flags"]

    _, info_pos = profile_metacoxi(
        "Zymo_1",
        RunMode.CLINICAL,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
        is_positive_control=True,
    )
    assert info_pos["host_coi_concordant"] is None
    assert "HOST_COI_MISMATCH" not in info_pos["qc_flags"]

    host_spec_path = tmp_path / "host_spec.json"
    host_spec_path.write_text(json.dumps(_human_host_spec().model_dump(mode="json")), encoding="utf-8")
    runner = CliRunner()
    for sid, flag in (("Blank_1_CLI", "--is-negative-control"), ("Zymo_1_CLI", "--is-positive-control")):
        qc_json = tmp_path / f"{sid}.host_qc.json"
        mc_tsv = tmp_path / f"{sid}.metacoxi.tsv"
        res = runner.invoke(
            app,
            [
                "qc-host",
                "--sample-id",
                sid,
                "--mode",
                "clinical",
                "--input-type",
                "dna",
                "--host-spec",
                str(host_spec_path),
                "--host",
                "Homo_sapiens",
                "--metacoxi-pileup",
                str(pileup),
                "--metacoxi-metadata",
                str(meta),
                flag,
                "--out-qc-json",
                str(qc_json),
                "--out-metacoxi-tsv",
                str(mc_tsv),
            ],
        )
        assert res.exit_code == 0, res.output
        payload = json.loads(qc_json.read_text(encoding="utf-8"))
        assert payload["host_coi_concordant"] is None
        assert "HOST_COI_MISMATCH" not in payload["qc_flags"]
        assert "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" not in payload["qc_flags"]


def test_metacoxi_contaminated_coi_blocklist(tmp_path: Path) -> None:
    """P1 #11: known contaminated COI accessions are excluded while unblocked wildlife detections stay intact."""
    meta = _write_metacoxi_meta(
        tmp_path / "meta_bl.tsv",
        [
            {"Accession": "HS_REAL", "Species": "Homo sapiens", "Species_Taxid": 9606},
            {
                "Accession": "MH776986",
                "Species": "Distichodus rostratus",
                "Species_Taxid": 1027345,
                "Class": "Actinopterygii",
                "Class_Taxid": 7898,
            },
            {
                "Accession": "MH776981.1",
                "Species": "Clarias gabonensis",
                "Species_Taxid": 322707,
                "Class": "Actinopterygii",
                "Class_Taxid": 7898,
            },
            {
                "Accession": "KM578803",
                "Species": "Dermestes lardarius",
                "Species_Taxid": 219542,
                "Phylum": "Arthropoda",
                "Class": "Insecta",
            },
            {
                "Accession": "JQ350477",
                "Species": "Dipodidae sp. ETBM022-11",
                "Species_Taxid": 1147103,
            },
            {
                "Accession": "WILD_DERM_1",
                "Species": "Dermestes lardarius",
                "Species_Taxid": 219542,
                "Phylum": "Arthropoda",
                "Class": "Insecta",
            },
        ],
    )
    pileup_clin = _write_pileup(
        tmp_path / "clin_bl.tsv",
        [
            ["HS_REAL", 15.0, 658, 0.42, 70.0, 460, 20, 20, 0.42, 15.0, 1.0],
            ["MH776986", 40.0, 637, 0.42, 100.0, 637, 200, 221, 0.42, 40.0, 2.0],
            ["MH776981.1", 35.0, 633, 0.42, 100.0, 633, 180, 180, 0.42, 35.0, 2.0],
            ["KM578803", 25.0, 346, 0.40, 96.0, 332, 60, 60, 0.40, 25.0, 1.0],
            ["JQ350477", 20.0, 661, 0.42, 68.0, 451, 100, 103, 0.42, 20.0, 1.0],
        ],
    )
    df_clin, info_clin = profile_metacoxi(
        "ICU_BL",
        RunMode.CLINICAL,
        pileup_clin,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
    )
    assert df_clin["species_name"].to_list() == ["Homo sapiens"]
    assert list(info_clin["species_table"].keys()) == ["Homo sapiens"]
    assert info_clin["host_coi_concordant"] is True

    # Unblocked accession of Dermestes lardarius in wildlife mode is NOT blocked
    pileup_wild = _write_pileup(
        tmp_path / "wild_ok.tsv",
        [["WILD_DERM_1", 20.0, 346, 0.40, 90.0, 310, 30, 30, 0.40, 20.0, 1.0]],
    )
    df_wild, info_wild = profile_metacoxi(
        "WILD_OK",
        RunMode.WILDLIFE,
        pileup_wild,
        meta,
        declared_host_taxid=9402,
    )
    assert df_wild["species_name"].to_list() == ["Dermestes lardarius"]
    assert "Dermestes lardarius" in info_wild["species_table"]


def test_metacoxi_active_taxid_synonym_canonicalization(tmp_path: Path) -> None:
    """Low Challenge 2: accessions sharing an active Species_Taxid with different Species strings merge canonically."""
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "names.dmp").write_text(
        "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n",
        encoding="utf-8",
    )
    meta = _write_metacoxi_meta(
        tmp_path / "meta_syn.tsv",
        [
            {"Accession": "HS_SYN_1", "Species": "Homo sapiens", "Species_Taxid": 9606},
            {"Accession": "HS_SYN_2", "Species": "Homo sapiens sapiens", "Species_Taxid": 9606},
        ],
    )
    pileup = _write_pileup(
        tmp_path / "cov_syn.tsv",
        [
            ["HS_SYN_1", 5.0, 658, 0.42, 60.0, 400, 3, 2, 0.42, 5.0, 1.0],
            ["HS_SYN_2", 5.0, 658, 0.42, 60.0, 400, 3, 2, 0.42, 5.0, 1.0],
        ],
    )
    df, info = profile_metacoxi(
        "S_ACTIVE_SYN",
        RunMode.CLINICAL,
        pileup,
        meta,
        declared_host_taxid=9606,
        declared_host_name="Homo_sapiens",
        taxdump_dir=taxdump,
    )
    assert df.height == 1
    assert df["species_taxid"].to_list() == [9606]
    assert df["species_name"].to_list() == ["Homo sapiens"]
    assert df["n_accessions"].to_list() == [2]
    assert df["total_reads"].to_list() == [10]
    assert info["host_coi_concordant"] is True
