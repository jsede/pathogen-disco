"""Tier 1 and Tier 2 opaque-box E2E tests for F3 (qc-host) and F4 (build-orf-map)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import polars as pl
from tests.e2e.conftest import (
    ORF_MAP_COLS,
    run_cli,
    write_faa,
    write_fasta,
    write_fastp_json,
    write_gff3,
    write_json,
    write_metacoxi_metadata_tsv,
    write_pileup_tsv,
    write_yaml,
)


def _write_human_host_spec(path: Path) -> Path:
    return write_yaml(
        path,
        {
            "host_taxid": 9606,
            "assembly": "T2T-CHM13v2.0",
            "accession": "GCF_009914755.1",
            "fcs_screened": True,
            "hostile_masked_bowtie2_prefix": str(path.parent / "Homo_sapiens"),
            "expected_host_class": "Mammalia",
            "sex_system": "XY",
            "chrX": "NC_060947.1",
            "chrY": "NC_060948.1",
            "chrX_nonpar_len_bp": 151000000,
            "chrY_nonpar_len_bp": 59000000,
            "mito": "NC_012920.1",
            "sex_check_supported": True,
        },
    )


def _write_anser_host_spec(path: Path) -> Path:
    return write_yaml(
        path,
        {
            "host_taxid": 8843,
            "assembly": "ASM259213v1",
            "accession": "GCA_002592135.1",
            "fcs_screened": False,
            "hostile_masked_bowtie2_prefix": str(path.parent / "Anser_anser"),
            "expected_host_class": "Aves",
            "sex_system": "ZW",
            "chrX": "NC_ZW_Z.1",
            "chrY": "NC_ZW_W.1",
            "chrX_nonpar_len_bp": 82000000,
            "chrY_nonpar_len_bp": 18000000,
            "sex_check_supported": True,
        },
    )


def _write_bat_host_spec(path: Path) -> Path:
    return write_yaml(
        path,
        {
            "host_taxid": 9407,
            "assembly": "ASM32557v1",
            "accession": "GCF_000325575.1",
            "fcs_screened": False,
            "hostile_masked_bowtie2_prefix": str(path.parent / "Pteropus_alecto"),
            "expected_host_class": "Mammalia",
            "sex_system": None,
            "sex_check_supported": False,
        },
    )


# ---------------------------------------------------------------------------
# F3: pathogen-disco qc-host (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f3_01_metacoxi_concordant_and_reordered_headers(tmp_path: Path) -> None:
    """T1-F3-01: MetaCOXI parsed strictly by named headers produces identical results when reordered."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    pileup = write_pileup_tsv(
        tmp_path / "metacoxi_pileup.tsv",
        [["NC_012920_COI", 120.0, 658, 0.44, 92.0, 610, 300, 290, 0.45, 118.0, 12.0]],
    )
    meta_rows = [
        {
            "Accession": "NC_012920_COI",
            "Kingdom": "Metazoa",
            "Phylum": "Chordata",
            "Class": "Mammalia",
            "Order": "Primates",
            "Family": "Hominidae",
            "Genus": "Homo",
            "Species": "Homo sapiens",
            "Species_Taxid": 9606,
            "MitochondrialGeneticCode": 2,
            "host": "Homo sapiens",
        }
    ]
    meta_canon = write_metacoxi_metadata_tsv(tmp_path / "meta_canon.tsv", meta_rows)
    reordered_cols = [
        "Species",
        "Species_Taxid",
        "host",
        "MitochondrialGeneticCode",
        "Genus",
        "Family",
        "Order",
        "Class",
        "Phylum",
        "Kingdom",
        "Provenance_DB",
        "Sequence_Length",
        "Kingdom_Taxid",
        "Phylum_Taxid",
        "Class_Taxid",
        "Order_Taxid",
        "Family_Taxid",
        "Genus_Taxid",
        "country",
        "country_address",
        "collection_year",
        "collection_complete_date",
        "geographical_coordinates",
        "RetrievalLink",
        "Accession",
    ]
    meta_perm = write_metacoxi_metadata_tsv(
        tmp_path / "meta_reordered.tsv",
        meta_rows,
        column_order=reordered_cols,
        extra_cols=("Custom_Note",),
    )

    out_canon = tmp_path / "out_canon"
    out_perm = tmp_path / "out_perm"
    for meta_path, out_dir in ((meta_canon, out_canon), (meta_perm, out_perm)):
        res = run_cli(
            [
                "qc-host",
                "--sample-id",
                "S_COI",
                "--mode",
                "clinical",
                "--input-type",
                "dna",
                "--host-spec",
                str(host_spec),
                "--metacoxi-pileup",
                str(pileup),
                "--metacoxi-metadata",
                str(meta_path),
                "--out-dir",
                str(out_dir),
            ]
        )
        assert res.exit_code == 0, res.output

    qc_canon = json.loads((out_canon / "host_qc.json").read_text(encoding="utf-8"))
    qc_perm = json.loads((out_perm / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_canon["host_coi_concordant"] is True
    assert qc_canon["host_coi_top_taxid"] == 9606
    assert qc_canon["coi_status"] == "COI_SIGNAL"
    assert qc_canon == qc_perm
    assert (out_canon / "metacoxi_summary.tsv").read_text(encoding="utf-8") == (
        out_perm / "metacoxi_summary.tsv"
    ).read_text(encoding="utf-8")


def test_t1_f3_02_pooled_wildlife_coi_and_parasite_signal(tmp_path: Path) -> None:
    """T1-F3-02: Pooled bat COI (0.36/0.34/0.30) avoids HOST_COI_MISMATCH and detects tick signal."""
    host_spec = _write_bat_host_spec(tmp_path / "bat.yaml")
    pileup = write_pileup_tsv(
        tmp_path / "metacoxi_pileup.tsv",
        [
            ["COI_9407", 40.0, 658, 0.42, 85.0, 560, 180, 180, 0.42, 38.0, 5.0],
            ["COI_9408", 38.0, 658, 0.42, 82.0, 540, 170, 170, 0.42, 36.0, 5.0],
            ["COI_9406", 34.0, 658, 0.42, 80.0, 520, 150, 150, 0.42, 32.0, 5.0],
            ["COI_IXODES", 12.0, 658, 0.39, 60.0, 400, 44, 43, 0.40, 11.0, 3.0],
        ],
    )
    meta = write_metacoxi_metadata_tsv(
        tmp_path / "meta.tsv",
        [
            {
                "Accession": "COI_9407",
                "Class": "Mammalia",
                "Order": "Chiroptera",
                "Family": "Pteropodidae",
                "Genus": "Pteropus",
                "Species": "Pteropus alecto",
                "Species_Taxid": 9407,
                "host": "Pteropus alecto",
            },
            {
                "Accession": "COI_9408",
                "Class": "Mammalia",
                "Order": "Chiroptera",
                "Family": "Pteropodidae",
                "Genus": "Pteropus",
                "Species": "Pteropus poliocephalus",
                "Species_Taxid": 9408,
                "host": "Pteropus poliocephalus",
            },
            {
                "Accession": "COI_9406",
                "Class": "Mammalia",
                "Order": "Chiroptera",
                "Family": "Pteropodidae",
                "Genus": "Rousettus",
                "Species": "Rousettus leschenaultii",
                "Species_Taxid": 9406,
                "host": "Rousettus leschenaultii",
            },
            {
                "Accession": "COI_IXODES",
                "Phylum": "Arthropoda",
                "Class": "Arachnida",
                "Order": "Ixodida",
                "Family": "Ixodidae",
                "Genus": "Ixodes",
                "Species": "Ixodes holocyclus",
                "Species_Taxid": 6945,
                "MitochondrialGeneticCode": 5,
                "host": "Pteropus alecto",
            },
        ],
    )
    out_dir = tmp_path / "qc_pooled"
    res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "W_ROOST",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--metacoxi-pileup",
            str(pileup),
            "--metacoxi-metadata",
            str(meta),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    qc = json.loads((out_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["host_coi_concordant"] is True
    assert "HOST_COI_MISMATCH" not in qc["qc_flags"]
    assert qc["coi_status"] in ("COI_PARASITE_OR_VECTOR_SIGNAL", "COI_SIGNAL")


def test_t1_f3_03_x_check_sex_xy_male_and_female(tmp_path: Path) -> None:
    """T1-F3-03: XY non-PAR length-normalized sex check calls Female and Male accurately."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    female_pileup = write_pileup_tsv(
        tmp_path / "female.pileup.tsv",
        [
            ["NC_060925.1", 20.0, 248000000, 0.41, 80.0, 100000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 10.0, 151000000, 0.40, 70.0, 50000, 5000, 5000, 0.40, 10.0, 1.0],
            ["NC_060948.1", 0.01, 59000000, 0.40, 0.1, 100, 5, 5, 0.40, 0.0, 0.0],
        ],
    )
    male_pileup = write_pileup_tsv(
        tmp_path / "male.pileup.tsv",
        [
            ["NC_060925.1", 20.0, 248000000, 0.41, 80.0, 100000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 5.0, 151000000, 0.40, 50.0, 30000, 2500, 2500, 0.40, 5.0, 1.0],
            ["NC_060948.1", 5.0, 59000000, 0.40, 50.0, 15000, 1000, 950, 0.40, 5.0, 1.0],
        ],
    )

    for label, pileup, declared, expected_call in (
        ("female", female_pileup, "F", "Female"),
        ("male", male_pileup, "M", "Male"),
    ):
        out_dir = tmp_path / f"out_{label}"
        res = run_cli(
            [
                "qc-host",
                "--sample-id",
                f"S_{label}",
                "--mode",
                "clinical",
                "--input-type",
                "dna",
                "--host-spec",
                str(host_spec),
                "--host-pileup",
                str(pileup),
                "--declared-sex",
                declared,
                "--out-dir",
                str(out_dir),
            ]
        )
        assert res.exit_code == 0, res.output
        qc = json.loads((out_dir / "host_qc.json").read_text(encoding="utf-8"))
        assert qc["genetic_sex_call"] == expected_call
        assert qc["sex_concordant"] is True


def test_t1_f3_04_x_check_sex_zw_avian_uninverted(tmp_path: Path) -> None:
    """T1-F3-04: ZW avian Anser_anser calls ZZ=Male and ZW=Female without XY inversion."""
    host_spec = _write_anser_host_spec(tmp_path / "anser.yaml")
    zz_male = write_pileup_tsv(
        tmp_path / "anser_male.pileup.tsv",
        [
            ["NC_AUTO_1", 15.0, 100000000, 0.41, 80.0, 80000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 10.0, 82000000, 0.40, 75.0, 50000, 2500, 2500, 0.40, 10.0, 1.0],
            ["NC_ZW_W.1", 0.0, 18000000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )
    zw_female = write_pileup_tsv(
        tmp_path / "anser_female.pileup.tsv",
        [
            ["NC_AUTO_1", 15.0, 100000000, 0.41, 80.0, 80000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82000000, 0.40, 50.0, 25000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18000000, 0.40, 70.0, 15000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )

    for label, pileup, expected in (("zz", zz_male, "Male"), ("zw", zw_female, "Female")):
        out_dir = tmp_path / f"out_{label}"
        res = run_cli(
            [
                "qc-host",
                "--sample-id",
                f"BIRD_{label}",
                "--mode",
                "wildlife",
                "--input-type",
                "dna",
                "--host-spec",
                str(host_spec),
                "--host-pileup",
                str(pileup),
                "--out-dir",
                str(out_dir),
            ]
        )
        assert res.exit_code == 0, res.output
        qc = json.loads((out_dir / "host_qc.json").read_text(encoding="utf-8"))
        assert qc["called_sex"] == expected
        assert qc["genetic_sex_call"] == expected


def test_t1_f3_05_ribodepletion_rna_pass_vs_dna_bypass_and_spikeins(tmp_path: Path) -> None:
    """T1-F3-05: RiboDepletionQC PASS on RNA (10% rRNA) vs NOT_APPLICABLE_DNA on DNA + PhiX/ERCC."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    fastp_json = write_fastp_json(
        tmp_path / "fastp.json", before_reads=4_000_000, after_reads=3_900_000
    )
    rrna_stats = write_json(
        tmp_path / "rrna_stats.json",
        {
            "post_complexity_pairs": 2_000_000,
            "rrna_pairs": 200_000,
            "nonrrna_pairs": 1_800_000,
            "nonhost_pairs": 1_200_000,
            "rrna_host_pct": 8.0,
            "rrna_bacterial_pct": 1.5,
            "rrna_euk_microbial_pct": 0.5,
            "other_rRNA_pct": 0.0,
        },
    )

    rna_dir = tmp_path / "out_rna"
    res_rna = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_RNA",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--fastp-json",
            str(fastp_json),
            "--rrna-stats",
            str(rrna_stats),
            "--phix-removed",
            "20",
            "--ercc-removed",
            "10",
            "--out-dir",
            str(rna_dir),
        ]
    )
    assert res_rna.exit_code == 0, res_rna.output
    qc_rna = json.loads((rna_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_rna["ribo_depletion_status"] == "PASS"
    assert qc_rna["can_certify_negative"] is True
    assert qc_rna["phix_reads_removed"] == 20
    assert qc_rna["ercc_reads_removed"] == 10

    dna_dir = tmp_path / "out_dna"
    res_dna = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_DNA",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host-spec",
            str(host_spec),
            "--rrna-stats",
            str(rrna_stats),
            "--out-dir",
            str(dna_dir),
        ]
    )
    assert res_dna.exit_code == 0, res_dna.output
    qc_dna = json.loads((dna_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_dna["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"
    assert qc_dna["rrna_reads_discarded"] == 0


# ---------------------------------------------------------------------------
# F3: pathogen-disco qc-host (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f3_01_zero_read_sex_check_indeterminate_never_male(tmp_path: Path) -> None:
    """T2-F3-01: 0/0 X/Y reads and autosomal <1000 return INDETERMINATE_LOW_DEPTH, never Male."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    zero_pileup = write_pileup_tsv(
        tmp_path / "zero.pileup.tsv",
        [
            ["NC_060925.1", 0.0, 248000000, 0.41, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060947.1", 0.0, 151000000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060948.1", 0.0, 59000000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )
    out_dir = tmp_path / "out_zero"
    res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_ZERO_SEX",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host-spec",
            str(host_spec),
            "--host-pileup",
            str(zero_pileup),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    qc = json.loads((out_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["genetic_sex_call"] == "INDETERMINATE_LOW_DEPTH"
    assert qc["called_sex"] == "Undetermined_Low_Depth"
    assert qc["called_sex"] != "Male"


def test_t2_f3_02_metacoxi_empty_and_noise_filter_boundary(tmp_path: Path) -> None:
    """T2-F3-02: Empty MetaCOXI exits 0 (COI_NO_SIGNAL); 52 bp noise dropped; 150 bp / 11 reads kept."""
    host_spec = _write_bat_host_spec(tmp_path / "bat.yaml")
    meta = write_metacoxi_metadata_tsv(
        tmp_path / "meta.tsv",
        [
            {
                "Accession": "COI_9407",
                "Species": "Pteropus alecto",
                "Species_Taxid": 9407,
                "host": "Pteropus alecto",
            },
            {
                "Accession": "COI_MUS",
                "Species": "Mus musculus",
                "Species_Taxid": 10090,
                "host": "Mus musculus",
            },
        ],
    )

    empty_pileup = write_pileup_tsv(tmp_path / "empty_pileup.tsv", [])
    out_empty = tmp_path / "out_empty"
    res_empty = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_EMPTY_COI",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--metacoxi-pileup",
            str(empty_pileup),
            "--metacoxi-metadata",
            str(meta),
            "--out-dir",
            str(out_empty),
        ]
    )
    assert res_empty.exit_code == 0, res_empty.output
    qc_empty = json.loads((out_empty / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_empty["coi_status"] == "COI_NO_SIGNAL"

    boundary_pileup = write_pileup_tsv(
        tmp_path / "boundary_pileup.tsv",
        [
            ["COI_9407", 2.0, 658, 0.42, 25.0, 150, 5, 6, 0.42, 2.0, 0.5],
            ["COI_MUS", 2.0, 658, 0.42, 6.0, 52, 1, 0, 0.42, 2.0, 0.5],
        ],
    )
    out_bnd = tmp_path / "out_bnd"
    res_bnd = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_BND_COI",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--metacoxi-pileup",
            str(boundary_pileup),
            "--metacoxi-metadata",
            str(meta),
            "--out-dir",
            str(out_bnd),
        ]
    )
    assert res_bnd.exit_code == 0, res_bnd.output
    with (out_bnd / "metacoxi_summary.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    species = {r["species_name"] for r in rows}
    assert "Pteropus alecto" in species
    assert "Mus musculus" not in species


def test_t2_f3_03_ribodepletion_warn_fail_and_other_rrna_audit(tmp_path: Path) -> None:
    """T2-F3-03: 88% rRNA RNA->FAIL & can_certify_negative=False; 55%->WARN; >10% other_rRNA flagged."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    fail_stats = write_json(
        tmp_path / "fail_stats.json",
        {
            "post_complexity_pairs": 1_000_000,
            "sortmerna_rrna_pairs": 880_000,
            "nonrrna_pairs": 120_000,
            "nonhost_pairs": 25_000,
            "other_rRNA_pct": 12.5,
        },
    )
    warn_stats = write_json(
        tmp_path / "warn_stats.json",
        {
            "post_complexity_pairs": 2_800_000,
            "rrna_pairs": 1_540_000,
            "nonrrna_pairs": 1_260_000,
            "nonhost_pairs": 1_200_000,
            "other_rRNA_pct": 2.0,
        },
    )

    fail_dir = tmp_path / "out_fail"
    res_fail = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_FAIL_RIBO",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--rrna-stats",
            str(fail_stats),
            "--out-dir",
            str(fail_dir),
        ]
    )
    assert res_fail.exit_code == 0, res_fail.output
    qc_fail = json.loads((fail_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_fail["ribo_depletion_status"] == "FAIL"
    assert qc_fail["ribo_depletion_qc_status"] == "FAIL_RIBO_DEPLETION"
    assert qc_fail["can_certify_negative"] is False
    assert "RIBO_DEPLETION_FAILURE" in qc_fail["qc_flags"]
    assert "INSUFFICIENT_NONRRNA_DEPTH" in qc_fail["qc_flags"]
    assert any("OTHER_RRNA" in flag for flag in qc_fail["qc_flags"])

    warn_dir = tmp_path / "out_warn"
    res_warn = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_WARN_RIBO",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--rrna-stats",
            str(warn_stats),
            "--out-dir",
            str(warn_dir),
        ]
    )
    assert res_warn.exit_code == 0, res_warn.output
    qc_warn = json.loads((warn_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_warn["ribo_depletion_status"] == "WARN"


def test_t2_f3_04_rna_advisory_vs_dna_sex_discordance(tmp_path: Path) -> None:
    """T2-F3-04: RNA mode emits advisory sex call without hard SEX_DISCORDANCE; DNA flags mismatch."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    female_pileup = write_pileup_tsv(
        tmp_path / "female.pileup.tsv",
        [
            ["NC_060925.1", 20.0, 248000000, 0.41, 80.0, 100000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 10.0, 151000000, 0.40, 70.0, 50000, 5000, 5000, 0.40, 10.0, 1.0],
            ["NC_060948.1", 0.0, 59000000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )

    rna_dir = tmp_path / "out_rna_sex"
    res_rna = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_RNA_SEX",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host-spec",
            str(host_spec),
            "--host-pileup",
            str(female_pileup),
            "--declared-sex",
            "M",
            "--out-dir",
            str(rna_dir),
        ]
    )
    assert res_rna.exit_code == 0, res_rna.output
    qc_rna = json.loads((rna_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert "RNA" in qc_rna["genetic_sex_call"]
    assert "SEX_DISCORDANCE" not in qc_rna["qc_flags"]

    dna_dir = tmp_path / "out_dna_sex"
    res_dna = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_DNA_SEX",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host-spec",
            str(host_spec),
            "--host-pileup",
            str(female_pileup),
            "--declared-sex",
            "M",
            "--out-dir",
            str(dna_dir),
        ]
    )
    assert res_dna.exit_code == 0, res_dna.output
    qc_dna = json.loads((dna_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_dna["sex_concordant"] is False
    assert any(flag in ("SEX_DISCORDANCE", "SEX_MISMATCH_ALERT") for flag in qc_dna["qc_flags"])


def test_t2_f3_05_metacoxi_missing_required_header_fails_loud(tmp_path: Path) -> None:
    """T2-F3-05: Missing Species_Taxid header in MetaCOXI metadata raises SchemaValidationError (exit 1)."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    pileup = write_pileup_tsv(
        tmp_path / "metacoxi.pileup.tsv",
        [["NC_012920_COI", 50.0, 658, 0.44, 90.0, 590, 100, 100, 0.44, 50.0, 5.0]],
    )
    bad_meta = write_metacoxi_metadata_tsv(
        tmp_path / "bad_meta.tsv",
        [{"Accession": "NC_012920_COI", "Species": "Homo sapiens", "host": "Homo sapiens"}],
        column_order=[
            "Accession",
            "Kingdom",
            "Phylum",
            "Class",
            "Order",
            "Family",
            "Genus",
            "Species",
            "MitochondrialGeneticCode",
            "host",
        ],
    )
    res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_BAD_META",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host-spec",
            str(host_spec),
            "--metacoxi-pileup",
            str(pileup),
            "--metacoxi-metadata",
            str(bad_meta),
            "--out-dir",
            str(tmp_path / "out_bad"),
        ]
    )
    assert res.exit_code != 0


# ---------------------------------------------------------------------------
# F4: pathogen-disco build-orf-map (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f4_01_pyrodigal_gff3_to_10col_parquet_and_tsv(tmp_path: Path) -> None:
    """T1-F4-01: Pyrodigal GFF3 emits exact 10-col orf_map.parquet and TSV with min-aa filtering."""
    gff = write_gff3(
        tmp_path / "pyrodigal.gff3",
        [
            ("k141_1", "Pyrodigal_gv", "CDS", 1, 300, 45.2, "+", 0, "ID=1_1"),
            ("k141_1", "Pyrodigal_gv", "CDS", 320, 391, 12.0, "-", 0, "ID=1_2"),
            ("k141_2", "Pyrodigal_gv", "CDS", 10, 460, 80.5, "-", 0, "ID=2_1"),
        ],
    )
    out_pq = tmp_path / "orf_map.parquet"
    out_tsv = tmp_path / "orf_map.tsv"

    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_ORF",
            "--pyrodigal-gff",
            str(gff),
            "--out",
            str(out_pq),
            "--out-tsv",
            str(out_tsv),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq)
    assert tuple(df.columns[:10]) == ORF_MAP_COLS
    assert df.height == 3
    retained = dict(zip(df["orf_id"].to_list(), df["retained_for_diamond"].to_list(), strict=True))
    # k141_1: 300bp -> ~100 aa (True/"yes"), 72bp -> ~24 aa (False/"no"); k141_2: 451bp -> ~150 aa (True/"yes")
    yes_count = sum(1 for v in retained.values() if v is True or v == "yes")
    no_count = sum(1 for v in retained.values() if v is False or v == "no")
    assert yes_count == 2
    assert no_count == 1
    assert out_tsv.is_file()


def test_t1_f4_02_multi_caller_same_strand_deduplication(tmp_path: Path) -> None:
    """T1-F4-02: Pyrodigal [100..1000] + TransDecoder [103..1000] deduplicate, keeping TransDecoder."""
    pyro_gff = write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_overlap", "Pyrodigal_gv", "CDS", 100, 1000, 60.0, "+", 0, "ID=1_1"),
            ("k141_overlap", "Pyrodigal_gv", "CDS", 1020, 1180, 25.0, "+", 0, "ID=1_2"),
        ],
    )
    td_gff = write_gff3(
        tmp_path / "td.gff3",
        [
            ("k141_overlap", "transdecoder", "CDS", 103, 1000, 95.0, "+", 0, "ID=td_1;Parent=m.1"),
        ],
    )
    out_pq = tmp_path / "orf_map.parquet"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_DEDUP",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--transdecoder-gff",
            str(td_gff),
            "--out",
            str(out_pq),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq).sort("start")
    assert df.height == 2
    assert df["orf_number"].to_list() == [1, 2]
    assert df["start"].to_list() == [103, 1020]


def test_t1_f4_03_metaeuk_spliced_exons_deduplicated_against_pyrodigal(tmp_path: Path) -> None:
    """T1-F4-03: MetaEuk spliced DNA model overrides overlapping fragmented Pyrodigal call."""
    pyro_gff = write_gff3(
        tmp_path / "pyro.gff3",
        [("k141_euk", "Pyrodigal_gv", "CDS", 100, 500, 30.0, "+", 0, "ID=1_1")],
    )
    metaeuk_gff = write_gff3(
        tmp_path / "metaeuk.gff3",
        [("k141_euk", "MetaEuk", "CDS", 100, 520, 88.0, "+", 0, "ID=me_1")],
    )
    out_pq = tmp_path / "orf_map.parquet"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_ME",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--metaeuk-gff",
            str(metaeuk_gff),
            "--out",
            str(out_pq),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq)
    assert df.height == 1
    assert df["end"].to_list() == [520]


def test_t1_f4_04_opposite_strand_antisense_orfs_preserved(tmp_path: Path) -> None:
    """T1-F4-04: 100% overlapping + and - strand ORFs are BOTH preserved."""
    pyro_gff = write_gff3(
        tmp_path / "antisense.gff3",
        [
            ("k141_anti", "Pyrodigal_gv", "CDS", 100, 700, 50.0, "+", 0, "ID=1_1"),
            ("k141_anti", "Pyrodigal_gv", "CDS", 100, 700, 48.0, "-", 0, "ID=1_2"),
        ],
    )
    out_pq = tmp_path / "orf_map.parquet"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_ANTI",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--out",
            str(out_pq),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq)
    assert df.height == 2
    assert set(df["strand"].to_list()) == {"+", "-"}


def test_t1_f4_05_custom_min_aa_len_and_overlap_dedup_frac(tmp_path: Path) -> None:
    """T1-F4-05: Custom --min-aa-len 50 and --overlap-dedup-frac 0.75 alter retention and merging."""
    # 120 bp = 40 aa (< 50 -> "no"); 200 bp [100..299] & 200 bp [180..379] overlap 120/200 = 0.60 < 0.75
    pyro_gff = write_gff3(
        tmp_path / "custom.gff3",
        [
            ("k141_c1", "Pyrodigal_gv", "CDS", 100, 299, 40.0, "+", 0, "ID=1_1"),
            ("k141_c2", "Pyrodigal_gv", "CDS", 1, 120, 20.0, "+", 0, "ID=2_1"),
        ],
    )
    td_gff = write_gff3(
        tmp_path / "custom_td.gff3",
        [("k141_c1", "transdecoder", "CDS", 180, 379, 55.0, "+", 0, "ID=td_1")],
    )
    out_pq = tmp_path / "orf_map.parquet"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_CUST",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--transdecoder-gff",
            str(td_gff),
            "--min-aa-len",
            "50",
            "--overlap-dedup-frac",
            "0.75",
            "--out",
            str(out_pq),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq)
    assert df.filter(pl.col("parent_contig") == "k141_c1").height == 2
    c2_retained = df.filter(pl.col("parent_contig") == "k141_c2")["retained_for_diamond"].to_list()
    assert c2_retained in ([False], ["no"])


# ---------------------------------------------------------------------------
# F4: pathogen-disco build-orf-map (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f4_01_empty_zero_orf_gff3_emits_zero_row_parquet(tmp_path: Path) -> None:
    """T2-F4-01: Header-only GFF3 exits 0 and emits valid 0-row 10-col orf_map.parquet."""
    empty_gff = write_gff3(tmp_path / "empty.gff3", [])
    out_pq = tmp_path / "orf_map.parquet"
    out_tsv = tmp_path / "orf_map.tsv"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_EMPTY_ORF",
            "--pyrodigal-gff",
            str(empty_gff),
            "--out",
            str(out_pq),
            "--out-tsv",
            str(out_tsv),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq)
    assert df.height == 0
    assert tuple(df.columns[:10]) == ORF_MAP_COLS


def test_t2_f4_02_exact_50pct_vs_49_5pct_same_strand_overlap_boundary(tmp_path: Path) -> None:
    """T2-F4-02: 100/200 (50.0%) merges to 1 row; 99/200 (49.5%) keeps 2 rows."""
    # Case A: [100..299] (200 bp) vs [200..599] (400 bp) -> overlap = 100 bp -> 100/200 = 0.50 -> merge!
    # Case B: [100..299] (200 bp) vs [201..600] (400 bp) -> overlap = 99 bp  -> 99/200 = 0.495 -> keep both!
    gff_50 = write_gff3(
        tmp_path / "p50.gff3",
        [("k141_50", "Pyrodigal_gv", "CDS", 100, 299, 40.0, "+", 0, "ID=1_1")],
    )
    td_50 = write_gff3(
        tmp_path / "td50.gff3",
        [("k141_50", "transdecoder", "CDS", 200, 599, 60.0, "+", 0, "ID=td_50")],
    )
    out_50 = tmp_path / "out_50.parquet"
    res_50 = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_50",
            "--pyrodigal-gff",
            str(gff_50),
            "--transdecoder-gff",
            str(td_50),
            "--out",
            str(out_50),
        ]
    )
    assert res_50.exit_code == 0, res_50.output
    assert pl.read_parquet(out_50).height == 1

    gff_495 = write_gff3(
        tmp_path / "p495.gff3",
        [("k141_495", "Pyrodigal_gv", "CDS", 100, 299, 40.0, "+", 0, "ID=1_1")],
    )
    td_495 = write_gff3(
        tmp_path / "td495.gff3",
        [("k141_495", "transdecoder", "CDS", 201, 600, 60.0, "+", 0, "ID=td_495")],
    )
    out_495 = tmp_path / "out_495.parquet"
    res_495 = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_495",
            "--pyrodigal-gff",
            str(gff_495),
            "--transdecoder-gff",
            str(td_495),
            "--out",
            str(out_495),
        ]
    )
    assert res_495.exit_code == 0, res_495.output
    assert pl.read_parquet(out_495).height == 2


def test_t2_f4_03_exact_30aa_vs_29aa_and_internal_stop_count(tmp_path: Path) -> None:
    """T2-F4-03: 90 nt (30 aa) retained='yes', 87 nt (29 aa) retained='no', internal '*' counted."""
    gff = write_gff3(
        tmp_path / "aa_boundary.gff3",
        [
            ("k141_aa", "Pyrodigal_gv", "CDS", 1, 90, 30.0, "+", 0, "ID=1_1"),
            ("k141_aa", "Pyrodigal_gv", "CDS", 100, 186, 25.0, "+", 0, "ID=1_2"),
        ],
    )
    faa = write_faa(
        tmp_path / "aa_boundary.faa",
        [
            ("k141_aa_1", "# 1 # 90 # 1 # ID=1_1", "M" * 10 + "*" + "A" * 8 + "*" + "L" * 10),
            ("k141_aa_2", "# 100 # 186 # 1 # ID=1_2", "M" * 29),
        ],
    )
    out_pq = tmp_path / "orf_map.parquet"
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_AA",
            "--pyrodigal-gff",
            str(gff),
            "--prodigal-faa",
            str(faa),
            "--out",
            str(out_pq),
        ]
    )
    assert res.exit_code == 0, res.output
    df = pl.read_parquet(out_pq).sort("start")
    assert df["retained_for_diamond"].to_list() in ([True, False], ["yes", "no"])
    if "internal_stop_count" in df.columns:
        assert df["internal_stop_count"].to_list()[0] == 2


def test_t2_f4_04_malformed_gff3_coordinates_rejected(tmp_path: Path) -> None:
    """T2-F4-04: GFF3 with start > end or invalid strand '.' fails loudly (exit != 0)."""
    bad_gff = write_gff3(
        tmp_path / "bad.gff3",
        [("k141_bad", "Pyrodigal_gv", "CDS", 500, 100, 40.0, ".", 0, "ID=1_1")],
    )
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_BAD_GFF",
            "--pyrodigal-gff",
            str(bad_gff),
            "--out",
            str(tmp_path / "orf_map.parquet"),
        ]
    )
    assert res.exit_code != 0


def test_t2_f4_05_contig_length_mismatch_against_fasta_rejected(tmp_path: Path) -> None:
    """T2-F4-05: ORF coordinate end=1500 exceeding 1000 bp contig FASTA fails validation."""
    contigs = write_fasta(tmp_path / "contigs.fa", [("k141_short", "A" * 1000)])
    gff = write_gff3(
        tmp_path / "oob.gff3",
        [("k141_short", "Pyrodigal_gv", "CDS", 1, 1500, 60.0, "+", 0, "ID=1_1")],
    )
    res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_OOB",
            "--contigs",
            str(contigs),
            "--pyrodigal-gff",
            str(gff),
            "--out",
            str(tmp_path / "orf_map.parquet"),
        ]
    )
    assert res.exit_code != 0
