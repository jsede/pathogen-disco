"""Tier 3 opaque-box E2E tests: pairwise cross-feature pipelines and 2x2 quadrants (T3-01..T3-14)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import polars as pl
import pytest
from tests.e2e.conftest import (
    extract_taxon_calls,
    make_provenance_bundle,
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    run_cli,
    sha256_file,
    validate_report_html,
    write_abundance_tsv,
    write_ani_matrix_tsv,
    write_batch_manifest_tsv,
    write_blastn_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_fastq_gz,
    write_gff3,
    write_json,
    write_manifest_yaml,
    write_metacoxi_metadata_tsv,
    write_nci_account_txt,
    write_orf_map,
    write_pileup_tsv,
    write_qstat_json,
    write_rdna_tags_tsv,
    write_samplesheet,
    write_taxdump,
    write_trace_txt,
    write_unassembled_tsv,
    write_univec_tsv,
    write_v1_pipeline_summary_tsv,
    write_v1_top10_tsv,
    write_yaml,
)


def _find_html(out_dir: Path, sample_id: str) -> Path:
    preferred = out_dir / f"{sample_id}.sample_report.html"
    if preferred.is_file():
        return preferred
    fallback = out_dir / "sample_report.html"
    assert fallback.is_file(), f"Neither {preferred} nor {fallback} found in {out_dir}"
    return fallback


def _find_report_json(out_dir: Path, sample_id: str) -> Path:
    preferred = out_dir / "sample_report.json"
    if preferred.is_file():
        return preferred
    alt = out_dir / f"{sample_id}.sample_report.json"
    assert alt.is_file(), f"Neither {preferred} nor {alt} found in {out_dir}"
    return alt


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
            "chrX_nonpar_len_bp": 151_000_000,
            "chrY_nonpar_len_bp": 59_000_000,
            "mito": "NC_012920.1",
            "sex_check_supported": True,
        },
    )


def test_t3_01_preflight_to_qc_host_anser_zw(tmp_path: Path) -> None:
    """T3-01: preflight validates Anser_anser ZW manifest -> qc-host calls ZZ=Male / ZW=Female."""
    r1_m = write_fastq_gz(tmp_path / "reads" / "M_R1.fastq.gz")
    r2_m = write_fastq_gz(tmp_path / "reads" / "M_R2.fastq.gz")
    r1_f = write_fastq_gz(tmp_path / "reads" / "F_R1.fastq.gz")
    r2_f = write_fastq_gz(tmp_path / "reads" / "F_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "BIRD_M",
                "fastq_1": str(r1_m),
                "fastq_2": str(r2_m),
                "batch_id": "B_ZW",
                "mode": "wildlife",
                "input_type": "dna",
                "specimen_class": "non_sterile",
                "host": "Anser_anser",
                "declared_sex": "M",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            },
            {
                "sample_id": "BIRD_F",
                "fastq_1": str(r1_f),
                "fastq_2": str(r2_f),
                "batch_id": "B_ZW",
                "mode": "wildlife",
                "input_type": "dna",
                "specimen_class": "non_sterile",
                "host": "Anser_anser",
                "declared_sex": "F",
                "flowcell_lane": "L001",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "is_negative_control": "false",
            },
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    pre_res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host",
            "Anser_anser",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert pre_res.exit_code == 0, pre_res.output

    male_pileup = write_pileup_tsv(
        tmp_path / "male.pileup.tsv",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 10.0, 82_000_000, 0.40, 75.0, 50_000, 2500, 2500, 0.40, 10.0, 1.0],
            ["NC_ZW_W.1", 0.0, 18_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )
    female_pileup = write_pileup_tsv(
        tmp_path / "female.pileup.tsv",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82_000_000, 0.40, 50.0, 25_000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18_000_000, 0.40, 70.0, 15_000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )

    for sid, pileup, declared, expected in (
        ("BIRD_M", male_pileup, "M", "Male"),
        ("BIRD_F", female_pileup, "F", "Female"),
    ):
        qc_dir = tmp_path / f"qc_{sid}"
        qc_res = run_cli(
            [
                "qc-host",
                "--sample-id",
                sid,
                "--mode",
                "wildlife",
                "--input-type",
                "dna",
                "--manifest",
                str(manifest),
                "--host",
                "Anser_anser",
                "--host-pileup",
                str(pileup),
                "--declared-sex",
                declared,
                "--out-dir",
                str(qc_dir),
            ]
        )
        assert qc_res.exit_code == 0, qc_res.output
        qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
        assert qc["called_sex"] == expected
        assert qc["sex_concordant"] is True
        with (qc_dir / "sex_check.tsv").open("r", encoding="utf-8") as fh:
            sex_rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(sex_rows) == 1
        assert sex_rows[0]["sex_system"] == "ZW"
        assert sex_rows[0]["called_sex"] == expected


def test_t3_02_preflight_to_report_provenance_round_trip(tmp_path: Path) -> None:
    """T3-02: preflight provenance.json embeds identical manifest_sha256 & mode in report."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    ntc_r1 = write_fastq_gz(tmp_path / "reads" / "NTC_R1.fastq.gz")
    ntc_r2 = write_fastq_gz(tmp_path / "reads" / "NTC_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S_PROV",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_PROV",
                "mode": "clinical",
                "input_type": "rna",
                "specimen_class": "sterile",
                "host": "Homo_sapiens",
                "declared_sex": "F",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            },
            {
                "sample_id": "NTC_01",
                "fastq_1": str(ntc_r1),
                "fastq_2": str(ntc_r2),
                "batch_id": "B_PROV",
                "mode": "clinical",
                "input_type": "rna",
                "specimen_class": "sterile",
                "host": "Homo_sapiens",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": "true",
            },
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    prov_path = tmp_path / "provenance.json"
    pre_res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(prov_path),
        ]
    )
    assert pre_res.exit_code == 0, pre_res.output
    pre_prov = json.loads(prov_path.read_text(encoding="utf-8"))

    tax_path = write_json(
        tmp_path / "S_PROV.taxon.json",
        [
            make_taxon_summary_call(
                "S_PROV",
                taxid=11072,
                scientific_name="Japanese encephalitis virus",
                kingdom_group="viruses",
            )
        ],
    )
    qc_path = write_json(tmp_path / "S_PROV.qc.json", make_qc_status("S_PROV"))
    ctx_path = write_json(
        tmp_path / "S_PROV.ctx.json",
        make_sample_context("S_PROV", batch_id="B_PROV", mode="clinical", input_type="rna"),
    )
    rep_dir = tmp_path / "rep_out"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(tax_path),
            "--qc-statuses",
            str(qc_path),
            "--sample-contexts",
            str(ctx_path),
            "--provenance",
            str(prov_path),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    rep_json = json.loads(_find_report_json(rep_dir, "S_PROV").read_text(encoding="utf-8"))
    emb_prov = json.loads((rep_dir / "provenance.json").read_text(encoding="utf-8"))
    assert rep_json["provenance"]["manifest_sha256"] == pre_prov["manifest_sha256"]
    assert rep_json["provenance"]["mode"] == "clinical"
    assert rep_json["provenance"]["input_type"] == "rna"
    assert emb_prov["manifest_sha256"] == pre_prov["manifest_sha256"]


def test_t3_03_build_orf_map_to_consensus_dedup_and_nt_length(tmp_path: Path) -> None:
    """T3-03: build-orf-map >=50% dedup feeds consensus orf_map.parquet (n_distinct_orfs==2 & 666.67)."""
    pyro_gff = write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_overlap", "Pyrodigal_gv", "CDS", 100, 1000, 60.0, "+", 0, "ID=ov_p1"),
            ("k141_overlap", "Pyrodigal_gv", "CDS", 1020, 1180, 35.0, "+", 0, "ID=ov_p2"),
            ("k141_aa", "Pyrodigal_gv", "CDS", 1, 300, 50.0, "+", 0, "ID=aa_1"),
        ],
    )
    td_gff = write_gff3(
        tmp_path / "td.gff3",
        [
            ("k141_overlap", "TransDecoder", "CDS", 103, 1000, 85.0, "+", 0, "ID=ov_td1"),
        ],
    )
    orf_pq = tmp_path / "orf_map.parquet"
    orf_res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_ORF_CHAIN",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--transdecoder-gff",
            str(td_gff),
            "--out",
            str(orf_pq),
        ]
    )
    assert orf_res.exit_code == 0, orf_res.output
    df = pl.read_parquet(orf_pq)
    ov_df = df.filter(pl.col("parent_contig") == "k141_overlap")
    assert ov_df.height == 2
    ov_orfs = ov_df["orf_id"].to_list()
    aa_orf = df.filter(pl.col("parent_contig") == "k141_aa")["orf_id"].to_list()[0]

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                ov_orfs[0],
                299,
                "YP_COV1",
                "ORF1a [Betacoronavirus pandemicum]",
                96.0,
                290,
                1,
                290,
                1,
                290,
                1e-130,
                520.0,
                "3406825",
            ],
            [
                ov_orfs[1],
                53,
                "YP_COV2",
                "nsp [Betacoronavirus pandemicum]",
                95.0,
                50,
                1,
                50,
                1,
                50,
                1e-20,
                105.0,
                "3406825",
            ],
            [
                aa_orf,
                100,
                "YP_JEV",
                "RdRp [Japanese encephalitis virus]",
                95.0,
                90,
                1,
                90,
                1,
                90,
                1e-50,
                200.0,
                "11072",
            ],
        ],
    )
    cons_dir = tmp_path / "cons_out"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_ORF_CHAIN",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--orf-map",
            str(orf_pq),
            "--diamond",
            str(diamond),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    calls = extract_taxon_calls(
        json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    by_taxid = {c["taxid"]: c for c in calls}
    assert by_taxid[3406825]["n_distinct_orfs"] == 2
    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert "2000.0" not in contig_rows["k141_aa"]["nr_support_summary"]


def test_t3_04_qc_host_to_batch_qc_coi_and_sex_discordance(tmp_path: Path) -> None:
    """T3-04: qc-host HOST_COI_MISMATCH & SEX_DISCORDANCE propagate through batch-qc."""
    bat_spec = _write_bat_host_spec(tmp_path / "bat.yaml")
    human_spec = _write_human_host_spec(tmp_path / "human.yaml")

    coi_pileup = write_pileup_tsv(
        tmp_path / "coi.pileup.tsv",
        [
            ["COI_9823", 150.0, 658, 0.44, 88.0, 580, 450, 440, 0.44, 148.0, 10.0],
            ["COI_9407", 13.0, 658, 0.42, 70.0, 450, 40, 38, 0.42, 12.0, 2.0],
        ],
    )
    coi_meta = write_metacoxi_metadata_tsv(
        tmp_path / "coi_meta.tsv",
        [
            {
                "Accession": "COI_9823",
                "Class": "Mammalia",
                "Order": "Artiodactyla",
                "Family": "Suidae",
                "Genus": "Sus",
                "Species": "Sus scrofa",
                "Species_Taxid": 9823,
                "host": "Sus scrofa",
            },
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
        ],
    )
    qc_coi_dir = tmp_path / "qc_coi"
    res_coi = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_COI_SWAP",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host-spec",
            str(bat_spec),
            "--metacoxi-pileup",
            str(coi_pileup),
            "--metacoxi-metadata",
            str(coi_meta),
            "--out-dir",
            str(qc_coi_dir),
        ]
    )
    assert res_coi.exit_code == 0, res_coi.output

    male_pileup = write_pileup_tsv(
        tmp_path / "male.pileup.tsv",
        [
            ["NC_060925.1", 20.0, 248_000_000, 0.41, 80.0, 100_000, 5000, 5000, 0.41, 20.0, 2.0],
            ["NC_060947.1", 5.0, 151_000_000, 0.40, 50.0, 30_000, 2500, 2500, 0.40, 5.0, 1.0],
            ["NC_060948.1", 5.0, 59_000_000, 0.40, 50.0, 15_000, 1000, 950, 0.40, 5.0, 1.0],
        ],
    )
    qc_sex_dir = tmp_path / "qc_sex"
    res_sex = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_SEX_SWAP",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host-spec",
            str(human_spec),
            "--host-pileup",
            str(male_pileup),
            "--declared-sex",
            "F",
            "--out-dir",
            str(qc_sex_dir),
        ]
    )
    assert res_sex.exit_code == 0, res_sex.output

    t1 = write_json(tmp_path / "S_COI_SWAP.taxon.json", [])
    t2 = write_json(tmp_path / "S_SEX_SWAP.taxon.json", [])
    ntc_t = write_json(tmp_path / "NTC_01.taxon.json", [])
    ntc_q = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "S_COI_SWAP", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
            {"sample_id": "S_SEX_SWAP", "i7_index": "TCCGGAGA", "i5_index": "CCTATCCT"},
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "ATAGAGGC",
                "is_negative_control": True,
            },
        ],
    )
    bqc_dir = tmp_path / "bqc_out"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_QC_PROP",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(t1),
            "--taxon-summaries",
            str(t2),
            "--taxon-summaries",
            str(ntc_t),
            "--qc-statuses",
            str(qc_coi_dir / "host_qc.json"),
            "--qc-statuses",
            str(qc_sex_dir / "host_qc.json"),
            "--qc-statuses",
            str(ntc_q),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(bqc_dir),
        ]
    )
    assert bqc_res.exit_code == 0, bqc_res.output
    summary = json.loads((bqc_dir / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert "S_COI_SWAP" in summary["coi_mismatches"]
    assert "S_SEX_SWAP" in summary["sex_discordances"]
    coi_qc = json.loads((bqc_dir / "S_COI_SWAP.host_qc.json").read_text(encoding="utf-8"))
    sex_qc = json.loads((bqc_dir / "S_SEX_SWAP.host_qc.json").read_text(encoding="utf-8"))
    assert any("COI_MISMATCH" in f or "SAMPLE_SWAP" in f for f in coi_qc["qc_flags"])
    assert any("SEX_DISCORDANCE" in f or "SEX_MISMATCH" in f for f in sex_qc["qc_flags"])


def test_t3_05_consensus_to_batch_qc_index_hop_and_kitome(tmp_path: Path) -> None:
    """T3-05: Per-sample consensus feeds batch-qc to quarantine Victim hop/kitome & keep Outbreak."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    samples_spec: list[tuple[str, list[list[Any]], dict[str, Any]]] = [
        (
            "Batch_PosCtrl",
            [
                [
                    "k_hen",
                    2000,
                    "NC_HEN",
                    "Hendra henipavirus",
                    99.9,
                    2000,
                    1,
                    2000,
                    1,
                    2000,
                    0.0,
                    3600.0,
                    "928303",
                    "Viruses",
                ]
            ],
            {
                "contig_id": "k_hen",
                "contig_len_bp": 2000,
                "mapped_reads": 200_000,
                "rpm_total_reads": 200_000.0,
                "tpm_nonhost": 50_000.0,
                "mean_depth": 500.0,
                "median_depth": 500.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 20,
            },
        ),
        (
            "Sample_Victim",
            [
                [
                    "k_v_hen",
                    1500,
                    "NC_HEN",
                    "Hendra henipavirus",
                    99.9,
                    1500,
                    1,
                    1500,
                    1,
                    1500,
                    0.0,
                    2700.0,
                    "928303",
                    "Viruses",
                ],
                [
                    "k_v_ral",
                    1000,
                    "NC_RAL",
                    "Ralstonia pickettii",
                    99.5,
                    1000,
                    1,
                    1000,
                    1,
                    1000,
                    0.0,
                    1800.0,
                    "329",
                    "Bacteria",
                ],
            ],
            {
                "contig_id": "k_v_hen",
                "contig_len_bp": 1500,
                "mapped_reads": 400,
                "rpm_total_reads": 400.0,
                "tpm_nonhost": 400.0,
                "mean_depth": 8.0,
                "median_depth": 8.0,
                "coverage_breadth_pct": 95.0,
                "read_dispersion_kmer_bins": 10,
            },
        ),
        (
            "Sample_Outbreak_TruePos",
            [
                [
                    "k_o_hen",
                    2000,
                    "NC_HEN2",
                    "Hendra henipavirus",
                    99.5,
                    2000,
                    1,
                    2000,
                    1,
                    2000,
                    0.0,
                    3550.0,
                    "928303",
                    "Viruses",
                ]
            ],
            {
                "contig_id": "k_o_hen",
                "contig_len_bp": 2000,
                "mapped_reads": 30_000,
                "rpm_total_reads": 30_000.0,
                "tpm_nonhost": 15_000.0,
                "mean_depth": 120.0,
                "median_depth": 120.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 20,
            },
        ),
        (
            "NTC_Blank",
            [
                [
                    "k_n_ral",
                    1000,
                    "NC_RAL",
                    "Ralstonia pickettii",
                    99.5,
                    1000,
                    1,
                    1000,
                    1,
                    1000,
                    0.0,
                    1800.0,
                    "329",
                    "Bacteria",
                ]
            ],
            {
                "contig_id": "k_n_ral",
                "contig_len_bp": 1000,
                "mapped_reads": 50,
                "rpm_total_reads": 50.0,
                "tpm_nonhost": 50.0,
                "mean_depth": 2.0,
                "median_depth": 2.0,
                "coverage_breadth_pct": 90.0,
                "read_dispersion_kmer_bins": 5,
            },
        ),
    ]

    taxon_paths: list[Path] = []
    qc_paths: list[Path] = []
    for sid, blast_rows, abund_row in samples_spec:
        blast = write_blastn_tsv(tmp_path / f"{sid}.blast.tsv", blast_rows)
        abund_rows = [abund_row]
        if sid == "Sample_Victim":
            abund_rows.append(
                {
                    "contig_id": "k_v_ral",
                    "contig_len_bp": 1000,
                    "mapped_reads": 45,
                    "rpm_total_reads": 45.0,
                    "tpm_nonhost": 45.0,
                    "mean_depth": 2.0,
                    "median_depth": 2.0,
                    "coverage_breadth_pct": 90.0,
                    "read_dispersion_kmer_bins": 5,
                }
            )
        abund = write_abundance_tsv(tmp_path / f"{sid}.abund.tsv", abund_rows)
        c_dir = tmp_path / f"cons_{sid}"
        c_res = run_cli(
            [
                "consensus",
                "--sample-id",
                sid,
                "--mode",
                "wildlife",
                "--input-type",
                "rna",
                "--taxdump-dir",
                str(taxdump),
                "--blast",
                str(blast),
                "--abundance",
                str(abund),
                "--raw-read-pairs",
                "1000000",
                "--out-dir",
                str(c_dir),
            ]
        )
        assert c_res.exit_code == 0, c_res.output
        taxon_paths.append(c_dir / "taxon_summary.json")
        qc_paths.append(
            write_json(
                tmp_path / f"{sid}.qc.json",
                make_qc_status(sid, host_coi_top_taxid=9407, host_coi_top_name="Pteropus alecto"),
            )
        )

    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "Batch_PosCtrl",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "Sample_Victim",
                "i7_index": "ATTACTCG",
                "i5_index": "ATAGAGGC",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "Sample_Outbreak_TruePos",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "NTC_Blank",
                "i7_index": "CGCTCATT",
                "i5_index": "TATAGCCT",
                "is_negative_control": True,
                "raw_read_pairs": 1_000_000,
            },
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani.tsv",
        [
            {
                "taxid": 928303,
                "sample_a": "Batch_PosCtrl",
                "sample_b": "Sample_Victim",
                "ani_pct": 100.0,
                "snp_diff": 0,
            },
            {
                "taxid": 928303,
                "sample_a": "Batch_PosCtrl",
                "sample_b": "Sample_Outbreak_TruePos",
                "ani_pct": 99.5,
                "snp_diff": 2,
            },
        ],
    )
    bqc_dir = tmp_path / "bqc_out"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_T3_05",
            "--mode",
            "wildlife",
            *[arg for p in taxon_paths for arg in ("--taxon-summaries", str(p))],
            *[arg for q in qc_paths for arg in ("--qc-statuses", str(q))],
            "--batch-manifest",
            str(manifest),
            "--ani-matrix",
            str(ani),
            "--out-dir",
            str(bqc_dir),
        ]
    )
    assert bqc_res.exit_code == 0, bqc_res.output
    victim = {
        c["taxid"]: c
        for c in extract_taxon_calls(
            json.loads((bqc_dir / "Sample_Victim.taxon_summary.json").read_text(encoding="utf-8"))
        )
    }
    assert victim[928303]["quarantine_status"] == "INDEX_HOP_SUSPECT"
    assert victim[928303]["donor_sample_id"] == "Batch_PosCtrl"
    assert victim[329]["quarantine_status"] == "LIKELY_KITOME"
    outbreak = extract_taxon_calls(
        json.loads(
            (bqc_dir / "Sample_Outbreak_TruePos.taxon_summary.json").read_text(encoding="utf-8")
        )
    )
    assert outbreak[0]["quarantine_status"] == "CLEAN"
    assert outbreak[0]["call_tier"] == "CONFIRMED_PATHOGEN"


def test_t3_06_batch_qc_to_report_controls_incomplete_banner_and_cap(tmp_path: Path) -> None:
    """T3-06: batch-qc BATCH_CONTROLS_INCOMPLETE caps HIGH->MODERATE and triggers HTML banner."""
    s_tax = write_json(
        tmp_path / "S_CAP.taxon.json",
        [make_taxon_summary_call("S_CAP", taxid=573, confidence_tier="high_confidence")],
    )
    s_qc = write_json(tmp_path / "S_CAP.qc.json", make_qc_status("S_CAP"))
    s_ctx = write_json(tmp_path / "S_CAP.ctx.json", make_sample_context("S_CAP", input_type="dna"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S_CAP",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "status": "COMPLETED",
            },
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
                "status": "FAILED",
            },
        ],
    )
    bqc_dir = tmp_path / "bqc"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_CAP",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s_tax),
            "--qc-statuses",
            str(s_qc),
            "--batch-manifest",
            str(manifest),
            "--allow-partial-batch",
            "--out-dir",
            str(bqc_dir),
        ]
    )
    assert bqc_res.exit_code == 0, bqc_res.output

    prov = write_json(
        tmp_path / "prov.json",
        make_provenance_bundle(input_type="dna", batch_id="B_CAP", batch_incomplete=True),
    )
    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(bqc_dir / "S_CAP.taxon_summary.json"),
            "--qc-statuses",
            str(bqc_dir / "S_CAP.host_qc.json"),
            "--sample-contexts",
            str(s_ctx),
            "--provenance",
            str(prov),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    validate_report_html(_find_html(rep_dir, "S_CAP"), expect_invalidity_banner=True)
    rep_json = json.loads(_find_report_json(rep_dir, "S_CAP").read_text(encoding="utf-8"))
    calls = extract_taxon_calls(rep_json)
    assert calls[0]["confidence_tier"] == "moderate_confidence"
    assert calls[0]["call_tier"] != "CONFIRMED_PATHOGEN"


def test_t3_07_clinical_rna_quadrant_unassembled_and_no_top10_truncation(tmp_path: Path) -> None:
    """T3-07 (clinical x rna): rescues 12 JEV reads + emits Fungi/Parasite/Bacteria without Top-10 loss."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast_rows: list[list[Any]] = []
    abund_rows: list[dict[str, Any]] = []
    for i in range(11):
        cid = f"k_host_{i}"
        blast_rows.append(
            [
                cid,
                310,
                f"HS_{i}",
                "Homo sapiens mRNA",
                99.5,
                310,
                1,
                310,
                1,
                310,
                0.0,
                560.0,
                "9606",
                "Eukaryota",
            ]
        )
        abund_rows.append(
            {
                "contig_id": cid,
                "contig_len_bp": 310,
                "mapped_reads": 100,
                "rpm_total_reads": 100.0,
                "tpm_nonhost": 5000.0,
                "mean_depth": 10.0,
                "median_depth": 10.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 5,
            }
        )
    for i in range(10):
        cid = f"k_kit_{i}"
        blast_rows.append(
            [
                cid,
                300,
                f"RAL_{i}",
                "Ralstonia pickettii",
                99.0,
                300,
                1,
                300,
                1,
                300,
                0.0,
                540.0,
                "329",
                "Bacteria",
            ]
        )
        abund_rows.append(
            {
                "contig_id": cid,
                "contig_len_bp": 300,
                "mapped_reads": 90,
                "rpm_total_reads": 90.0,
                "tpm_nonhost": 4000.0,
                "mean_depth": 9.0,
                "median_depth": 9.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 5,
            }
        )
    blast_rows.extend(
        [
            [
                "k_fungi",
                4500,
                "CP_CRYP",
                "Cryptococcus neoformans",
                99.6,
                4455,
                1,
                4455,
                1,
                4455,
                0.0,
                8000.0,
                "5207",
                "Eukaryota",
            ],
            [
                "k_para",
                3200,
                "CP_PFAL",
                "Plasmodium falciparum",
                99.4,
                3136,
                1,
                3136,
                1,
                3136,
                0.0,
                5800.0,
                "5833",
                "Eukaryota",
            ],
            [
                "k_bact",
                5000,
                "CP_SPNEU",
                "Streptococcus pneumoniae",
                99.5,
                4950,
                1,
                4950,
                1,
                4950,
                0.0,
                9000.0,
                "1313",
                "Bacteria",
            ],
        ]
    )
    abund_rows.extend(
        [
            {
                "contig_id": "k_fungi",
                "contig_len_bp": 4500,
                "mapped_reads": 260,
                "rpm_total_reads": 260.0,
                "tpm_nonhost": 180.0,
                "mean_depth": 20.0,
                "median_depth": 20.0,
                "coverage_breadth_pct": 99.0,
                "read_dispersion_kmer_bins": 15,
            },
            {
                "contig_id": "k_para",
                "contig_len_bp": 3200,
                "mapped_reads": 160,
                "rpm_total_reads": 160.0,
                "tpm_nonhost": 150.0,
                "mean_depth": 18.0,
                "median_depth": 18.0,
                "coverage_breadth_pct": 98.0,
                "read_dispersion_kmer_bins": 12,
            },
            {
                "contig_id": "k_bact",
                "contig_len_bp": 5000,
                "mapped_reads": 200,
                "rpm_total_reads": 200.0,
                "tpm_nonhost": 120.0,
                "mean_depth": 22.0,
                "median_depth": 22.0,
                "coverage_breadth_pct": 99.0,
                "read_dispersion_kmer_bins": 16,
            },
        ]
    )
    blast = write_blastn_tsv(tmp_path / "blast.tsv", blast_rows)
    abund = write_abundance_tsv(tmp_path / "abund.tsv", abund_rows)
    unassembled = write_unassembled_tsv(
        tmp_path / "unassembled.tsv",
        [
            {
                "sample_id": "S_CLIN_RNA",
                "taxid": 11072,
                "scientific_name": "Japanese encephalitis virus",
                "read_pairs": 12,
                "distinct_kmer_positions": 180,
                "read_dispersion_kmer_bins": 12,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 98.7,
                "rpm_total_reads": 12.0,
                "best_hit_evalue": 1e-40,
                "is_tier1_alert": True,
            }
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CLIN_RNA",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--specimen-class",
            "sterile",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--abundance",
            str(abund),
            "--unassembled",
            str(unassembled),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    qc_path = write_json(tmp_path / "qc.json", make_qc_status("S_CLIN_RNA"))
    ctx_path = write_json(
        tmp_path / "ctx.json",
        make_sample_context(
            "S_CLIN_RNA", mode="clinical", input_type="rna", specimen_class="sterile"
        ),
    )
    prov_path = write_json(
        tmp_path / "prov.json", make_provenance_bundle(mode="clinical", input_type="rna")
    )
    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(qc_path),
            "--sample-contexts",
            str(ctx_path),
            "--provenance",
            str(prov_path),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    with (rep_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        by_taxid = {r["taxid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert by_taxid["11072"]["call_tier"] == "PROBABLE_UNASSEMBLED"
    assert by_taxid["5207"]["kingdom_group"] == "fungi"
    assert by_taxid["5833"]["kingdom_group"] == "eukaryotic_parasite"
    assert by_taxid["1313"]["kingdom_group"] == "bacteria"
    html = validate_report_html(_find_html(rep_dir, "S_CLIN_RNA"), expect_invalidity_banner=False)
    assert "Japanese encephalitis virus" in html
    assert "Cryptococcus neoformans" in html
    assert "Plasmodium falciparum" in html
    assert "Streptococcus pneumoniae" in html


def test_t3_08_clinical_dna_quadrant_rrna_bypass_and_18s_marker_cap(tmp_path: Path) -> None:
    """T3-08 (clinical x dna): qc-host sets NOT_APPLICABLE_DNA; consensus caps 18S at Candida genus."""
    host_spec = _write_human_host_spec(tmp_path / "human.yaml")
    rrna_stats = write_json(
        tmp_path / "rrna.json",
        {
            "post_complexity_pairs": 1_000_000,
            "sortmerna_rrna_pairs": 880_000,
            "nonrrna_pairs": 120_000,
            "nonhost_pairs": 25_000,
        },
    )
    qc_dir = tmp_path / "qc"
    qc_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_CLIN_DNA",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host-spec",
            str(host_spec),
            "--rrna-stats",
            str(rrna_stats),
            "--out-dir",
            str(qc_dir),
        ]
    )
    assert qc_res.exit_code == 0, qc_res.output
    qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"
    assert qc["can_certify_negative"] is True

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast_rows: list[list[Any]] = [
        [
            "k141_1",
            420,
            f"ACC_CA_{i}",
            "Candida albicans 18S ribosomal RNA gene",
            100.0,
            420,
            1,
            420,
            500,
            919,
            0.0,
            776.0,
            "5476",
            "Eukaryota",
        ]
        for i in range(1, 10)
    ]
    blast_rows.append(
        [
            "k141_1",
            420,
            "ACC_CT_1",
            "Candida tropicalis 18S ribosomal RNA gene",
            100.0,
            420,
            1,
            420,
            500,
            919,
            0.0,
            776.0,
            "5482",
            "Eukaryota",
        ]
    )
    blast = write_blastn_tsv(tmp_path / "blast.tsv", blast_rows)
    rdna = write_rdna_tags_tsv(
        tmp_path / "rdna.tsv",
        [
            {
                "contig_id": "k141_1",
                "marker_type": "18S_rRNA",
                "aligned_bp": 420,
                "contig_cov_frac": 1.0,
                "pident": 100.0,
            }
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CLIN_DNA",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--rdna-tags",
            str(rdna),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["final_name"] == "Candida"
    assert row["final_rank"] == "genus"
    assert row["is_rrna_or_its_locus"].lower() == "true"
    calls = extract_taxon_calls(
        json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert all(c["call_tier"] != "CONFIRMED_PATHOGEN" for c in calls)


def test_t3_09_wildlife_rna_quadrant_pooled_coi_bleed_and_prf_cov(tmp_path: Path) -> None:
    """T3-09 (wildlife x rna): pooled COI passes; host-exon bleed quarantined; CoV PRF preserved."""
    bat_spec = _write_bat_host_spec(tmp_path / "bat.yaml")
    pileup = write_pileup_tsv(
        tmp_path / "coi.pileup.tsv",
        [
            ["COI_9407", 40.0, 658, 0.42, 85.0, 560, 180, 180, 0.42, 38.0, 5.0],
            ["COI_9408", 38.0, 658, 0.42, 82.0, 540, 170, 170, 0.42, 36.0, 5.0],
            ["COI_9406", 34.0, 658, 0.42, 80.0, 520, 150, 150, 0.42, 32.0, 5.0],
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
        ],
    )
    qc_dir = tmp_path / "qc"
    qc_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "W_RNA",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host-spec",
            str(bat_spec),
            "--metacoxi-pileup",
            str(pileup),
            "--metacoxi-metadata",
            str(meta),
            "--out-dir",
            str(qc_dir),
        ]
    )
    assert qc_res.exit_code == 0, qc_res.output
    qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["host_coi_concordant"] is True
    assert "HOST_COI_MISMATCH" not in qc["qc_flags"]

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_bat_exon_1",
                "prodigal_id": "1",
                "parent_contig": "k141_bat_exon",
                "orf_number": 1,
                "start": 1,
                "end": 540,
                "strand": "+",
                "nt_length": 540,
                "aa_length_est": 180,
                "retained_for_diamond": "yes",
                "caller": "pyrodigal",
                "score": 90.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k141_cov_1",
                "prodigal_id": "2",
                "parent_contig": "k141_cov",
                "orf_number": 1,
                "start": 1,
                "end": 8400,
                "strand": "+",
                "nt_length": 8400,
                "aa_length_est": 2800,
                "retained_for_diamond": "yes",
                "caller": "pyrodigal",
                "score": 450.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
        ],
        fmt="parquet",
        include_extended=True,
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_bat_exon_1",
                180,
                "XP_751001.1",
                "C2H2 zinc finger protein [Aspergillus fumigatus]",
                78.0,
                160,
                1,
                160,
                1,
                160,
                2e-55,
                210.0,
                "746128",
            ],
            [
                "k141_bat_exon_1",
                180,
                "XP_006090001.1",
                "zinc finger protein 123 [Myotis lucifugus]",
                75.0,
                158,
                1,
                158,
                1,
                158,
                1e-48,
                182.0,
                "59463",
            ],
            [
                "k141_cov_1",
                2800,
                "YP_COV",
                "ORF1ab polyprotein [Betacoronavirus pandemicum]",
                92.0,
                2700,
                1,
                2700,
                1,
                2700,
                0.0,
                4200.0,
                "3406825",
            ],
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "W_RNA",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--expected-host-class",
            "Mammalia",
            "--taxdump-dir",
            str(taxdump),
            "--orf-map",
            str(orf_map),
            "--diamond",
            str(diamond),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    calls = {
        c["taxid"]: c
        for c in extract_taxon_calls(
            json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
        )
    }
    assert calls[746128]["quarantine_status"] == "HOST_EXON_BLEED"
    assert calls[746128]["call_tier"] == "QUARANTINED_HOST_BLEED"
    assert calls[3406825]["quarantine_status"] == "CLEAN"
    assert calls[3406825]["confidence_tier"] in ("high_confidence", "moderate_confidence")


def test_t3_10_wildlife_dna_quadrant_zw_sex_eve_and_adenovirus(tmp_path: Path) -> None:
    """T3-10 (wildlife x dna): ZW sexing accurate; Bornaviridae flagged EVE; Mastadenovirus confirmed."""
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    female_pileup = write_pileup_tsv(
        tmp_path / "anser_female.pileup.tsv",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82_000_000, 0.40, 50.0, 25_000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18_000_000, 0.40, 70.0, 15_000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )
    qc_dir = tmp_path / "qc"
    qc_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "W_DNA",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--manifest",
            str(manifest),
            "--host",
            "Anser_anser",
            "--host-pileup",
            str(female_pileup),
            "--declared-sex",
            "F",
            "--out-dir",
            str(qc_dir),
        ]
    )
    assert qc_res.exit_code == 0, qc_res.output
    qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["called_sex"] == "Female"
    assert qc["sex_concordant"] is True

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k141_bornavirus_eve",
                900,
                "ACC_BDV",
                "Borna disease virus 1",
                81.0,
                650,
                1,
                650,
                100,
                749,
                1e-120,
                620.0,
                "186762",
                "Viruses",
            ],
            [
                "k141_bornavirus_eve",
                900,
                "ACC_LINE1",
                "Pteropus alecto LINE-1",
                92.0,
                221,
                680,
                900,
                1,
                221,
                1e-90,
                380.0,
                "9407",
                "Eukaryota",
            ],
            [
                "k141_adenovirus",
                2400,
                "ACC_ADV",
                "Bat mastadenovirus",
                96.0,
                2400,
                1,
                2400,
                1,
                2400,
                0.0,
                3200.0,
                "10535",
                "Viruses",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_bornavirus_eve_1",
                200,
                "YP_BDV",
                "NP [Borna disease virus 1]",
                80.0,
                190,
                1,
                190,
                1,
                190,
                1e-60,
                240.0,
                "186762",
            ],
            [
                "k141_adenovirus_1",
                400,
                "YP_ADV1",
                "hexon [Bat mastadenovirus]",
                95.0,
                390,
                1,
                390,
                1,
                390,
                1e-150,
                600.0,
                "10535",
            ],
            [
                "k141_adenovirus_2",
                380,
                "YP_ADV2",
                "polymerase [Bat mastadenovirus]",
                94.0,
                370,
                1,
                370,
                1,
                370,
                1e-145,
                580.0,
                "10535",
            ],
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {
                "contig_id": "k141_adenovirus",
                "contig_len_bp": 2400,
                "mapped_reads": 450,
                "rpm_total_reads": 450.0,
                "tpm_nonhost": 500.0,
                "mean_depth": 45.0,
                "median_depth": 45.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 15,
            },
            {
                "contig_id": "k141_bornavirus_eve",
                "contig_len_bp": 900,
                "mapped_reads": 12,
                "rpm_total_reads": 12.0,
                "tpm_nonhost": 15.0,
                "mean_depth": 1.1,
                "median_depth": 1.1,
                "coverage_breadth_pct": 85.0,
                "read_dispersion_kmer_bins": 4,
            },
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "W_DNA",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--diamond",
            str(diamond),
            "--abundance",
            str(abund),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    calls = {
        c["taxid"]: c
        for c in extract_taxon_calls(
            json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
        )
    }
    assert calls[186762]["quarantine_status"] == "EVE_ARTIFACT"
    assert calls[186762]["call_tier"] == "SUSPECTED_EVE"
    assert calls[10535]["quarantine_status"] == "CLEAN"
    assert calls[10535]["call_tier"] == "CONFIRMED_PATHOGEN"


def test_t3_11_preflight_db_override_to_consensus_cache_invalidation(tmp_path: Path) -> None:
    """T3-11: Same-byte-length merged.dmp edit changes manifest_sha256 and remaps TaxID in consensus."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S_HASH",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_HASH",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Homo_sapiens",
                "declared_sex": "F",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    site1 = tmp_path / "site1"
    manifest1 = write_manifest_yaml(tmp_path / "manifest1.yaml", site1)
    prov1_path = tmp_path / "prov1.json"
    res1 = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest1),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "pre1.json"),
            "--provenance-out",
            str(prov1_path),
        ]
    )
    assert res1.exit_code == 0, res1.output

    # Edit taxdump/merged.dmp with identical byte length (999001 -> 999005)
    taxdump2 = site1 / "taxdump_v2"
    write_default_clinical_taxdump(taxdump2)
    merged_v1 = (site1 / "taxdump" / "merged.dmp").read_bytes()
    merged_v2 = merged_v1.replace(b"999001", b"999005")
    assert len(merged_v1) == len(merged_v2)
    (taxdump2 / "merged.dmp").write_bytes(merged_v2)

    override_yaml = write_yaml(
        tmp_path / "override_taxdump.yaml",
        {
            "override_reason": "Updated merged.dmp mapping 999005->3406825",
            "taxonomy": {
                "ncbi_taxdump": {
                    "path": str(taxdump2),
                    "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                    "release_date": "2024-03-20",
                    "approx_size_gb": 0.498,
                    "stage_to_jobfs_policy": "always",
                    "sha256_manifest": {
                        "nodes.dmp": sha256_file(taxdump2 / "nodes.dmp"),
                        "names.dmp": sha256_file(taxdump2 / "names.dmp"),
                        "merged.dmp": sha256_file(taxdump2 / "merged.dmp"),
                        "delnodes.dmp": sha256_file(taxdump2 / "delnodes.dmp"),
                    },
                }
            },
        },
    )
    prov2_path = tmp_path / "prov2.json"
    res2 = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest1),
            "--db-override",
            str(override_yaml),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "pre2.json"),
            "--provenance-out",
            str(prov2_path),
        ]
    )
    assert res2.exit_code == 0, res2.output
    p1 = json.loads(prov1_path.read_text(encoding="utf-8"))
    p2 = json.loads(prov2_path.read_text(encoding="utf-8"))
    assert p1["manifest_sha256"] != p2["manifest_sha256"]

    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k141_m",
                800,
                "NC_SARS2",
                "SARS-CoV-2",
                99.5,
                800,
                1,
                800,
                1,
                800,
                0.0,
                1500.0,
                "999005",
                "Viruses",
            ]
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_HASH",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump2),
            "--blast",
            str(blast),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["final_taxid"] == "3406825"
    assert "merged_taxid_resolved" in row["flags"]


def test_t3_12_consensus_report_to_shadow_audit(tmp_path: Path) -> None:
    """T3-12: consensus -> report -> shadow-audit detects quarantined vector, JEV rescue & 3x fix."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k_vec",
                1100,
                "VEC_1",
                "Expression vector pcDNA3.1-GFP",
                99.5,
                1100,
                1,
                1100,
                1,
                1100,
                0.0,
                2000.0,
                "32630",
                "other sequences",
            ],
            [
                "k_vec",
                1100,
                "NC_CMV",
                "Human betaherpesvirus 5",
                99.8,
                550,
                1,
                550,
                1000,
                1549,
                0.0,
                1010.0,
                "10359",
                "Viruses",
            ],
        ],
    )
    univec = write_univec_tsv(
        tmp_path / "univec.tsv", [["k_vec", "gnl|uv|U13850.1", 99.2, 540, 551, 1090, 0.0, 990.0]]
    )
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k_aa_1",
                "prodigal_id": "1",
                "parent_contig": "k_aa",
                "orf_number": 1,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": "yes",
            }
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k_aa_1",
                100,
                "YP_SP",
                "protein [Streptococcus pneumoniae]",
                96.0,
                95,
                1,
                95,
                1,
                95,
                1e-50,
                200.0,
                "1313",
            ]
        ],
    )
    unassembled = write_unassembled_tsv(
        tmp_path / "unassembled.tsv",
        [
            {
                "sample_id": "S_SHD",
                "taxid": 11072,
                "scientific_name": "Japanese encephalitis virus",
                "read_pairs": 10,
                "distinct_kmer_positions": 140,
                "read_dispersion_kmer_bins": 10,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 99.0,
                "rpm_total_reads": 10.0,
                "best_hit_evalue": 1e-35,
                "is_tier1_alert": True,
            }
        ],
    )
    cons_dir = tmp_path / "cons"
    c_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_SHD",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--specimen-class",
            "sterile",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--univec",
            str(univec),
            "--orf-map",
            str(orf_map),
            "--diamond",
            str(diamond),
            "--unassembled",
            str(unassembled),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert c_res.exit_code == 0, c_res.output

    rep_dir = tmp_path / "rep"
    r_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(write_json(tmp_path / "qc.json", make_qc_status("S_SHD"))),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_SHD"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle())),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert r_res.exit_code == 0, r_res.output

    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S_SHD.pipeline-summary.tsv",
        [
            {
                "contig_id": "k_vec",
                "hit_source": "nt",
                "hit_staxid": "10359",
                "hit_s": "Human betaherpesvirus 5",
                "hit_name": "Human betaherpesvirus 5",
                "hit_bitscore": "1010",
                "hit_qlen": "1100",
                "hit_bits_per_bp": "0.92",
            },
            {
                "contig_id": "k_aa",
                "hit_source": "nr",
                "nr_qlen": "100",
                "nr_bitscore": "200",
                "nr_bits_per_kbp": "2000.0",
                "hit_staxid": "1313",
                "hit_s": "Streptococcus pneumoniae",
                "hit_name": "Streptococcus pneumoniae",
                "hit_bitscore": "200",
                "hit_qlen": "100",
                "hit_bits_per_bp": "2.0",
            },
        ],
    )
    v1_top10 = write_v1_top10_tsv(
        tmp_path / "S_SHD.pipeline-top10.tsv", viral_rows=["k_vec\t500.0\tHuman betaherpesvirus 5"]
    )
    shd_dir = tmp_path / "shadow"
    s_res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v1-summary",
            str(v1_top10),
            "--v2-report",
            str(_find_report_json(rep_dir, "S_SHD")),
            "--sample-id",
            "S_SHD",
            "--out-dir",
            str(shd_dir),
        ]
    )
    assert s_res.exit_code == 0, s_res.output
    delta = json.loads((shd_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in delta["deltas"]}
    assert "RESCUED_UNASSEMBLED" in cats
    assert "QUARANTINED_VECTOR_OR_SPIKEIN" in cats
    assert "UNIT_BUG_FIXED" in cats


def test_t3_13_preflight_gadi_on47_to_accounting(tmp_path: Path) -> None:
    """T3-13: preflight outputs gadi_project=on47 -> accounting parses SU delta & <25% hugemem flag."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S_ACCT",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_ACCT",
                "mode": "wildlife",
                "input_type": "dna",
                "host": "Homo_sapiens",
                "declared_sex": "F",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    manifest = write_manifest_yaml(
        tmp_path / "manifest.yaml", tmp_path / "site", gadi_project="on47"
    )
    prov_path = tmp_path / "prov.json"
    pre_res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "pre.json"),
            "--provenance-out",
            str(prov_path),
        ]
    )
    assert pre_res.exit_code == 0, pre_res.output
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    project = prov["resolved_manifest"]["gadi_project"]
    assert project == "on47"

    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "1001.gadi-pbs",
                "name": "MEGAHIT_HUGEMEM (S_ACCT)",
                "status": "COMPLETED",
                "exit": "0",
                "duration": "2h",
                "realtime": "2h",
                "%cpu": "50.0%",
                "peak_rss": "8 GB",
                "peak_vmem": "10 GB",
            }
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat.json",
        {
            "1001.gadi-pbs": {
                "queue": "hugemem",
                "Resource_List": {
                    "ncpus": 48,
                    "mem": "1470gb",
                    "walltime": "10:00:00",
                    "jobfs": "200gb",
                },
                "resources_used": {
                    "cput": "01:00:00",
                    "walltime": "02:00:00",
                    "mem": "8gb",
                    "vmem": "10gb",
                    "jobfs": "1gb",
                },
            }
        },
    )
    before = write_nci_account_txt(tmp_path / "before.txt", project=project, used_su=1000.0)
    after = write_nci_account_txt(tmp_path / "after.txt", project=project, used_su=1042.5)
    acct_dir = tmp_path / "acct"
    acct_res = run_cli(
        [
            "accounting",
            "--trace",
            str(trace),
            "--qstat-json",
            str(qstat),
            "--nci-account-before",
            str(before),
            "--nci-account-after",
            str(after),
            "--out-dir",
            str(acct_dir),
        ]
    )
    assert acct_res.exit_code == 0, acct_res.output
    summary = json.loads((acct_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["su_delta"] == pytest.approx(42.50)
    assert any("MEGAHIT" in proc for proc in summary["low_efficiency_processes"])


def test_t3_14_aliases_batch_qc_to_report_nullable_taxid_round_trip(tmp_path: Path) -> None:
    """T3-14: Deleted null taxid + alias inputs round-trip cleanly through consensus -> batch-qc -> report."""
    taxdump = write_taxdump(
        tmp_path / "taxdump",
        nodes=[
            (1, 1, "no rank"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),
        ],
        names=[(1, "root", "scientific name"), (562, "Escherichia coli", "scientific name")],
        delnodes=[888888],
    )
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k_del",
                500,
                "ACC_DEL",
                "Deleted entry",
                98.0,
                500,
                1,
                500,
                1,
                500,
                0.0,
                1000.0,
                "888888",
                "Viruses",
            ],
            [
                "k_del",
                500,
                "ACC_EC",
                "Escherichia coli",
                91.0,
                480,
                1,
                480,
                1,
                480,
                1e-180,
                910.0,
                "562",
                "Bacteria",
            ],
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_ALIAS",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    cons_calls = extract_taxon_calls(
        json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    alias_bleed = make_taxon_summary_call(
        "S_ALIAS",
        taxid=746128,
        scientific_name="Aspergillus fumigatus",
        kingdom_group="fungi",
        confidence_tier="flagged_artifact_or_background",
        extra={"contamination_status": "HOST_BLEED_SUSPECT"},
    )
    del alias_bleed["quarantine_status"]
    merged_tax_path = write_json(tmp_path / "merged_calls.json", [*cons_calls, alias_bleed])
    ntc_tax_path = write_json(tmp_path / "NTC_01.taxon.json", [])
    s_qc = write_json(tmp_path / "S_ALIAS.qc.json", make_qc_status("S_ALIAS"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "S_ALIAS", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
            },
        ],
    )
    bqc_dir = tmp_path / "bqc"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_ALIAS",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(merged_tax_path),
            "--taxon-summaries",
            str(ntc_tax_path),
            "--qc-statuses",
            str(s_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(bqc_dir),
        ]
    )
    assert bqc_res.exit_code == 0, bqc_res.output

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(bqc_dir / "S_ALIAS.taxon_summary.json"),
            "--qc-statuses",
            str(bqc_dir / "S_ALIAS.host_qc.json"),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_ALIAS"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle())),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    rep_json = json.loads(_find_report_json(rep_dir, "S_ALIAS").read_text(encoding="utf-8"))
    all_calls = rep_json.get("calls", []) + rep_json.get("quarantined_calls", [])
    assert any(
        c["taxid"] is None and (c.get("unresolved_taxid_key") or "").startswith("DELETED:")
        for c in all_calls
    )
    bleed = next(c for c in all_calls if c["taxid"] == 746128)
    assert bleed["quarantine_status"] == "HOST_EXON_BLEED"
    assert bleed["contamination_status"] == "HOST_EXON_BLEED"
    assert bleed["call_tier"] == "QUARANTINED_HOST_BLEED"
