"""Tier 4 opaque-box E2E wildlife multi-step workflows (T4-02, T4-03, T4-09)."""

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
    run_cli,
    validate_report_html,
    write_abundance_tsv,
    write_ani_matrix_tsv,
    write_batch_manifest_tsv,
    write_blastn_tsv,
    write_cdd_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_gff3,
    write_json,
    write_manifest_yaml,
    write_metacoxi_metadata_tsv,
    write_pileup_tsv,
    write_taxdump,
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
            "host_taxid": 9402,
            "assembly": "ASM32557v1",
            "accession": "GCF_000325575.1",
            "fcs_screened": False,
            "hostile_masked_bowtie2_prefix": str(path.parent / "Pteropus_alecto"),
            "expected_host_class": "Mammalia",
            "sex_system": None,
            "sex_check_supported": False,
        },
    )


def test_t4_02_wildlife_rna_unsequenced_bat_host_hsp70_orf_dedup_and_prf_cov(
    tmp_path: Path,
) -> None:
    """T4-02 (FM-A2, FM-B1, FM-T2-3): build-orf-map >=50% dedup -> consensus -> wildlife RNA report."""
    pyro_gff = write_gff3(
        tmp_path / "pyro.gff3",
        [
            ("k141_hsp70", "Pyrodigal_gv", "CDS", 1, 450, 75.0, "+", 0, "ID=hsp_1"),
            ("k141_bat_exon", "Pyrodigal_gv", "CDS", 1, 540, 82.0, "+", 0, "ID=bat_1"),
            ("k141_overlap", "Pyrodigal_gv", "CDS", 100, 1000, 60.0, "+", 0, "ID=ov_p1"),
            ("k141_overlap", "Pyrodigal_gv", "CDS", 1020, 1180, 35.0, "+", 0, "ID=ov_p2"),
            ("k141_cov", "Pyrodigal_gv", "CDS", 1, 8400, 420.0, "+", 0, "ID=cov_1"),
        ],
    )
    td_gff = write_gff3(
        tmp_path / "td.gff3",
        [
            ("k141_overlap", "TransDecoder", "CDS", 103, 1000, 88.0, "+", 0, "ID=ov_td1"),
        ],
    )
    orf_pq = tmp_path / "orf_map.parquet"
    orf_res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_BAT",
            "--pyrodigal-gff",
            str(pyro_gff),
            "--transdecoder-gff",
            str(td_gff),
            "--out",
            str(orf_pq),
        ]
    )
    assert orf_res.exit_code == 0, orf_res.output

    orf_df = pl.read_parquet(orf_pq)
    ov_rows = orf_df.filter(pl.col("parent_contig") == "k141_overlap")
    assert ov_rows.height == 2
    ov_orf_ids = ov_rows["orf_id"].to_list()
    hsp_orf_id = orf_df.filter(pl.col("parent_contig") == "k141_hsp70")["orf_id"].to_list()[0]
    bat_orf_id = orf_df.filter(pl.col("parent_contig") == "k141_bat_exon")["orf_id"].to_list()[0]
    cov_orf_id = orf_df.filter(pl.col("parent_contig") == "k141_cov")["orf_id"].to_list()[0]

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                hsp_orf_id,
                150,
                "XP_567890.1",
                "heat shock 70 kDa protein [Cryptococcus neoformans]",
                94.0,
                148,
                1,
                148,
                1,
                148,
                1e-85,
                290.0,
                "5207",
            ],
            [
                hsp_orf_id,
                150,
                "NP_005336.3",
                "heat shock 70 kDa protein 1A [Homo sapiens]",
                93.3,
                148,
                1,
                148,
                1,
                148,
                1e-83,
                284.0,
                "9606",
            ],
            [
                hsp_orf_id,
                150,
                "XP_001609123.1",
                "HSP70 [Babesia bovis]",
                92.0,
                148,
                1,
                148,
                1,
                148,
                1e-80,
                276.0,
                "5865",
            ],
            [
                bat_orf_id,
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
                bat_orf_id,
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
                ov_orf_ids[0],
                299,
                "YP_JEV1",
                "polyprotein [Japanese encephalitis virus]",
                95.0,
                290,
                1,
                290,
                1,
                290,
                1e-130,
                520.0,
                "11072",
            ],
            [
                ov_orf_ids[1],
                53,
                "YP_JEV2",
                "NS5 [Japanese encephalitis virus]",
                94.0,
                50,
                1,
                50,
                1,
                50,
                1e-20,
                105.0,
                "11072",
            ],
            [
                cov_orf_id,
                2800,
                "YP_COV",
                "ORF1a/1b polyprotein [Betacoronavirus pandemicum]",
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
    cdd = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [[hsp_orf_id, 1, 148, "pfam00012", "HSP70 heat shock protein", 1e-60, 210.0, 88.0]],
    )
    blast_empty = write_blastn_tsv(tmp_path / "blast_empty.tsv", [])

    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_BAT",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--expected-host-class",
            "Mammalia",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast_empty),
            "--diamond",
            str(diamond),
            "--orf-map",
            str(orf_pq),
            "--cdd",
            str(cdd),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    hsp = contig_rows["k141_hsp70"]
    assert hsp["final_name"] == "Eukaryota"
    assert hsp["final_rank"] in ("domain", "none")
    assert hsp["confidence_tier"] == "low_confidence_candidate"
    assert "conserved_housekeeping_domain:pfam00012" in hsp["flags"]
    assert "cross_phylum_homology_tie" in hsp["flags"]

    bat_exon = contig_rows["k141_bat_exon"]
    assert bat_exon["confidence_tier"] == "low_confidence_candidate"
    assert "suspected_unsequenced_host_exon" in bat_exon["flags"]
    assert "diamond_only_eukaryote_uncorroborated" in bat_exon["flags"]

    cov_row = contig_rows["k141_cov"]
    assert cov_row["confidence_tier"] in ("high_confidence", "moderate_confidence")
    assert cov_row["quarantine_status"] != "EVE_ARTIFACT"

    calls = {
        c["taxid"]: c
        for c in extract_taxon_calls(
            json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
        )
    }
    assert 5207 not in calls
    assert calls[746128]["quarantine_status"] == "HOST_EXON_BLEED"
    assert calls[746128]["call_tier"] == "QUARANTINED_HOST_BLEED"
    assert calls[11072]["n_distinct_orfs"] == 2
    assert "EVE_ARTIFACT" not in calls[3406825]["contamination_status"]

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(
                write_json(
                    tmp_path / "qc.json",
                    make_qc_status(
                        "S_BAT", host_coi_top_taxid=9402, host_coi_top_name="Pteropus alecto"
                    ),
                )
            ),
            "--sample-contexts",
            str(
                write_json(
                    tmp_path / "ctx.json",
                    make_sample_context(
                        "S_BAT",
                        mode="wildlife",
                        input_type="rna",
                        declared_host_name="Pteropus_alecto",
                        declared_host_taxid=9402,
                    ),
                )
            ),
            "--provenance",
            str(
                write_json(
                    tmp_path / "prov.json",
                    make_provenance_bundle(mode="wildlife", input_type="rna"),
                )
            ),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    html = validate_report_html(_find_html(rep_dir, "S_BAT"), expect_invalidity_banner=False)
    assert "Aspergillus fumigatus" in html
    assert "Betacoronavirus pandemicum" in html


def test_t4_03_wildlife_dna_avian_zw_sexing_metacoxi_swap_and_eve_vs_virus(
    tmp_path: Path,
) -> None:
    """T4-03 (FM-B2, FM-D5): Anser ZW sexing + reordered MetaCOXI swap + DNA Bornaviridae EVE vs AdV."""
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")

    pileup_anser_m = write_pileup_tsv(
        tmp_path / "anser_male.log",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 10.0, 82_000_000, 0.40, 75.0, 50_000, 2500, 2500, 0.40, 10.0, 1.0],
            ["NC_ZW_W.1", 0.0, 18_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )
    pileup_anser_f = write_pileup_tsv(
        tmp_path / "anser_female.log",
        [
            ["NC_AUTO_1", 15.0, 100_000_000, 0.41, 80.0, 80_000, 5000, 5000, 0.41, 15.0, 2.0],
            ["NC_ZW_Z.1", 5.0, 82_000_000, 0.40, 50.0, 25_000, 1250, 1250, 0.40, 5.0, 1.0],
            ["NC_ZW_W.1", 10.0, 18_000_000, 0.40, 70.0, 15_000, 1100, 1100, 0.40, 10.0, 1.0],
        ],
    )
    pileup_zero = write_pileup_tsv(
        tmp_path / "zero.log",
        [
            ["NC_060925.1", 0.0, 248_000_000, 0.41, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060947.1", 0.0, 151_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
            ["NC_060948.1", 0.0, 59_000_000, 0.40, 0.0, 0, 0, 0, 0.0, 0.0, 0.0],
        ],
    )

    metacoxi_cov = write_pileup_tsv(
        tmp_path / "metacoxi_cov.tsv",
        [
            ["COI_9823", 150.0, 658, 0.44, 88.0, 580, 450, 440, 0.44, 148.0, 10.0],
            ["COI_9402", 13.0, 658, 0.42, 70.0, 450, 40, 38, 0.42, 12.0, 2.0],
            ["COI_10090", 2.0, 658, 0.42, 6.0, 52, 1, 0, 0.42, 2.0, 0.5],
        ],
    )
    meta_rows = [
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
            "Accession": "COI_9402",
            "Class": "Mammalia",
            "Order": "Chiroptera",
            "Family": "Pteropodidae",
            "Genus": "Pteropus",
            "Species": "Pteropus alecto",
            "Species_Taxid": 9402,
            "host": "Pteropus alecto",
        },
        {
            "Accession": "COI_10090",
            "Class": "Mammalia",
            "Order": "Rodentia",
            "Family": "Muridae",
            "Genus": "Mus",
            "Species": "Mus musculus",
            "Species_Taxid": 10090,
            "host": "Mus musculus",
        },
    ]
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
    meta_canon = write_metacoxi_metadata_tsv(tmp_path / "meta_canon.tsv", meta_rows)
    meta_reordered = write_metacoxi_metadata_tsv(
        tmp_path / "meta_reordered.tsv",
        meta_rows,
        column_order=reordered_cols,
    )

    qc_m_canon = tmp_path / "qc_m_canon"
    qc_m_reord = tmp_path / "qc_m_reord"
    for meta_path, out_dir in ((meta_canon, qc_m_canon), (meta_reordered, qc_m_reord)):
        res = run_cli(
            [
                "qc-host",
                "--sample-id",
                "S_BIRD_M",
                "--mode",
                "wildlife",
                "--input-type",
                "dna",
                "--manifest",
                str(manifest),
                "--host",
                "Anser_anser",
                "--host-pileup",
                str(pileup_anser_m),
                "--metacoxi-pileup",
                str(metacoxi_cov),
                "--metacoxi-metadata",
                str(meta_path),
                "--out-dir",
                str(out_dir),
            ]
        )
        assert res.exit_code == 0, res.output

    assert (qc_m_canon / "metacoxi_summary.tsv").read_text(encoding="utf-8") == (
        qc_m_reord / "metacoxi_summary.tsv"
    ).read_text(encoding="utf-8")
    qc_m = json.loads((qc_m_reord / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_m["called_sex"] == "Male"
    assert qc_m["host_coi_top_name"] == "Sus scrofa"
    assert any(
        f in ("SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION", "HOST_COI_MISMATCH")
        for f in qc_m["qc_flags"]
    )
    assert "Mus musculus" not in (qc_m_reord / "metacoxi_summary.tsv").read_text(encoding="utf-8")

    # Female ZW + 0/0 XY + Empty MetaCOXI
    qc_f_dir = tmp_path / "qc_f"
    res_f = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_BIRD_F",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--manifest",
            str(manifest),
            "--host",
            "Anser_anser",
            "--host-pileup",
            str(pileup_anser_f),
            "--out-dir",
            str(qc_f_dir),
        ]
    )
    assert res_f.exit_code == 0, res_f.output
    assert (
        json.loads((qc_f_dir / "host_qc.json").read_text(encoding="utf-8"))["called_sex"]
        == "Female"
    )

    qc_z_dir = tmp_path / "qc_zero"
    res_z = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_ZERO",
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--manifest",
            str(manifest),
            "--host",
            "Homo_sapiens",
            "--host-pileup",
            str(pileup_zero),
            "--metacoxi-pileup",
            str(write_pileup_tsv(tmp_path / "empty_coi.tsv", [])),
            "--metacoxi-metadata",
            str(meta_reordered),
            "--out-dir",
            str(qc_z_dir),
        ]
    )
    assert res_z.exit_code == 0, res_z.output
    qc_z = json.loads((qc_z_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_z["called_sex"] == "Undetermined_Low_Depth"
    assert qc_z["called_sex"] != "Male"
    assert qc_z["coi_status"] == "COI_NO_SIGNAL"

    # FM-B2: Bornaviridae DNA EVE vs Bat mastadenovirus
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
                "9402",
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
            "S_EVE",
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

    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    eve = contig_rows["k141_bornavirus_eve"]
    assert eve["quarantine_status"] == "EVE_ARTIFACT"
    assert eve["confidence_tier"] == "low_confidence_candidate"
    assert "rna_virus_in_dna_library_eve" in eve["flags"]
    assert "host_viral_junction_eve_or_chimera" in eve["flags"]

    adeno = contig_rows["k141_adenovirus"]
    assert adeno["quarantine_status"] == "CLEAN"
    assert adeno["confidence_tier"] == "high_confidence"
    assert adeno["final_name"] == "Bat mastadenovirus"

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(
                write_json(
                    tmp_path / "qc_eve.json",
                    make_qc_status(
                        "S_EVE", host_coi_top_taxid=9402, host_coi_top_name="Pteropus alecto"
                    ),
                )
            ),
            "--sample-contexts",
            str(
                write_json(
                    tmp_path / "ctx_eve.json",
                    make_sample_context(
                        "S_EVE",
                        mode="wildlife",
                        input_type="dna",
                        declared_host_name="Pteropus_alecto",
                        declared_host_taxid=9402,
                    ),
                )
            ),
            "--provenance",
            str(
                write_json(
                    tmp_path / "prov_eve.json",
                    make_provenance_bundle(mode="wildlife", input_type="dna"),
                )
            ),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    rep_json = json.loads(_find_report_json(rep_dir, "S_EVE").read_text(encoding="utf-8"))
    assert any(
        c["taxid"] == 10535 and c["call_tier"] == "CONFIRMED_VIRAL_DETECTION"
        for c in rep_json.get("calls", [])
    )
    assert any(
        c["taxid"] == 186762 and c["call_tier"] == "SUSPECTED_EVE"
        for c in rep_json.get("quarantined_calls", [])
    )


def test_t4_09_wildlife_batch_index_hop_kitome_pooled_coi_and_deleted_taxid(
    tmp_path: Path,
) -> None:
    """T4-09 (FM-D3, FM-T2-5): Pooled COI + raw-read index-hopping + kitome + DELETED TaxID."""
    bat_spec = _write_bat_host_spec(tmp_path / "bat.yaml")
    pooled_pileup = write_pileup_tsv(
        tmp_path / "pooled_coi.tsv",
        [
            ["COI_9402", 40.0, 658, 0.42, 85.0, 560, 180, 180, 0.42, 38.0, 5.0],
            ["COI_9408", 38.0, 658, 0.42, 82.0, 540, 170, 170, 0.42, 36.0, 5.0],
            ["COI_9406", 34.0, 658, 0.42, 80.0, 520, 150, 150, 0.42, 32.0, 5.0],
        ],
    )
    pooled_meta = write_metacoxi_metadata_tsv(
        tmp_path / "pooled_meta.tsv",
        [
            {
                "Accession": "COI_9402",
                "Class": "Mammalia",
                "Order": "Chiroptera",
                "Family": "Pteropodidae",
                "Genus": "Pteropus",
                "Species": "Pteropus alecto",
                "Species_Taxid": 9402,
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
    qc_roost_dir = tmp_path / "qc_roost"
    qc_roost_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "Sample_Victim",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host-spec",
            str(bat_spec),
            "--metacoxi-pileup",
            str(pooled_pileup),
            "--metacoxi-metadata",
            str(pooled_meta),
            "--out-dir",
            str(qc_roost_dir),
        ]
    )
    assert qc_roost_res.exit_code == 0, qc_roost_res.output
    pooled_qc = json.loads((qc_roost_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert pooled_qc["host_coi_concordant"] is True
    assert "HOST_COI_MISMATCH" not in pooled_qc["qc_flags"]

    # Build taxdump with Nipah (11157 / 928303) + delnodes 888888
    taxdump = write_taxdump(
        tmp_path / "taxdump",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (11157, 2559587, "family"),
            (3052225, 11157, "genus"),
            (928303, 3052225, "species"),
            (12133, 3052225, "species"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (1224, 2, "phylum"),
            (329, 1224, "species"),
            (562, 1224, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (11157, "Paramyxoviridae", "scientific name"),
            (3052225, "Henipavirus", "scientific name"),
            (928303, "Hendra henipavirus", "scientific name"),
            (12133, "Nipah henipavirus", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (1224, "Pseudomonadota", "scientific name"),
            (329, "Ralstonia pickettii", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
        ],
        delnodes=[888888],
    )

    # Run consensus for Batch_PosCtrl, Sample_Victim, Sample_Outbreak_TruePos, NTC_Blank, Donor_Nipah, Victim_Nipah
    sample_configs: list[tuple[str, int, list[list[Any]], list[dict[str, Any]]]] = [
        (
            "Batch_PosCtrl",
            1_000_000,
            [
                [
                    "k_pos",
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
            [
                {
                    "contig_id": "k_pos",
                    "contig_len_bp": 2000,
                    "mapped_reads": 200_000,
                    "rpm_total_reads": 200_000.0,
                    "tpm_nonhost": 50_000.0,
                    "mean_depth": 500.0,
                    "median_depth": 500.0,
                    "coverage_breadth_pct": 100.0,
                    "read_dispersion_kmer_bins": 20,
                }
            ],
        ),
        (
            "Sample_Victim",
            1_000_000,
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
                [
                    "k_v_del",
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
                    "k_v_del",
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
            [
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
                },
                {
                    "contig_id": "k_v_del",
                    "contig_len_bp": 500,
                    "mapped_reads": 15,
                    "rpm_total_reads": 15.0,
                    "tpm_nonhost": 15.0,
                    "mean_depth": 1.5,
                    "median_depth": 1.5,
                    "coverage_breadth_pct": 90.0,
                    "read_dispersion_kmer_bins": 3,
                },
            ],
        ),
        (
            "Sample_Outbreak_TruePos",
            1_000_000,
            [
                [
                    "k_out",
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
            [
                {
                    "contig_id": "k_out",
                    "contig_len_bp": 2000,
                    "mapped_reads": 30_000,
                    "rpm_total_reads": 30_000.0,
                    "tpm_nonhost": 15_000.0,
                    "mean_depth": 150.0,
                    "median_depth": 150.0,
                    "coverage_breadth_pct": 100.0,
                    "read_dispersion_kmer_bins": 20,
                }
            ],
        ),
        (
            "NTC_Blank",
            1_000_000,
            [
                [
                    "k_ntc",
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
            [
                {
                    "contig_id": "k_ntc",
                    "contig_len_bp": 1000,
                    "mapped_reads": 50,
                    "rpm_total_reads": 50.0,
                    "tpm_nonhost": 50.0,
                    "mean_depth": 2.0,
                    "median_depth": 2.0,
                    "coverage_breadth_pct": 90.0,
                    "read_dispersion_kmer_bins": 5,
                }
            ],
        ),
        (
            "Donor_Nipah",
            20_000_000,
            [
                [
                    "k_dnip",
                    2000,
                    "NC_NIP",
                    "Nipah henipavirus",
                    99.9,
                    2000,
                    1,
                    2000,
                    1,
                    2000,
                    0.0,
                    3600.0,
                    "12133",
                    "Viruses",
                ]
            ],
            [
                {
                    "contig_id": "k_dnip",
                    "contig_len_bp": 2000,
                    "mapped_reads": 100_000,
                    "rpm_total_reads": 5000.0,
                    "tpm_nonhost": 50_000.0,
                    "mean_depth": 400.0,
                    "median_depth": 400.0,
                    "coverage_breadth_pct": 100.0,
                    "read_dispersion_kmer_bins": 20,
                }
            ],
        ),
        (
            "Victim_Nipah",
            500_000,
            [
                [
                    "k_vnip",
                    1500,
                    "NC_NIP",
                    "Nipah henipavirus",
                    99.9,
                    1500,
                    1,
                    1500,
                    1,
                    1500,
                    0.0,
                    2700.0,
                    "12133",
                    "Viruses",
                ]
            ],
            [
                {
                    "contig_id": "k_vnip",
                    "contig_len_bp": 1500,
                    "mapped_reads": 200,
                    "rpm_total_reads": 400.0,
                    "tpm_nonhost": 400.0,
                    "mean_depth": 6.0,
                    "median_depth": 6.0,
                    "coverage_breadth_pct": 95.0,
                    "read_dispersion_kmer_bins": 8,
                }
            ],
        ),
    ]

    taxon_paths: list[Path] = []
    qc_paths: list[Path] = []
    for sid, raw_reads, blast_rows, abund_rows in sample_configs:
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
                str(write_blastn_tsv(tmp_path / f"{sid}.blast.tsv", blast_rows)),
                "--abundance",
                str(write_abundance_tsv(tmp_path / f"{sid}.abund.tsv", abund_rows)),
                "--raw-read-pairs",
                str(raw_reads),
                "--out-dir",
                str(c_dir),
            ]
        )
        assert c_res.exit_code == 0, c_res.output
        taxon_paths.append(c_dir / "taxon_summary.json")
        if sid == "Sample_Victim":
            qc_paths.append(qc_roost_dir / "host_qc.json")
        else:
            qc_paths.append(
                write_json(
                    tmp_path / f"{sid}.qc.json",
                    make_qc_status(
                        sid, host_coi_top_taxid=9402, host_coi_top_name="Pteropus alecto"
                    ),
                )
            )

    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "Batch_PosCtrl",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "Sample_Victim",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "ATAGAGGC",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "Sample_Outbreak_TruePos",
                "flowcell_lane": "L001",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "NTC_Blank",
                "flowcell_lane": "L001",
                "i7_index": "CGCTCATT",
                "i5_index": "TATAGCCT",
                "is_negative_control": True,
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "Donor_Nipah",
                "flowcell_lane": "L001",
                "i7_index": "GGACTCCT",
                "i5_index": "AAGGAGTA",
                "raw_read_pairs": 20_000_000,
            },
            {
                "sample_id": "Victim_Nipah",
                "flowcell_lane": "L001",
                "i7_index": "TAAGGCGA",
                "i5_index": "TAGATCGC",
                "raw_read_pairs": 500_000,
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
            {
                "taxid": 12133,
                "sample_a": "Donor_Nipah",
                "sample_b": "Victim_Nipah",
                "ani_pct": 100.0,
                "snp_diff": 0,
            },
        ],
    )
    bqc_dir = tmp_path / "bqc"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_WILD_HOP",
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

    victim_calls = extract_taxon_calls(
        json.loads((bqc_dir / "Sample_Victim.taxon_summary.json").read_text(encoding="utf-8"))
    )
    victim_hen = next(c for c in victim_calls if c["taxid"] == 928303)
    assert victim_hen["quarantine_status"] == "INDEX_HOP_SUSPECT"
    assert victim_hen["call_tier"] == "QUARANTINED_INDEX_HOP"
    assert victim_hen["donor_sample_id"] == "Batch_PosCtrl"
    assert "suspected_index_hopping_bleed" in victim_hen["warnings"]
    assert "shared_index_arm_with_donor:Batch_PosCtrl" in victim_hen["warnings"]

    victim_ral = next(c for c in victim_calls if c["taxid"] == 329)
    assert victim_ral["quarantine_status"] == "LIKELY_KITOME"
    assert victim_ral["call_tier"] in ("QUARANTINED_KITOME_NTC", "QUARANTINED_KITOME")
    assert "ntc_background_exceeded" in victim_ral["warnings"]

    deleted_summary = next(c for c in victim_calls if c["taxid"] is None or c["taxid"] == 0)
    assert deleted_summary["taxid"] is None or deleted_summary["taxid"] == 0

    outbreak_calls = extract_taxon_calls(
        json.loads(
            (bqc_dir / "Sample_Outbreak_TruePos.taxon_summary.json").read_text(encoding="utf-8")
        )
    )
    assert outbreak_calls[0]["quarantine_status"] == "CLEAN"
    assert outbreak_calls[0]["confidence_tier"] == "high_confidence"
    assert outbreak_calls[0]["call_tier"] == "CONFIRMED_VIRAL_DETECTION"

    vnip_calls = extract_taxon_calls(
        json.loads((bqc_dir / "Victim_Nipah.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert vnip_calls[0]["contamination_status"] == "INDEX_HOP_SUSPECT"
    assert vnip_calls[0]["confidence_tier"] == "flagged_artifact_or_background"
    assert vnip_calls[0]["batch_lane_max_ratio"] == pytest.approx(0.002)

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(bqc_dir / "Sample_Victim.taxon_summary.json"),
            "--qc-statuses",
            str(bqc_dir / "Sample_Victim.host_qc.json"),
            "--sample-contexts",
            str(
                write_json(
                    tmp_path / "ctx_v.json",
                    make_sample_context(
                        "Sample_Victim",
                        mode="wildlife",
                        input_type="rna",
                        declared_host_name="Pteropus_alecto",
                        declared_host_taxid=9402,
                    ),
                )
            ),
            "--provenance",
            str(
                write_json(
                    tmp_path / "prov_v.json",
                    make_provenance_bundle(
                        mode="wildlife", input_type="rna", batch_id="B_WILD_HOP"
                    ),
                )
            ),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    validate_report_html(_find_html(rep_dir, "Sample_Victim"), expect_invalidity_banner=False)
