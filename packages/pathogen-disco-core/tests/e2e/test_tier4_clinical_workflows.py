"""Tier 4 opaque-box E2E clinical multi-step workflows (T4-01, T4-04..T4-08, T4-10..T4-15)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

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
    write_amrfinder_tsv,
    write_batch_manifest_tsv,
    write_blastn_tsv,
    write_contaminant_blocklist_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_fasta,
    write_fastp_json,
    write_fastq_gz,
    write_gff3,
    write_json,
    write_manifest_yaml,
    write_nci_account_txt,
    write_orf_map,
    write_per_base_coverage_tsv,
    write_pileup_tsv,
    write_qstat_json,
    write_rdna_tags_tsv,
    write_repeat_screen_tsv,
    write_samplesheet,
    write_taxonomy_tsv,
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


def _write_clinical_preflight(
    base_dir: Path,
    *,
    sample_id: str,
    input_type: str,
    specimen_class: str = "sterile",
) -> tuple[Path, Path]:
    r1 = write_fastq_gz(base_dir / "reads" / f"{sample_id}_R1.fastq.gz")
    r2 = write_fastq_gz(base_dir / "reads" / f"{sample_id}_R2.fastq.gz")
    ntc_r1 = write_fastq_gz(base_dir / "reads" / "NTC_01_R1.fastq.gz")
    ntc_r2 = write_fastq_gz(base_dir / "reads" / "NTC_01_R2.fastq.gz")
    samplesheet = write_samplesheet(
        base_dir / "samplesheet.csv",
        [
            {
                "sample_id": sample_id,
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_CLIN",
                "mode": "clinical",
                "input_type": input_type,
                "specimen_class": specimen_class,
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
                "batch_id": "B_CLIN",
                "mode": "clinical",
                "input_type": input_type,
                "specimen_class": specimen_class,
                "host": "Homo_sapiens",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": "true",
            },
        ],
    )
    manifest = write_manifest_yaml(base_dir / "manifest.yaml", base_dir / "site")
    prov_path = base_dir / "provenance.json"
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
            input_type,
            "--host",
            "Homo_sapiens",
            "--out",
            str(base_dir / "preflight_report.json"),
            "--provenance-out",
            str(prov_path),
        ]
    )
    assert pre_res.exit_code == 0, pre_res.output
    return manifest, prov_path


def test_t4_01_clinical_dna_conserved_18s_and_tied_score_skew(tmp_path: Path) -> None:
    """T4-01 (FM-A1, FM-E2): Clinical DNA 18S Candida cap + semicolon/skew Enterobacteriaceae tie."""
    manifest, prov_path = _write_clinical_preflight(
        tmp_path / "pre", sample_id="S_A1", input_type="dna"
    )

    rrna_stats = write_json(
        tmp_path / "rrna.json",
        {
            "post_complexity_pairs": 1_000_000,
            "sortmerna_rrna_pairs": 880_000,
            "nonrrna_pairs": 120_000,
            "nonhost_pairs": 500_000,
        },
    )
    qc_dir = tmp_path / "qc"
    qc_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_A1",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--manifest",
            str(manifest),
            "--host",
            "Homo_sapiens",
            "--rrna-stats",
            str(rrna_stats),
            "--out-dir",
            str(qc_dir),
        ]
    )
    assert qc_res.exit_code == 0, qc_res.output
    qc_json = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc_json["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"

    tax_tsv = write_taxonomy_tsv(
        tmp_path / "taxonomy.tsv",
        [
            {
                "taxid": 5476,
                "domain": "Eukaryota",
                "phylum": "Ascomycota",
                "class": "Saccharomycetes",
                "order": "Saccharomycetales",
                "family": "Debaryomycetaceae",
                "genus": "Candida",
                "species": "Candida albicans",
            },
            {
                "taxid": 5482,
                "domain": "Eukaryota",
                "phylum": "Ascomycota",
                "class": "Saccharomycetes",
                "order": "Saccharomycetales",
                "family": "Debaryomycetaceae",
                "genus": "Candida",
                "species": "Candida tropicalis",
            },
            {
                "taxid": 562,
                "domain": "Bacteria",
                "phylum": "Pseudomonadota",
                "class": "Gammaproteobacteria",
                "order": "Enterobacterales",
                "family": "Enterobacteriaceae",
                "genus": "Escherichia",
                "species": "Escherichia coli",
            },
            {
                "taxid": 623,
                "domain": "Bacteria",
                "phylum": "Pseudomonadota",
                "class": "Gammaproteobacteria",
                "order": "Enterobacterales",
                "family": "Enterobacteriaceae",
                "genus": "Shigella",
                "species": "Shigella flexneri",
            },
            {
                "taxid": 28901,
                "domain": "Bacteria",
                "phylum": "Pseudomonadota",
                "class": "Gammaproteobacteria",
                "order": "Enterobacterales",
                "family": "Enterobacteriaceae",
                "genus": "Salmonella",
                "species": "Salmonella enterica",
            },
            {
                "taxid": 546,
                "domain": "Bacteria",
                "phylum": "Pseudomonadota",
                "class": "Gammaproteobacteria",
                "order": "Enterobacterales",
                "family": "Enterobacteriaceae",
                "genus": "Citrobacter",
                "species": "Citrobacter freundii",
            },
        ],
    )
    candida_rows: list[list[Any]] = [
        [
            "k141_1",
            420,
            f"ACC_CA_{i}",
            "Candida albicans isolate X 18S ribosomal RNA gene",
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
    candida_rows.append(
        [
            "k141_1",
            420,
            "ACC_CT_1",
            "Candida tropicalis isolate Y 18S ribosomal RNA gene",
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
    sal_rows = [
        [
            "k141_skew",
            500,
            f"SAL_{i}",
            "Salmonella enterica",
            99.5,
            500,
            1,
            500,
            1,
            500,
            0.0,
            900.0,
            "28901",
            "Bacteria",
        ]
        for i in range(1, 11)
    ]
    cit_row = [
        "k141_skew",
        500,
        "CIT_1",
        "Citrobacter freundii",
        99.5,
        500,
        1,
        500,
        1,
        500,
        0.0,
        900.0,
        "546",
        "Bacteria",
    ]
    semi_row = [
        "k141_semicolon",
        500,
        "EC_SF",
        "Escherichia coli / Shigella flexneri",
        100.0,
        500,
        1,
        500,
        1,
        500,
        0.0,
        950.0,
        "562;623",
        "Bacteria",
    ]

    blast_a = write_blastn_tsv(
        tmp_path / "blast_a.tsv", [*candida_rows, semi_row, cit_row, *sal_rows]
    )
    blast_b = write_blastn_tsv(
        tmp_path / "blast_b.tsv", [*candida_rows, semi_row, *sal_rows, cit_row]
    )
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
    diamond_empty = write_diamond_tsv(tmp_path / "diamond_empty.tsv", [], include_header=True)
    orf_empty = write_orf_map(tmp_path / "orf_empty.parquet", [], fmt="parquet")

    cons_a = tmp_path / "cons_a"
    cons_b = tmp_path / "cons_b"
    for blast_path, out_dir in ((blast_a, cons_a), (blast_b, cons_b)):
        res = run_cli(
            [
                "consensus",
                "--sample-id",
                "S_A1",
                "--mode",
                "clinical",
                "--input-type",
                "dna",
                "--taxonomy-tsv",
                str(tax_tsv),
                "--blast",
                str(blast_path),
                "--diamond",
                str(diamond_empty),
                "--orf-map",
                str(orf_empty),
                "--rdna-tags",
                str(rdna),
                "--out-dir",
                str(out_dir),
            ]
        )
        assert res.exit_code == 0, res.output

    assert (cons_a / "contig_calls.tsv").read_bytes() == (cons_b / "contig_calls.tsv").read_bytes()
    with (cons_a / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    k1 = rows["k141_1"]
    assert k1["final_name"] == "Candida"
    assert k1["final_rank"] == "genus"
    assert k1["confidence_tier"] == "low_confidence_candidate"
    assert k1["is_rrna_or_its_locus"].lower() == "true"
    assert "conserved_rrna_marker" in k1["flags"]
    assert "uncorroborated_marker_only" in k1["flags"]
    assert rows["k141_semicolon"]["final_name"] == "Enterobacteriaceae"
    assert rows["k141_semicolon"]["final_rank"] == "family"
    assert rows["k141_skew"]["final_name"] == "Enterobacteriaceae"
    assert rows["k141_skew"]["final_rank"] == "family"

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_a / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_a / "contig_calls.tsv"),
            "--qc-statuses",
            str(qc_dir / "host_qc.json"),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_A1", input_type="dna"))),
            "--provenance",
            str(prov_path),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    rep_json = json.loads(_find_report_json(rep_dir, "S_A1").read_text(encoding="utf-8"))
    all_calls = rep_json.get("calls", []) + rep_json.get("quarantined_calls", [])
    assert all(c["call_tier"] != "CONFIRMED_PATHOGEN" for c in all_calls if c.get("taxid") == 5476)
    validate_report_html(_find_html(rep_dir, "S_A1"), expect_invalidity_banner=False)


def test_t4_04_clinical_rna_host_retention_cigar_and_spikein_quarantine(tmp_path: Path) -> None:
    """T4-04 (FM-B3, FM-C3): Clinical RNA host-retention & PhiX/ERCC/poly-G spike-in quarantine."""
    manifest, prov_path = _write_clinical_preflight(
        tmp_path / "pre", sample_id="S_TOXO", input_type="rna"
    )

    # Fastq & fastp representing 20 PhiX + 10 ERCC + 10 poly-G + 10 JEV + 10 T. gondii TUB1 + 10 GRA1 + 50 ACTB
    fastp = write_fastp_json(tmp_path / "fastp.json", before_reads=240, after_reads=220)
    host_pileup = write_pileup_tsv(
        tmp_path / "host.pileup.tsv",
        [
            ["NC_060925.1", 5.0, 248_000_000, 0.41, 10.0, 5000, 50, 50, 0.41, 5.0, 1.0],
        ],
    )
    qc_dir = tmp_path / "qc"
    qc_res = run_cli(
        [
            "qc-host",
            "--sample-id",
            "S_TOXO",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--manifest",
            str(manifest),
            "--host",
            "Homo_sapiens",
            "--host-pileup",
            str(host_pileup),
            "--fastp-json",
            str(fastp),
            "--phix-removed",
            "20",
            "--ercc-removed",
            "10",
            "--out-dir",
            str(qc_dir),
        ]
    )
    assert qc_res.exit_code == 0, qc_res.output
    qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))
    assert qc["phix_reads_removed"] == 20
    assert qc["ercc_reads_removed"] == 10

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k141_phix",
                538,
                "NC_001422.1",
                "Enterobacteria phage phiX174, complete genome",
                100.0,
                538,
                1,
                538,
                1,
                538,
                0.0,
                995.0,
                "10847",
                "Viruses",
            ],
            [
                "k141_jev",
                1200,
                "NC_001437.1",
                "Japanese encephalitis virus, complete genome",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2180.0,
                "11072",
                "Viruses",
            ],
            [
                "k141_tub1",
                1100,
                "XM_TUB1",
                "Toxoplasma gondii beta-tubulin (TUB1) mRNA",
                99.2,
                1100,
                1,
                1100,
                1,
                1100,
                0.0,
                2000.0,
                "5811",
                "Eukaryota",
            ],
            [
                "k141_gra1",
                900,
                "XM_GRA1",
                "Toxoplasma gondii dense granule protein GRA1 mRNA",
                99.5,
                900,
                1,
                900,
                1,
                900,
                0.0,
                1650.0,
                "5811",
                "Eukaryota",
            ],
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {
                "contig_id": "k141_phix",
                "contig_len_bp": 538,
                "mapped_reads": 5000,
                "rpm_total_reads": 5000.0,
                "tpm_nonhost": 45_000.0,
                "mean_depth": 400.0,
                "median_depth": 400.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 5,
            },
            {
                "contig_id": "k141_jev",
                "contig_len_bp": 1200,
                "mapped_reads": 150,
                "rpm_total_reads": 150.0,
                "tpm_nonhost": 120.0,
                "mean_depth": 18.0,
                "median_depth": 18.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 12,
            },
            {
                "contig_id": "k141_tub1",
                "contig_len_bp": 1100,
                "mapped_reads": 120,
                "rpm_total_reads": 120.0,
                "tpm_nonhost": 250.0,
                "mean_depth": 15.0,
                "median_depth": 15.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 10,
            },
            {
                "contig_id": "k141_gra1",
                "contig_len_bp": 900,
                "mapped_reads": 100,
                "rpm_total_reads": 100.0,
                "tpm_nonhost": 220.0,
                "mean_depth": 14.0,
                "median_depth": 14.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 9,
            },
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_TOXO",
            "--mode",
            "clinical",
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
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output
    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert contig_rows["k141_phix"]["quarantine_status"] == "VECTOR_OR_SPIKEIN_ARTIFACT"

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(qc_dir / "host_qc.json"),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_TOXO", input_type="rna"))),
            "--provenance",
            str(prov_path),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    rep_json = json.loads(_find_report_json(rep_dir, "S_TOXO").read_text(encoding="utf-8"))
    viral_actionable = [c for c in rep_json.get("calls", []) if c["kingdom_group"] == "viruses"]
    assert viral_actionable and viral_actionable[0]["taxid"] == 11072
    assert all(c["taxid"] != 10847 for c in viral_actionable)
    phix_q = next(c for c in rep_json.get("quarantined_calls", []) if c["taxid"] == 10847)
    assert phix_q["call_tier"] in ("QUARANTINED_SPIKEIN_ARTIFACT", "QUARANTINED_VECTOR_OR_SPIKEIN")
    assert any(
        c["taxid"] == 5811 and c["call_tier"] == "CONFIRMED_PATHOGEN"
        for c in rep_json.get("calls", [])
    )


def test_t4_05_clinical_dna_blocklist_and_dfam_repeat_scrubbing(tmp_path: Path) -> None:
    """T4-05 (FM-C1): Blocklist NZ_JABC01000099.1 + Dfam AluSx scrubs N. gonorrhoeae false positive."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k141_alu_leak",
                380,
                "NZ_JABC01000099.1",
                "Neisseria gonorrhoeae strain X contig99, whole genome shotgun sequence",
                99.5,
                380,
                1,
                380,
                1,
                380,
                0.0,
                695.0,
                "485",
                "Bacteria",
            ],
            [
                "k141_alu_leak",
                380,
                "CP068277.2",
                "Homo sapiens isolate CHM13 chromosome 1",
                91.0,
                375,
                1,
                375,
                1000,
                1374,
                1e-160,
                590.0,
                "9606",
                "Eukaryota",
            ],
        ],
    )
    blocklist = write_contaminant_blocklist_tsv(
        tmp_path / "blocklist.tsv",
        [("NZ_JABC01000099.1", "human_alu_contamination")],
    )
    repeat_screen = write_repeat_screen_tsv(
        tmp_path / "repeat_screen.tsv",
        [
            {
                "contig_id": "k141_alu_leak",
                "repeat_name": "AluSx",
                "repeat_family": "Dfam",
                "pident": 90.0,
                "aligned_bp": 375,
                "coverage_pct": 88.0,
            }
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_C1",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--contaminant-blocklist",
            str(blocklist),
            "--repeat-screen",
            str(repeat_screen),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    ntc_tax = write_json(tmp_path / "NTC_01.taxon.json", [])
    s_qc = write_json(tmp_path / "S_C1.qc.json", make_qc_status("S_C1"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    b_manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "S_C1", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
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
            "B_C1",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--taxon-summaries",
            str(ntc_tax),
            "--qc-statuses",
            str(s_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(b_manifest),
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
            str(bqc_dir / "S_C1.taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(bqc_dir / "S_C1.host_qc.json"),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_C1", input_type="dna"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle(input_type="dna"))),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["final_name"] != "Neisseria gonorrhoeae"
    assert "db_contaminant_or_host_repeat" in row["flags"]
    rep_json = json.loads(_find_report_json(rep_dir, "S_C1").read_text(encoding="utf-8"))
    assert all(c["taxid"] != 485 for c in rep_json.get("calls", []))


def test_t4_06_clinical_dna_vector_quarantine_vs_natural_plasmid(tmp_path: Path) -> None:
    """T4-06 (FM-C2, FM-T2-1): pcDNA3.1 UniVec+blaTEM-1 quarantined; pKPC-2+blaKPC-2 preserved."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast_rows: list[list[Any]] = [
        [
            "k141_pcdna_cmv",
            1100,
            f"VEC_{i}",
            "Cloning vector pcDNA3.1-GFP, complete sequence",
            99.5,
            1100,
            1,
            1100,
            1,
            1100,
            0.0,
            2000.0 if i == 1 else 1200.0,
            "32630",
            "other sequences",
        ]
        for i in range(1, 10)
    ]
    blast_rows.extend(
        [
            [
                "k141_pcdna_cmv",
                1100,
                "NC_006273.2",
                "Human betaherpesvirus 5 strain Merlin, complete genome",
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
            [
                "k141_pcdna_cmv",
                1100,
                "CP_TEM1",
                "Klebsiella pneumoniae blaTEM-1",
                99.0,
                495,
                1,
                495,
                1,
                495,
                0.0,
                1060.0,
                "573",
                "Bacteria",
            ],
            [
                "k141_kp_plasmid",
                2200,
                "CP_KPC2",
                "Klebsiella pneumoniae strain X plasmid pKPC-2, complete sequence",
                99.8,
                2200,
                1,
                2200,
                1,
                2200,
                0.0,
                3900.0,
                "573",
                "Bacteria",
            ],
        ]
    )
    blast = write_blastn_tsv(tmp_path / "blast.tsv", blast_rows)
    univec = write_univec_tsv(
        tmp_path / "univec.tsv",
        [["k141_pcdna_cmv", "gnl|uv|U13850.1", 99.2, 540, 551, 1090, 0.0, 990.0]],
    )
    amr = write_amrfinder_tsv(
        tmp_path / "amrfinder.tsv",
        [
            {
                "Protein id": "k141_pcdna_cmv_1",
                "Contig id": "k141_pcdna_cmv",
                "Start": 10,
                "Stop": 800,
                "Strand": "+",
                "Gene symbol": "blaTEM-1",
            },
            {
                "Protein id": "k141_kp_plasmid_1",
                "Contig id": "k141_kp_plasmid",
                "Start": 100,
                "Stop": 980,
                "Strand": "+",
                "Gene symbol": "blaKPC-2",
            },
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_VEC",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--univec",
            str(univec),
            "--amrfinder",
            str(amr),
            "--raw-read-pairs",
            "1000000",
            "--nonhost-read-pairs",
            "10000",
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(write_json(tmp_path / "qc.json", make_qc_status("S_VEC"))),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_VEC", input_type="dna"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle(input_type="dna"))),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output

    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    vec = contig_rows["k141_pcdna_cmv"]
    assert vec["quarantine_status"] == "VECTOR_OR_SPIKEIN_ARTIFACT"
    assert vec["confidence_tier"] == "flagged_artifact_or_background"
    assert vec["is_univec_vector_artifact"].lower() == "true"
    assert vec["amr_suppressed_vector"].lower() == "true"
    assert vec["final_taxid"] != "573"
    assert "VECTOR_OR_SYNTHETIC_ARTIFACT" in vec["warnings"]

    kpc = contig_rows["k141_kp_plasmid"]
    assert kpc["final_name"] == "Klebsiella pneumoniae"
    assert kpc["final_taxid"] == "573"
    assert kpc["amr_suppressed_vector"].lower() == "false"

    rep_json = json.loads(_find_report_json(rep_dir, "S_VEC").read_text(encoding="utf-8"))
    assert all(c["taxid"] != 10359 for c in rep_json.get("calls", []))
    kp_call = next(c for c in rep_json.get("calls", []) if c["taxid"] == 573)
    assert kp_call["call_tier"] != "QUARANTINED_VECTOR_ARTIFACT"
    assert "blaKPC-2" in kp_call["amr_genes"]
    assert "blaTEM-1" not in kp_call["amr_genes"]


def test_t4_07_clinical_rna_multi_hsp_chimera_detection_and_split(tmp_path: Path) -> None:
    """T4-07 (FM-D1): build-orf-map -> consensus with per-base coverage catches host-FluA chimera."""
    gff = write_gff3(
        tmp_path / "orfs.gff3",
        [
            ("k141_chimera", "Pyrodigal_gv", "CDS", 1, 750, 90.0, "+", 0, "ID=1_1"),
            ("k141_chimera", "Pyrodigal_gv", "CDS", 751, 1590, 95.0, "+", 0, "ID=1_2"),
        ],
    )
    orf_pq = tmp_path / "orf_map.parquet"
    orf_res = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_CHIM",
            "--pyrodigal-gff",
            str(gff),
            "--out",
            str(orf_pq),
        ]
    )
    assert orf_res.exit_code == 0, orf_res.output

    import polars as pl

    orf_ids = pl.read_parquet(orf_pq)["orf_id"].to_list()
    assert len(orf_ids) == 2

    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "k141_chimera",
                1600,
                "NC_FLU",
                "Influenza A virus segment 1 PB2",
                99.1,
                850,
                751,
                1600,
                1,
                850,
                0.0,
                1550.0,
                "11320",
                "Viruses",
            ],
            [
                "k141_chimera",
                1600,
                "NC_HS4",
                "Homo sapiens chromosome 4 sequence",
                98.8,
                750,
                1,
                750,
                100,
                849,
                0.0,
                1350.0,
                "9606",
                "Eukaryota",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                orf_ids[0],
                250,
                "NP_HS",
                "LINE-1 [Homo sapiens]",
                96.0,
                245,
                1,
                245,
                1,
                245,
                1e-130,
                480.0,
                "9606",
            ],
            [
                orf_ids[1],
                280,
                "YP_FLU",
                "PB2 [Influenza A virus]",
                99.0,
                278,
                1,
                278,
                1,
                278,
                1e-160,
                560.0,
                "11320",
            ],
        ],
    )
    cov = write_per_base_coverage_tsv(
        tmp_path / "per_base_cov.tsv",
        [
            {
                "contig_id": "k141_chimera",
                "start": 1,
                "end": 750,
                "median_depth": 120.0,
                "spanning_pairs": 0,
            },
            {
                "contig_id": "k141_chimera",
                "start": 751,
                "end": 1600,
                "median_depth": 4.0,
                "spanning_pairs": 0,
            },
        ],
    )
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CHIM",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--diamond",
            str(diamond),
            "--orf-map",
            str(orf_pq),
            "--per-base-coverage",
            str(cov),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(write_json(tmp_path / "qc.json", make_qc_status("S_CHIM"))),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_CHIM", input_type="rna"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle(input_type="rna"))),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output

    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = list(csv.DictReader(fh, delimiter="\t"))
    parent = next(
        r
        for r in contig_rows
        if r["contig_id"] == "k141_chimera" or r.get("split_parent_contig_id") == "k141_chimera"
    )
    assert parent["is_chimeric_suspect"].lower() == "true"
    assert "cross_domain_chimeric_contig" in parent["flags"]
    assert "coverage_breakpoint_detected" in parent["flags"]
    assert parent["confidence_tier"] != "high_confidence"

    rep_json = json.loads(_find_report_json(rep_dir, "S_CHIM").read_text(encoding="utf-8"))
    all_calls = rep_json.get("calls", []) + rep_json.get("quarantined_calls", [])
    flu_calls = [c for c in all_calls if c.get("taxid") == 11320]
    assert flu_calls
    assert all(c["confidence_tier"] != "high_confidence" for c in flu_calls)
    assert any(c["call_tier"] in ("QUARANTINED_CHIMERA", "SPLIT_LOW_CONFIDENCE") for c in flu_calls)


def test_t4_08_clinical_sterile_csf_unassembled_rescue_and_clonal_stack(tmp_path: Path) -> None:
    """T4-08 (FM-D2, FM-T2-4): Sterile CSF rescues JEV, rejects C. acnes NTC, flags S. aureus stack."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")

    # Part A: FM-D2 sterile CSF (JEV 12 dispersed pairs + C. acnes 15 clonal/NTC + S. aureus 4 clonal)
    unassembled_a = write_unassembled_tsv(
        tmp_path / "unasm_a.tsv",
        [
            {
                "sample_id": "S_CSF",
                "taxid": 11072,
                "scientific_name": "Japanese encephalitis virus",
                "read_pairs": 12,
                "distinct_kmer_positions": 180,
                "read_dispersion_kmer_bins": 12,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 98.7,
                "rpm_total_reads": 12.0,
                "best_hit_evalue": 1e-30,
                "is_tier1_alert": True,
            },
            {
                "sample_id": "S_CSF",
                "taxid": 1747,
                "scientific_name": "Cutibacterium acnes",
                "read_pairs": 15,
                "distinct_kmer_positions": 15,
                "read_dispersion_kmer_bins": 1,
                "verified_by_alignment": True,
                "best_hit_taxid": 1747,
                "best_pident": 99.0,
                "rpm_total_reads": 15.0,
                "best_hit_evalue": 1e-25,
                "is_tier1_alert": False,
            },
            {
                "sample_id": "S_CSF",
                "taxid": 1280,
                "scientific_name": "Staphylococcus aureus",
                "read_pairs": 4,
                "distinct_kmer_positions": 12,
                "read_dispersion_kmer_bins": 1,
                "verified_by_alignment": True,
                "best_hit_taxid": 1280,
                "best_pident": 99.0,
                "rpm_total_reads": 4.0,
                "best_hit_evalue": 1e-20,
                "is_tier1_alert": False,
            },
        ],
    )
    cons_a = tmp_path / "cons_a"
    res_a = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CSF",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--specimen-class",
            "sterile",
            "--taxdump-dir",
            str(taxdump),
            "--unassembled",
            str(unassembled_a),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_a),
        ]
    )
    assert res_a.exit_code == 0, res_a.output

    ntc_tax = write_json(
        tmp_path / "NTC_01.taxon.json",
        [
            make_taxon_summary_call(
                "NTC_01",
                taxid=1747,
                scientific_name="Cutibacterium acnes",
                rpm_total_reads=12.0,
                total_reads_attributed=12,
            )
        ],
    )
    s_qc = write_json(tmp_path / "S_CSF.qc.json", make_qc_status("S_CSF"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S_CSF",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
                "raw_read_pairs": 1_000_000,
            },
        ],
    )
    bqc_dir = tmp_path / "bqc"
    bqc_res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_CSF",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(cons_a / "taxon_summary.json"),
            "--taxon-summaries",
            str(ntc_tax),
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
            str(bqc_dir / "S_CSF.taxon_summary.json"),
            "--qc-statuses",
            str(bqc_dir / "S_CSF.host_qc.json"),
            "--sample-contexts",
            str(
                write_json(
                    tmp_path / "ctx.json",
                    make_sample_context("S_CSF", input_type="rna", specimen_class="sterile"),
                )
            ),
            "--provenance",
            str(
                write_json(
                    tmp_path / "prov.json",
                    make_provenance_bundle(input_type="rna", batch_id="B_CSF"),
                )
            ),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output

    rep_json = json.loads(_find_report_json(rep_dir, "S_CSF").read_text(encoding="utf-8"))
    all_calls = {
        c["taxid"]: c for c in rep_json.get("calls", []) + rep_json.get("quarantined_calls", [])
    }
    jev = all_calls[11072]
    assert jev["assembly_status"] == "unassembled_read_rescue"
    assert jev["evidence_basis"] == "read_only_verified"
    assert jev["call_tier"] == "PROBABLE_UNASSEMBLED"
    assert jev["confidence_tier"] == "moderate_confidence"
    assert jev["total_reads_attributed"] == 12
    assert "dispersed_genomic_reads" in jev["warnings"]

    acnes = all_calls[1747]
    assert acnes["call_tier"] in (
        "REJECTED_NTC_OR_CLONAL_STACK",
        "QUARANTINED_KITOME_NTC",
        "QUARANTINED_KITOME",
    )
    assert all(c["taxid"] != 1747 for c in rep_json.get("calls", []))

    staph = all_calls[1280]
    assert staph["evidence_basis"] == "read_only_verified"
    assert staph["confidence_tier"] == "low_confidence_candidate"
    assert "CLONAL_UNASSEMBLED_STACK" in staph["warnings"]

    # Part B: FM-T2-4 mate-exclusive attribution (k_210 mapped_reads=4 + 1 exclusive unmapped-mate/2 unmapped = 5)
    blast_b = write_blastn_tsv(
        tmp_path / "blast_b.tsv",
        [
            [
                "k_210",
                210,
                "NC_JEV",
                "Japanese encephalitis virus",
                99.0,
                210,
                1,
                210,
                1,
                210,
                1e-90,
                390.0,
                "11072",
                "Viruses",
            ]
        ],
    )
    abund_b = write_abundance_tsv(
        tmp_path / "abund_b.tsv",
        [
            {
                "contig_id": "k_210",
                "contig_len_bp": 210,
                "mapped_reads": 3,
                "rpm_total_reads": 3.0,
                "tpm_nonhost": 20.0,
                "mean_depth": 2.0,
                "median_depth": 2.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 3,
            }
        ],
    )
    unasm_b = write_unassembled_tsv(
        tmp_path / "unasm_b.tsv",
        [
            {
                "sample_id": "S_MATE",
                "taxid": 11072,
                "scientific_name": "Japanese encephalitis virus",
                "read_pairs": 2,
                "distinct_kmer_positions": 90,
                "read_dispersion_kmer_bins": 3,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 99.0,
                "rpm_total_reads": 2.0,
                "best_hit_evalue": 1e-25,
                "is_tier1_alert": True,
            }
        ],
    )
    cons_b = tmp_path / "cons_b"
    res_b = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_MATE",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--specimen-class",
            "sterile",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast_b),
            "--abundance",
            str(abund_b),
            "--unassembled",
            str(unasm_b),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_b),
        ]
    )
    assert res_b.exit_code == 0, res_b.output
    calls_b = extract_taxon_calls(
        json.loads((cons_b / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    jev_b = next(c for c in calls_b if c["taxid"] == 11072)
    assert jev_b["total_reads_attributed"] == 5


def test_t4_10_clinical_ribodepletion_failure_banner_rna_vs_dna(tmp_path: Path) -> None:
    """T4-10 (FM-D4): 88% rRNA triggers FAIL_RIBO_DEPLETION & banner in RNA vs clean NOT_APPLICABLE_DNA."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    rrna_stats = write_json(
        tmp_path / "qc_stats.json",
        {
            "post_complexity_pairs": 1_000_000,
            "sortmerna_rrna_pairs": 880_000,
            "nonrrna_pairs": 120_000,
            "nonhost_pairs": 25_000,
        },
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")

    for input_type, expect_banner in (("rna", True), ("dna", False)):
        sid = f"S_D4_{input_type.upper()}"
        qc_dir = tmp_path / f"qc_{input_type}"
        qc_res = run_cli(
            [
                "qc-host",
                "--sample-id",
                sid,
                "--mode",
                "clinical",
                "--input-type",
                input_type,
                "--manifest",
                str(manifest),
                "--host",
                "Homo_sapiens",
                "--rrna-stats",
                str(rrna_stats),
                "--out-dir",
                str(qc_dir),
            ]
        )
        assert qc_res.exit_code == 0, qc_res.output
        qc = json.loads((qc_dir / "host_qc.json").read_text(encoding="utf-8"))

        if input_type == "rna":
            assert qc["ribo_depletion_status"] == "FAIL"
            assert qc["ribo_depletion_qc_status"] == "FAIL_RIBO_DEPLETION"
            assert "RIBO_DEPLETION_FAILURE" in qc["qc_flags"]
            assert "INSUFFICIENT_NONRRNA_DEPTH" in qc["qc_flags"]
            assert qc["can_certify_negative"] is False
            assert qc["rrna_reads_discarded"] == 880_000
            assert qc["effective_nonrrna_read_pairs"] == 120_000
        else:
            assert qc["ribo_depletion_status"] == "NOT_APPLICABLE"
            assert qc["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"
            assert "RIBO_DEPLETION_FAILURE" not in qc["qc_flags"]
            assert qc["rrna_reads_discarded"] == 0
            assert qc["can_certify_negative"] is True

        cons_dir = tmp_path / f"cons_{input_type}"
        cons_res = run_cli(
            [
                "consensus",
                "--sample-id",
                sid,
                "--mode",
                "clinical",
                "--input-type",
                input_type,
                "--taxdump-dir",
                str(taxdump),
                "--blast",
                str(write_blastn_tsv(tmp_path / f"empty_{input_type}.tsv", [])),
                "--out-dir",
                str(cons_dir),
            ]
        )
        assert cons_res.exit_code == 0, cons_res.output

        rep_dir = tmp_path / f"rep_{input_type}"
        rep_res = run_cli(
            [
                "report",
                "--taxon-summaries",
                str(cons_dir / "taxon_summary.json"),
                "--qc-statuses",
                str(qc_dir / "host_qc.json"),
                "--sample-contexts",
                str(
                    write_json(
                        tmp_path / f"ctx_{input_type}.json",
                        make_sample_context(sid, input_type=input_type),
                    )
                ),
                "--provenance",
                str(
                    write_json(
                        tmp_path / f"prov_{input_type}.json",
                        make_provenance_bundle(input_type=input_type),
                    )
                ),
                "--out-dir",
                str(rep_dir),
            ]
        )
        assert rep_res.exit_code == 0, rep_res.output
        validate_report_html(_find_html(rep_dir, sid), expect_invalidity_banner=expect_banner)


def test_t4_11_clinical_taxdump_merged_delnodes_skew_and_long_contig_delta_b(
    tmp_path: Path,
) -> None:
    """T4-11 (FM-E1, FM-T2-2): merged/delnodes TaxDump, 180:10:10 skew collapse, and 20kb delta_B."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast_rows: list[list[Any]] = [
        [
            "k141_merged",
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
            "999001",
            "Viruses",
        ],
        [
            "k141_del",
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
            "k141_del",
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
        [
            "k141_long",
            20000,
            "CP_550",
            "Enterobacter cloacae",
            99.5,
            20000,
            1,
            20000,
            1,
            20000,
            0.0,
            35000.0,
            "550",
            "Bacteria",
        ],
        [
            "k141_long",
            20000,
            "CP_158836",
            "Enterobacter hormaechei",
            99.1,
            20000,
            1,
            20000,
            1,
            20000,
            0.0,
            34780.0,
            "158836",
            "Bacteria",
        ],
    ]
    for i in range(180):
        blast_rows.append(
            [
                "k141_skew",
                450,
                f"EC_{i}",
                "Escherichia coli",
                99.5,
                450,
                1,
                450,
                1,
                450,
                0.0,
                820.0,
                "562",
                "Bacteria",
            ]
        )
    for i in range(10):
        blast_rows.append(
            [
                "k141_skew",
                450,
                f"SF_{i}",
                "Shigella flexneri",
                99.5,
                450,
                1,
                450,
                1,
                450,
                0.0,
                820.0,
                "623",
                "Bacteria",
            ]
        )
    for i in range(10):
        blast_rows.append(
            [
                "k141_skew",
                450,
                f"SE_{i}",
                "Salmonella enterica",
                99.5,
                450,
                1,
                450,
                1,
                450,
                0.0,
                820.0,
                "28901",
                "Bacteria",
            ]
        )

    blast = write_blastn_tsv(tmp_path / "blast.tsv", blast_rows)
    cons_dir = tmp_path / "cons"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_E1_T22",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert res.exit_code == 0, res.output

    with (cons_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    merged_row = contig_rows["k141_merged"]
    assert merged_row["final_taxid"] == "3406825"
    assert merged_row["final_name"] == "Betacoronavirus pandemicum"
    assert merged_row["taxid_resolution_status"] == "merged"
    assert "merged_taxid_resolved" in merged_row["flags"]
    assert "TAXID_REDIRECTED:999001->3406825" in merged_row["decision_trace"]

    del_row = contig_rows["k141_del"]
    assert del_row["final_name"] != "Escherichia coli"
    assert "deleted_or_missing_taxid_in_top_hit" in del_row["flags"]

    skew_row = contig_rows["k141_skew"]
    assert skew_row["final_rank"] == "family"
    assert skew_row["final_name"] == "Enterobacteriaceae"
    assert skew_row["confidence_tier"] != "high_confidence"

    long_row = contig_rows["k141_long"]
    assert "158836" in long_row["competing_taxa"]


def test_t4_12_clinical_schema_guard_empty_exit0_and_aa_nt_bits_per_kbp(tmp_path: Path) -> None:
    """T4-12 (FM-E3): 9-col BLAST exits !=0; 0-contig empty exits 0; AA qlen uses nt_length (666.67)."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")

    # Subcase A: 9-col legacy BLASTn rejected
    legacy_9col = tmp_path / "legacy_9col_blast.tsv"
    legacy_9col.write_text(
        "k141_1\t500\tNC_001\tvirus\t99.0\t500\t0.0\t900\t11072\n", encoding="utf-8"
    )
    res_9col = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_9COL",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(legacy_9col),
            "--out-dir",
            str(tmp_path / "out_9col"),
        ]
    )
    assert res_9col.exit_code != 0
    assert "14" in res_9col.output or "SchemaValidationError" in res_9col.output

    # Subcase B: 0-contig empty sample exits 0 across build-orf-map -> consensus -> report
    empty_contigs = write_fasta(tmp_path / "empty_contigs.fa", [])
    empty_gff = write_gff3(tmp_path / "empty.gff3", [])
    empty_orf_pq = tmp_path / "empty_orf.parquet"
    res_orf_empty = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_EMPTY",
            "--contigs",
            str(empty_contigs),
            "--pyrodigal-gff",
            str(empty_gff),
            "--out",
            str(empty_orf_pq),
        ]
    )
    assert res_orf_empty.exit_code == 0, res_orf_empty.output

    cons_empty = tmp_path / "cons_empty"
    res_cons_empty = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_EMPTY",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(write_blastn_tsv(tmp_path / "empty_blast.tsv", [])),
            "--diamond",
            str(write_diamond_tsv(tmp_path / "empty_diamond.tsv", [])),
            "--orf-map",
            str(empty_orf_pq),
            "--out-dir",
            str(cons_empty),
        ]
    )
    assert res_cons_empty.exit_code == 0, res_cons_empty.output
    empty_payload = json.loads((cons_empty / "taxon_summary.json").read_text(encoding="utf-8"))
    if isinstance(empty_payload, dict):
        assert empty_payload.get("status") == "COMPLETED_NO_CONTIGS"
        assert empty_payload.get("n_contigs", 0) == 0

    rep_empty = tmp_path / "rep_empty"
    res_rep_empty = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(cons_empty / "taxon_summary.json"),
            "--contig-decisions",
            str(cons_empty / "contig_calls.tsv"),
            "--qc-statuses",
            str(write_json(tmp_path / "qc_empty.json", make_qc_status("S_EMPTY"))),
            "--sample-contexts",
            str(
                write_json(
                    tmp_path / "ctx_empty.json", make_sample_context("S_EMPTY", input_type="dna")
                )
            ),
            "--provenance",
            str(write_json(tmp_path / "prov_empty.json", make_provenance_bundle(input_type="dna"))),
            "--out-dir",
            str(rep_empty),
        ]
    )
    assert res_rep_empty.exit_code == 0, res_rep_empty.output
    validate_report_html(_find_html(rep_empty, "S_EMPTY"), expect_invalidity_banner=False)

    # Subcase C: 300 nt / 100 aa ORF with bitscore=200 -> bits_per_kbp_nt == 666.67 (not 2000.0)
    gff_c = write_gff3(
        tmp_path / "orf_c.gff3",
        [("k141_1", "Pyrodigal_gv", "CDS", 1, 300, 60.0, "+", 0, "ID=1_1")],
    )
    orf_c_pq = tmp_path / "orf_c.parquet"
    res_orf_c = run_cli(
        [
            "build-orf-map",
            "--sample-id",
            "S_AA_NT",
            "--pyrodigal-gff",
            str(gff_c),
            "--out",
            str(orf_c_pq),
        ]
    )
    assert res_orf_c.exit_code == 0, res_orf_c.output

    import polars as pl

    orf_c_id = pl.read_parquet(orf_c_pq)["orf_id"].to_list()[0]
    diamond_c = write_diamond_tsv(
        tmp_path / "diamond_c.tsv",
        [
            [
                orf_c_id,
                100,
                "YP_001",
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
            ]
        ],
    )
    cons_c = tmp_path / "cons_c"
    res_cons_c = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_AA_NT",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--diamond",
            str(diamond_c),
            "--orf-map",
            str(orf_c_pq),
            "--out-dir",
            str(cons_c),
        ]
    )
    assert res_cons_c.exit_code == 0, res_cons_c.output
    with (cons_c / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        row_c = next(csv.DictReader(fh, delimiter="\t"))
    assert "2000.0" not in row_c["nr_support_summary"]


def test_t4_13_clinical_kingdom_separated_light_mode_arial_no_top10_truncation(
    tmp_path: Path,
) -> None:
    """T4-13 (FM-E4): 21 high-TPM contigs never occlude Fungi/Parasite/Bacteria in Arial light-mode HTML."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast_rows: list[list[Any]] = []
    abund_rows: list[dict[str, Any]] = []
    for i in range(11):
        cid = f"k_host_{i}"
        tax = "9606" if i == 0 else "4530"
        name = "Homo sapiens" if i == 0 else "Oryza sativa"
        blast_rows.append(
            [cid, 310, f"H_{i}", name, 99.5, 310, 1, 310, 1, 310, 0.0, 560.0, tax, "Eukaryota"]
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
                f"R_{i}",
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
                "k_crypto",
                4500,
                "CP_5207",
                "Cryptococcus neoformans",
                99.6,
                4455,
                1,
                4455,
                1,
                4455,
                0.0,
                8100.0,
                "5207",
                "Eukaryota",
            ],
            [
                "k_plasmo",
                3200,
                "CP_5833",
                "Plasmodium falciparum",
                99.4,
                3136,
                1,
                3136,
                1,
                3136,
                0.0,
                5700.0,
                "5833",
                "Eukaryota",
            ],
            [
                "k_strep",
                5000,
                "CP_1313",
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
                "contig_id": "k_crypto",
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
                "contig_id": "k_plasmo",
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
                "contig_id": "k_strep",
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
    cons_dir = tmp_path / "cons"
    cons_res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_E4",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(write_blastn_tsv(tmp_path / "blast.tsv", blast_rows)),
            "--abundance",
            str(write_abundance_tsv(tmp_path / "abund.tsv", abund_rows)),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(cons_dir),
        ]
    )
    assert cons_res.exit_code == 0, cons_res.output

    ntc_tax = write_json(
        tmp_path / "NTC.taxon.json",
        [
            make_taxon_summary_call(
                "NTC_01", taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=100.0
            )
        ],
    )
    s_qc = write_json(tmp_path / "S_E4.qc.json", make_qc_status("S_E4"))
    ntc_qc = write_json(tmp_path / "NTC.qc.json", make_qc_status("NTC_01"))
    b_manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "S_E4", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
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
            "B_E4",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(cons_dir / "taxon_summary.json"),
            "--taxon-summaries",
            str(ntc_tax),
            "--qc-statuses",
            str(s_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(b_manifest),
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
            str(bqc_dir / "S_E4.taxon_summary.json"),
            "--contig-decisions",
            str(cons_dir / "contig_calls.tsv"),
            "--qc-statuses",
            str(bqc_dir / "S_E4.host_qc.json"),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_E4", input_type="rna"))),
            "--provenance",
            str(
                write_json(
                    tmp_path / "prov.json",
                    make_provenance_bundle(input_type="rna", batch_id="B_E4"),
                )
            ),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output

    with (rep_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        org_by_tax = {r["taxid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert org_by_tax["5207"]["kingdom_group"] == "fungi"
    assert org_by_tax["5207"]["call_tier"] == "CONFIRMED_PATHOGEN"
    assert org_by_tax["5833"]["kingdom_group"] == "eukaryotic_parasite"
    assert org_by_tax["5833"]["call_tier"] == "CONFIRMED_PATHOGEN"
    assert org_by_tax["1313"]["kingdom_group"] == "bacteria"
    assert org_by_tax["1313"]["call_tier"] == "CONFIRMED_PATHOGEN"

    html = validate_report_html(_find_html(rep_dir, "S_E4"), expect_invalidity_banner=False)
    assert "Cryptococcus neoformans" in html
    assert "Plasmodium falciparum" in html
    assert "Streptococcus pneumoniae" in html


def test_t4_14_clinical_scatter_gather_determinism_manifest_hash_and_failed_ntc(
    tmp_path: Path,
) -> None:
    """T4-14 (FM-T4-1): 1 vs 4 shuffled chunks determinism, same-size merged.dmp hash & failed NTC cap."""
    # Case 2: Same-byte-length edit to taxdump/merged.dmp invalidates manifest_sha256
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    ntc_r1 = write_fastq_gz(tmp_path / "reads" / "NTC_R1.fastq.gz")
    ntc_r2 = write_fastq_gz(tmp_path / "reads" / "NTC_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "Sample_A",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_T41",
                "mode": "clinical",
                "input_type": "rna",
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
                "batch_id": "B_T41",
                "mode": "clinical",
                "input_type": "rna",
                "host": "Homo_sapiens",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": "true",
            },
        ],
    )
    site_dir = tmp_path / "site"
    manifest_v1 = write_manifest_yaml(tmp_path / "manifest_v1.yaml", site_dir)
    prov1_path = tmp_path / "prov1.json"
    pre1 = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest_v1),
            "--mode",
            "clinical",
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
    assert pre1.exit_code == 0, pre1.output

    # Same-byte-length edit to merged.dmp
    taxdump_v2 = site_dir / "taxdump_v2"
    write_default_clinical_taxdump(taxdump_v2)
    m_v1_bytes = (site_dir / "taxdump" / "merged.dmp").read_bytes()
    m_v2_bytes = m_v1_bytes.replace(b"999001", b"999002")
    assert len(m_v1_bytes) == len(m_v2_bytes)
    (taxdump_v2 / "merged.dmp").write_bytes(m_v2_bytes)

    ovr_yaml = write_yaml(
        tmp_path / "override.yaml",
        {
            "override_reason": "Same-byte-length merged.dmp edit",
            "taxonomy": {
                "ncbi_taxdump": {
                    "path": str(taxdump_v2),
                    "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                    "release_date": "2024-03-20",
                    "approx_size_gb": 0.498,
                    "stage_to_jobfs_policy": "always",
                    "sha256_manifest": {
                        "nodes.dmp": sha256_file(taxdump_v2 / "nodes.dmp"),
                        "names.dmp": sha256_file(taxdump_v2 / "names.dmp"),
                        "merged.dmp": sha256_file(taxdump_v2 / "merged.dmp"),
                        "delnodes.dmp": sha256_file(taxdump_v2 / "delnodes.dmp"),
                    },
                }
            },
        },
    )
    prov2_path = tmp_path / "prov2.json"
    pre2 = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest_v1),
            "--db-override",
            str(ovr_yaml),
            "--mode",
            "clinical",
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
    assert pre2.exit_code == 0, pre2.output
    p1 = json.loads(prov1_path.read_text(encoding="utf-8"))
    p2 = json.loads(prov2_path.read_text(encoding="utf-8"))
    assert p1["manifest_sha256"] != p2["manifest_sha256"]

    # Case 1: 1 vs 4 shuffled chunks byte-for-byte determinism
    taxdump = site_dir / "taxdump"
    rows = [
        [
            "k141_tie",
            800,
            "NC_001",
            "Enterobacteriaceae ref",
            98.0,
            300,
            1,
            300,
            1,
            300,
            1e-120,
            500.0,
            "562;623",
            "Bacteria",
        ],
        [
            "k141_tie",
            800,
            "NC_001",
            "Enterobacteriaceae ref",
            98.0,
            300,
            400,
            699,
            400,
            699,
            1e-120,
            500.0,
            "623;562",
            "Bacteria",
        ],
        [
            "k141_hi",
            2200,
            "CP_KPC2",
            "Klebsiella pneumoniae",
            99.8,
            2200,
            1,
            2200,
            1,
            2200,
            0.0,
            3900.0,
            "573",
            "Bacteria",
        ],
    ]
    single = write_blastn_tsv(tmp_path / "single.tsv", rows)
    chunks = [
        write_blastn_tsv(tmp_path / "c0.tsv", [rows[2]]),
        write_blastn_tsv(tmp_path / "c1.tsv", []),
        write_blastn_tsv(tmp_path / "c2.tsv", [rows[1]]),
        write_blastn_tsv(tmp_path / "c3.tsv", [rows[0]]),
    ]
    cons_1 = tmp_path / "cons_1"
    cons_4 = tmp_path / "cons_4"
    res_1 = run_cli(
        [
            "consensus",
            "--sample-id",
            "Sample_A",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(single),
            "--out-dir",
            str(cons_1),
        ]
    )
    res_4 = run_cli(
        [
            "consensus",
            "--sample-id",
            "Sample_A",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            *[arg for c in chunks for arg in ("--blast", str(c))],
            "--out-dir",
            str(cons_4),
        ]
    )
    assert res_1.exit_code == 0, res_1.output
    assert res_4.exit_code == 0, res_4.output
    assert (cons_1 / "contig_calls.tsv").read_bytes() == (cons_4 / "contig_calls.tsv").read_bytes()
    assert (cons_1 / "taxon_summary.json").read_bytes() == (
        cons_4 / "taxon_summary.json"
    ).read_bytes()

    # Case 3: Failed NTC stamps BATCH_CONTROLS_INCOMPLETE, caps clinical HIGH_CONFIDENCE, shows banner
    b_manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "Sample_A",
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
            "B_T41",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(cons_1 / "taxon_summary.json"),
            "--qc-statuses",
            str(write_json(tmp_path / "Sample_A.qc.json", make_qc_status("Sample_A"))),
            "--batch-manifest",
            str(b_manifest),
            "--allow-partial-batch",
            "--out-dir",
            str(bqc_dir),
        ]
    )
    assert bqc_res.exit_code == 0, bqc_res.output
    sample_a_qc = json.loads((bqc_dir / "Sample_A.host_qc.json").read_text(encoding="utf-8"))
    assert "BATCH_CONTROLS_INCOMPLETE" in sample_a_qc["qc_flags"]
    assert sample_a_qc["can_certify_negative"] is False
    adj_calls = extract_taxon_calls(
        json.loads((bqc_dir / "Sample_A.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert all(c["confidence_tier"] != "high_confidence" for c in adj_calls)

    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(bqc_dir / "Sample_A.taxon_summary.json"),
            "--contig-decisions",
            str(cons_1 / "contig_calls.tsv"),
            "--qc-statuses",
            str(bqc_dir / "Sample_A.host_qc.json"),
            "--sample-contexts",
            str(
                write_json(tmp_path / "ctx.json", make_sample_context("Sample_A", batch_id="B_T41"))
            ),
            "--provenance",
            str(prov1_path),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output
    validate_report_html(_find_html(rep_dir, "Sample_A"), expect_invalidity_banner=True)


def test_t4_15_post_run_gadi_su_accounting_and_v1_shadow_audit(tmp_path: Path) -> None:
    """T4-15 (F8 + F9): Post-run Gadi SU accounting + v1.3.1 shadow-mode delta audit."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "101.gadi-pbs",
                "name": "SPADES_HUGEMEM (S_AUDIT)",
                "status": "COMPLETED",
                "exit": "0",
                "duration": "2h",
                "realtime": "2h",
                "%cpu": "100.0%",
                "peak_rss": "8 GB",
            },
            {
                "task_id": "2",
                "native_id": "102.gadi-pbs",
                "name": "CONSENSUS (S_AUDIT)",
                "status": "COMPLETED",
                "exit": "0",
                "duration": "30m",
                "realtime": "30m",
                "%cpu": "700.0%",
                "peak_rss": "24 GB",
            },
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat.json",
        {
            "101.gadi-pbs": {
                "queue": "hugemem",
                "Resource_List": {
                    "ncpus": 48,
                    "mem": "1470gb",
                    "walltime": "08:00:00",
                    "jobfs": "200gb",
                },
                "resources_used": {
                    "cput": "02:00:00",
                    "walltime": "02:00:00",
                    "mem": "8gb",
                    "vmem": "10gb",
                    "jobfs": "1gb",
                },
            },
            "102.gadi-pbs": {
                "queue": "normal",
                "Resource_List": {
                    "ncpus": 8,
                    "mem": "32gb",
                    "walltime": "01:00:00",
                    "jobfs": "20gb",
                },
                "resources_used": {
                    "cput": "03:30:00",
                    "walltime": "00:30:00",
                    "mem": "24gb",
                    "vmem": "26gb",
                    "jobfs": "4gb",
                },
            },
        },
    )
    before = write_nci_account_txt(tmp_path / "nci_before.txt", project="on47", used_su=2000.0)
    after = write_nci_account_txt(tmp_path / "nci_after.txt", project="on47", used_su=2087.25)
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
    acct = json.loads((acct_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert acct["su_delta"] == pytest.approx(87.25)
    assert any("SPADES_HUGEMEM" in p for p in acct["low_efficiency_processes"])

    # Shadow audit: v1.3.1 65-col TSV vs v2.0 report JSON emitted from real report CLI
    tax_path = write_json(
        tmp_path / "taxon_summary.json",
        [
            make_taxon_summary_call(
                "S_AUDIT",
                taxid=573,
                scientific_name="Klebsiella pneumoniae",
                kingdom_group="bacteria",
            ),
            make_taxon_summary_call(
                "S_AUDIT",
                taxid=5207,
                scientific_name="Cryptococcus neoformans",
                kingdom_group="fungi",
                tpm_nonhost_sum=180.0,
            ),
            make_taxon_summary_call(
                "S_AUDIT",
                taxid=11072,
                scientific_name="Japanese encephalitis virus",
                kingdom_group="viruses",
                confidence_tier="moderate_confidence",
                evidence_basis="read_only_verified",
                assembly_status="unassembled_read_rescue",
                n_contigs=0,
                unassembled_verified_reads=12,
                total_reads_attributed=12,
            ),
            make_taxon_summary_call(
                "S_AUDIT",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                kingdom_group="bacteria",
                evidence_basis="contig_nr_only",
            ),
            make_taxon_summary_call(
                "S_AUDIT",
                taxid=10359,
                scientific_name="Human betaherpesvirus 5",
                kingdom_group="viruses",
                confidence_tier="flagged_artifact_or_background",
                quarantine_status="VECTOR_OR_SPIKEIN_ARTIFACT",
            ),
        ],
    )
    rep_dir = tmp_path / "rep"
    rep_res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(tax_path),
            "--qc-statuses",
            str(write_json(tmp_path / "qc.json", make_qc_status("S_AUDIT"))),
            "--sample-contexts",
            str(write_json(tmp_path / "ctx.json", make_sample_context("S_AUDIT"))),
            "--provenance",
            str(write_json(tmp_path / "prov.json", make_provenance_bundle())),
            "--out-dir",
            str(rep_dir),
        ]
    )
    assert rep_res.exit_code == 0, rep_res.output

    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S_AUDIT.pipeline-summary.tsv",
        [
            {
                "contig_id": "k_kp",
                "tpm_tpm": "1200.0",
                "hit_source": "nt",
                "hit_staxid": "573",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
                "hit_bitscore": "3900",
                "hit_qlen": "2200",
                "hit_bits_per_bp": "1.77",
            },
            {
                "contig_id": "k_crypto",
                "tpm_tpm": "180.0",
                "hit_source": "nt",
                "hit_staxid": "5207",
                "hit_s": "Cryptococcus neoformans",
                "hit_name": "Cryptococcus neoformans",
                "hit_bitscore": "2500",
                "hit_qlen": "4500",
                "hit_bits_per_bp": "0.55",
            },
            {
                "contig_id": "k_spneu",
                "tpm_tpm": "300.0",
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
            {
                "contig_id": "k_vec",
                "tpm_tpm": "4000.0",
                "hit_source": "nt",
                "hit_staxid": "10359",
                "hit_s": "Human betaherpesvirus 5",
                "hit_name": "Human betaherpesvirus 5",
                "hit_bitscore": "1010",
                "hit_qlen": "1100",
                "hit_bits_per_bp": "0.92",
            },
        ],
    )
    v1_top10 = write_v1_top10_tsv(
        tmp_path / "S_AUDIT.pipeline-top10.tsv",
        overall_rows=[
            "k_kp\t1200.0\tKlebsiella pneumoniae",
            "k_vec\t4000.0\tHuman betaherpesvirus 5",
        ],
    )
    shadow_dir = tmp_path / "shadow"
    shadow_res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v1-summary",
            str(v1_top10),
            "--v2-report",
            str(_find_report_json(rep_dir, "S_AUDIT")),
            "--sample-id",
            "S_AUDIT",
            "--out-dir",
            str(shadow_dir),
        ]
    )
    assert shadow_res.exit_code == 0, shadow_res.output
    delta = json.loads((shadow_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in delta["deltas"]}
    assert "CONCORDANT" in cats
    assert "RESCUED_UNASSEMBLED" in cats
    assert "RESCUED_FROM_TOP10_OCCLUSION" in cats
    assert "QUARANTINED_VECTOR_OR_SPIKEIN" in cats
    assert "UNIT_BUG_FIXED" in cats
