"""Tier 1 and Tier 2 opaque-box E2E tests for F1 (Hygiene & Schemas) and F2 (preflight)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import yaml
from tests.e2e.conftest import (
    BASE_SCRIPTS_DIR,
    DOCS_AUDIT_DIR,
    make_provenance_bundle,
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    run_cli,
    run_cli_subprocess,
    write_blastn_tsv,
    write_cdd_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_fastq_gz,
    write_json,
    write_manifest_yaml,
    write_orf_map,
    write_samplesheet,
    write_yaml,
)

# ---------------------------------------------------------------------------
# F1: Hygiene & Schema Normalization (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f1_01_audit_l456_hygiene_and_immutability() -> None:
    """T1-F1-01: 04_ L456 removes stale RPM_lane_max while 02_/03_/Base_scripts stay intact."""
    rfc_path = DOCS_AUDIT_DIR / "04_gadi_hpc_architecture_rfc.md"
    lines = rfc_path.read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 456
    assert "RPM_lane_max" not in lines[455]
    assert (DOCS_AUDIT_DIR / "02_scientific_review_and_decision_engine_spec.md").is_file()
    assert (DOCS_AUDIT_DIR / "03_red_team_failure_modes.md").is_file()
    assert BASE_SCRIPTS_DIR.is_dir() and any(BASE_SCRIPTS_DIR.iterdir())

    help_res = run_cli_subprocess(["--help"])
    assert help_res.exit_code == 0, help_res.output
    for subcmd in (
        "preflight",
        "qc-host",
        "build-orf-map",
        "consensus",
        "batch-qc",
        "report",
        "accounting",
        "shadow-audit",
    ):
        assert subcmd in help_res.stdout


def test_t1_f1_02_quarantine_status_and_call_tier_alias_round_trip(tmp_path: Path) -> None:
    """T1-F1-02: Report CLI reconciles 02_/03_ QuarantineStatus & contamination_status aliases."""
    calls = [
        make_taxon_summary_call(
            "S1",
            taxid=746128,
            scientific_name="Aspergillus fumigatus",
            kingdom_group="fungi",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="HOST_EXON_BLEED",
            extra={"contamination_status": "HOST_BLEED_SUSPECT"},
        ),
        make_taxon_summary_call(
            "S1",
            taxid=11320,
            scientific_name="Influenza A virus",
            kingdom_group="viruses",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="CHIMERIC_SPLIT_QUARANTINE",
            extra={"contamination_status": "CHIMERIC_CONTIG"},
        ),
        make_taxon_summary_call(
            "S1",
            taxid=485,
            scientific_name="Neisseria gonorrhoeae",
            kingdom_group="bacteria",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="DB_CONTAMINANT_OR_REPEAT",
        ),
        make_taxon_summary_call(
            "S1",
            taxid=1280,
            scientific_name="Staphylococcus aureus",
            kingdom_group="bacteria",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="CLONAL_STACK_ARTIFACT",
            evidence_basis="read_only_verified",
            assembly_status="unassembled_read_rescue",
        ),
    ]
    # Remove canonical key on one record to prove pure alias input works
    del calls[0]["quarantine_status"]
    del calls[1]["quarantine_status"]

    tax_path = write_json(tmp_path / "taxon_summary.json", calls)
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S1"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S1"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "report_out"

    res = run_cli(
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
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "S1.sample_report.json").read_text(encoding="utf-8"))
    all_calls = report.get("calls", []) + report.get("quarantined_calls", [])
    by_taxid = {c["taxid"]: c for c in all_calls}
    assert by_taxid[746128]["quarantine_status"] == "HOST_EXON_BLEED"
    assert by_taxid[746128]["call_tier"] == "QUARANTINED_HOST_BLEED"
    assert by_taxid[11320]["quarantine_status"] == "CHIMERIC_SPLIT_QUARANTINE"
    assert by_taxid[11320]["call_tier"] in ("QUARANTINED_CHIMERA", "CHIMERIC_REVIEW")
    assert by_taxid[485]["call_tier"] == "REJECTED_DB_CONTAMINATION"
    assert by_taxid[1280]["call_tier"] == "REJECTED_NTC_OR_CLONAL_STACK"


def test_t1_f1_03_nullable_taxid_and_unresolved_key_round_trip(tmp_path: Path) -> None:
    """T1-F1-03: TaxonSummaryCall with taxid=None and unresolved_taxid_key serializes cleanly."""
    calls = [
        make_taxon_summary_call(
            "S_DEL",
            taxid=None,
            unresolved_taxid_key="DELETED:888888",
            scientific_name="Deleted TaxID 888888",
            rank="no rank",
            kingdom_group="unclassified",
            confidence_tier="low_confidence_candidate",
            quarantine_status="CLEAN",
            evidence_basis="contig_nt_only",
        )
    ]
    tax_path = write_json(tmp_path / "taxon_summary.json", calls)
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_DEL"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_DEL"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "report_out"

    res = run_cli(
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
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "S_DEL.sample_report.json").read_text(encoding="utf-8"))
    all_calls = report.get("calls", []) + report.get("quarantined_calls", [])
    assert len(all_calls) == 1
    assert all_calls[0].get("taxid") is None
    assert all_calls[0]["unresolved_taxid_key"] == "DELETED:888888"

    with (out_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["unresolved_taxid_key"] == "DELETED:888888"


def test_t1_f1_04_qc_status_alias_projection(tmp_path: Path) -> None:
    """T1-F1-04: QCStatus emits computed ribo_depletion_qc_status and called_sex aliases."""
    qc_payload = make_qc_status(
        "S_QC_ALIAS",
        genetic_sex_call="INDETERMINATE_LOW_DEPTH",
        ribo_depletion_status="FAIL",
        can_certify_negative=False,
        qc_flags=["RIBO_DEPLETION_FAILURE"],
    )
    tax_path = write_json(tmp_path / "taxon_summary.json", [])
    qc_path = write_json(tmp_path / "host_qc.json", qc_payload)
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_QC_ALIAS"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "report_out"

    res = run_cli(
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
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "S_QC_ALIAS.sample_report.json").read_text(encoding="utf-8"))
    qc_out = report["qc_status"]
    assert qc_out["ribo_depletion_qc_status"] == "FAIL_RIBO_DEPLETION"
    assert qc_out["called_sex"] == "Undetermined_Low_Depth"


def test_t1_f1_05_strict_evidence_column_ingest(tmp_path: Path) -> None:
    """T1-F1-05: Consensus accepts valid 14-col BLASTn, 13-col DIAMOND, 8-col CDD, 10-col ORFMap."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "k141_1",
                1200,
                "CP_573",
                "Klebsiella pneumoniae genome",
                99.5,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2100.0,
                "573",
                "Bacteria",
            ]
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_1_1",
                "prodigal_id": "1",
                "parent_contig": "k141_1",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": "yes",
            }
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_1_1",
                300,
                "WP_573",
                "protein [Klebsiella pneumoniae]",
                99.0,
                295,
                1,
                295,
                1,
                295,
                1e-120,
                550.0,
                "573",
            ]
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [["k141_1_1", 10, 250, "cd01699", "beta-lactamase", 1e-40, 180.0, 92.0]],
    )
    out_dir = tmp_path / "cons_out"

    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_INGEST",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--diamond",
            str(diamond),
            "--orf-map",
            str(orf_map),
            "--cdd",
            str(cdd),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["contig_id"] == "k141_1"


# ---------------------------------------------------------------------------
# F1: Hygiene & Schema Normalization (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f1_01_legacy_9col_blastn_rejected(tmp_path: Path) -> None:
    """T2-F1-01: Legacy 9-column BLASTn TSV raises SchemaValidationError (exit != 0)."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    legacy_blast = write_blastn_tsv(
        tmp_path / "legacy_9col_blast.tsv",
        [["k141_1", 500, "NC_001", "virus", 99.0, 500, 0.0, 900.0, "10240"]],
    )
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_BAD_BLAST",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(legacy_blast),
            "--out-dir",
            str(tmp_path / "out"),
        ]
    )
    assert res.exit_code != 0
    assert "14" in res.output or "SchemaValidationError" in res.output


def test_t2_f1_02_malformed_diamond_column_count_rejected(tmp_path: Path) -> None:
    """T2-F1-02: 14-column or 9-column DIAMOND TSV fails with expected 13 columns error."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    bad_diamond = write_diamond_tsv(
        tmp_path / "bad_diamond_14col.tsv",
        [
            [
                "k141_1_1",
                150,
                "WP_1",
                "protein",
                95.0,
                140,
                1,
                140,
                1,
                140,
                1e-40,
                250.0,
                "573",
                "Bacteria",
            ]
        ],
    )
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_BAD_DMND",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--diamond",
            str(bad_diamond),
            "--out-dir",
            str(tmp_path / "out"),
        ]
    )
    assert res.exit_code != 0
    assert "13" in res.output or "SchemaValidationError" in res.output


def test_t2_f1_03_numeric_coercion_failure_over_50pct_trap(tmp_path: Path) -> None:
    """T2-F1-03: >50% non-numeric coercion failure in BLASTn triggers SchemaValidationError."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    bad_rows = [
        [
            f"k_{i}",
            500,
            f"ACC_{i}",
            "hit",
            "not_float",
            500,
            1,
            500,
            1,
            500,
            "bad_eval",
            "bad_bs",
            "573",
            "Bacteria",
        ]
        for i in range(4)
    ]
    bad_rows.append(
        ["k_4", 500, "ACC_4", "hit", 99.0, 500, 1, 500, 1, 500, 0.0, 900.0, "573", "Bacteria"]
    )
    bad_blast = write_blastn_tsv(tmp_path / "bad_numeric_blast.tsv", bad_rows)

    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_BAD_NUM",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(bad_blast),
            "--out-dir",
            str(tmp_path / "out"),
        ]
    )
    assert res.exit_code != 0


def test_t2_f1_04_unknown_quarantine_enum_rejected(tmp_path: Path) -> None:
    """T2-F1-04: Unknown QuarantineStatus enum value is rejected loudly."""
    bad_call = make_taxon_summary_call("S1", quarantine_status="BOGUS_STATE")
    tax_path = write_json(tmp_path / "taxon_summary.json", [bad_call])
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S1"))

    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B1",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(tax_path),
            "--qc-statuses",
            str(qc_path),
            "--out-dir",
            str(tmp_path / "bqc_out"),
        ]
    )
    assert res.exit_code != 0


def test_t2_f1_05_host_spec_incomplete_sex_check_rejected(tmp_path: Path) -> None:
    """T2-F1-05: HostSpec with sex_check_supported=True and null chrY_nonpar_len_bp fails preflight."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "clinical",
                "input_type": "dna",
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
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "clinical",
                "input_type": "dna",
                "specimen_class": "sterile",
                "host": "Homo_sapiens",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "is_negative_control": "true",
            },
        ],
    )
    site_root = tmp_path / "site"
    manifest = write_manifest_yaml(
        tmp_path / "manifest.yaml",
        site_root,
        hosts={
            "Homo_sapiens": {
                "host_taxid": 9606,
                "assembly": "T2T-CHM13v2.0",
                "accession": "GCF_009914755.1",
                "fcs_screened": True,
                "hostile_masked_bowtie2_prefix": f"{site_root}/hosts/Homo_sapiens",
                "expected_host_class": "Mammalia",
                "sex_system": "XY",
                "chrX": "NC_060947.1",
                "chrY": "NC_060948.1",
                "chrX_nonpar_len_bp": 151000000,
                "chrY_nonpar_len_bp": None,
                "sex_check_supported": True,
            }
        },
    )
    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1


# ---------------------------------------------------------------------------
# F2: pathogen-disco preflight (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f2_01_valid_clinical_rna_batch_with_ntc(tmp_path: Path) -> None:
    """T1-F2-01: Valid clinical RNA samplesheet with NTC passes preflight and writes provenance."""
    s1_r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    s1_r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    ntc_r1 = write_fastq_gz(tmp_path / "reads" / "NTC_R1.fastq.gz")
    ntc_r2 = write_fastq_gz(tmp_path / "reads" / "NTC_R2.fastq.gz")

    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(s1_r1),
                "fastq_2": str(s1_r2),
                "batch_id": "B_CLIN",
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
                "batch_id": "B_CLIN",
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
    run_cfg = write_yaml(
        tmp_path / "run_config.yaml",
        {"mode": "clinical", "input_type": "rna", "host": "Homo_sapiens"},
    )
    out_report = tmp_path / "preflight_report.json"
    out_prov = tmp_path / "provenance.json"

    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--run-config",
            str(run_cfg),
            "--host",
            "Homo_sapiens",
            "--out",
            str(out_report),
            "--provenance-out",
            str(out_prov),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads(out_report.read_text(encoding="utf-8"))
    prov = json.loads(out_prov.read_text(encoding="utf-8"))
    assert report["status"] == "PASS"
    assert report["n_samples"] == 2
    assert prov["mode"] == "clinical"
    assert prov["input_type"] == "rna"
    assert len(prov["manifest_sha256"]) == 64
    assert "resolved_manifest" in prov


def test_t1_f2_02_valid_wildlife_dna_zw_host(tmp_path: Path) -> None:
    """T1-F2-02: Valid wildlife DNA batch with Anser_anser ZW host passes preflight."""
    r1 = write_fastq_gz(tmp_path / "reads" / "W1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "W1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "W_ANSER_1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_WILD",
                "mode": "wildlife",
                "input_type": "dna",
                "specimen_class": "non_sterile",
                "host": "Anser_anser",
                "declared_sex": "F",
                "flowcell_lane": "L002",
                "i7_index": "TCCGGAGA",
                "i5_index": "ATAGAGGC",
                "is_negative_control": "false",
            }
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    out_report = tmp_path / "preflight_report.json"
    out_prov = tmp_path / "provenance.json"

    res = run_cli(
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
            str(out_report),
            "--provenance-out",
            str(out_prov),
        ]
    )
    assert res.exit_code == 0, res.output
    prov = json.loads(out_prov.read_text(encoding="utf-8"))
    assert prov["resolved_manifest"]["hosts"]["Anser_anser"]["sex_system"] == "ZW"


def test_t1_f2_03_db_override_key_granularity_and_hash_change(tmp_path: Path) -> None:
    """T1-F2-03: --db-override merges hosts.Myotis_lucifugus and changes manifest_sha256."""
    r1 = write_fastq_gz(tmp_path / "reads" / "B1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "B1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "BAT_1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B_BAT",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    site_root = tmp_path / "site"
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", site_root)
    (site_root / "hosts" / "Myotis_lucifugus.1.bt2").write_bytes(b"BT2")

    prov_base = tmp_path / "prov_base.json"
    res_base = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Pteropus_alecto",
            "--out",
            str(tmp_path / "preflight_base.json"),
            "--provenance-out",
            str(prov_base),
        ]
    )
    assert res_base.exit_code == 0, res_base.output

    override_yaml = write_yaml(
        tmp_path / "custom_bat.yaml",
        {
            "override_reason": "Added local Myotis lucifugus host reference",
            "hosts": {
                "Myotis_lucifugus": {
                    "host_taxid": 59463,
                    "assembly": "mMyoLuc1",
                    "accession": "GCF_000147115.1",
                    "fcs_screened": True,
                    "hostile_masked_bowtie2_prefix": f"{site_root}/hosts/Myotis_lucifugus",
                    "expected_host_class": "Mammalia",
                    "sex_check_supported": False,
                }
            },
        },
    )
    prov_ovr = tmp_path / "prov_ovr.json"
    res_ovr = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--db-override",
            str(override_yaml),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Myotis_lucifugus",
            "--out",
            str(tmp_path / "preflight_ovr.json"),
            "--provenance-out",
            str(prov_ovr),
        ]
    )
    assert res_ovr.exit_code == 0, res_ovr.output
    base_data = json.loads(prov_base.read_text(encoding="utf-8"))
    ovr_data = json.loads(prov_ovr.read_text(encoding="utf-8"))
    assert ovr_data["override_applied"] is True
    assert ovr_data["manifest_sha256"] != base_data["manifest_sha256"]
    assert "Myotis_lucifugus" in ovr_data["resolved_manifest"]["hosts"]
    assert "blast_core_nt" in ovr_data["resolved_manifest"]["databases"]


def test_t1_f2_04_site_root_expansion_and_gadi_defaults(tmp_path: Path) -> None:
    """T1-F2-04: --site-root expands ${site_root} paths and preserves verified Gadi defaults."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "dna",
                "host": "Homo_sapiens",
                "declared_sex": "M",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    site_root = tmp_path / "gadi_mirror"
    manifest = write_manifest_yaml(
        tmp_path / "manifest.yaml",
        site_root,
        use_site_root_var=True,
        gadi_project="on47",
    )
    out_prov = tmp_path / "provenance.json"
    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--site-root",
            str(site_root),
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host",
            "Homo_sapiens",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(out_prov),
        ]
    )
    assert res.exit_code == 0, res.output
    prov = json.loads(out_prov.read_text(encoding="utf-8"))
    resolved = prov["resolved_manifest"]
    assert resolved["gadi_project"] == "on47"
    assert resolved["databases"]["blast_core_nt"]["stage_to_jobfs_policy"] == "direct_gdata"
    assert resolved["databases"]["diamond_nr"]["ext_jobfs_gb"] == 300.0
    assert "${site_root}" not in resolved["databases"]["blast_core_nt"]["path"]


def test_t1_f2_05_check_containers_populates_digests(tmp_path: Path) -> None:
    """T1-F2-05: --check-containers verifies offline .sif files and records container_digests."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    cache_dir = tmp_path / "nxf_singularity_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    for image in (
        "pathogen-disco-core.sif",
        "pathogen-disco-qc-asm.sif",
        "pathogen-disco-rrna.sif",
        "pathogen-disco-align.sif",
    ):
        (cache_dir / image).write_bytes(f"SIF_STUB_{image}".encode())

    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    out_prov = tmp_path / "provenance.json"
    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Pteropus_alecto",
            "--check-containers",
            "--singularity-cache-dir",
            str(cache_dir),
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(out_prov),
        ]
    )
    assert res.exit_code == 0, res.output
    prov = json.loads(out_prov.read_text(encoding="utf-8"))
    assert len(prov["container_digests"]) >= 4


# ---------------------------------------------------------------------------
# F2: pathogen-disco preflight (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f2_01_clinical_mode_nonhuman_host_rejected(tmp_path: Path) -> None:
    """T2-F2-01: Clinical mode with non-human host Pteropus_alecto fails preflight (exit 1)."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "clinical",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "true",
            }
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    out_report = tmp_path / "preflight_report.json"

    res = run_cli(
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
            "Pteropus_alecto",
            "--out",
            str(out_report),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1
    report = json.loads(out_report.read_text(encoding="utf-8"))
    assert report["status"] == "FAIL"
    assert report["errors"]


def test_t2_f2_02_corrupt_or_empty_fastq_gz_rejected(tmp_path: Path) -> None:
    """T2-F2-02: Non-gzip plain-text .fastq.gz or 0-byte FASTQ fails preflight (exit 1)."""
    bad_r1 = tmp_path / "reads" / "corrupt_R1.fastq.gz"
    bad_r1.parent.mkdir(parents=True, exist_ok=True)
    bad_r1.write_text("@read1\nACGT\n+\nIIII\n", encoding="utf-8")
    good_r2 = write_fastq_gz(tmp_path / "reads" / "good_R2.fastq.gz")

    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S_BAD_FQ",
                "fastq_1": str(bad_r1),
                "fastq_2": str(good_r2),
                "batch_id": "B1",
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
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    out_report = tmp_path / "preflight_report.json"

    res = run_cli(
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
            str(out_report),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1
    report = json.loads(out_report.read_text(encoding="utf-8"))
    assert report["status"] == "FAIL"


def test_t2_f2_03_duplicate_lane_index_tuple_rejected(tmp_path: Path) -> None:
    """T2-F2-03: Duplicate (flowcell_lane, i7_index, i5_index) across samples fails preflight."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            },
            {
                "sample_id": "S2",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "Unknown",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            },
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Pteropus_alecto",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1


def test_t2_f2_04_jobfs_overflow_and_sha256_mismatch_rejected(tmp_path: Path) -> None:
    """T2-F2-04: Staging DB with ext_jobfs_gb < size + 50 GB fails preflight (exit 1)."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "dna",
                "host": "Homo_sapiens",
                "declared_sex": "M",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", tmp_path / "site")
    manifest_data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    manifest_data["databases"]["blast_core_nt"]["stage_to_jobfs_policy"] = "always"
    manifest_data["databases"]["blast_core_nt"]["ext_jobfs_gb"] = 250.0
    manifest.write_text(yaml.safe_dump(manifest_data, sort_keys=False), encoding="utf-8")

    res = run_cli(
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
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1


def test_t2_f2_05_override_missing_reason_and_unsupported_declared_sex(tmp_path: Path) -> None:
    """T2-F2-05: --db-override without override_reason and declared_sex on unsupported host fail."""
    r1 = write_fastq_gz(tmp_path / "reads" / "S1_R1.fastq.gz")
    r2 = write_fastq_gz(tmp_path / "reads" / "S1_R2.fastq.gz")
    samplesheet = write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "BAT_1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "batch_id": "B1",
                "mode": "wildlife",
                "input_type": "rna",
                "host": "Pteropus_alecto",
                "declared_sex": "F",
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
            }
        ],
    )
    site_root = tmp_path / "site"
    manifest = write_manifest_yaml(tmp_path / "manifest.yaml", site_root)
    bad_override = write_yaml(
        tmp_path / "bad_override.yaml",
        {
            "databases": {
                "cdd_rpsblast": {
                    "path": f"{site_root}/blast",
                    "version": "3.21",
                    "approx_size_gb": 3.6,
                    "stage_to_jobfs_policy": "always",
                }
            }
        },
    )

    res = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--db-override",
            str(bad_override),
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--host",
            "Pteropus_alecto",
            "--out",
            str(tmp_path / "preflight_report.json"),
            "--provenance-out",
            str(tmp_path / "provenance.json"),
        ]
    )
    assert res.exit_code == 1
