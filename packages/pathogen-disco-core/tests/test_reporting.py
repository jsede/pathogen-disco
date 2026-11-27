"""Unit tests for pathogen-disco reporting exporter (`reporting/exporter.py`)."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

import polars as pl
import pytest
from typer.testing import CliRunner

from pathogen_disco.cli import app
from pathogen_disco.reporting import run_report
from pathogen_disco.schemas.config import InputType, RunMode, SampleContext, SpecimenClass
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    TaxIDResolutionStatus,
    TaxonSummaryCall,
)


def _make_call(
    sample_id: str = "S1",
    *,
    taxid: int | None = 573,
    unresolved_taxid_key: str | None = None,
    taxid_resolution_status: TaxIDResolutionStatus = TaxIDResolutionStatus.ACTIVE,
    scientific_name: str = "Klebsiella pneumoniae",
    rank: str = "species",
    kingdom_group: KingdomGroup = KingdomGroup.BACTERIA,
    confidence_tier: ConfidenceTier = ConfidenceTier.HIGH_CONFIDENCE,
    quarantine_status: QuarantineStatus = QuarantineStatus.CLEAN,
    evidence_basis: EvidenceBasis = EvidenceBasis.CONTIG_MULTI_MODALITY,
    assembly_status: str = "assembled",
    n_contigs: int = 1,
    total_assembled_bp: int = 2200,
    max_contig_len_bp: int = 2200,
    unassembled_verified_reads: int = 0,
    total_reads_attributed: int = 250,
    rpm_total_reads: float = 250.0,
    tpm_nonhost_sum: float | None = 120.0,
    clinical_context_flag: str | None = None,
    donor_sample_id: str | None = None,
    is_tier1_alert: bool = False,
    hallmark_domains: list[str] | None = None,
    amr_genes: list[str] | None = None,
    warnings: list[str] | None = None,
) -> TaxonSummaryCall:
    return TaxonSummaryCall(
        sample_id=sample_id,
        taxid=taxid,
        unresolved_taxid_key=unresolved_taxid_key,
        taxid_resolution_status=taxid_resolution_status,
        scientific_name=scientific_name,
        rank=rank,
        kingdom_group=kingdom_group,
        confidence_tier=confidence_tier,
        quarantine_status=quarantine_status,
        evidence_basis=evidence_basis,
        assembly_status=assembly_status,
        n_contigs=n_contigs,
        total_assembled_bp=total_assembled_bp,
        max_contig_len_bp=max_contig_len_bp,
        unassembled_verified_reads=unassembled_verified_reads,
        total_reads_attributed=total_reads_attributed,
        rpm_total_reads=rpm_total_reads,
        tpm_nonhost_sum=tpm_nonhost_sum,
        clinical_context_flag=clinical_context_flag,
        donor_sample_id=donor_sample_id,
        is_tier1_alert=is_tier1_alert,
        hallmark_domains=hallmark_domains or [],
        amr_genes=amr_genes or [],
        warnings=warnings or [],
    )


def _write_json(path: Path, payload: Any) -> Path:
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def test_light_mode_arial_html_and_no_dark_media(tmp_path: Path) -> None:
    """Generated HTML5 uses light-mode Arial CSS with zero dark-mode media overrides."""
    tax_path = _write_json(
        tmp_path / "taxon.json",
        [_make_call("S_LIGHT").model_dump(mode="json")],
    )
    qc_path = _write_json(
        tmp_path / "qc.json",
        QCStatus(sample_id="S_LIGHT", can_certify_negative=True).model_dump(mode="json"),
    )
    out_dir = tmp_path / "out"
    artifacts = run_report(
        taxon_summary_paths=[tax_path],
        qc_status_paths=[qc_path],
        out_dir=out_dir,
    )
    html_text = artifacts["sample_report_html"].read_text(encoding="utf-8")
    lower = html_text.lower()
    assert "<!doctype html>" in lower
    assert "@media" not in lower or "prefers-color-scheme: dark" not in lower
    assert re.search(
        r"body\s*\{[^}]*font-family:\s*arial\b", html_text, flags=re.IGNORECASE | re.DOTALL
    )
    assert re.search(
        r"body\s*\{[^}]*background-color:\s*#ffffff\b", html_text, flags=re.IGNORECASE | re.DOTALL
    )
    assert re.search(
        r"body\s*\{[^}]*color:\s*#111827\b", html_text, flags=re.IGNORECASE | re.DOTALL
    )
    assert "<details" in lower


def test_negative_result_invalidity_banner_presence_and_absence(tmp_path: Path) -> None:
    """Negative-Result Invalidity Banner appears iff can_certify_negative is False."""
    banned_tokens = (
        "negative-result invalidity",
        "negative result invalid",
        "cannot certify negative",
        "can_certify_negative",
        "invalidity-banner",
    )

    qc_valid = _write_json(
        tmp_path / "qc_ok.json",
        QCStatus(sample_id="S_OK", can_certify_negative=True).model_dump(mode="json"),
    )
    tax_empty = _write_json(tmp_path / "tax_ok.json", [])
    out_ok = run_report(
        taxon_summary_paths=[tax_empty],
        qc_status_paths=[qc_valid],
        out_dir=tmp_path / "out_ok",
    )
    html_ok = out_ok["sample_report_html"].read_text(encoding="utf-8").lower()
    for token in banned_tokens:
        assert token not in html_ok

    qc_bad = _write_json(
        tmp_path / "qc_bad.json",
        QCStatus(
            sample_id="S_BAD",
            ribo_depletion_status="FAIL",
            can_certify_negative=False,
            qc_flags=["RIBO_DEPLETION_FAILURE", "BATCH_CONTROLS_INCOMPLETE"],
        ).model_dump(mode="json"),
    )
    out_bad = run_report(
        taxon_summary_paths=[tax_empty],
        qc_status_paths=[qc_bad],
        out_dir=tmp_path / "out_bad",
    )
    html_bad = out_bad["sample_report_html"].read_text(encoding="utf-8")
    assert "negative-result invalidity" in html_bad.lower()
    assert "RIBO_DEPLETION_FAILURE" in html_bad
    assert "BATCH_CONTROLS_INCOMPLETE" in html_bad


def test_fm_e4_zero_top10_truncation_across_kingdoms(tmp_path: Path) -> None:
    """25+ high-TPM background/kitome calls never truncate rank-26+ Fungi/Parasite/Virus/Bacteria."""
    calls: list[dict[str, Any]] = [
        _make_call(
            "S_E4",
            taxid=9606 + i,
            scientific_name=f"Background_Euk_{i}",
            kingdom_group=KingdomGroup.HOST_METAZOA if i == 0 else KingdomGroup.OTHER_EUK,
            confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            quarantine_status=QuarantineStatus.CLEAN
            if i == 0
            else QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
            tpm_nonhost_sum=9000.0 - i,
        ).model_dump(mode="json")
        for i in range(15)
    ]
    calls.extend(
        _make_call(
            "S_E4",
            taxid=50000 + i,
            scientific_name=f"Kitome_Taxon_{i}",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            quarantine_status=QuarantineStatus.LIKELY_KITOME,
            tpm_nonhost_sum=7000.0 - i,
        ).model_dump(mode="json")
        for i in range(15)
    )
    calls.extend(
        [
            _make_call(
                "S_E4",
                taxid=5207,
                scientific_name="Cryptococcus neoformans",
                kingdom_group=KingdomGroup.FUNGI,
                tpm_nonhost_sum=5.0,
            ).model_dump(mode="json"),
            _make_call(
                "S_E4",
                taxid=5833,
                scientific_name="Plasmodium falciparum",
                kingdom_group=KingdomGroup.EUK_PARASITE,
                tpm_nonhost_sum=4.0,
            ).model_dump(mode="json"),
            _make_call(
                "S_E4",
                taxid=11072,
                scientific_name="Japanese encephalitis virus",
                kingdom_group=KingdomGroup.VIRUSES,
                tpm_nonhost_sum=3.0,
            ).model_dump(mode="json"),
            _make_call(
                "S_E4",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                kingdom_group=KingdomGroup.BACTERIA,
                tpm_nonhost_sum=2.0,
            ).model_dump(mode="json"),
        ]
    )

    tax_path = _write_json(tmp_path / "tax.json", calls)
    artifacts = run_report(taxon_summary_paths=[tax_path], out_dir=tmp_path / "out_e4")

    with artifacts["organism_summary_tsv"].open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 34
    taxids = {r["taxid"] for r in rows}
    assert {"5207", "5833", "11072", "1313"}.issubset(taxids)

    html_text = artifacts["sample_report_html"].read_text(encoding="utf-8")
    for expected in (
        "Cryptococcus neoformans",
        "Plasmodium falciparum",
        "Japanese encephalitis virus",
        "Streptococcus pneumoniae",
    ):
        assert expected in html_text


def test_tier1_alert_commensal_and_quarantine_drawer_segregation(tmp_path: Path) -> None:
    """HTML segregates Tier-1 alerts, actionable pathogens, commensals, and quarantined drawer."""
    calls = [
        _make_call(
            "S_SEG",
            taxid=11072,
            scientific_name="Japanese encephalitis virus",
            kingdom_group=KingdomGroup.VIRUSES,
        ).model_dump(mode="json"),
        _make_call(
            "S_SEG",
            taxid=928303,
            scientific_name="Hendra henipavirus",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            n_contigs=0,
            total_reads_attributed=2,
            is_tier1_alert=True,
        ).model_dump(mode="json"),
        _make_call(
            "S_SEG",
            taxid=1313,
            scientific_name="Streptococcus oralis",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            clinical_context_flag="COMMENSAL_FLORA",
        ).model_dump(mode="json"),
        _make_call(
            "S_SEG",
            taxid=329,
            scientific_name="Ralstonia pickettii",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT,
            donor_sample_id="Donor_A",
        ).model_dump(mode="json"),
    ]
    tax_path = _write_json(tmp_path / "tax.json", calls)
    artifacts = run_report(taxon_summary_paths=[tax_path], out_dir=tmp_path / "out_seg")

    rep_json = json.loads(artifacts["sample_report_json"].read_text(encoding="utf-8"))
    assert len(rep_json["calls"]) == 3
    assert len(rep_json["quarantined_calls"]) == 1
    assert rep_json["quarantined_calls"][0]["taxid"] == 329

    html_text = artifacts["sample_report_html"].read_text(encoding="utf-8")
    details_idx = html_text.find("<details")
    assert details_idx != -1
    assert "Tier-1 High-Consequence Alert Review" in html_text[:details_idx]
    assert "Hendra henipavirus" in html_text[:details_idx]
    assert "Japanese encephalitis virus" in html_text[:details_idx]
    assert "Streptococcus oralis" in html_text[:details_idx]
    assert "Ralstonia pickettii" in html_text[details_idx:]
    assert "Donor_A" in html_text[details_idx:]


def test_duplicate_taxon_aggregation_and_null_taxid_handling(tmp_path: Path) -> None:
    """Duplicate taxid or unresolved_taxid_key calls aggregate metrics deterministically."""
    c1 = _make_call(
        "S_AGG",
        taxid=573,
        n_contigs=1,
        total_assembled_bp=1000,
        max_contig_len_bp=1000,
        total_reads_attributed=100,
        rpm_total_reads=50.0,
        tpm_nonhost_sum=20.0,
        hallmark_domains=["pfam1"],
        warnings=["w1"],
    )
    c2 = _make_call(
        "S_AGG",
        taxid=573,
        n_contigs=2,
        total_assembled_bp=2500,
        max_contig_len_bp=1600,
        total_reads_attributed=200,
        rpm_total_reads=100.0,
        tpm_nonhost_sum=30.0,
        hallmark_domains=["pfam2"],
        warnings=["w2"],
    )
    c_del = _make_call(
        "S_AGG",
        taxid=None,
        unresolved_taxid_key="DELETED:888888",
        taxid_resolution_status=TaxIDResolutionStatus.DELETED,
        scientific_name="Deleted TaxID 888888",
        kingdom_group=KingdomGroup.UNCLASSIFIED,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
    )
    tax_path = _write_json(
        tmp_path / "tax.json",
        [c1.model_dump(mode="json"), c2.model_dump(mode="json"), c_del.model_dump(mode="json")],
    )
    artifacts = run_report(taxon_summary_paths=[tax_path], out_dir=tmp_path / "out_agg")

    rep_json = json.loads(artifacts["sample_report_json"].read_text(encoding="utf-8"))
    by_name = {c["scientific_name"]: c for c in rep_json["calls"]}
    assert by_name["Klebsiella pneumoniae"]["n_contigs"] == 3
    assert by_name["Klebsiella pneumoniae"]["total_assembled_bp"] == 3500
    assert by_name["Klebsiella pneumoniae"]["max_contig_len_bp"] == 1600
    assert by_name["Klebsiella pneumoniae"]["total_reads_attributed"] == 300
    assert by_name["Klebsiella pneumoniae"]["hallmark_domains"] == ["pfam1", "pfam2"]
    assert by_name["Deleted TaxID 888888"]["taxid"] is None
    assert by_name["Deleted TaxID 888888"]["unresolved_taxid_key"] == "DELETED:888888"


def test_parquet_and_tsv_contig_calls_plus_empty_completed_no_contigs(tmp_path: Path) -> None:
    """Supports Parquet taxon summaries, contig_calls.tsv, and COMPLETED_NO_CONTIGS empty input."""
    contig = ContigDecisionRecord(
        sample_id="S_PARQ",
        contig_id="k141_1",
        contig_len_bp=1500,
        mapped_reads=120,
        rpm_total_reads=60.0,
        tpm_nonhost=45.0,
        final_taxid=573,
        final_name="Klebsiella pneumoniae",
        final_rank="species",
        final_kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        support_fraction=0.98,
        warnings=["test_flag"],
    )
    contig_tsv = tmp_path / "contig_calls.tsv"
    cols = [
        "sample_id",
        "contig_id",
        "contig_len_bp",
        "mapped_reads",
        "rpm_total_reads",
        "tpm_nonhost",
        "final_taxid",
        "final_name",
        "final_rank",
        "final_kingdom_group",
        "confidence_tier",
        "quarantine_status",
        "evidence_basis",
        "support_fraction",
        "warnings",
    ]
    with contig_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerow(
            {
                "sample_id": contig.sample_id,
                "contig_id": contig.contig_id,
                "contig_len_bp": contig.contig_len_bp,
                "mapped_reads": contig.mapped_reads,
                "rpm_total_reads": contig.rpm_total_reads,
                "tpm_nonhost": contig.tpm_nonhost,
                "final_taxid": contig.final_taxid,
                "final_name": contig.final_name,
                "final_rank": contig.final_rank,
                "final_kingdom_group": contig.final_kingdom_group.value,
                "confidence_tier": contig.confidence_tier.value,
                "quarantine_status": contig.quarantine_status.value,
                "evidence_basis": contig.evidence_basis.value,
                "support_fraction": contig.support_fraction,
                "warnings": "test_flag",
            }
        )

    tax_parq = tmp_path / "taxon.parquet"
    pl.DataFrame(
        [
            {
                "sample_id": "S_PARQ",
                "taxid": 573,
                "scientific_name": "Klebsiella pneumoniae",
                "rank": "species",
                "kingdom_group": "bacteria",
                "confidence_tier": "high_confidence",
                "quarantine_status": "CLEAN",
                "evidence_basis": "contig_multi_modality",
                "n_contigs": 1,
                "total_assembled_bp": 1500,
                "max_contig_len_bp": 1500,
                "total_reads_attributed": 120,
                "rpm_total_reads": 60.0,
                "tpm_nonhost_sum": 45.0,
                "hallmark_domains": "pfamA;pfamB",
                "warnings": "test_flag",
            }
        ]
    ).write_parquet(tax_parq)

    artifacts = run_report(
        taxon_summary_paths=[tax_parq],
        contig_decision_paths=[contig_tsv],
        out_dir=tmp_path / "out_parq",
    )
    rep_json = json.loads(artifacts["sample_report_json"].read_text(encoding="utf-8"))
    assert rep_json["n_contigs"] == 1
    assert len(rep_json["contig_decisions"]) == 1
    assert rep_json["calls"][0]["hallmark_domains"] == ["pfamA", "pfamB"]

    empty_wrap = _write_json(
        tmp_path / "empty.json",
        {"sample_id": "S_EMPTY", "status": "COMPLETED_NO_CONTIGS", "n_contigs": 0, "calls": []},
    )
    empty_artifacts = run_report(
        taxon_summary_paths=[empty_wrap],
        out_dir=tmp_path / "out_empty",
    )
    empty_json = json.loads(empty_artifacts["sample_report_json"].read_text(encoding="utf-8"))
    assert empty_json["status"] == "COMPLETED_NO_CONTIGS"
    assert empty_json["n_contigs"] == 0
    with empty_artifacts["organism_summary_tsv"].open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []
    assert "No pathogens detected" in empty_artifacts["sample_report_html"].read_text(
        encoding="utf-8"
    )


def test_xss_escaping_multisample_cohort_and_fail_loud(tmp_path: Path) -> None:
    """Escapes HTML special chars, writes multi-sample cohort outputs, and fails loud on bad input."""
    t1 = _write_json(
        tmp_path / "S1.json",
        [
            _make_call(
                "S1",
                taxid=573,
                scientific_name="Klebsiella <script>alert(1)</script> & Co.",
                warnings=["<img src=x onerror=alert(2)>"],
            ).model_dump(mode="json")
        ],
    )
    t2 = _write_json(tmp_path / "S2.json", [])
    c1 = _write_json(
        tmp_path / "c1.json",
        SampleContext(
            sample_id="S1",
            batch_id="B1",
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            specimen_class=SpecimenClass.STERILE,
            raw_read_pairs=1000,
            nonhost_read_pairs=500,
        ).model_dump(mode="json"),
    )
    c2 = _write_json(
        tmp_path / "c2.json",
        SampleContext(
            sample_id="S2",
            batch_id="B1",
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            specimen_class=SpecimenClass.STERILE,
            is_negative_control=True,
            raw_read_pairs=1000,
            nonhost_read_pairs=100,
        ).model_dump(mode="json"),
    )
    prov_path = _write_json(
        tmp_path / "prov.json",
        ProvenanceBundle(
            manifest_sha256="c" * 64,
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            created_utc="2026-11-27T00:00:00Z",
        ).model_dump(mode="json"),
    )
    artifacts = run_report(
        taxon_summary_paths=[t1, t2],
        sample_context_paths=[c1, c2],
        provenance_path=prov_path,
        out_dir=tmp_path / "out_cohort",
    )
    html_s1 = artifacts["S1_html"].read_text(encoding="utf-8")
    assert "<script>alert(1)</script>" not in html_s1
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in html_s1
    assert "&lt;img src=x onerror=alert(2)&gt;" in html_s1

    with artifacts["cohort_summary_tsv"].open("r", encoding="utf-8") as fh:
        cohort_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["sample_id"] for r in cohort_rows} == {"S1", "S2"}

    with pytest.raises(FileNotFoundError):
        run_report(taxon_summary_paths=[tmp_path / "missing.json"], out_dir=tmp_path / "out_err")

    bad_json = tmp_path / "bad.json"
    bad_json.write_text("{bad", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        run_report(taxon_summary_paths=[bad_json], out_dir=tmp_path / "out_err2")


def test_report_cli_integration(tmp_path: Path) -> None:
    """CLI `pathogen-disco report` runs end-to-end via Typer CliRunner."""
    tax_path = _write_json(
        tmp_path / "tax.json",
        [_make_call("S_CLI").model_dump(mode="json")],
    )
    out_dir = tmp_path / "cli_out"
    runner = CliRunner()
    res = runner.invoke(
        app,
        ["report", "--taxon-summaries", str(tax_path), "--out-dir", str(out_dir)],
    )
    assert res.exit_code == 0, res.output
    assert (out_dir / "S_CLI.sample_report.html").is_file()
    assert (out_dir / "S_CLI.sample_report.json").is_file()
    assert (out_dir / "organism_summary.tsv").is_file()
    assert (out_dir / "cohort_summary.tsv").is_file()
    assert (out_dir / "provenance.json").is_file()


def test_mixed_clean_and_quarantined_never_merge_and_deterministic_quarantine(
    tmp_path: Path,
) -> None:
    """CLEAN and QUARANTINED calls for the same (sample_id, taxid) stay separate; quarantined merges deterministically."""
    clean_call = _make_call(
        "S_MIXQ",
        taxid=573,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        total_reads_attributed=5,
        tpm_nonhost_sum=1.0,
        donor_sample_id=None,
    )
    kit_call = _make_call(
        "S_MIXQ",
        taxid=573,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.LIKELY_KITOME,
        total_reads_attributed=500,
        tpm_nonhost_sum=100.0,
        donor_sample_id="NTC_1",
    ).model_copy(update={"batch_ntc_ratio": 0.95})

    q_low = _make_call(
        "S_MIXQ",
        taxid=329,
        scientific_name="Ralstonia pickettii",
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.POSSIBLE_KITOME,
        total_reads_attributed=5,
        tpm_nonhost_sum=2.0,
    )
    q_high = _make_call(
        "S_MIXQ",
        taxid=329,
        scientific_name="Ralstonia pickettii",
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.LIKELY_KITOME,
        total_reads_attributed=500,
        tpm_nonhost_sum=50.0,
    )

    tax_path = _write_json(
        tmp_path / "tax.json",
        [
            clean_call.model_dump(mode="json"),
            kit_call.model_dump(mode="json"),
            q_low.model_dump(mode="json"),
            q_high.model_dump(mode="json"),
        ],
    )
    artifacts = run_report(taxon_summary_paths=[tax_path], out_dir=tmp_path / "out_mixq")
    rep = json.loads(artifacts["sample_report_json"].read_text(encoding="utf-8"))

    assert len(rep["calls"]) == 1
    assert rep["calls"][0]["taxid"] == 573
    assert rep["calls"][0]["total_reads_attributed"] == 5
    assert rep["calls"][0]["donor_sample_id"] is None
    assert rep["calls"][0]["batch_ntc_ratio"] is None

    q_by_tax = {c["taxid"]: c for c in rep["quarantined_calls"]}
    assert q_by_tax[573]["quarantine_status"] == "LIKELY_KITOME"
    assert q_by_tax[573]["total_reads_attributed"] == 500
    assert q_by_tax[573]["donor_sample_id"] == "NTC_1"
    assert q_by_tax[329]["confidence_tier"] == "high_confidence"
    assert q_by_tax[329]["quarantine_status"] == "LIKELY_KITOME"


def test_tsv_na_booleans_ints_path_traversal_and_nan_json_safety(tmp_path: Path) -> None:
    """Normalizes NA bools/ints in taxon TSV, blocks path traversal in sample_id, and strips NaN from JSON."""
    taxon_tsv = tmp_path / "taxon_na.tsv"
    cols = [
        "sample_id",
        "taxid",
        "scientific_name",
        "rank",
        "kingdom_group",
        "confidence_tier",
        "quarantine_status",
        "evidence_basis",
        "n_contigs",
        "total_assembled_bp",
        "max_contig_len_bp",
        "unassembled_verified_reads",
        "total_reads_attributed",
        "rpm_total_reads",
        "n_distinct_orfs",
        "is_tier1_alert",
        "is_univec_vector_artifact",
        "is_spikein_artifact",
        "is_split_daughter",
    ]
    with taxon_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerow(
            {
                "sample_id": "../escaped_sample",
                "taxid": "573",
                "scientific_name": "Klebsiella pneumoniae",
                "rank": "species",
                "kingdom_group": "bacteria",
                "confidence_tier": "high_confidence",
                "quarantine_status": "NA",
                "evidence_basis": "contig_multi_modality",
                "n_contigs": "NA",
                "total_assembled_bp": "",
                "max_contig_len_bp": "NA",
                "unassembled_verified_reads": "NA",
                "total_reads_attributed": "NA",
                "rpm_total_reads": "NA",
                "n_distinct_orfs": "NA",
                "is_tier1_alert": "NA",
                "is_univec_vector_artifact": "",
                "is_spikein_artifact": "false",
                "is_split_daughter": "true",
            }
        )

    nan_parquet = tmp_path / "nan_taxon.parquet"
    pl.DataFrame(
        [
            {
                "sample_id": "../../evil_s2",
                "taxid": 1313,
                "scientific_name": "Streptococcus pneumoniae",
                "rank": "species",
                "kingdom_group": "bacteria",
                "confidence_tier": "high_confidence",
                "quarantine_status": "CLEAN",
                "evidence_basis": "contig_multi_modality",
                "n_contigs": 1,
                "total_assembled_bp": 1000,
                "max_contig_len_bp": 1000,
                "total_reads_attributed": 50,
                "rpm_total_reads": float("inf"),
                "tpm_nonhost_sum": float("nan"),
            }
        ]
    ).write_parquet(nan_parquet)

    parent_dir = tmp_path / "sandbox"
    out_dir = parent_dir / "nested_out"
    artifacts = run_report(
        taxon_summary_paths=[taxon_tsv, nan_parquet],
        out_dir=out_dir,
    )

    assert not (parent_dir / "escaped_sample.sample_report.html").exists()
    assert not (tmp_path / "evil_s2.sample_report.html").exists()
    for key, art_path in artifacts.items():
        assert art_path.resolve().is_relative_to(out_dir.resolve()), (
            f"{key} escaped out_dir: {art_path}"
        )
        assert art_path.is_file()

    def _reject_nonfinite(constant: str) -> Any:
        raise ValueError(f"Non-standard JSON constant: {constant}")

    for sid in ("../escaped_sample", "../../evil_s2"):
        parsed = json.loads(
            artifacts[f"{sid}_json"].read_text(encoding="utf-8"),
            parse_constant=_reject_nonfinite,
        )
        assert parsed["sample_id"] == sid


def test_three_way_sanitized_filename_stem_collision_preserves_all_outputs(tmp_path: Path) -> None:
    """3-way sanitized stem collisions (e.g. '..A_2', 'A', 'A/') produce 3 distinct HTML/JSON files."""
    sample_ids = ["..A_2", "A", "A/"]
    tax_path = _write_json(
        tmp_path / "three_way.json",
        [_make_call(sid, taxid=573).model_dump(mode="json") for sid in sample_ids],
    )
    out_dir = tmp_path / "out_3way"
    artifacts = run_report(taxon_summary_paths=[tax_path], out_dir=out_dir)

    json_paths = [artifacts[f"{sid}_json"] for sid in sample_ids]
    html_paths = [artifacts[f"{sid}_html"] for sid in sample_ids]
    assert len({p.resolve() for p in json_paths}) == 3
    assert len({p.resolve() for p in html_paths}) == 3

    for sid in sample_ids:
        payload = json.loads(artifacts[f"{sid}_json"].read_text(encoding="utf-8"))
        assert payload["sample_id"] == sid
        assert artifacts[f"{sid}_html"].is_file()
