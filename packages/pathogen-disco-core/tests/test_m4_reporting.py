"""Unit and integration tests for M4 offline Sample & Cohort HTML reporting."""

from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import zipfile
from importlib import resources
from pathlib import Path
from typing import Any

import pytest
from tests.e2e.conftest import validate_report_html
from typer.testing import CliRunner

from pathogen_disco.cli import app
from pathogen_disco.reporting.exporter import COHORT_SUMMARY_COLS, run_report
from pathogen_disco.reporting.templates.html_builder import (
    load_template_asset,
    safe_json_dumps,
)
from pathogen_disco.schemas.config import InputType, RunMode, SampleContext, SpecimenClass
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    ContigDecisionRecord,
    ContigDecisionsMode,
    EvidenceBasis,
    KingdomGroup,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    TaxonSummaryCall,
)

_FORBIDDEN_JS_SINKS = (
    "innerHTML",
    "outerHTML",
    "insertAdjacentHTML",
    "document.write",
    "eval(",
    "new Function",
)

_FORBIDDEN_EXTERNAL_TOKENS = (
    "http://",
    "https://",
    "//cdn",
    "@import url",
)

_BANNED_INACTIVE_BANNER_TOKENS = (
    "negative-result invalidity",
    "negative result invalid",
    "cannot certify negative",
    "can_certify_negative",
    "invalidity-banner",
    "wildlife qc sensitivity advisory",
    "wildlife-advisory-banner",
)


def _write_json(path: Path, payload: Any) -> Path:
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def _extract_pd_json(html_text: str, script_id: str) -> dict[str, Any]:
    m = re.search(
        rf'<script id="{re.escape(script_id)}" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m is not None, f"Missing <script id={script_id!r}> in HTML"
    parsed: dict[str, Any] = json.loads(m.group(1))
    return parsed


def test_template_package_resources_and_wheel_packaging(tmp_path: Path) -> None:
    """Templates load via importlib.resources and are packaged in built wheels."""
    pkg_files = resources.files("pathogen_disco.reporting.templates")
    for fname in (
        "__init__.py",
        "sample_report.css",
        "sample_report.js",
        "cohort_report.js",
        "html_builder.py",
    ):
        assert pkg_files.joinpath(fname).is_file(), f"Missing template asset {fname}"

    assert "Arial" in load_template_asset("sample_report.css")
    assert "safeSpreadsheetCell" in load_template_asset("sample_report.js")
    assert "safeSpreadsheetCell" in load_template_asset("cohort_report.js")

    uv_bin = shutil.which("uv")
    if uv_bin is not None:
        pkg_root = Path(__file__).resolve().parents[1]
        wheel_out = tmp_path / "wheel_dist"
        proc = subprocess.run(
            [uv_bin, "build", "--wheel", "--out-dir", str(wheel_out)],
            cwd=str(pkg_root),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"uv build failed:\n{proc.stdout}\n{proc.stderr}"
        wheels = list(wheel_out.glob("*.whl"))
        assert len(wheels) == 1
        with zipfile.ZipFile(wheels[0]) as zf:
            names = set(zf.namelist())
        for expected in (
            "pathogen_disco/reporting/templates/__init__.py",
            "pathogen_disco/reporting/templates/sample_report.css",
            "pathogen_disco/reporting/templates/sample_report.js",
            "pathogen_disco/reporting/templates/cohort_report.js",
            "pathogen_disco/reporting/templates/html_builder.py",
        ):
            assert expected in names, f"Wheel missing {expected}"


def test_template_assets_xss_offline_and_banned_token_hygiene() -> None:
    """Template CSS/JS contain zero unsafe sinks, external URLs, or banned banner tokens."""
    css = load_template_asset("sample_report.css")
    sample_js = load_template_asset("sample_report.js")
    cohort_js = load_template_asset("cohort_report.js")

    for name, text in (
        ("sample_report.css", css),
        ("sample_report.js", sample_js),
        ("cohort_report.js", cohort_js),
    ):
        low = text.lower()
        for tok in _FORBIDDEN_EXTERNAL_TOKENS:
            assert tok not in low, f"External reference {tok!r} found in {name}"
        for tok in _BANNED_INACTIVE_BANNER_TOKENS:
            assert tok not in low, f"Banned banner token {tok!r} found in {name}"

    assert "@media" not in css.lower() or "prefers-color-scheme: dark" not in css.lower()
    for name, js in (("sample_report.js", sample_js), ("cohort_report.js", cohort_js)):
        for sink in _FORBIDDEN_JS_SINKS:
            assert sink not in js, f"Unsafe DOM sink {sink!r} found in {name}"

    escaped = safe_json_dumps({"x": "<script>alert(1)</script>&\u2028\u2029"})
    assert "<" not in escaped and ">" not in escaped and "&" not in escaped
    assert "\\u003c" in escaped and "\\u003e" in escaped and "\\u0026" in escaped
    assert "\\u2028" in escaped and "\\u2029" in escaped


def test_bat_rna_scale_sample_html_under_250kb_and_features(tmp_path: Path) -> None:
    """Bat_RNA_BC01E03-scale payload renders <250 KB HTML with funnel, 5 tabs, spotlight, and drill-down."""
    sid = "Bat_RNA_BC01E03"
    # Build 529 unique resolved CDD domain labels
    domain_pool = [
        f"cd{21000 + i}|dom_{i}: Resolved viral or cellular domain description number {i}"
        for i in range(529)
    ]

    calls: list[dict[str, Any]] = [
        TaxonSummaryCall(
            sample_id=sid,
            taxid=1928434,
            scientific_name="Betacoronavirus sp.",
            rank="species",
            subgenus="Nobecovirus",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=3,
            total_assembled_bp=29583,
            max_contig_len_bp=29049,
            total_reads_attributed=12014,
            rpm_total_reads=20309.6,
            tpm_nonhost_sum=331.8,
            max_contig_coverage_breadth_pct=100.0,
            n_distinct_orfs=9,
            total_unique_domains=33,
            hallmark_domains=domain_pool[:15],
            top_reference_accession="PV683364.1",
            top_reference_title="Betacoronavirus sp. isolate ARRED001_51-16-57",
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # Higher-rank viral detections must stay in Tab 0 (Viruses), never buried
        TaxonSummaryCall(
            sample_id=sid,
            taxid=464095,
            scientific_name="Picornavirales",
            rank="order",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            n_contigs=1,
            total_assembled_bp=2342,
            max_contig_len_bp=2342,
            total_reads_attributed=210,
            rpm_total_reads=354.9,
            hallmark_domains=["cd23169|ps-ssRNAv-Picornavirales: Picornavirales RdRp"],
            wildlife_novelty_flag="NOVEL_LINEAGE_CANDIDATE",
            decision_trace=["NOVEL_LINEAGE_CANDIDATE"],
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=2732408,
            scientific_name="Pisuviricota",
            rank="phylum",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            n_contigs=3,
            total_assembled_bp=2976,
            max_contig_len_bp=1427,
            total_reads_attributed=180,
            rpm_total_reads=304.2,
            hallmark_domains=["pfam00910|RNA_helicase: Viral helicase"],
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=2559587,
            scientific_name="Riboviria",
            rank="realm",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            n_contigs=1,
            total_assembled_bp=2962,
            max_contig_len_bp=2962,
            total_reads_attributed=250,
            rpm_total_reads=422.6,
            hallmark_domains=["cd00205|rhv_like: Picornavirus capsid"],
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=694006,
            scientific_name="Rousettus bat coronavirus HKU9",
            rank="species",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            unassembled_verified_reads=6,
            total_reads_attributed=6,
            rpm_total_reads=20.29,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=746128,
            scientific_name="Aspergillus fumigatus",
            rank="species",
            kingdom_group=KingdomGroup.FUNGI,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            is_curated_pathogen=True,
            n_contigs=2,
            total_assembled_bp=1800,
            max_contig_len_bp=1100,
            total_reads_attributed=40,
            rpm_total_reads=67.6,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
    ]
    # Add 2 actionable bacteria + 360 commensal/diet/background + 15 quarantined calls = 383 total taxa
    for i in range(2):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=50000 + i,
                scientific_name=f"Actionable_Pathogen_Bact_{i}",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                n_contigs=8,
                total_assembled_bp=9600,
                max_contig_len_bp=1800,
                total_reads_attributed=300 - i * 20,
                rpm_total_reads=500.0 - i * 50.0,
                hallmark_domains=[domain_pool[(i * 5 + j) % len(domain_pool)] for j in range(5)],
                total_unique_domains=10,
                mode=RunMode.WILDLIFE,
                specimen_class=SpecimenClass.NON_STERILE,
            ).model_dump(mode="json")
        )
    for i in range(360):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=100000 + i,
                scientific_name=f"Commensal_Or_Diet_Taxon_{i}",
                rank="species",
                kingdom_group=(KingdomGroup.OTHER_EUK if i % 5 == 0 else KingdomGroup.BACTERIA),
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                n_contigs=64,
                total_assembled_bp=32000,
                max_contig_len_bp=1200,
                total_reads_attributed=50 + (i % 40),
                rpm_total_reads=85.0 - (i * 0.1),
                hallmark_domains=[domain_pool[(i * 3 + j) % len(domain_pool)] for j in range(5)],
                total_unique_domains=12,
                mode=RunMode.WILDLIFE,
                specimen_class=SpecimenClass.NON_STERILE,
            ).model_dump(mode="json")
        )
    for i in range(15):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=200000 + i,
                scientific_name=f"Quarantined_Taxon_{i}",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.LIKELY_KITOME,
                donor_sample_id="NTC_01",
                batch_ntc_ratio=0.45,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=20,
                total_assembled_bp=12000,
                max_contig_len_bp=800,
                total_reads_attributed=12,
                rpm_total_reads=20.0,
                mode=RunMode.WILDLIFE,
                specimen_class=SpecimenClass.NON_STERILE,
            ).model_dump(mode="json")
        )

    # True Bat_RNA_BC01E03 scale: 23,460 total contigs
    # (15 viral + 2 curated fungal + 16 actionable bacterial + 23,127 commensal/background + 300 quarantined = 23,460)
    contigs: list[dict[str, Any]] = []
    for i in range(15):
        taxid = 1928434 if i < 3 else (464095 if i == 3 else 2732408)
        name = "Betacoronavirus sp." if i < 3 else ("Picornavirales" if i == 3 else "Pisuviricota")
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__vctg_{i}",
                contig_len_bp=29049 if i == 0 else 1400,
                mapped_reads=12008 if i == 0 else 80,
                rpm_total_reads=20299.49 if i == 0 else 135.2,
                mean_depth=53.24 if i == 0 else 8.5,
                coverage_breadth_pct=100.0 if i == 0 else 95.0,
                final_taxid=taxid,
                final_name=name,
                final_rank="species",
                final_kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=1.0,
                nt_support_summary={
                    "best_bitscore": 53533.0,
                    "qcov_nr": 1.0,
                    "median_pident": 99.93,
                    "hit_count": 1,
                },
                nr_support_summary={
                    "best_bitscore": 8369.0,
                    "qcov_nr": 1.0,
                    "median_pident": 96.5,
                    "bits_per_kbp_nt": 657.17,
                    "hit_count": 17,
                },
                cdd_domains=domain_pool[i * 10 : i * 10 + 15],
            ).model_dump(mode="json")
        )
    for i in range(2):
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__cur_{i}",
                contig_len_bp=1100,
                mapped_reads=20,
                rpm_total_reads=33.8,
                final_taxid=746128,
                final_name="Aspergillus fumigatus",
                final_rank="species",
                final_kingdom_group=KingdomGroup.FUNGI,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=0.98,
                is_curated_pathogen=True,
                cdd_domains=domain_pool[:5],
            ).model_dump(mode="json")
        )
    for i in range(16):
        b_idx = i % 2
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__act_{i}",
                contig_len_bp=1000 + i * 20,
                mapped_reads=30 + i,
                rpm_total_reads=50.0 + i,
                final_taxid=50000 + b_idx,
                final_name=f"Actionable_Pathogen_Bact_{b_idx}",
                final_rank="species",
                final_kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=0.95,
                cdd_domains=[domain_pool[(i + j) % len(domain_pool)] for j in range(5)],
            ).model_dump(mode="json")
        )
    for i in range(23127):
        t_idx = i % 360
        tid = 100000 + t_idx
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__bctg_{i}",
                contig_len_bp=800 + (i % 500),
                mapped_reads=20 + (i % 50),
                rpm_total_reads=35.0,
                mean_depth=4.2,
                coverage_breadth_pct=88.0,
                final_taxid=tid,
                final_name=f"Commensal_Or_Diet_Taxon_{t_idx}",
                final_rank="species",
                final_kingdom_group=(
                    KingdomGroup.OTHER_EUK if t_idx % 5 == 0 else KingdomGroup.BACTERIA
                ),
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=0.95,
                cdd_domains=[domain_pool[(i + j) % len(domain_pool)] for j in range(5)],
            ).model_dump(mode="json")
        )
    for i in range(300):
        q_idx = i % 15
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__qctg_{i}",
                contig_len_bp=600,
                mapped_reads=5 + (i % 10),
                rpm_total_reads=10.0,
                final_taxid=200000 + q_idx,
                final_name=f"Quarantined_Taxon_{q_idx}",
                final_rank="species",
                final_kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.LIKELY_KITOME,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                support_fraction=0.9,
            ).model_dump(mode="json")
        )
    assert len(calls) == 383
    assert len(contigs) == 23460

    qc = QCStatus(
        sample_id=sid,
        host_coi_top_taxid=9402,
        host_coi_top_name="Pteropus alecto",
        host_coi_fraction=0.9529,
        host_coi_concordant=True,
        coi_status="COI_SIGNAL",
        species_table={
            "Pteropus alecto": {
                "taxid": 9402,
                "phylum": "Chordata",
                "class_name": "Mammalia",
                "total_reads": 283,
                "fraction": 0.9529,
                "avg_fold_sum": 25.13,
                "is_declared_host": True,
                "is_parasite_or_vector": False,
            },
            "Pteropus conspicillatus": {
                "taxid": 132908,
                "phylum": "Chordata",
                "class_name": "Mammalia",
                "total_reads": 14,
                "fraction": 0.0471,
                "avg_fold_sum": 1.2,
                "is_declared_host": False,
                "is_parasite_or_vector": False,
            },
        },
        genetic_sex_call="SEX_CHECK_UNSUPPORTED",
        sex_concordant=None,
        polyx_length_dropped=25906,
        rrna_reads_discarded=15933,
        rrna_total_pct=5.77,
        effective_nonrrna_read_pairs=260112,
        ribo_depletion_status="PASS",
        can_certify_negative=True,
        human_handler_reads_rpm=0.0,
        qc_flags=["LOW_NONRRNA_DEPTH_ADVISORY"],
    )
    ctx = SampleContext(
        sample_id=sid,
        batch_id="smoke_01",
        flowcell_lane="L001",
        i7_index="AGGCAGAA",
        i5_index="CTCCTTAC",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        declared_host_name="Pteropus_alecto",
        declared_host_taxid=9402,
        declared_sex="Unknown",
        raw_read_pairs=295771,
        post_fastp_read_pairs=282818,
        nonhost_read_pairs=260112,
        skipped_optional_dbs=["SPIKEIN_SCREEN_SKIPPED_NO_DB"],
    )
    prov = ProvenanceBundle(
        manifest_id="gadi_on47_v2",
        manifest_sha256="a" * 64,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        created_utc="2026-11-28T00:00:00Z",
    )

    tax_path = _write_json(tmp_path / f"{sid}.taxon_summary.json", calls)
    ctg_path = _write_json(tmp_path / f"{sid}.contig_calls.json", contigs)
    qc_path = _write_json(tmp_path / f"{sid}.host_qc.json", qc.model_dump(mode="json"))
    ctx_path = _write_json(tmp_path / f"{sid}.sample_context.json", ctx.model_dump(mode="json"))
    prov_path = _write_json(tmp_path / "provenance.json", prov.model_dump(mode="json"))

    out_dir = tmp_path / "report"
    arts = run_report(
        taxon_summary_paths=[tax_path],
        contig_decision_paths=[ctg_path],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        provenance_path=prov_path,
        out_dir=out_dir,
        contig_decisions_mode=ContigDecisionsMode.FEATURED,
    )

    html_path = arts[f"{sid}_html"]
    html_bytes = html_path.stat().st_size
    assert html_bytes < 250 * 1024, f"Sample HTML exceeded 250 KB budget: {html_bytes} bytes"

    html_text = validate_report_html(
        html_path,
        expect_invalidity_banner=False,
        expect_wildlife_advisory=True,
        expect_audit_drawer=True,
    )
    assert "<svg " in html_text
    assert "295,771" in html_text
    assert "282,818" in html_text
    assert "260,112" in html_text
    assert "Hero Viral Discovery Spotlight" in html_text
    assert 'data-focus-taxon="T:1928434"' in html_text
    assert 'id="pd-ssr-clean"' not in html_text  # Not emitted when >25 calls

    details_idx = html_text.find("<details")
    pd_data_idx = html_text.find('<script id="pd-data"')
    assert details_idx != -1 and pd_data_idx > details_idx

    pd_data = _extract_pd_json(html_text, "pd-data")
    assert pd_data["meta"]["skip_dbs"] == ["SPIKEIN_SCREEN_SKIPPED_NO_DB"]
    assert pd_data["meta"]["n_ctg"] == 23460
    assert pd_data["meta"]["n_ctg_emb"] <= 620
    assert len(pd_data["calls"]) == 368
    assert len(pd_data["qcalls"]) == 15
    assert len(pd_data["dom"]) >= 500
    assert not any(d[0].startswith("gnl|CDD|") for d in pd_data["dom"])

    # 100% of all 15 viral contigs + 2 curated fungal contigs must be retained; non-curated wildlife bacteria get top-2
    viral_emb = sum(
        len(pd_data["contigs"].get(f"T:{tid}|C", [])) for tid in (1928434, 464095, 2732408)
    )
    assert viral_emb == 15
    assert len(pd_data["contigs"].get("T:746128|C", [])) == 2
    assert len(pd_data["contigs"].get("T:50000|C", [])) == 2

    calls_by_tid = {c.get("tid"): c for c in pd_data["calls"]}
    for viral_tid in (1928434, 464095, 2732408, 2559587, 694006):
        assert calls_by_tid[viral_tid]["tab"] == 0
    assert calls_by_tid[694006].get("unasm") is True
    assert calls_by_tid[746128]["tab"] == 1  # Aspergillus fumigatus in Curated/Actionable Non-Viral


def test_html_contig_selection_top5_actionable_vs_top2_commensal_and_quarantined(
    tmp_path: Path,
) -> None:
    """Actionable non-viral pathogens retain top-5 contigs; commensals/quarantined get top-2; viruses 100%."""
    sid = "S_SEL"
    calls = [
        TaxonSummaryCall(
            sample_id=sid,
            taxid=1928434,
            scientific_name="Betacoronavirus sp.",
            rank="species",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=8,
            total_assembled_bp=16000,
            total_reads_attributed=800,
            rpm_total_reads=1600.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=573,
            scientific_name="Klebsiella pneumoniae",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=10,
            total_assembled_bp=12000,
            total_reads_attributed=400,
            rpm_total_reads=800.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=28037,
            scientific_name="Streptococcus mitis",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            clinical_context_flag="COMMENSAL_FLORA",
            n_contigs=10,
            total_assembled_bp=8000,
            total_reads_attributed=200,
            rpm_total_reads=400.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=329,
            scientific_name="Ralstonia pickettii",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            quarantine_status=QuarantineStatus.LIKELY_KITOME,
            donor_sample_id="NTC_1",
            batch_ntc_ratio=0.3,
            evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
            n_contigs=10,
            total_assembled_bp=6000,
            total_reads_attributed=100,
            rpm_total_reads=200.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.STERILE,
        ).model_dump(mode="json"),
    ]
    contigs: list[dict[str, Any]] = []
    for i in range(8):
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"v_{i}",
                contig_len_bp=2000,
                mapped_reads=100 - i,
                rpm_total_reads=200.0 - i,
                final_taxid=1928434,
                final_name="Betacoronavirus sp.",
                final_rank="species",
                final_kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=1.0,
            ).model_dump(mode="json")
        )
    for taxid, name, qs, prefix in (
        (573, "Klebsiella pneumoniae", QuarantineStatus.CLEAN, "kp"),
        (28037, "Streptococcus mitis", QuarantineStatus.CLEAN, "sm"),
        (329, "Ralstonia pickettii", QuarantineStatus.LIKELY_KITOME, "rp"),
    ):
        for i in range(10):
            contigs.append(
                ContigDecisionRecord(
                    sample_id=sid,
                    contig_id=f"{prefix}_{i}",
                    contig_len_bp=1000,
                    mapped_reads=40 - i,
                    rpm_total_reads=80.0 - i,
                    final_taxid=taxid,
                    final_name=name,
                    final_rank="species",
                    final_kingdom_group=KingdomGroup.BACTERIA,
                    confidence_tier=(
                        ConfidenceTier.HIGH_CONFIDENCE
                        if qs == QuarantineStatus.CLEAN
                        else ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                    ),
                    quarantine_status=qs,
                    evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                    support_fraction=0.95,
                ).model_dump(mode="json")
            )

    tax_p = _write_json(tmp_path / f"{sid}.tax.json", calls)
    ctg_p = _write_json(tmp_path / f"{sid}.ctg.json", contigs)
    prov_p = _write_json(
        tmp_path / "prov.json",
        ProvenanceBundle(
            manifest_sha256="b" * 64,
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            specimen_class=SpecimenClass.STERILE,
            created_utc="2026-11-28T00:00:00Z",
        ).model_dump(mode="json"),
    )
    arts_none = run_report(
        taxon_summary_paths=[tax_p],
        contig_decision_paths=[ctg_p],
        provenance_path=prov_p,
        out_dir=tmp_path / "out_none",
        contig_decisions_mode=ContigDecisionsMode.NONE,
    )
    arts_all = run_report(
        taxon_summary_paths=[tax_p],
        contig_decision_paths=[ctg_p],
        provenance_path=prov_p,
        out_dir=tmp_path / "out_all",
        contig_decisions_mode=ContigDecisionsMode.ALL,
    )
    html_none = arts_none[f"{sid}_html"].read_text(encoding="utf-8")
    html_all = arts_all[f"{sid}_html"].read_text(encoding="utf-8")
    assert html_none == html_all

    pd_data = _extract_pd_json(html_none, "pd-data")
    assert len(pd_data["contigs"]["T:1928434|C"]) == 8
    assert len(pd_data["contigs"]["T:573|C"]) == 5
    assert len(pd_data["contigs"]["T:28037|C"]) == 2
    assert len(pd_data["contigs"]["T:329|Q"]) == 2


def test_raw_cdd_23460_contig_stress_and_hero_single_escaping(tmp_path: Path) -> None:
    """Raw pre-M2 CDD 23,460-contig stress stays <250 KB, retains all viral contigs, and Hero spotlight escapes once."""
    sid = "Bat_RawCDD_Stress"
    raw_domains = [f"gnl|CDD|{100000 + i}" for i in range(2500)]
    calls: list[dict[str, Any]] = [
        TaxonSummaryCall(
            sample_id=sid,
            taxid=1928434,
            scientific_name="Betacoronavirus sp.",
            rank="species",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=15,
            total_assembled_bp=40000,
            total_reads_attributed=12000,
            rpm_total_reads=20000.0,
            top_reference_accession="PV683364.1",
            top_reference_title="A & B <test>",
            hallmark_domains=raw_domains[:15],
        ).model_dump(mode="json")
    ]
    for i in range(132):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=300000 + i,
                scientific_name=f"PreM2_Bacteria_{i}",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                n_contigs=150,
                total_assembled_bp=120000,
                total_reads_attributed=500 - i,
                rpm_total_reads=800.0 - i * 2.0,
                hallmark_domains=raw_domains[i * 5 : i * 5 + 5],
                total_unique_domains=120,
            ).model_dump(mode="json")
        )
    for i in range(222):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=400000 + i,
                scientific_name=f"Background_Taxon_{i}",
                rank="species",
                kingdom_group=KingdomGroup.OTHER_EUK,
                confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=15,
                total_assembled_bp=6000,
                total_reads_attributed=20,
                rpm_total_reads=30.0,
            ).model_dump(mode="json")
        )
    for i in range(28):
        calls.append(
            TaxonSummaryCall(
                sample_id=sid,
                taxid=500000 + i,
                scientific_name=f"Quarantined_Raw_{i}",
                rank="species",
                kingdom_group=KingdomGroup.UNCLASSIFIED,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=10,
                total_assembled_bp=4000,
                total_reads_attributed=10,
                rpm_total_reads=15.0,
            ).model_dump(mode="json")
        )
    assert len(calls) == 383

    contigs: list[dict[str, Any]] = []
    for i in range(15):
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__v_{i}",
                contig_len_bp=2000,
                mapped_reads=100 + i,
                rpm_total_reads=200.0,
                final_taxid=1928434,
                final_name="Betacoronavirus sp.",
                final_rank="species",
                final_kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=1.0,
                cdd_domains=raw_domains[i * 10 : i * 10 + 35],
            ).model_dump(mode="json")
        )
    for i in range(23445):
        if i < 19800:
            idx = i % 132
            tid = 300000 + idx
            name = f"PreM2_Bacteria_{idx}"
            kg = KingdomGroup.BACTERIA
            qs = QuarantineStatus.CLEAN
        elif i < 23165:
            idx = i % 222
            tid = 400000 + idx
            name = f"Background_Taxon_{idx}"
            kg = KingdomGroup.OTHER_EUK
            qs = QuarantineStatus.CLEAN
        else:
            idx = i % 28
            tid = 500000 + idx
            name = f"Quarantined_Raw_{idx}"
            kg = KingdomGroup.UNCLASSIFIED
            qs = QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT
        contigs.append(
            ContigDecisionRecord(
                sample_id=sid,
                contig_id=f"{sid}__c_{i}",
                contig_len_bp=800,
                mapped_reads=20 + (i % 50),
                rpm_total_reads=35.0,
                final_taxid=tid,
                final_name=name,
                final_rank="species",
                final_kingdom_group=kg,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                quarantine_status=qs,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=0.95,
                cdd_domains=raw_domains[(i * 7) % 2400 : ((i * 7) % 2400) + 40],
            ).model_dump(mode="json")
        )
    assert len(contigs) == 23460

    arts = run_report(
        taxon_summary_paths=[_write_json(tmp_path / f"{sid}.tax.json", calls)],
        contig_decision_paths=[_write_json(tmp_path / f"{sid}.ctg.json", contigs)],
        out_dir=tmp_path / "raw_out",
    )
    html_text = arts[f"{sid}_html"].read_text(encoding="utf-8")
    html_bytes = len(html_text.encode("utf-8"))
    assert html_bytes < 250 * 1024, f"Raw-CDD stress HTML exceeded 250 KB: {html_bytes} bytes"
    assert "PV683364.1 — A &amp; B &lt;test&gt;" in html_text
    assert "&amp;amp;" not in html_text
    assert "&amp;lt;" not in html_text

    pd_data = _extract_pd_json(html_text, "pd-data")
    assert len(pd_data["contigs"]["T:1928434|C"]) == 15
    assert len(pd_data["calls"]) == 355
    assert len(pd_data["qcalls"]) == 28


def test_cohort_report_batch_qc_wiring_expanded_tsv_and_100_sample_budget(tmp_path: Path) -> None:
    """Cohort dashboard renders NTC-pinned heatmap, index-hop/kitome panel, expanded TSV, and <350 KB at 100 samples."""
    # Subtest 1: 4-sample realistic cohort with --batch-qc CLI flag, NTC, COI/sex mismatch, index-hop, kitome
    tax_paths: list[Path] = []
    qc_paths: list[Path] = []
    ctx_paths: list[Path] = []

    samples_spec = [
        ("S_NTC", True, "L001", "ATTACTCG", "TATAGCCT", True, True),
        ("S_DONOR", False, "L001", "ATTACTCG", "CGAGGCTG", True, True),
        ("S_VICTIM", False, "L001", "ATTACTCG", "AACCGAGA", False, False),
        ("S_CLEAN", False, "L002", "GGACTCCT", "GTAAGGAG", True, True),
    ]
    for sid, is_ntc, lane, i7, i5, coi_ok, sex_ok in samples_spec:
        s_calls: list[dict[str, Any]] = [
            TaxonSummaryCall(
                sample_id=sid,
                taxid=329,
                scientific_name="Ralstonia pickettii",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=(
                    ConfidenceTier.HIGH_CONFIDENCE
                    if is_ntc
                    else ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                ),
                quarantine_status=(
                    QuarantineStatus.CLEAN if is_ntc else QuarantineStatus.LIKELY_KITOME
                ),
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                n_contigs=1,
                total_assembled_bp=1200,
                total_reads_attributed=100 if is_ntc else 40,
                rpm_total_reads=500.0 if is_ntc else 20.0,
                batch_ntc_ratio=None if is_ntc else 0.04,
            ).model_dump(mode="json")
        ]
        if sid == "S_DONOR":
            s_calls.append(
                TaxonSummaryCall(
                    sample_id=sid,
                    taxid=1928434,
                    scientific_name="Betacoronavirus sp.",
                    rank="species",
                    kingdom_group=KingdomGroup.VIRUSES,
                    confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                    evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                    n_contigs=2,
                    total_assembled_bp=29000,
                    total_reads_attributed=5000,
                    rpm_total_reads=25000.0,
                ).model_dump(mode="json")
            )
        elif sid == "S_VICTIM":
            s_calls.append(
                TaxonSummaryCall(
                    sample_id=sid,
                    taxid=1928434,
                    scientific_name="Betacoronavirus sp.",
                    rank="species",
                    kingdom_group=KingdomGroup.VIRUSES,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT,
                    donor_sample_id="S_DONOR",
                    batch_lane_max_ratio=0.004,
                    evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                    n_contigs=1,
                    total_assembled_bp=500,
                    total_reads_attributed=4,
                    rpm_total_reads=100.0,
                ).model_dump(mode="json")
            )
        tax_paths.append(_write_json(tmp_path / f"{sid}.taxon.json", s_calls))
        qc_flags: list[str] = []
        if not coi_ok:
            qc_flags.append("HOST_COI_MISMATCH")
        if not sex_ok:
            qc_flags.append("SEX_DISCORDANCE")
        qc_paths.append(
            _write_json(
                tmp_path / f"{sid}.qc.json",
                QCStatus(
                    sample_id=sid,
                    coi_status="COI_SIGNAL",
                    host_coi_top_name="Homo sapiens" if coi_ok else "Sus scrofa",
                    host_coi_fraction=0.98,
                    host_coi_concordant=coi_ok,
                    genetic_sex_call="F",
                    sex_concordant=sex_ok,
                    effective_nonrrna_read_pairs=1_200_000,
                    rrna_total_pct=8.5,
                    ribo_depletion_status="PASS",
                    can_certify_negative=coi_ok and sex_ok,
                    human_handler_reads_rpm=12.3,
                    qc_flags=qc_flags,
                ).model_dump(mode="json"),
            )
        )
        ctx_paths.append(
            _write_json(
                tmp_path / f"{sid}.ctx.json",
                SampleContext(
                    sample_id=sid,
                    batch_id="BATCH_M4",
                    flowcell_lane=lane,
                    i7_index=i7,
                    i5_index=i5,
                    mode=RunMode.CLINICAL,
                    input_type=InputType.RNA,
                    specimen_class=SpecimenClass.STERILE,
                    is_negative_control=is_ntc,
                    input_dna_rna_ng_ul=12.5,
                    raw_read_pairs=1_500_000,
                    post_fastp_read_pairs=1_450_000,
                    nonhost_read_pairs=800_000,
                ).model_dump(mode="json"),
            )
        )

    bqc_path = _write_json(
        tmp_path / "batch_qc_summary.json",
        {
            "batch_id": "BATCH_M4",
            "mode": "clinical",
            "batch_incomplete": False,
            "controls_incomplete": False,
            "n_samples_expected": 4,
            "n_samples_completed": 4,
            "n_ntcs": 1,
            "missing_or_failed_samples": [],
            "coi_mismatches": ["S_VICTIM"],
            "sex_discordances": ["S_VICTIM"],
            "quarantined_counts": {"INDEX_HOP_SUSPECT": 1, "LIKELY_KITOME": 3},
        },
    )

    out_dir = tmp_path / "cli_cohort_out"
    cli_args = ["report", "--batch-qc", str(bqc_path), "--out-dir", str(out_dir)]
    for p in tax_paths:
        cli_args.extend(["--taxon-summaries", str(p)])
    for p in qc_paths:
        cli_args.extend(["--qc-statuses", str(p)])
    for p in ctx_paths:
        cli_args.extend(["--sample-contexts", str(p)])

    res = CliRunner().invoke(app, cli_args)
    assert res.exit_code == 0, res.output

    cohort_html_path = out_dir / "cohort_report.html"
    assert cohort_html_path.is_file()
    cohort_html = cohort_html_path.read_text(encoding="utf-8")
    low_ch = cohort_html.lower()
    for tok in _FORBIDDEN_EXTERNAL_TOKENS:
        assert tok not in low_ch
    for sink in _FORBIDDEN_JS_SINKS:
        assert sink not in cohort_html
    for tok in _BANNED_INACTIVE_BANNER_TOKENS:
        assert tok not in low_ch

    cohort_data = _extract_pd_json(cohort_html, "pd-cohort-data")
    assert cohort_data["batch"]["bid"] == "BATCH_M4"
    assert cohort_data["batch"]["coi_mm"] == ["S_VICTIM"]
    assert cohort_data["events"]["index_hop"][0]["shared_arm"] == "i7"
    assert cohort_data["events"]["index_hop"][0]["donor_sid"] == "S_DONOR"
    assert len(cohort_data["events"]["ntc_kitome"]) >= 1

    with (out_dir / "cohort_summary.tsv").open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == list(COHORT_SUMMARY_COLS)
        rows_by_sid = {r["sample_id"]: r for r in reader}
    assert rows_by_sid["S_DONOR"]["n_viral_calls"] == "1"
    assert rows_by_sid["S_DONOR"]["flowcell_lane"] == "L001"
    assert rows_by_sid["S_DONOR"]["sample_report_html"] == "S_DONOR.sample_report.html"
    assert rows_by_sid["S_DONOR"]["sample_report_json"] == "S_DONOR.sample_report.json"

    # Fail-loud on missing / malformed --batch-qc
    with pytest.raises(FileNotFoundError):
        run_report(
            taxon_summary_paths=tax_paths[:1],
            batch_qc_path=tmp_path / "missing_bqc.json",
            out_dir=tmp_path / "err_bqc1",
        )
    bad_bqc = _write_json(tmp_path / "bad_bqc.json", {"unexpected": True})
    with pytest.raises(SchemaValidationError):
        run_report(
            taxon_summary_paths=tax_paths[:1],
            batch_qc_path=bad_bqc,
            out_dir=tmp_path / "err_bqc2",
        )

    # Subtest 2: 100-sample stress test (<350 KB budget)
    stress_dir = tmp_path / "stress_100"
    stress_dir.mkdir()
    stress_tax_all: list[dict[str, Any]] = []
    stress_qc_all: list[dict[str, Any]] = []
    stress_ctx_all: list[dict[str, Any]] = []
    for i in range(100):
        sid = f"Sample_{i:03d}"
        is_ntc = i < 3
        stress_ctx_all.append(
            SampleContext(
                sample_id=sid,
                batch_id="STRESS_100",
                flowcell_lane=f"L00{(i % 4) + 1}",
                i7_index=f"I7_{i:04d}",
                i5_index=f"I5_{i:04d}",
                mode=RunMode.WILDLIFE,
                input_type=InputType.RNA,
                specimen_class=SpecimenClass.NON_STERILE,
                is_negative_control=is_ntc,
                raw_read_pairs=1_000_000,
                nonhost_read_pairs=500_000,
            ).model_dump(mode="json")
        )
        stress_qc_all.append(
            QCStatus(
                sample_id=sid,
                coi_status="COI_SIGNAL",
                host_coi_top_name="Pteropus alecto",
                host_coi_fraction=0.95,
                host_coi_concordant=True,
                effective_nonrrna_read_pairs=500_000,
                rrna_total_pct=6.5,
                ribo_depletion_status="PASS",
                can_certify_negative=True,
            ).model_dump(mode="json")
        )
        for v_idx in range(5):
            tid = 1900000 + ((i + v_idx) % 25)
            stress_tax_all.append(
                TaxonSummaryCall(
                    sample_id=sid,
                    taxid=tid,
                    scientific_name=f"Bat_Virus_{tid}",
                    rank="species",
                    kingdom_group=KingdomGroup.VIRUSES,
                    confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                    evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                    n_contigs=2,
                    total_assembled_bp=10000,
                    total_reads_attributed=150,
                    rpm_total_reads=150.0,
                ).model_dump(mode="json")
            )

    st_tax_p = _write_json(stress_dir / "all_tax.json", stress_tax_all)
    st_qc_p = _write_json(stress_dir / "all_qc.json", stress_qc_all)
    st_ctx_p = _write_json(stress_dir / "all_ctx.json", stress_ctx_all)
    st_arts = run_report(
        taxon_summary_paths=[st_tax_p],
        qc_status_paths=[st_qc_p],
        sample_context_paths=[st_ctx_p],
        out_dir=stress_dir / "out",
    )
    st_bytes = st_arts["cohort_report_html"].stat().st_size
    assert st_bytes < 350 * 1024, f"100-sample cohort HTML exceeded 350 KB: {st_bytes} bytes"


def test_node_js_syntax_and_dom_hydration_smoke(tmp_path: Path) -> None:
    """If node is installed, verify inline JS syntax and execute DOM hydration + formula neutralization."""
    node_bin = shutil.which("node")
    if node_bin is None:
        pytest.skip("node not available in environment")

    tax_path = _write_json(
        tmp_path / "S_JS.taxon.json",
        [
            TaxonSummaryCall(
                sample_id="S_JS",
                taxid=1928434,
                scientific_name="=CMD('calc') Betacoronavirus",
                rank="species",
                kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                n_contigs=1,
                total_assembled_bp=29000,
                total_reads_attributed=500,
                rpm_total_reads=500.0,
                hallmark_domains=["cd21596|RdRp: Viral RdRp"],
            ).model_dump(mode="json")
        ],
    )
    ctg_path = _write_json(
        tmp_path / "S_JS.contigs.json",
        [
            ContigDecisionRecord(
                sample_id="S_JS",
                contig_id="S_JS__ctg_1",
                contig_len_bp=29000,
                mapped_reads=500,
                rpm_total_reads=500.0,
                final_taxid=1928434,
                final_name="=CMD('calc') Betacoronavirus",
                final_rank="species",
                final_kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
                support_fraction=1.0,
                cdd_domains=["cd21596|RdRp: Viral RdRp"],
            ).model_dump(mode="json")
        ],
    )
    arts = run_report(
        taxon_summary_paths=[tax_path],
        contig_decision_paths=[ctg_path],
        out_dir=tmp_path / "js_out",
    )

    for html_key in ("S_JS_html", "cohort_report_html"):
        text = arts[html_key].read_text(encoding="utf-8")
        scripts = re.findall(
            r"<script(?:\s[^>]*)?>(.*?)</script>",
            text,
            flags=re.DOTALL | re.IGNORECASE,
        )
        # Last <script> block is the executable JS
        js_file = tmp_path / f"{html_key}.js"
        js_file.write_text(scripts[-1], encoding="utf-8")
        chk = subprocess.run([node_bin, "--check", str(js_file)], capture_output=True, text=True)
        assert chk.returncode == 0, f"node --check failed on {html_key}:\n{chk.stderr}"

    # Execute sample_report.js against a lightweight Node DOM mock with #taxon=1928434
    sample_html = arts["S_JS_html"].read_text(encoding="utf-8")
    pd_data_raw = re.search(
        r'<script id="pd-data" type="application/json">(.*?)</script>',
        sample_html,
        flags=re.DOTALL,
    )
    assert pd_data_raw is not None
    sample_js = load_template_asset("sample_report.js")

    harness = tmp_path / "dom_harness.js"
    harness.write_text(
        """
const assert = require("assert");
const fs = require("fs");
function makeNode(tag, id) {
  const n = {
    tagName: String(tag || "div").toUpperCase(),
    id: id || "",
    className: "",
    textContent: "",
    title: "",
    style: {},
    children: [],
    attrs: {},
    listeners: {},
    get firstChild() { return this.children[0] || null; },
    appendChild(c) { this.children.push(c); return c; },
    removeChild(c) { const i = this.children.indexOf(c); if (i >= 0) this.children.splice(i, 1); },
    setAttribute(k, v) { this.attrs[k] = String(v); if (k === "id") this.id = String(v); },
    getAttribute(k) { return this.attrs[k] || null; },
    addEventListener(ev, fn) { (this.listeners[ev] = this.listeners[ev] || []).push(fn); },
    click() {},
    querySelector(sel) {
      const m = /\\[data-taxon-key="([^"]+)"\\]/.exec(sel);
      if (m) {
        const stack = [...this.children];
        while (stack.length) {
          const cur = stack.shift();
          if (cur.attrs && cur.attrs["data-taxon-key"] === m[1]) return cur;
          if (cur.children) stack.push(...cur.children);
        }
      }
      return null;
    },
    querySelectorAll(sel) {
      const res = [];
      const stack = [...this.children];
      while (stack.length) {
        const cur = stack.shift();
        if (sel === "tr[data-taxon-key]" && cur.tagName === "TR" && cur.attrs && "data-taxon-key" in cur.attrs) {
          res.push(cur);
        }
        if (cur.children) stack.push(...cur.children);
      }
      return res;
    },
    scrollIntoView() {}
  };
  return n;
}
const nodes = {
  "pd-data": Object.assign(makeNode("script", "pd-data"), { textContent: process.argv[2] }),
  "pd-tabs": makeNode("div", "pd-tabs"),
  "pd-toolbar": makeNode("div", "pd-toolbar"),
  "pd-table-wrap": makeNode("div", "pd-table-wrap"),
  "pd-audit-wrap": makeNode("div", "pd-audit-wrap"),
  "pd-coi-table-wrap": makeNode("div", "pd-coi-table-wrap")
};
global.document = {
  readyState: "complete",
  body: makeNode("body", "body"),
  createElement(tag) { return makeNode(tag); },
  createTextNode(t) { return { textContent: String(t), children: [] }; },
  getElementById(id) { return nodes[id] || null; },
  querySelectorAll() { return []; },
  addEventListener() {}
};
global.window = { location: { hash: "#taxon=1928434" }, addEventListener() {}, print() {} };
global.Blob = function(parts) { this.text = parts.join(""); };
let capturedCsv = "";
global.URL = {
  createObjectURL(blob) { capturedCsv = blob.text; return "blob:test"; },
  revokeObjectURL() {}
};
eval(fs.readFileSync(process.argv[3], "utf8"));
const tabBtns = nodes["pd-tabs"].children;
assert.strictEqual(tabBtns.length, 5);
assert(tabBtns[0].className.includes("active"), "Viruses tab must be default active");
assert(tabBtns[0].textContent.startsWith("Viruses (1)"));
// Contig drill-down row auto-expanded via #taxon=1928434
const tbl = nodes["pd-table-wrap"].children[0];
const tbody = tbl.children[1];
assert(tbody.children.some(tr => tr.className.includes("pd-drill-row")), "Expected expanded drill-down row");
// Trigger CSV export button and verify formula neutralization
const csvBtn = nodes["pd-toolbar"].children.find(c => c.tagName === "BUTTON" && c.textContent === "Export Filtered CSV");
assert(csvBtn && csvBtn.listeners.click && csvBtn.listeners.click.length > 0);
csvBtn.listeners.click[0]();
assert(capturedCsv.includes("'=CMD('calc') Betacoronavirus"), "Formula prefix '=' must be neutralized with quote");
""",
        encoding="utf-8",
    )
    js_path = tmp_path / "sample_report.js"
    js_path.write_text(sample_js, encoding="utf-8")
    run = subprocess.run(
        [node_bin, str(harness), pd_data_raw.group(1), str(js_path)],
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, f"Node DOM hydration smoke failed:\n{run.stdout}\n{run.stderr}"


def test_node_js_edge_cases_regression(tmp_path: Path) -> None:
    """Regression coverage for Shift+Click sort, undefined #taxon=, malformed hash URIError, and backslash/newline focusTaxon."""
    node_bin = shutil.which("node")
    if node_bin is None:
        pytest.skip("node not available in environment")

    sample_js_path = tmp_path / "sample_report.js"
    cohort_js_path = tmp_path / "cohort_report.js"
    sample_js_path.write_text(load_template_asset("sample_report.js"), encoding="utf-8")
    cohort_js_path.write_text(load_template_asset("cohort_report.js"), encoding="utf-8")

    # Sample JS payload with unresolved taxon containing backslash and newline in key
    special_key = "U:Weird\\Taxon\nName"
    sample_payload = json.dumps(
        {
            "v": "2.0",
            "meta": {"sid": "S_EDGE"},
            "qc": {"flags": []},
            "vocab": {
                "kg": ["bacteria"],
                "ct": ["DETECTED_ORGANISM"],
                "cf": ["moderate_confidence"],
                "eb": ["contig_nt_only"],
                "qs": ["CLEAN"],
                "as": ["assembled"],
                "rk": ["species"],
                "tk": [],
            },
            "dom": [],
            "calls": [
                {
                    "k": special_key,
                    "name": "Weird\\Taxon\nName",
                    "ukey": special_key,
                    "rk": 0,
                    "kg": 0,
                    "cf": 0,
                    "qs": 0,
                    "ct": 0,
                    "eb": 0,
                    "as": 0,
                    "nc": 1,
                    "bp": 800,
                    "rd": 25,
                    "rpm": 12.5,
                    "udom": 0,
                    "tab": 3,
                }
            ],
            "qcalls": [],
            "contigs": {
                f"{special_key}|C": [{"cid": "ctg_special", "len": 800, "rd": 25, "rpm": 12.5}]
            },
        }
    )
    cohort_payload = json.dumps(
        {
            "v": "2.0",
            "batch": {"bid": "B_EDGE"},
            "samples": [
                {
                    "sid": "S1",
                    "stem": "S1",
                    "mode": "clinical",
                    "inp": "rna",
                    "spec": "sterile",
                    "ntc": False,
                    "pos": False,
                    "stat": "COMPLETED",
                    "raw": 1000,
                    "nonhost": 500,
                    "nonrrna": 500,
                    "rrna_pct": 1.0,
                    "hrpm": 0.0,
                    "n_ctg": 1,
                    "n_clean": 1,
                    "n_path": 1,
                    "n_vir": 1,
                    "n_t1": 0,
                    "n_quar": 0,
                    "coi_s": "COI_SIGNAL",
                    "coi_n": "Homo sapiens",
                    "coi_f": 0.99,
                    "coi_c": True,
                    "csex": "F",
                    "sex_c": True,
                    "ccn": True,
                    "flags": [],
                    "html": "S1.sample_report.html",
                },
                {
                    "sid": "S2",
                    "stem": "S2",
                    "mode": "clinical",
                    "inp": "rna",
                    "spec": "sterile",
                    "ntc": False,
                    "pos": False,
                    "stat": "COMPLETED",
                    "raw": 1000,
                    "nonhost": 500,
                    "nonrrna": 500,
                    "rrna_pct": 1.0,
                    "hrpm": 0.0,
                    "n_ctg": 1,
                    "n_clean": 1,
                    "n_path": 3,
                    "n_vir": 1,
                    "n_t1": 0,
                    "n_quar": 0,
                    "coi_s": "COI_SIGNAL",
                    "coi_n": "Homo sapiens",
                    "coi_f": 0.99,
                    "coi_c": True,
                    "csex": "F",
                    "sex_c": True,
                    "ccn": True,
                    "flags": [],
                    "html": "S2.sample_report.html",
                },
            ],
            "taxa": [],
            "matrix": [],
            "events": {
                "index_hop": [
                    {
                        "donor_sid": "S1",
                        "victim_sid": "S2",
                        "victim_html": "S2.sample_report.html",
                        "name": "MissingTidTaxon",
                        "lane": "L001",
                        "shared_arm": "i7",
                        "victim_rpm": 5.0,
                        "lane_r": 0.002,
                    }
                ],
                "ntc_kitome": [],
            },
        }
    )

    edge_harness = tmp_path / "edge_harness.js"
    edge_harness.write_text(
        """
const assert = require("assert");
const fs = require("fs");

function makeNode(tag, id) {
  const n = {
    tagName: String(tag || "div").toUpperCase(),
    id: id || "",
    className: "",
    textContent: "",
    title: "",
    href: "",
    style: {},
    children: [],
    attrs: {},
    listeners: {},
    scrolled: false,
    get firstChild() { return this.children[0] || null; },
    appendChild(c) { this.children.push(c); return c; },
    removeChild(c) { const i = this.children.indexOf(c); if (i >= 0) this.children.splice(i, 1); },
    setAttribute(k, v) { this.attrs[k] = String(v); if (k === "id") this.id = String(v); },
    getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; },
    addEventListener(ev, fn) { (this.listeners[ev] = this.listeners[ev] || []).push(fn); },
    querySelectorAll(sel) {
      const res = [];
      const stack = [...this.children];
      while (stack.length) {
        const cur = stack.shift();
        if (sel === "tr[data-taxon-key]" && cur.tagName === "TR" && cur.attrs && "data-taxon-key" in cur.attrs) {
          res.push(cur);
        }
        if (cur.children) stack.push(...cur.children);
      }
      return res;
    },
    scrollIntoView() { this.scrolled = true; }
  };
  return n;
}

function collectLinks(node, out = []) {
  if (!node) return out;
  if (node.tagName === "A" && node.href) out.push(node.href);
  if (node.children) node.children.forEach(c => collectLinks(c, out));
  return out;
}

// Part 1: sample_report.js malformed #taxon=%E0%A4%A + focusTaxon with backslash and newline
{
  const nodes = {
    "pd-data": Object.assign(makeNode("script", "pd-data"), { textContent: process.argv[2] }),
    "pd-tabs": makeNode("div", "pd-tabs"),
    "pd-toolbar": makeNode("div", "pd-toolbar"),
    "pd-table-wrap": makeNode("div", "pd-table-wrap"),
    "pd-audit-wrap": makeNode("div", "pd-audit-wrap"),
    "pd-coi-table-wrap": makeNode("div", "pd-coi-table-wrap")
  };
  const hashListeners = [];
  const heroBtn = makeNode("button");
  heroBtn.setAttribute("data-focus-taxon", process.argv[4]);
  global.document = {
    readyState: "complete",
    body: makeNode("body", "body"),
    createElement(tag) { return makeNode(tag); },
    createTextNode(t) { return { textContent: String(t), children: [] }; },
    getElementById(id) { return nodes[id] || null; },
    querySelectorAll(sel) { return sel === "[data-focus-taxon]" ? [heroBtn] : []; },
    addEventListener() {}
  };
  global.window = {
    location: { hash: "#taxon=%E0%A4%A" },
    addEventListener(ev, fn) { if (ev === "hashchange") hashListeners.push(fn); },
    print() {}
  };
  // Must not throw URIError on initial load
  eval(fs.readFileSync(process.argv[5], "utf8"));
  assert.strictEqual(nodes["pd-tabs"].children.length, 5);

  // Also test malformed hashchange does not throw
  global.window.location.hash = "#taxon=%E0%A4%A";
  hashListeners.forEach(fn => fn());

  // Click Hero button with backslash + newline key: must expand drill row and scrollIntoView without SyntaxError
  heroBtn.listeners.click[0]();
  const tbl = nodes["pd-table-wrap"].children[0];
  const tbody = tbl.children[1];
  const mainTr = tbody.children.find(tr => tr.getAttribute("data-taxon-key") === process.argv[4]);
  assert(mainTr && mainTr.scrolled, "Expected row matching backslash/newline key to scroll into view");
  assert(tbody.children.some(tr => tr.className.includes("pd-drill-row")), "Expected drill-down row expanded");
}

// Part 2: cohort_report.js Shift+Click toggle without duplicates + ev.tid === undefined no #taxon=undefined
{
  const nodes = {
    "pd-cohort-data": Object.assign(makeNode("script", "pd-cohort-data"), { textContent: process.argv[3] }),
    "pd-cohort-matrix": makeNode("div", "pd-cohort-matrix"),
    "pd-cohort-heatmap": makeNode("div", "pd-cohort-heatmap"),
    "pd-cohort-controls": makeNode("div", "pd-cohort-controls")
  };
  global.document = {
    readyState: "complete",
    body: makeNode("body", "body"),
    createElement(tag) { return makeNode(tag); },
    createTextNode(t) { return { textContent: String(t), children: [] }; },
    getElementById(id) { return nodes[id] || null; },
    querySelectorAll() { return []; },
    addEventListener() {}
  };
  global.window = { location: { hash: "" }, addEventListener() {}, print() {} };
  eval(fs.readFileSync(process.argv[6], "utf8"));

  // Check index_hop link has no #taxon=undefined
  const controlLinks = collectLinks(nodes["pd-cohort-controls"]);
  assert(controlLinks.length === 1, "Expected 1 victim link in controls panel");
  assert.strictEqual(controlLinks[0], "./S2.sample_report.html");
  assert(!controlLinks.some(h => h.includes("undefined")), "Must never emit #taxon=undefined");

  // Shift+Click Pathogens twice: 1st sets secondary sort desc (▼), 2nd toggles in place to asc (▲)
  function getPathHeader() {
    const tblSlot = nodes["pd-cohort-matrix"].children[1];
    const tbl = tblSlot.children[0];
    const thead = tbl.children[0];
    const hTr = thead.children[0];
    return hTr.children.find(th => th.textContent.startsWith("Pathogens"));
  }
  function getRowIds() {
    const tblSlot = nodes["pd-cohort-matrix"].children[1];
    const tbl = tblSlot.children[0];
    const tbody = tbl.children[1];
    return tbody.children.map(tr => tr.children[0].children[0].textContent);
  }
  // Click Mode first so Pathogens becomes secondary sort when Shift+Clicked
  const tblSlot0 = nodes["pd-cohort-matrix"].children[1];
  const modeTh = tblSlot0.children[0].children[0].children[0].children[1];
  modeTh.listeners.click[0]({ shiftKey: false });

  getPathHeader().listeners.click[0]({ shiftKey: true });
  assert(getPathHeader().textContent.includes("▼"), "First Shift+Click on Pathogens sorts descending");
  assert.deepStrictEqual(getRowIds(), ["S2", "S1"]);

  getPathHeader().listeners.click[0]({ shiftKey: true });
  assert(getPathHeader().textContent.includes("▲"), "Second Shift+Click on Pathogens must flip direction in place");
  assert.deepStrictEqual(getRowIds(), ["S1", "S2"]);
}
""",
        encoding="utf-8",
    )
    run = subprocess.run(
        [
            node_bin,
            str(edge_harness),
            sample_payload,
            cohort_payload,
            special_key,
            str(sample_js_path),
            str(cohort_js_path),
        ],
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, f"Node JS edge-case regression failed:\n{run.stdout}\n{run.stderr}"


def test_kpi2_tier1_alert_host_mixed_tab_routing_and_funnel_typography(tmp_path: Path) -> None:
    """KPI #2 includes non-viral Tier-1 alerts, HOST_BACKGROUND/mixed commensals route to Tab 4, and funnel uses HTML typography without SVG <text>."""
    sid = "S_CLIN_ROUTING"
    calls = [
        TaxonSummaryCall(
            sample_id=sid,
            taxid=28450,
            scientific_name="Burkholderia pseudomallei",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            unassembled_verified_reads=8,
            total_reads_attributed=8,
            rpm_total_reads=37.5,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            decision_trace=["TIER1_ALERT:28450"],
            warnings=["HIGH_CONSEQUENCE_TRACE_ALERT"],
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=9606,
            scientific_name="Homo sapiens",
            rank="species",
            kingdom_group=KingdomGroup.HOST_METAZOA,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            unassembled_verified_reads=10,
            total_reads_attributed=10,
            rpm_total_reads=40.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid,
            taxid=816,
            scientific_name="Segatella copri",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            assembly_status="mixed",
            n_contigs=5,
            total_assembled_bp=4000,
            unassembled_verified_reads=20,
            total_reads_attributed=200,
            rpm_total_reads=900.0,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
    ]
    qc = QCStatus(
        sample_id=sid,
        ribo_depletion_status="PASS",
        rrna_total_pct=18.0,
        effective_nonrrna_read_pairs=136999,
        can_certify_negative=False,
        qc_flags=["INSUFFICIENT_NONRRNA_DEPTH"],
    )
    ctx = SampleContext(
        sample_id=sid,
        batch_id="B_CLIN",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        declared_host_name="Homo_sapiens",
        declared_host_taxid=9606,
        raw_read_pairs=213517,
        post_fastp_read_pairs=170249,
        nonhost_read_pairs=136771,
    )
    prov = ProvenanceBundle(
        manifest_id="gadi_on47_v2",
        manifest_sha256="b" * 64,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        created_utc="2026-12-01T00:00:00Z",
        batch_incomplete=False,
    )
    tax_path = _write_json(tmp_path / f"{sid}.taxon_summary.json", calls)
    ctg_path = _write_json(tmp_path / f"{sid}.contig_calls.json", [])
    qc_path = _write_json(tmp_path / f"{sid}.host_qc.json", qc.model_dump(mode="json"))
    ctx_path = _write_json(tmp_path / f"{sid}.sample_context.json", ctx.model_dump(mode="json"))
    prov_path = _write_json(tmp_path / "provenance.json", prov.model_dump(mode="json"))

    arts = run_report(
        taxon_summary_paths=[tax_path],
        contig_decision_paths=[ctg_path],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        provenance_path=prov_path,
        out_dir=tmp_path / "report",
        contig_decisions_mode=ContigDecisionsMode.FEATURED,
    )
    html_text = Path(arts[f"{sid}_html"]).read_text(encoding="utf-8")
    assert "Tier-1 alerts: 1" in html_text
    assert (
        '<div class="pd-kpi-title">2. Curated / Actionable Non-Viral</div>\n      <div class="pd-kpi-val">1</div>'
        in html_text
    )
    assert "<svg " in html_text
    assert 'class="pd-funnel-row"' in html_text
    funnel_block = html_text.split('<div class="pd-funnel-card">', 1)[1].split(
        '<section class="alert-box">', 1
    )[0]
    assert "<text " not in funnel_block

    pd_data = _extract_pd_json(html_text, "pd-data")
    calls_by_tid = {c["tid"]: c for c in pd_data["calls"]}
    assert calls_by_tid[28450]["tab"] == 2
    assert calls_by_tid[9606]["tab"] == 3
    assert calls_by_tid[816]["tab"] == 3


def test_round2_p1_p2_html_js_tab_gating_quarantine_focus_cohort_kpi_and_hero(
    tmp_path: Path,
) -> None:
    """R2 P1 #6/#7 & P2: tab=3 unasm gating, quarantined focusTaxon, Cohort KPI #2, Hero spotlight & chimera TaxID."""
    node_bin = shutil.which("node")
    assert node_bin is not None, "Node.js is required to test sample_report.js DOM behavior"

    sid = "S_R2_HTML"
    # 1. Mixed commensal in Tab 4 (assigned_tab == 3) -> MUST NOT carry obj["unasm"] = True
    commensal_mixed = TaxonSummaryCall(
        sample_id=sid,
        taxid=816,
        scientific_name="Bacteroides",
        rank="genus",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        assembly_status="mixed",
        clinical_context_flag="COMMENSAL_FLORA",
        n_contigs=2,
        total_assembled_bp=1200,
        unassembled_verified_reads=40,
        total_reads_attributed=120,
        rpm_total_reads=80.0,
        mode=RunMode.CLINICAL,
        specimen_class=SpecimenClass.NON_STERILE,
    )
    # 2. Unassembled-only viral alert with n_contigs=0 and rank="none" -> Hero shows "Unassembled read rescue" + "Inspect Evidence"
    unasm_virus = TaxonSummaryCall(
        sample_id=sid,
        taxid=694006,
        scientific_name="Rousettus bat coronavirus HKU9",
        rank="none",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
        assembly_status="unassembled_read_rescue",
        n_contigs=0,
        total_assembled_bp=0,
        unassembled_verified_reads=5,
        total_reads_attributed=5,
        rpm_total_reads=2.5,
        is_tier1_alert=True,
        is_curated_pathogen=True,
        warnings=["HIGH_CONSEQUENCE_TRACE_ALERT"],
        decision_trace=["TIER1_ALERT:11118"],
        mode=RunMode.WILDLIFE,
        specimen_class=SpecimenClass.NON_STERILE,
    )
    # 3. Quarantined-only virus (EVE) -> excluded from Cohort KPI #2; reachable via focusTaxon('#taxon=999111')
    eve_virus = TaxonSummaryCall(
        sample_id=sid,
        taxid=999111,
        scientific_name="Endogenous bat retrovirus",
        rank="species",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.EVE_ARTIFACT,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=600,
        total_reads_attributed=25,
        rpm_total_reads=12.5,
        mode=RunMode.WILDLIFE,
        specimen_class=SpecimenClass.NON_STERILE,
    )
    # 4. Quarantined chimeric split parent -> TaxID cell renders "— (Chimera)", never "ACTIVE:Chimeric Contig (Split)"
    chimera_call = TaxonSummaryCall(
        sample_id=sid,
        taxid=None,
        unresolved_taxid_key="ACTIVE:Chimeric Contig (Split)",
        scientific_name="Chimeric Contig (Split)",
        rank="none",
        kingdom_group=KingdomGroup.UNCLASSIFIED,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=1500,
        total_reads_attributed=30,
        rpm_total_reads=15.0,
        mode=RunMode.WILDLIFE,
        specimen_class=SpecimenClass.NON_STERILE,
    )

    tax_path = _write_json(
        tmp_path / f"{sid}.taxon_summary.json",
        [
            commensal_mixed.model_dump(mode="json"),
            unasm_virus.model_dump(mode="json"),
            eve_virus.model_dump(mode="json"),
            chimera_call.model_dump(mode="json"),
        ],
    )
    ctg_path = _write_json(tmp_path / f"{sid}.contig_calls.json", [])
    arts = run_report(
        taxon_summary_paths=[tax_path],
        contig_decision_paths=[ctg_path],
        out_dir=tmp_path / "report_r2",
    )
    sample_html = Path(arts[f"{sid}_html"]).read_text(encoding="utf-8")
    cohort_html = Path(arts["cohort_report_html"]).read_text(encoding="utf-8")

    # P1 #6: Tab 4 (index 3) commensal mixed call does NOT get unasm=True
    pd_data = _extract_pd_json(sample_html, "pd-data")
    by_tid = {c.get("tid"): c for c in pd_data["calls"]}
    assert by_tid[816]["tab"] == 3
    assert "unasm" not in by_tid[816]
    assert by_tid[694006].get("unasm") is True

    # P2 Hero Spotlight: no literal '<div class="muted">none</div>' and uses 'Inspect Evidence' for 0-contig virus
    hero_block = sample_html.split("Hero Viral Discovery Spotlight", 1)[1].split("</section>", 1)[0]
    assert '<div class="muted">none</div>' not in hero_block
    assert "Unassembled read rescue" in hero_block
    assert ">Inspect Evidence<" in hero_block
    assert ">Inspect Contigs<" not in hero_block

    # P2 SSR Quarantine table: renders '— (Chimera)' instead of raw 'ACTIVE:Chimeric Contig (Split)'
    ssr_quar = sample_html.split('<div id="pd-ssr-quar">', 1)[1].split("</div>", 1)[0]
    assert "— (Chimera)" in ssr_quar
    assert "ACTIVE:Chimeric Contig (Split)" not in ssr_quar

    # P2 Cohort KPI #2: counts ONLY the 1 clean virus (694006), NOT the quarantined EVE virus (999111)
    assert (
        '<div class="pd-kpi-title">2. Viral Taxa &amp; Tier-1</div>\n      <div class="pd-kpi-val">1</div>'
        in cohort_html
    )

    # P1 #7: Node.js DOM test of focusTaxon() on quarantined #taxon=999111 opening <details class="audit-drawer">
    sample_js_path = (
        Path(__file__).resolve().parents[1]
        / "src"
        / "pathogen_disco"
        / "reporting"
        / "templates"
        / "sample_report.js"
    )
    harness = tmp_path / "r2_quar_focus.mjs"
    harness.write_text(
        """
import fs from "node:fs";
import assert from "node:assert";

function makeNode(tag, id = "") {
  const node = {
    tagName: tag.toUpperCase(),
    id,
    className: "",
    textContent: "",
    open: false,
    attrs: {},
    children: [],
    listeners: {},
    scrolled: false,
    setAttribute(k, v) { this.attrs[k] = String(v); },
    getAttribute(k) { return this.attrs[k] ?? null; },
    appendChild(child) { this.children.push(child); return child; },
    removeChild(child) {
      const idx = this.children.indexOf(child);
      if (idx >= 0) this.children.splice(idx, 1);
      return child;
    },
    get firstChild() { return this.children[0] || null; },
    addEventListener(ev, fn) { (this.listeners[ev] ||= []).push(fn); },
    scrollIntoView() { this.scrolled = true; },
    querySelectorAll(sel) {
      const out = [];
      const walk = (n) => {
        if (!n || !n.children) return;
        for (const c of n.children) {
          if (sel === "tr[data-taxon-key]" && c.tagName === "TR" && c.attrs && c.attrs["data-taxon-key"]) {
            out.push(c);
          }
          walk(c);
        }
      };
      walk(this);
      return out;
    }
  };
  return node;
}

const auditDrawer = makeNode("details");
auditDrawer.className = "audit-drawer";
const nodes = {
  "pd-data": Object.assign(makeNode("script", "pd-data"), { textContent: process.argv[2] }),
  "pd-tabs": makeNode("div", "pd-tabs"),
  "pd-toolbar": makeNode("div", "pd-toolbar"),
  "pd-table-wrap": makeNode("div", "pd-table-wrap"),
  "pd-audit-wrap": makeNode("div", "pd-audit-wrap"),
  "pd-coi-table-wrap": makeNode("div", "pd-coi-table-wrap")
};
global.document = {
  readyState: "complete",
  body: makeNode("body", "body"),
  createElement(tag) { return makeNode(tag); },
  createTextNode(t) { return { textContent: String(t), children: [] }; },
  getElementById(id) { return nodes[id] || null; },
  querySelector(sel) { return sel === "details.audit-drawer" ? auditDrawer : null; },
  querySelectorAll() { return []; },
  addEventListener() {}
};
global.window = {
  location: { hash: "#taxon=999111" },
  addEventListener() {},
  print() {}
};

eval(fs.readFileSync(process.argv[3], "utf8"));

assert.strictEqual(auditDrawer.open, true, "Expected details.audit-drawer to open for quarantined #taxon=999111");
const qTbl = nodes["pd-audit-wrap"].children[0];
const qBody = qTbl.children[1];
const qRow = qBody.children.find(tr => tr.getAttribute && tr.getAttribute("data-taxon-key") === "T:999111");
assert(qRow && qRow.scrolled, "Expected quarantined row to be located and scrolled into view");
assert(qBody.children.some(tr => tr.className.includes("pd-drill-row")), "Expected quarantined drill-down row expanded");
const chimeraRow = qBody.children.find(tr => tr.children && tr.children[1] && tr.children[1].textContent === "Chimeric Contig (Split)");
assert(chimeraRow && chimeraRow.children[2].textContent === "— (Chimera)", "Expected chimera TaxID cell to render '— (Chimera)'");
""",
        encoding="utf-8",
    )
    run = subprocess.run(
        [node_bin, str(harness), json.dumps(pd_data), str(sample_js_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert run.returncode == 0, f"Node DOM test failed:\nSTDOUT: {run.stdout}\nSTDERR: {run.stderr}"


def _node_check_inline_js(html_text: str, tmp_path: Path, name: str) -> None:
    node_bin = shutil.which("node")
    assert node_bin is not None, "Node.js is required for syntax check"
    scripts = re.findall(r"<script>(.*?)</script>", html_text, flags=re.DOTALL)
    assert scripts, f"Missing inline <script> in {name}"
    js_file = tmp_path / f"{name}.js"
    js_file.write_text("\n".join(scripts), encoding="utf-8")
    proc = subprocess.run(
        [node_bin, "--check", str(js_file)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"node --check failed for {name}: {proc.stderr}"


def test_tier1_alert_counts_assembled_and_trace_calls_and_kpi6_clonal_split(
    tmp_path: Path,
) -> None:
    """P0 #2 & P2 #17c: _is_tier1_alert counts assembled + trace calls (not Tab 2), and KPI #6 splits Clonal."""
    from pathogen_disco.reporting.exporter import _is_tier1_alert as exp_is_tier1
    from pathogen_disco.reporting.templates.html_builder import _is_tier1_alert as html_is_tier1

    fluc = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=2955935,
        scientific_name="Gammainfluenzavirus influenzae",
        rank="species",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        n_contigs=12,
        total_assembled_bp=13_000,
        total_reads_attributed=4_000,
        rpm_total_reads=200.0,
        is_tier1_alert=True,
        is_curated_pathogen=True,
        mode=RunMode.CLINICAL,
        specimen_class=SpecimenClass.NON_STERILE,
    )
    crypto = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=5207,
        scientific_name="Cryptococcus neoformans",
        rank="species",
        kingdom_group=KingdomGroup.FUNGI,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        n_contigs=10,
        total_assembled_bp=50_000,
        total_reads_attributed=1_500,
        rpm_total_reads=75.0,
        is_tier1_alert=True,
        is_curated_pathogen=True,
        mode=RunMode.CLINICAL,
        specimen_class=SpecimenClass.NON_STERILE,
    )
    clonal = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=77001,
        scientific_name="Clonal bacterium",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.CLONAL_STACK_ARTIFACT,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=400,
        total_reads_attributed=50,
        rpm_total_reads=2.5,
        mode=RunMode.CLINICAL,
    )
    kitome = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=77002,
        scientific_name="Kitome bacterium",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.LIKELY_KITOME,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=400,
        total_reads_attributed=40,
        rpm_total_reads=2.0,
        mode=RunMode.CLINICAL,
    )
    hop = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=77003,
        scientific_name="Hopped virus",
        rank="species",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=500,
        total_reads_attributed=30,
        rpm_total_reads=1.5,
        mode=RunMode.CLINICAL,
    )
    other_q = TaxonSummaryCall(
        sample_id="S_FLUC",
        taxid=77004,
        scientific_name="Repeat artifact",
        rank="species",
        kingdom_group=KingdomGroup.UNCLASSIFIED,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=300,
        total_reads_attributed=20,
        rpm_total_reads=1.0,
        mode=RunMode.CLINICAL,
    )
    ntc_trace = TaxonSummaryCall(
        sample_id="S_NTC",
        taxid=1392,
        scientific_name="Bacillus anthracis",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
        assembly_status="unassembled_read_rescue",
        n_contigs=0,
        total_assembled_bp=0,
        unassembled_verified_reads=4,
        total_reads_attributed=4,
        rpm_total_reads=1.0,
        is_tier1_alert=True,
        mode=RunMode.CLINICAL,
    )
    quar_t1 = TaxonSummaryCall(
        sample_id="S_NTC",
        taxid=543,
        scientific_name="Quarantined Tier1",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
        quarantine_status=QuarantineStatus.LIKELY_KITOME,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        n_contigs=1,
        total_assembled_bp=300,
        total_reads_attributed=10,
        rpm_total_reads=2.0,
        is_tier1_alert=True,
        mode=RunMode.CLINICAL,
    )

    for fn in (exp_is_tier1, html_is_tier1):
        assert fn(fluc) is True
        assert fn(crypto) is True
        assert fn(ntc_trace) is True
        assert fn(quar_t1) is False

    out_dir = tmp_path / "t1_kpi6_out"
    arts = run_report(
        taxon_summary_paths=[
            _write_json(
                tmp_path / "S_FLUC.taxon.json",
                [
                    fluc.model_dump(mode="json"),
                    crypto.model_dump(mode="json"),
                    clonal.model_dump(mode="json"),
                    kitome.model_dump(mode="json"),
                    hop.model_dump(mode="json"),
                    other_q.model_dump(mode="json"),
                ],
            ),
            _write_json(
                tmp_path / "S_NTC.taxon.json",
                [ntc_trace.model_dump(mode="json"), quar_t1.model_dump(mode="json")],
            ),
        ],
        out_dir=out_dir,
    )

    with (out_dir / "cohort_summary.tsv").open("r", encoding="utf-8") as fh:
        cohort_rows = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert cohort_rows["S_FLUC"]["n_tier1_alerts"] == "2"
    assert cohort_rows["S_NTC"]["n_tier1_alerts"] == "1"

    fluc_html = Path(arts["S_FLUC_html"]).read_text(encoding="utf-8")
    assert "Tier-1 alerts: 2" in fluc_html
    pd_fluc = _extract_pd_json(fluc_html, "pd-data")
    by_tid = {c["tid"]: c for c in pd_fluc["calls"]}
    assert by_tid[2955935]["tab"] == 0
    assert by_tid[2955935].get("t1") is True
    assert by_tid[5207]["tab"] == 1
    assert "unasm" not in by_tid[5207]
    assert by_tid[5207].get("t1") is True

    cohort_html = Path(arts["cohort_report_html"]).read_text(encoding="utf-8")
    assert "Tier-1 alerts: 3" in cohort_html
    assert "Kitome: 2 | Clonal: 1 | Hop: 1 | Other: 1" in cohort_html
    _node_check_inline_js(fluc_html, tmp_path, "fluc")
    _node_check_inline_js(cohort_html, tmp_path, "cohort")


def test_html_size_budget_with_5500_cryptococcus_contigs_and_massive_background_calls(
    tmp_path: Path,
) -> None:
    """P1 #9: top-25/taxon featured cap & compact calls/qcalls keep all extreme sample HTMLs < 250 KB."""
    from pathogen_disco.reporting.templates.html_builder import render_sample_html

    # Sub-case A: Zymo_1_DNA scale (5,509 C. neoformans contigs)
    sid_a = "Zymo_5509_Crypto"
    calls_a = [
        TaxonSummaryCall(
            sample_id=sid_a,
            taxid=5207,
            scientific_name="Cryptococcus neoformans",
            rank="species",
            kingdom_group=KingdomGroup.FUNGI,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=5509,
            total_assembled_bp=18_000_000,
            total_reads_attributed=100_000,
            rpm_total_reads=5000.0,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json")
    ] + [
        TaxonSummaryCall(
            sample_id=sid_a,
            taxid=10000 + i,
            scientific_name=f"Bg_Taxon_{i}",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
            n_contigs=1,
            total_assembled_bp=500,
            total_reads_attributed=10,
            rpm_total_reads=1.0,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json")
        for i in range(59)
    ] + [
        TaxonSummaryCall(
            sample_id=sid_a,
            taxid=20000 + i,
            scientific_name=f"Quar_Taxon_{i}",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            quarantine_status=QuarantineStatus.LIKELY_KITOME,
            evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
            n_contigs=1,
            total_assembled_bp=400,
            total_reads_attributed=5,
            rpm_total_reads=0.5,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json")
        for i in range(45)
    ]
    contigs_a = [
        ContigDecisionRecord(
            sample_id=sid_a,
            contig_id=f"{sid_a}__c_{i}",
            contig_len_bp=1000 + (i % 500),
            mapped_reads=10 + i,
            rpm_total_reads=20.0,
            final_taxid=5207,
            final_name="Cryptococcus neoformans",
            final_rank="species",
            final_kingdom_group=KingdomGroup.FUNGI,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            support_fraction=0.95,
            cdd_domains=[f"pfam{1000 + (i % 30)}|Dom_{i % 30}: Fungal domain"],
        ).model_dump(mode="json")
        for i in range(5509)
    ]
    arts_a = run_report(
        taxon_summary_paths=[_write_json(tmp_path / f"{sid_a}.tax.json", calls_a)],
        contig_decision_paths=[_write_json(tmp_path / f"{sid_a}.ctg.json", contigs_a)],
        out_dir=tmp_path / "out_a",
    )
    html_a = Path(arts_a[f"{sid_a}_html"]).read_text(encoding="utf-8")
    assert len(html_a.encode("utf-8")) < 250_000
    pd_a = _extract_pd_json(html_a, "pd-data")
    assert len(pd_a["contigs"]["T:5207|C"]) == 25
    _node_check_inline_js(html_a, tmp_path, "zymo_5509")

    # Sub-case B: Blank_1_RNA / ICU068_1_RNA scale (2,400 clean calls + 1,600 qcalls)
    sid_b = "Blank_Massive_Calls"
    prio_calls_b = [
        TaxonSummaryCall(
            sample_id=sid_b,
            taxid=2955935,
            scientific_name="Gammainfluenzavirus influenzae",
            rank="species",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=12,
            total_assembled_bp=13_000,
            total_reads_attributed=3_000,
            rpm_total_reads=150.0,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json"),
        TaxonSummaryCall(
            sample_id=sid_b,
            taxid=1313,
            scientific_name="Streptococcus pneumoniae",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            n_contigs=15,
            total_assembled_bp=20_000,
            total_reads_attributed=2_000,
            rpm_total_reads=100.0,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json"),
    ] + [
        TaxonSummaryCall(
            sample_id=sid_b,
            taxid=11000 + i,
            scientific_name=f"Priority_Virus_{i}",
            rank="species",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            n_contigs=1,
            total_assembled_bp=1000,
            total_reads_attributed=50,
            rpm_total_reads=5.0,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json")
        for i in range(3)
    ]
    read_only_calls_b = [
        TaxonSummaryCall(
            sample_id=sid_b,
            taxid=30000 + i,
            scientific_name=f"ReadOnly_Bact_{i}",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            n_contigs=0,
            total_assembled_bp=0,
            unassembled_verified_reads=2,
            total_reads_attributed=2,
            rpm_total_reads=0.5,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json")
        for i in range(1600)
    ]
    bg_calls_b = [
        TaxonSummaryCall(
            sample_id=sid_b,
            taxid=40000 + i,
            scientific_name=f"Bg_Call_{i}",
            rank="species",
            kingdom_group=KingdomGroup.OTHER_EUK,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
            n_contigs=1,
            total_assembled_bp=400,
            total_reads_attributed=5,
            rpm_total_reads=0.2,
            mode=RunMode.CLINICAL,
        ).model_dump(mode="json")
        for i in range(795)
    ]
    qcalls_b = (
        [
            TaxonSummaryCall(
                sample_id=sid_b,
                taxid=50000 + i,
                scientific_name=f"Likely_Kit_{i}",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.LIKELY_KITOME,
                evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
                assembly_status="unassembled_read_rescue",
                n_contigs=0,
                total_assembled_bp=0,
                total_reads_attributed=4,
                rpm_total_reads=1.0,
                mode=RunMode.CLINICAL,
            ).model_dump(mode="json")
            for i in range(1100)
        ]
        + [
            TaxonSummaryCall(
                sample_id=sid_b,
                taxid=60000 + i,
                scientific_name=f"Poss_Kit_{i}",
                rank="species",
                kingdom_group=KingdomGroup.BACTERIA,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.POSSIBLE_KITOME,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=1,
                total_assembled_bp=500,
                total_reads_attributed=10,
                rpm_total_reads=2.0,
                mode=RunMode.CLINICAL,
            ).model_dump(mode="json")
            for i in range(300)
        ]
        + [
            TaxonSummaryCall(
                sample_id=sid_b,
                taxid=70001,
                scientific_name="Hopped_Critical",
                rank="species",
                kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=1,
                total_assembled_bp=800,
                total_reads_attributed=25,
                rpm_total_reads=5.0,
                donor_sample_id="Donor_1",
                mode=RunMode.CLINICAL,
            ).model_dump(mode="json")
        ]
        + [
            TaxonSummaryCall(
                sample_id=sid_b,
                taxid=80000 + i,
                scientific_name=f"Contam_{i}",
                rank="species",
                kingdom_group=KingdomGroup.UNCLASSIFIED,
                confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
                n_contigs=1,
                total_assembled_bp=300,
                total_reads_attributed=5,
                rpm_total_reads=0.1,
                mode=RunMode.CLINICAL,
            ).model_dump(mode="json")
            for i in range(199)
        ]
    )
    viral_contigs_b = [
        ContigDecisionRecord(
            sample_id=sid_b,
            contig_id=f"{sid_b}__v_{i}",
            contig_len_bp=1000,
            mapped_reads=200 + i,
            rpm_total_reads=10.0,
            final_taxid=2955935,
            final_name="Gammainfluenzavirus influenzae",
            final_rank="species",
            final_kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            support_fraction=0.95,
        ).model_dump(mode="json")
        for i in range(12)
    ]
    arts_b = run_report(
        taxon_summary_paths=[
            _write_json(
                tmp_path / f"{sid_b}.tax.json",
                prio_calls_b + read_only_calls_b + bg_calls_b + qcalls_b,
            )
        ],
        contig_decision_paths=[_write_json(tmp_path / f"{sid_b}.ctg.json", viral_contigs_b)],
        out_dir=tmp_path / "out_b",
    )
    html_b = Path(arts_b[f"{sid_b}_html"]).read_text(encoding="utf-8")
    assert len(html_b.encode("utf-8")) < 250_000
    assert '<div class="pd-kpi-val">1600</div>' in html_b
    pd_b = _extract_pd_json(html_b, "pd-data")
    clean_tids_b = {c.get("tid") for c in pd_b["calls"]}
    for prio_tid in (2955935, 1313, 11000, 11001, 11002):
        assert prio_tid in clean_tids_b
    quar_tids_b = {c.get("tid") for c in pd_b["qcalls"]}
    assert 70001 in quar_tids_b
    assert len(pd_b["contigs"]["T:2955935|C"]) == 12
    _node_check_inline_js(html_b, tmp_path, "massive_calls")

    # Sub-case C: direct render_sample_html invocation with 5,500 priority contigs
    direct_html = render_sample_html(
        sample_id="Direct_5500",
        status="COMPLETED",
        n_contigs=5500,
        clean_calls=[TaxonSummaryCall.model_validate(calls_a[0])],
        quarantined_calls=[],
        featured_contigs=[ContigDecisionRecord.model_validate(c) for c in contigs_a[:5500]],
        contig_calls_parquet="consensus/Direct_5500.contig_calls.parquet",
        qc=QCStatus(sample_id="Direct_5500"),
        ctx=None,
        provenance=ProvenanceBundle(
            manifest_sha256="a" * 64,
            mode=RunMode.CLINICAL,
            input_type=InputType.DNA,
            created_utc="2026-12-03T00:00:00Z",
        ),
    )
    assert len(direct_html.encode("utf-8")) < 250_000
    _node_check_inline_js(direct_html, tmp_path, "direct_5500")


def test_mixed_assembly_status_tab1_routing_vs_unassembled_tab2(tmp_path: Path) -> None:
    """Assembled CONFIRMED/PROBABLE pathogens with assembly_status='mixed' route to Tab 1 without unasm=True."""
    sid = "S_MIXED_ROUTING"
    calls = [
        # 1. Assembled CONFIRMED_PATHOGEN with unassembled reads -> assembly_status="mixed" -> Tab 1, no unasm
        TaxonSummaryCall(
            sample_id=sid,
            taxid=5207,
            scientific_name="Cryptococcus neoformans",
            rank="species",
            kingdom_group=KingdomGroup.FUNGI,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            assembly_status="mixed",
            n_contigs=5509,
            total_assembled_bp=4_381_297,
            unassembled_verified_reads=120,
            total_reads_attributed=50_000,
            rpm_total_reads=2500.0,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # 2. Assembled PROBABLE_PATHOGEN with unassembled reads -> assembly_status="mixed" -> Tab 1, no unasm
        TaxonSummaryCall(
            sample_id=sid,
            taxid=1639,
            scientific_name="Listeria monocytogenes",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            assembly_status="mixed",
            n_contigs=3,
            total_assembled_bp=1_979_743,
            unassembled_verified_reads=45,
            total_reads_attributed=12_000,
            rpm_total_reads=600.0,
            is_tier1_alert=False,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # 3. True unassembled Tier-1 trace alert -> Tab 2, unasm=True
        TaxonSummaryCall(
            sample_id=sid,
            taxid=1392,
            scientific_name="Bacillus anthracis",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="unassembled_read_rescue",
            n_contigs=0,
            total_assembled_bp=0,
            unassembled_verified_reads=6,
            total_reads_attributed=6,
            rpm_total_reads=1.5,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # 4. Edge case: assembly_status="mixed" with n_contigs=0 & READ_ONLY_VERIFIED (PROBABLE_UNASSEMBLED) -> Tab 2, unasm=True
        TaxonSummaryCall(
            sample_id=sid,
            taxid=632,
            scientific_name="Yersinia pestis",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="mixed",
            n_contigs=0,
            total_assembled_bp=0,
            unassembled_verified_reads=18,
            total_reads_attributed=18,
            rpm_total_reads=4.5,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # 5. Edge case: assembly_status="mixed" with n_contigs=2 & READ_ONLY_VERIFIED -> Tab 2, unasm=True
        TaxonSummaryCall(
            sample_id=sid,
            taxid=28450,
            scientific_name="Burkholderia pseudomallei",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            assembly_status="mixed",
            n_contigs=2,
            total_assembled_bp=600,
            unassembled_verified_reads=10,
            total_reads_attributed=15,
            rpm_total_reads=3.5,
            is_tier1_alert=True,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
        # 6. Edge case: assembly_status="mixed" with n_contigs=1 & READ_ONLY_KMER (call_tier="LOW_CONFIDENCE_READ_CANDIDATE") -> Tab 2, unasm=True
        TaxonSummaryCall(
            sample_id=sid,
            taxid=487,
            scientific_name="Neisseria meningitidis",
            rank="species",
            kingdom_group=KingdomGroup.BACTERIA,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_KMER,
            assembly_status="mixed",
            n_contigs=1,
            total_assembled_bp=400,
            unassembled_verified_reads=12,
            total_reads_attributed=20,
            rpm_total_reads=4.0,
            is_curated_pathogen=True,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        ).model_dump(mode="json"),
    ]
    arts = run_report(
        taxon_summary_paths=[_write_json(tmp_path / f"{sid}.tax.json", calls)],
        out_dir=tmp_path / "out_mixed",
    )
    html_text = Path(arts[f"{sid}_html"]).read_text(encoding="utf-8")
    pd_data = _extract_pd_json(html_text, "pd-data")
    by_tid = {c["tid"]: c for c in pd_data["calls"]}

    # Assembled mixed pathogens stay in Tab 1 without unasm=True
    for asm_tid in (5207, 1639):
        assert by_tid[asm_tid]["tab"] == 1
        assert not by_tid[asm_tid].get("unasm")

    # Unassembled/trace calls remain in Tab 2 with unasm=True
    for unasm_tid in (1392, 632, 28450, 487):
        assert by_tid[unasm_tid]["tab"] == 2
        assert by_tid[unasm_tid].get("unasm") is True

    _node_check_inline_js(html_text, tmp_path, "mixed_routing")
