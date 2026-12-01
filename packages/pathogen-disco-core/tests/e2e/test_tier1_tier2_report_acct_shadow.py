"""Tier 1 and Tier 2 opaque-box E2E tests for F7 (report), F8 (accounting), and F9 (shadow-audit)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
from tests.e2e.conftest import (
    make_provenance_bundle,
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    run_cli,
    validate_report_html,
    write_json,
    write_nci_account_txt,
    write_qstat_json,
    write_trace_txt,
    write_v1_pipeline_summary_tsv,
    write_v1_top10_tsv,
)


def _find_html(out_dir: Path, sample_id: str) -> Path:
    preferred = out_dir / f"{sample_id}.sample_report.html"
    if preferred.is_file():
        return preferred
    fallback = out_dir / "sample_report.html"
    assert fallback.is_file(), f"Neither {preferred} nor {fallback} found in {out_dir}"
    return fallback


# ---------------------------------------------------------------------------
# F7: pathogen-disco report (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f7_01_minimalist_light_mode_arial_html(tmp_path: Path) -> None:
    """T1-F7-01: report emits valid HTML5 with Arial typography and light-mode CSS."""
    tax_path = write_json(
        tmp_path / "taxon_summary.json",
        [make_taxon_summary_call("S_HTML", taxid=573, scientific_name="Klebsiella pneumoniae")],
    )
    qc_path = write_json(
        tmp_path / "host_qc.json", make_qc_status("S_HTML", can_certify_negative=True)
    )
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_HTML"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_out"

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
    html_path = _find_html(out_dir, "S_HTML")
    validate_report_html(html_path, expect_invalidity_banner=False)


def test_t1_f7_02_zero_top10_tpm_truncation_and_kingdom_separation(tmp_path: Path) -> None:
    """T1-F7-02 (FM-E4): 21 high-TPM host/kitome calls do not occlude Fungi, Parasite, or Bacteria."""
    calls: list[dict[str, object]] = []
    for i in range(11):
        calls.append(
            make_taxon_summary_call(
                "S_FM_E4",
                taxid=4530 + i if i > 0 else 9606,
                scientific_name=f"Background_Euk_{i}",
                kingdom_group="host_metazoa" if i == 0 else "other_eukaryota",
                confidence_tier="flagged_artifact_or_background",
                quarantine_status="CLEAN" if i == 0 else "DB_CONTAMINANT_OR_REPEAT",
                tpm_nonhost_sum=5000.0,
            )
        )
    for i in range(10):
        calls.append(
            make_taxon_summary_call(
                "S_FM_E4",
                taxid=329 + i,
                scientific_name=f"Kitome_Taxon_{i}",
                kingdom_group="bacteria",
                confidence_tier="flagged_artifact_or_background",
                quarantine_status="LIKELY_KITOME",
                tpm_nonhost_sum=4000.0,
            )
        )
    calls.extend(
        [
            make_taxon_summary_call(
                "S_FM_E4",
                taxid=5207,
                scientific_name="Cryptococcus neoformans",
                kingdom_group="fungi",
                confidence_tier="high_confidence",
                tpm_nonhost_sum=180.0,
            ),
            make_taxon_summary_call(
                "S_FM_E4",
                taxid=5833,
                scientific_name="Plasmodium falciparum",
                kingdom_group="eukaryotic_parasite",
                confidence_tier="high_confidence",
                tpm_nonhost_sum=150.0,
            ),
            make_taxon_summary_call(
                "S_FM_E4",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                kingdom_group="bacteria",
                confidence_tier="high_confidence",
                tpm_nonhost_sum=120.0,
            ),
        ]
    )

    tax_path = write_json(tmp_path / "taxon_summary.json", calls)
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_FM_E4"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_FM_E4"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_e4"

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
    with (out_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        org_rows = list(csv.DictReader(fh, delimiter="\t"))
    by_taxid = {r["taxid"]: r for r in org_rows}
    assert by_taxid["5207"]["kingdom_group"] == "fungi"
    assert by_taxid["5207"]["call_tier"] == "CONFIRMED_PATHOGEN"
    assert by_taxid["5833"]["kingdom_group"] == "eukaryotic_parasite"
    assert by_taxid["5833"]["call_tier"] == "CONFIRMED_PATHOGEN"
    assert by_taxid["1313"]["kingdom_group"] == "bacteria"
    assert by_taxid["1313"]["call_tier"] == "CONFIRMED_PATHOGEN"

    html = validate_report_html(_find_html(out_dir, "S_FM_E4"))
    assert "Cryptococcus neoformans" in html
    assert "Plasmodium falciparum" in html
    assert "Streptococcus pneumoniae" in html


def test_t1_f7_03_non_dismissible_negative_result_invalidity_banner(tmp_path: Path) -> None:
    """T1-F7-03: can_certify_negative=False renders Negative-Result Invalidity Banner naming cause."""
    tax_path = write_json(tmp_path / "taxon_summary.json", [])
    qc_path = write_json(
        tmp_path / "host_qc.json",
        make_qc_status(
            "S_BANNER",
            ribo_depletion_status="FAIL",
            can_certify_negative=False,
            qc_flags=["RIBO_DEPLETION_FAILURE", "BATCH_CONTROLS_INCOMPLETE"],
        ),
    )
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_BANNER"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_banner"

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
    html = validate_report_html(_find_html(out_dir, "S_BANNER"), expect_invalidity_banner=True)
    assert "RIBO_DEPLETION_FAILURE" in html or "BATCH_CONTROLS_INCOMPLETE" in html


def test_t1_f7_04_quarantine_audit_drawer_segregation(tmp_path: Path) -> None:
    """T1-F7-04: HTML segregates quarantined calls into collapsible <details> Audit Drawer."""
    calls = [
        make_taxon_summary_call(
            "S_DRAWER",
            taxid=11072,
            scientific_name="Japanese encephalitis virus",
            kingdom_group="viruses",
            confidence_tier="high_confidence",
        ),
        make_taxon_summary_call(
            "S_DRAWER",
            taxid=1313,
            scientific_name="Streptococcus oralis",
            kingdom_group="bacteria",
            confidence_tier="low_confidence_candidate",
            clinical_context_flag="COMMENSAL_FLORA",
        ),
        make_taxon_summary_call(
            "S_DRAWER",
            taxid=928303,
            scientific_name="Hendra henipavirus",
            kingdom_group="viruses",
            confidence_tier="low_confidence_candidate",
            evidence_basis="read_only_verified",
            assembly_status="unassembled_read_rescue",
            total_reads_attributed=2,
        ),
        make_taxon_summary_call(
            "S_DRAWER",
            taxid=10359,
            scientific_name="Human betaherpesvirus 5",
            kingdom_group="viruses",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="VECTOR_OR_SPIKEIN_ARTIFACT",
        ),
        make_taxon_summary_call(
            "S_DRAWER",
            taxid=329,
            scientific_name="Ralstonia pickettii",
            kingdom_group="bacteria",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="INDEX_HOP_SUSPECT",
            donor_sample_id="Donor_1",
        ),
    ]
    tax_path = write_json(tmp_path / "taxon_summary.json", calls)
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_DRAWER"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_DRAWER"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_drawer"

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
    html = validate_report_html(_find_html(out_dir, "S_DRAWER"), expect_audit_drawer=True)
    details_idx = html.lower().find("<details")
    assert details_idx != -1
    assert "Human betaherpesvirus 5" in html[details_idx:]


def test_t1_f7_05_cohort_summary_tsv_and_embedded_provenance(tmp_path: Path) -> None:
    """T1-F7-05: Multi-sample batch report generates cohort_summary.tsv and embeds provenance.json."""
    t1 = write_json(tmp_path / "S1.taxon.json", [make_taxon_summary_call("S1", taxid=573)])
    t2 = write_json(tmp_path / "S2.taxon.json", [])
    q1 = write_json(tmp_path / "S1.qc.json", make_qc_status("S1"))
    q2 = write_json(
        tmp_path / "S2.qc.json",
        make_qc_status("S2", can_certify_negative=False, qc_flags=["BATCH_CONTROLS_INCOMPLETE"]),
    )
    c1 = write_json(tmp_path / "S1.ctx.json", make_sample_context("S1"))
    c2 = write_json(tmp_path / "S2.ctx.json", make_sample_context("S2"))
    prov = write_json(
        tmp_path / "provenance.json",
        make_provenance_bundle(manifest_sha256="b" * 64, batch_incomplete=True),
    )
    out_dir = tmp_path / "rep_cohort"

    res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(t1),
            "--taxon-summaries",
            str(t2),
            "--qc-statuses",
            str(q1),
            "--qc-statuses",
            str(q2),
            "--sample-contexts",
            str(c1),
            "--sample-contexts",
            str(c2),
            "--provenance",
            str(prov),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "cohort_summary.tsv").open("r", encoding="utf-8") as fh:
        cohort_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["sample_id"] for r in cohort_rows} == {"S1", "S2"}
    assert not (out_dir / "provenance.json").exists()
    for sid in ("S1", "S2"):
        rep = json.loads((out_dir / f"{sid}.sample_report.json").read_text(encoding="utf-8"))
        assert rep["provenance"]["manifest_sha256"] == "b" * 64
        assert rep["provenance"]["batch_incomplete"] is True


# ---------------------------------------------------------------------------
# F7: pathogen-disco report (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f7_01_empty_zero_taxon_completed_no_contigs(tmp_path: Path) -> None:
    """T2-F7-01: Empty 0-taxon sample exits 0, emitting valid light-mode HTML and 0-row TSV."""
    tax_path = write_json(
        tmp_path / "taxon_summary.json",
        {"status": "COMPLETED_NO_CONTIGS", "n_contigs": 0, "calls": []},
    )
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_ZERO"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_ZERO"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_zero"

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
    html = validate_report_html(_find_html(out_dir, "S_ZERO"), expect_invalidity_banner=False)
    assert "no pathogens" in html.lower() or "0" in html
    with (out_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []


def test_t2_f7_02_null_taxid_deleted_rendering(tmp_path: Path) -> None:
    """T2-F7-02: TaxonSummaryCall(taxid=None, unresolved_taxid_key='DELETED:888888') renders cleanly."""
    tax_path = write_json(
        tmp_path / "taxon_summary.json",
        [
            make_taxon_summary_call(
                "S_DEL",
                taxid=None,
                unresolved_taxid_key="DELETED:888888",
                scientific_name="Deleted entry 888888",
                kingdom_group="unclassified",
                confidence_tier="low_confidence_candidate",
            )
        ],
    )
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_DEL"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_DEL"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_del"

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
    html = validate_report_html(_find_html(out_dir, "S_DEL"))
    assert "DELETED:888888" in html or "Deleted entry 888888" in html


def test_t2_f7_03_html_xss_escaping_in_taxon_and_warnings(tmp_path: Path) -> None:
    """T2-F7-03: Special HTML characters (<script>, &) are escaped in sample_report.html."""
    tax_path = write_json(
        tmp_path / "taxon_summary.json",
        [
            make_taxon_summary_call(
                "S_XSS",
                taxid=573,
                scientific_name="Klebsiella <script>alert(1)</script> & sp.",
                warnings=["note_<img src=x onerror=alert(2)>"],
            )
        ],
    )
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_XSS"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_XSS"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_xss"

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
    html = _find_html(out_dir, "S_XSS").read_text(encoding="utf-8")
    assert "<script>alert(1)</script>" not in html
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in html


def test_t2_f7_04_missing_or_unreadable_input_fails_loud(tmp_path: Path) -> None:
    """T2-F7-04: Missing --taxon-summaries file exits non-zero cleanly."""
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_MISS"))
    res = run_cli(
        [
            "report",
            "--taxon-summaries",
            str(tmp_path / "does_not_exist.json"),
            "--qc-statuses",
            str(qc_path),
            "--out-dir",
            str(tmp_path / "rep_err"),
        ]
    )
    assert res.exit_code != 0


def test_t2_f7_05_rank_51_pathogen_retained_under_50_same_kingdom_artifacts(tmp_path: Path) -> None:
    """T2-F7-05: 50 high-TPM bacterial kitomes do not truncate rank-51 bacterial CONFIRMED_PATHOGEN."""
    calls = [
        make_taxon_summary_call(
            "S_51",
            taxid=20000 + i,
            scientific_name=f"Kitome_Bacterium_{i}",
            kingdom_group="bacteria",
            confidence_tier="flagged_artifact_or_background",
            quarantine_status="LIKELY_KITOME",
            tpm_nonhost_sum=5000.0 - i,
        )
        for i in range(50)
    ]
    calls.append(
        make_taxon_summary_call(
            "S_51",
            taxid=1313,
            scientific_name="Streptococcus pneumoniae",
            kingdom_group="bacteria",
            confidence_tier="high_confidence",
            quarantine_status="CLEAN",
            tpm_nonhost_sum=12.0,
        )
    )
    tax_path = write_json(tmp_path / "taxon_summary.json", calls)
    qc_path = write_json(tmp_path / "host_qc.json", make_qc_status("S_51"))
    ctx_path = write_json(tmp_path / "sample_context.json", make_sample_context("S_51"))
    prov_path = write_json(tmp_path / "provenance.json", make_provenance_bundle())
    out_dir = tmp_path / "rep_51"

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
    with (out_dir / "organism_summary.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 51
    assert any(r["taxid"] == "1313" and r["call_tier"] == "CONFIRMED_PATHOGEN" for r in rows)


# ---------------------------------------------------------------------------
# F8: pathogen-disco accounting (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f8_01_trace_only_fallback_computes_totals(tmp_path: Path) -> None:
    """T1-F8-01: trace.txt-only fallback succeeds and emits su_accounting_report.tsv & .json."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "101.gadi-pbs",
                "name": "QC_HOST (S1)",
                "duration": "10m",
                "realtime": "10m",
                "%cpu": "90.0%",
                "peak_rss": "2 GB",
            },
            {
                "task_id": "2",
                "native_id": "102.gadi-pbs",
                "name": "CONSENSUS (S1)",
                "duration": "20m",
                "realtime": "20m",
                "%cpu": "80.0%",
                "peak_rss": "4 GB",
            },
        ],
    )
    out_dir = tmp_path / "acct_trace"
    res = run_cli(["accounting", "--trace", str(trace), "--out-dir", str(out_dir)])
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["total_tasks"] == 2
    assert summary["completed_tasks"] == 2
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        assert len(list(csv.DictReader(fh, delimiter="\t"))) == 2


def test_t1_f8_02_qstat_low_efficiency_under_25pct_flagged(tmp_path: Path) -> None:
    """T1-F8-02: qstat job at 2.08% CPU and 2.08% RAM efficiency (<25%) is flagged over-allocated."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "201.gadi-pbs",
                "name": "ALIGN_CORE_NT (S1)",
                "duration": "2h",
                "realtime": "2h",
                "%cpu": "50.0%",
                "peak_rss": "8 GB",
            }
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat.json",
        {
            "201.gadi-pbs": {
                "queue": "hugemem",
                "Resource_List": {
                    "ncpus": 24,
                    "mem": "384gb",
                    "walltime": "04:00:00",
                    "jobfs": "50gb",
                },
                "resources_used": {
                    "cput": "01:00:00",
                    "walltime": "02:00:00",
                    "mem": "8gb",
                    "vmem": "10gb",
                    "jobfs": "2gb",
                },
            }
        },
    )
    out_dir = tmp_path / "acct_low"
    res = run_cli(
        ["accounting", "--trace", str(trace), "--qstat-json", str(qstat), "--out-dir", str(out_dir)]
    )
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["low_efficiency_processes"]
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows[0]["low_efficiency_flag"].lower() == "true"
    assert float(rows[0]["cpu_efficiency"]) == pytest.approx(1.0 / 48.0, abs=0.01)
    assert float(rows[0]["ram_efficiency"]) == pytest.approx(8.0 / 384.0, abs=0.01)


def test_t1_f8_03_nci_account_before_after_su_delta(tmp_path: Path) -> None:
    """T1-F8-03: --nci-account-before (1000.00) and --nci-account-after (1042.50) yields su_delta=42.50."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [{"task_id": "1", "native_id": "301.gadi-pbs", "name": "PREFLIGHT (S1)"}],
    )
    before = write_nci_account_txt(tmp_path / "before.txt", project="on47", used_su=1000.0)
    after = write_nci_account_txt(tmp_path / "after.txt", project="on47", used_su=1042.5)
    out_dir = tmp_path / "acct_nci"

    res = run_cli(
        [
            "accounting",
            "--trace",
            str(trace),
            "--nci-account-before",
            str(before),
            "--nci-account-after",
            str(after),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["su_balance_before"] == pytest.approx(1000.0)
    assert summary["su_balance_after"] == pytest.approx(1042.5)
    assert summary["su_delta"] == pytest.approx(42.5)


def test_t1_f8_04_healthy_efficiency_ge_25pct_not_flagged(tmp_path: Path) -> None:
    """T1-F8-04: 87.5% CPU and 75% RAM efficiency job is NOT flagged low_efficiency_flag."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "401.gadi-pbs",
                "name": "DIAMOND (S1)",
                "duration": "1h",
                "realtime": "1h",
                "%cpu": "700.0%",
                "peak_rss": "24 GB",
            }
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat.json",
        {
            "401.gadi-pbs": {
                "queue": "normal",
                "Resource_List": {
                    "ncpus": 8,
                    "mem": "32gb",
                    "walltime": "02:00:00",
                    "jobfs": "300gb",
                },
                "resources_used": {
                    "cput": "07:00:00",
                    "walltime": "01:00:00",
                    "mem": "24gb",
                    "vmem": "26gb",
                    "jobfs": "180gb",
                },
            }
        },
    )
    out_dir = tmp_path / "acct_ok"
    res = run_cli(
        ["accounting", "--trace", str(trace), "--qstat-json", str(qstat), "--out-dir", str(out_dir)]
    )
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["low_efficiency_processes"] == []
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows[0]["low_efficiency_flag"].lower() == "false"


def test_t1_f8_05_cached_vs_completed_task_counts(tmp_path: Path) -> None:
    """T1-F8-05: CACHED tasks with 0s duration are tallied separately without ZeroDivisionError."""
    trace = write_trace_txt(
        tmp_path / "trace.txt",
        [
            {
                "task_id": "1",
                "native_id": "-",
                "name": "QC_HOST (S1)",
                "status": "CACHED",
                "duration": "0ms",
                "realtime": "0ms",
                "%cpu": "0.0%",
                "peak_rss": "0",
            },
            {
                "task_id": "2",
                "native_id": "502.gadi-pbs",
                "name": "REPORT (S1)",
                "status": "COMPLETED",
                "duration": "5m",
                "realtime": "5m",
                "%cpu": "95.0%",
                "peak_rss": "1 GB",
            },
        ],
    )
    out_dir = tmp_path / "acct_cache"
    res = run_cli(["accounting", "--trace", str(trace), "--out-dir", str(out_dir)])
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["total_tasks"] == 2
    assert summary["cached_tasks"] == 1
    assert summary["completed_tasks"] == 1


# ---------------------------------------------------------------------------
# F8: pathogen-disco accounting (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f8_01_header_only_empty_trace_exits_0(tmp_path: Path) -> None:
    """T2-F8-01: Header-only 0-task trace.txt exits 0 and emits 0-row TSV."""
    trace = write_trace_txt(tmp_path / "trace_empty.txt", [])
    out_dir = tmp_path / "acct_empty"
    res = run_cli(["accounting", "--trace", str(trace), "--out-dir", str(out_dir)])
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["total_tasks"] == 0
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []


def test_t2_f8_02_zero_walltime_and_zero_mem_guard(tmp_path: Path) -> None:
    """T2-F8-02: 00:00:00 walltime and 0 requested mem do not raise ZeroDivisionError."""
    trace = write_trace_txt(
        tmp_path / "trace_zero.txt",
        [
            {
                "task_id": "1",
                "native_id": "601.gadi-pbs",
                "name": "FAST_STEP (S1)",
                "duration": "0ms",
                "realtime": "0ms",
                "%cpu": "0.0%",
                "peak_rss": "0",
            }
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat_zero.json",
        {
            "601.gadi-pbs": {
                "queue": "express",
                "Resource_List": {"ncpus": 0, "mem": "0b", "walltime": "00:00:00", "jobfs": "0b"},
                "resources_used": {
                    "cput": "00:00:00",
                    "walltime": "00:00:00",
                    "mem": "0b",
                    "vmem": "0b",
                    "jobfs": "0b",
                },
            }
        },
    )
    out_dir = tmp_path / "acct_zero"
    res = run_cli(
        ["accounting", "--trace", str(trace), "--qstat-json", str(qstat), "--out-dir", str(out_dir)]
    )
    assert res.exit_code == 0, res.output


def test_t2_f8_03_unit_normalization_kb_mb_gb_and_duration_formats(tmp_path: Path) -> None:
    """T2-F8-03: Mixed KB/MB/GB and Nextflow/PBS duration strings normalize consistently."""
    trace = write_trace_txt(
        tmp_path / "trace_units.txt",
        [
            {
                "task_id": "1",
                "native_id": "701.gadi-pbs",
                "name": "MEGAHIT (S1)",
                "duration": "1h 30m 5s",
                "realtime": "1h 30m",
                "%cpu": "400.0%",
                "peak_rss": "512 MB",
            }
        ],
    )
    qstat = write_qstat_json(
        tmp_path / "qstat_units.json",
        {
            "701.gadi-pbs": {
                "queue": "normal",
                "Resource_List": {
                    "ncpus": 4,
                    "mem": "10.5 GB",
                    "walltime": "12:00:00",
                    "jobfs": "1048576kb",
                },
                "resources_used": {
                    "cput": "03:00:00",
                    "walltime": "01:30:00",
                    "mem": "512mb",
                    "vmem": "1gb",
                    "jobfs": "100mb",
                },
            }
        },
    )
    out_dir = tmp_path / "acct_units"
    res = run_cli(
        ["accounting", "--trace", str(trace), "--qstat-json", str(qstat), "--out-dir", str(out_dir)]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "su_accounting_report.tsv").open("r", encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert float(row["mem_requested_gb"]) == pytest.approx(10.5, rel=1e-2)
    assert float(row["walltime_sec"]) == pytest.approx(5400.0, rel=1e-2)


def test_t2_f8_04_malformed_qstat_or_missing_trace_exits_1(tmp_path: Path) -> None:
    """T2-F8-04: Malformed qstat JSON or missing trace.txt fails with exit != 0."""
    res_missing = run_cli(
        [
            "accounting",
            "--trace",
            str(tmp_path / "missing_trace.txt"),
            "--out-dir",
            str(tmp_path / "out1"),
        ]
    )
    assert res_missing.exit_code != 0

    trace = write_trace_txt(tmp_path / "trace.txt", [{"task_id": "1", "native_id": "801.gadi-pbs"}])
    bad_qstat = tmp_path / "bad_qstat.json"
    bad_qstat.write_text("{not valid json", encoding="utf-8")
    res_bad_json = run_cli(
        [
            "accounting",
            "--trace",
            str(trace),
            "--qstat-json",
            str(bad_qstat),
            "--out-dir",
            str(tmp_path / "out2"),
        ]
    )
    assert res_bad_json.exit_code != 0


def test_t2_f8_05_failed_killed_tasks_exit_137_tallied(tmp_path: Path) -> None:
    """T2-F8-05: Failed/killed PBS tasks (exit=137, status=FAILED) are counted in failed_tasks."""
    trace = write_trace_txt(
        tmp_path / "trace_fail.txt",
        [
            {
                "task_id": "1",
                "native_id": "901.gadi-pbs",
                "name": "SPADES (S1)",
                "status": "FAILED",
                "exit": "137",
                "duration": "45m",
                "realtime": "45m",
                "%cpu": "100.0%",
                "peak_rss": "16 GB",
            },
            {
                "task_id": "2",
                "native_id": "902.gadi-pbs",
                "name": "SPADES (S2)",
                "status": "COMPLETED",
                "exit": "0",
                "duration": "20m",
                "realtime": "20m",
                "%cpu": "200.0%",
                "peak_rss": "8 GB",
            },
        ],
    )
    out_dir = tmp_path / "acct_fail"
    res = run_cli(["accounting", "--trace", str(trace), "--out-dir", str(out_dir)])
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "su_accounting_report.json").read_text(encoding="utf-8"))
    assert summary["failed_tasks"] == 1
    assert summary["completed_tasks"] == 1


# ---------------------------------------------------------------------------
# F9: pathogen-disco shadow-audit (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f9_01_concordant_call_classification(tmp_path: Path) -> None:
    """T1-F9-01: Matching v1.3.1 summary and v2.0 report taxid 573 categorizes CONCORDANT."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S1.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_kleb",
                "hit_source": "nt",
                "hit_sseqid": "CP_KPC2",
                "hit_stitle": "Klebsiella pneumoniae",
                "hit_staxid": "573",
                "hit_bitscore": "3900",
                "hit_evalue": "0.0",
                "hit_pident": "99.8",
                "hit_qlen": "2200",
                "hit_bits_per_bp": "1.77",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
            }
        ],
    )
    v2_rep = write_json(
        tmp_path / "S1.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S1",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call("S1", taxid=573, scientific_name="Klebsiella pneumoniae")
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_concordant"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S1",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    assert report["summary_counts"].get("CONCORDANT", 0) >= 1


def test_t1_f9_02_rescued_unassembled_and_top10_occlusion(tmp_path: Path) -> None:
    """T1-F9-02: Detects RESCUED_UNASSEMBLED (11072) and RESCUED_FROM_TOP10_OCCLUSION (5207)."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S2.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_crypto",
                "tpm_tpm": "180.0",
                "hit_source": "nt",
                "hit_staxid": "5207",
                "hit_s": "Cryptococcus neoformans",
                "hit_name": "Cryptococcus neoformans",
                "hit_bitscore": "2000",
                "hit_qlen": "4500",
                "hit_bits_per_bp": "0.44",
            }
        ],
    )
    v1_top10 = write_v1_top10_tsv(
        tmp_path / "S2.pipeline-top10.tsv",
        overall_rows=["k141_host_1\t5000.0\tHomo sapiens"],
    )
    v2_rep = write_json(
        tmp_path / "S2.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S2",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call(
                    "S2",
                    taxid=5207,
                    scientific_name="Cryptococcus neoformans",
                    kingdom_group="fungi",
                ),
                make_taxon_summary_call(
                    "S2",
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
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_rescue"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v1-summary",
            str(v1_top10),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S2",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in report["deltas"]}
    assert "RESCUED_UNASSEMBLED" in cats
    assert "RESCUED_FROM_TOP10_OCCLUSION" in cats


def test_t1_f9_03_quarantined_v1_false_positives_categorized(tmp_path: Path) -> None:
    """T1-F9-03: Classifies QUARANTINED_VECTOR_OR_SPIKEIN, KITOME, INDEX_HOP, EVE, and HOST_BLEED."""
    v1_rows = [
        {
            "contig_id": "c_vec",
            "hit_staxid": "10359",
            "hit_name": "Human betaherpesvirus 5",
            "hit_source": "nt",
        },
        {
            "contig_id": "c_kit",
            "hit_staxid": "329",
            "hit_name": "Ralstonia pickettii",
            "hit_source": "nt",
        },
        {
            "contig_id": "c_hop",
            "hit_staxid": "928303",
            "hit_name": "Hendra henipavirus",
            "hit_source": "nt",
        },
        {
            "contig_id": "c_eve",
            "hit_staxid": "186762",
            "hit_name": "Borna disease virus 1",
            "hit_source": "nt",
        },
        {
            "contig_id": "c_bleed",
            "hit_staxid": "746128",
            "hit_name": "Aspergillus fumigatus",
            "hit_source": "nr",
        },
    ]
    v1_sum = write_v1_pipeline_summary_tsv(tmp_path / "S3.pipeline-summary.tsv", v1_rows)
    v2_rep = write_json(
        tmp_path / "S3.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S3",
            "status": "COMPLETED",
            "n_contigs": 5,
            "calls": [],
            "quarantined_calls": [
                make_taxon_summary_call(
                    "S3",
                    taxid=10359,
                    scientific_name="Human betaherpesvirus 5",
                    kingdom_group="viruses",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="VECTOR_OR_SPIKEIN_ARTIFACT",
                ),
                make_taxon_summary_call(
                    "S3",
                    taxid=329,
                    scientific_name="Ralstonia pickettii",
                    kingdom_group="bacteria",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="LIKELY_KITOME",
                ),
                make_taxon_summary_call(
                    "S3",
                    taxid=928303,
                    scientific_name="Hendra henipavirus",
                    kingdom_group="viruses",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="INDEX_HOP_SUSPECT",
                ),
                make_taxon_summary_call(
                    "S3",
                    taxid=186762,
                    scientific_name="Borna disease virus 1",
                    kingdom_group="viruses",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="EVE_ARTIFACT",
                ),
                make_taxon_summary_call(
                    "S3",
                    taxid=746128,
                    scientific_name="Aspergillus fumigatus",
                    kingdom_group="fungi",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="HOST_EXON_BLEED",
                ),
            ],
        },
    )
    out_dir = tmp_path / "shadow_quar"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S3",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in report["deltas"]}
    assert {
        "QUARANTINED_VECTOR_OR_SPIKEIN",
        "QUARANTINED_KITOME",
        "QUARANTINED_INDEX_HOP",
        "QUARANTINED_EVE",
        "QUARANTINED_HOST_BLEED",
    }.issubset(cats)


def test_t1_f9_04_unit_bug_fixed_3x_aa_nt_inflation_detected(tmp_path: Path) -> None:
    """T1-F9-04: Detects 3x AA/NT nr_bits_per_kbp inflation (2000 vs 666.67) as UNIT_BUG_FIXED."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S4.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_unit",
                "length": "300",
                "nr_qlen": "100",
                "nr_bitscore": "200.0",
                "nr_bits_per_kbp": "2000.0",
                "nr_bits_per_bp": "2.0",
                "hit_source": "nr",
                "hit_staxid": "11072",
                "hit_bitscore": "200.0",
                "hit_qlen": "100",
                "hit_bits_per_bp": "2.0",
                "hit_name": "Japanese encephalitis virus",
            }
        ],
    )
    v2_rep = write_json(
        tmp_path / "S4.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S4",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call(
                    "S4",
                    taxid=11072,
                    scientific_name="Japanese encephalitis virus",
                    kingdom_group="viruses",
                    total_assembled_bp=300,
                    max_contig_len_bp=300,
                    evidence_basis="contig_nr_only",
                )
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_unit"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S4",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in report["deltas"]}
    assert "UNIT_BUG_FIXED" in cats


def test_t1_f9_05_rank_refined_marker_cap_and_gap_safe_lca(tmp_path: Path) -> None:
    """T1-F9-05: Candida 18S species->genus cap and Unclassified->species viral rescue log RANK_REFINED."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S5.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_18s",
                "hit_staxid": "5476",
                "hit_s": "Candida albicans",
                "hit_name": "Candida albicans",
                "hit_source": "nt",
            },
            {
                "contig_id": "k141_cov",
                "hit_staxid": "3406825",
                "hit_s": "Unclassified",
                "hit_name": "Unclassified",
                "hit_source": "nt",
            },
        ],
    )
    v2_rep = write_json(
        tmp_path / "S5.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S5",
            "status": "COMPLETED",
            "n_contigs": 2,
            "calls": [
                make_taxon_summary_call(
                    "S5",
                    taxid=5475,
                    scientific_name="Candida",
                    rank="genus",
                    kingdom_group="fungi",
                    confidence_tier="low_confidence_candidate",
                    evidence_basis="rrna_marker_only",
                ),
                make_taxon_summary_call(
                    "S5",
                    taxid=3406825,
                    scientific_name="Betacoronavirus pandemicum",
                    rank="species",
                    kingdom_group="viruses",
                    confidence_tier="high_confidence",
                ),
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_rank"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S5",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    cats = {d["delta_category"] for d in report["deltas"]}
    assert "RANK_REFINED" in cats


# ---------------------------------------------------------------------------
# F9: pathogen-disco shadow-audit (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f9_01_empty_v1_summary_and_empty_v2_report_exits_0(tmp_path: Path) -> None:
    """T2-F9-01: Header-only 65-col v1.3.1 TSV + 0-taxon v2.0 JSON exits 0 with 0-row delta TSV."""
    v1_sum = write_v1_pipeline_summary_tsv(tmp_path / "empty.pipeline-summary.tsv", [])
    v2_rep = write_json(
        tmp_path / "empty.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S_EMPTY",
            "status": "COMPLETED_NO_CONTIGS",
            "n_contigs": 0,
            "calls": [],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_empty"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S_EMPTY",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "shadow_delta_report.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []


def test_t2_f9_02_v1_staxid_na_blank_and_semicolon_handled(tmp_path: Path) -> None:
    """T2-F9-02: v1.3.1 hit_staxid values 'NA', '', and '562;623' parse without ValueError."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "semi.pipeline-summary.tsv",
        [
            {"contig_id": "c1", "hit_staxid": "NA", "hit_name": "Unclassified"},
            {"contig_id": "c2", "hit_staxid": "", "hit_name": "Unclassified"},
            {"contig_id": "c3", "hit_staxid": "562;623", "hit_name": "Escherichia coli"},
        ],
    )
    v2_rep = write_json(
        tmp_path / "semi.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S_SEMI",
            "status": "COMPLETED",
            "n_contigs": 3,
            "calls": [
                make_taxon_summary_call(
                    "S_SEMI", taxid=543, scientific_name="Enterobacteriaceae", rank="family"
                )
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_semi"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S_SEMI",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output


def test_t2_f9_03_malformed_v1_summary_missing_required_cols_exits_1(tmp_path: Path) -> None:
    """T2-F9-03: v1.3.1 TSV missing contig_id or hit_staxid raises SchemaValidationError (exit 1)."""
    bad_v1 = write_v1_pipeline_summary_tsv(
        tmp_path / "bad.pipeline-summary.tsv",
        [{"flag": "1"}],
        drop_cols=("contig_id", "hit_staxid"),
    )
    v2_rep = write_json(
        tmp_path / "S1.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S1",
            "status": "COMPLETED",
            "n_contigs": 0,
            "calls": [],
            "quarantined_calls": [],
        },
    )
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(bad_v1),
            "--v2-report",
            str(v2_rep),
            "--out-dir",
            str(tmp_path / "shadow_bad"),
        ]
    )
    assert res.exit_code != 0


def test_t2_f9_04_multi_sample_batch_shadow_audit_aggregation(tmp_path: Path) -> None:
    """T2-F9-04: Passing multiple --v1-summary and --v2-report files aggregates cohort counts."""
    v1_a = write_v1_pipeline_summary_tsv(
        tmp_path / "SA.pipeline-summary.tsv",
        [{"contig_id": "c1", "hit_staxid": "573", "hit_name": "Klebsiella pneumoniae"}],
    )
    v1_b = write_v1_pipeline_summary_tsv(
        tmp_path / "SB.pipeline-summary.tsv",
        [{"contig_id": "c2", "hit_staxid": "1313", "hit_name": "Streptococcus pneumoniae"}],
    )
    v2_a = write_json(
        tmp_path / "SA.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "SA",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [make_taxon_summary_call("SA", taxid=573)],
            "quarantined_calls": [],
        },
    )
    v2_b = write_json(
        tmp_path / "SB.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "SB",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call(
                    "SB", taxid=1313, scientific_name="Streptococcus pneumoniae"
                )
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_batch"

    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_a),
            "--v1-summary",
            str(v1_b),
            "--v2-report",
            str(v2_a),
            "--v2-report",
            str(v2_b),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    report = json.loads((out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"))
    assert len(report["samples_compared"]) == 2
    assert report["summary_counts"].get("CONCORDANT", 0) >= 2


def test_t2_f9_05_deleted_null_taxid_v2_vs_v1_unclassified(tmp_path: Path) -> None:
    """T2-F9-05: Quarantined/unresolved v2.0 record with taxid=None compares cleanly without TypeError."""
    v1_sum = write_v1_pipeline_summary_tsv(
        tmp_path / "S_DEL.pipeline-summary.tsv",
        [{"contig_id": "c_del", "hit_staxid": "888888", "hit_name": "Unclassified"}],
    )
    v2_rep = write_json(
        tmp_path / "S_DEL.sample_report.json",
        {
            "schema_version": "2.0",
            "sample_id": "S_DEL",
            "status": "COMPLETED",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call(
                    "S_DEL",
                    taxid=None,
                    unresolved_taxid_key="DELETED:888888",
                    scientific_name="Deleted TaxID 888888",
                    kingdom_group="unclassified",
                    confidence_tier="low_confidence_candidate",
                )
            ],
            "quarantined_calls": [],
        },
    )
    out_dir = tmp_path / "shadow_del"
    res = run_cli(
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--sample-id",
            "S_DEL",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
