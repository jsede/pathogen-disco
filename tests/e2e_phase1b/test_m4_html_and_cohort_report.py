"""M4 Phase 1b E2E tests for offline sample HTML, cohort_report.html, and BATCH_QC -> FINAL_REPORT wiring."""

from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path
from typing import Any

from conftest import (
    _core_src_on_sys_path,
    find_stub_manifest,
    find_stub_samplesheet,
    run_nextflow_stub,
)

_FORBIDDEN_JS_SINKS = (
    "innerHTML",
    "outerHTML",
    "insertAdjacentHTML",
    "document.write",
    "eval(",
    "new Function",
)
_FORBIDDEN_EXTERNAL = ("http://", "https://", "//cdn", "@import url")
_BANNED_INACTIVE_BANNER_TOKENS = (
    "negative-result invalidity",
    "negative result invalid",
    "cannot certify negative",
    "can_certify_negative",
    "invalidity-banner",
    "wildlife qc sensitivity advisory",
    "wildlife-advisory-banner",
)


def _assert_offline_light_arial_html(html_path: Path, *, expect_details: bool) -> str:
    text = html_path.read_text(encoding="utf-8")
    low = text.lower()
    assert "<!doctype html>" in low
    assert "<html" in low and "<head" in low and "<style" in low and "<body" in low
    assert re.search(r"body\s*\{[^}]*font-family:\s*arial\b", text, flags=re.IGNORECASE | re.DOTALL)
    assert re.search(
        r"body\s*\{[^}]*background-color:\s*#ffffff\b", text, flags=re.IGNORECASE | re.DOTALL
    )
    assert re.search(r"body\s*\{[^}]*color:\s*#111827\b", text, flags=re.IGNORECASE | re.DOTALL)
    assert "@media" not in low or "prefers-color-scheme: dark" not in low
    for tok in _FORBIDDEN_EXTERNAL:
        assert tok not in low, f"Unexpected external token {tok!r} in {html_path}"
    for sink in _FORBIDDEN_JS_SINKS:
        assert sink not in text, f"Unexpected unsafe JS sink {sink!r} in {html_path}"
    if expect_details:
        assert "<details" in low
    return text


def _extract_json_script(html_text: str, script_id: str) -> dict[str, Any]:
    m = re.search(
        rf'<script id="{re.escape(script_id)}" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m is not None, f"Missing <script id={script_id!r}>"
    parsed: dict[str, Any] = json.loads(m.group(1))
    return parsed


def _write_dummy_fastq_gz(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("@r1/1\nACGTACGTACGT\n+\nFFFFFFFFFFFF\n")
    return path


def test_m4_e2e_clinical_rna_cohort_report_and_batch_qc_wiring(tmp_path: Path) -> None:
    """Clinical RNA -stub-run wires BATCH_QC.out.summary -> FINAL_REPORT and emits cohort_report.html."""
    _core_src_on_sys_path()
    from pathogen_disco.reporting.exporter import COHORT_SUMMARY_COLS

    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "clin_rna",
        extra_args=("--publish_mode", "minimal"),
    )
    assert res.returncode == 0, f"Clinical RNA -stub-run failed:\n{res.stdout}\n{res.stderr}"

    report_dir = res.outdir / "report"
    bqc_summary = json.loads(
        (res.outdir / "batch_qc" / "batch_qc_summary.json").read_text(encoding="utf-8")
    )

    cohort_html_path = report_dir / "cohort_report.html"
    assert cohort_html_path.is_file()
    cohort_html = _assert_offline_light_arial_html(cohort_html_path, expect_details=False)
    for tok in _BANNED_INACTIVE_BANNER_TOKENS:
        assert tok not in cohort_html.lower()

    cohort_data = _extract_json_script(cohort_html, "pd-cohort-data")
    assert cohort_data["batch"]["bid"] == bqc_summary["batch_id"]
    assert cohort_data["batch"]["n_comp"] == bqc_summary["n_samples_completed"]
    assert cohort_data["batch"]["n_ntcs"] == bqc_summary["n_ntcs"]
    assert cohort_data["batch"]["ci"] == bqc_summary["controls_incomplete"]

    with (report_dir / "cohort_summary.tsv").open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == list(COHORT_SUMMARY_COLS)
        cohort_rows = list(reader)
    assert len(cohort_rows) == bqc_summary["n_samples_completed"]
    for row in cohort_rows:
        sid = row["sample_id"]
        assert row["sample_report_html"] == f"{sid}.sample_report.html"
        assert row["sample_report_json"] == f"{sid}.sample_report.json"

    for sample_rec in cohort_data["samples"]:
        sid = sample_rec["sid"]
        ctx = json.loads(
            (res.outdir / "qc" / f"{sid}.sample_context.json").read_text(encoding="utf-8")
        )
        assert "post_fastp_read_pairs" in ctx
        s_html = _assert_offline_light_arial_html(
            report_dir / sample_rec["html"], expect_details=True
        )
        assert "<svg " in s_html
        assert 'id="pd-tabs"' in s_html
        details_idx = s_html.lower().find("<details")
        pd_idx = s_html.find('<script id="pd-data"')
        assert details_idx != -1 and pd_idx > details_idx
        pd_data = _extract_json_script(s_html, "pd-data")
        assert pd_data["meta"]["sid"] == sid


def test_m4_e2e_wildlife_rna_and_single_sample_dna_reports(tmp_path: Path) -> None:
    """Wildlife RNA cohort and 1-sample wildlife DNA -stub-run emit valid sample + cohort HTML."""
    manifest = find_stub_manifest()

    wild_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="wildlife", input_type="rna"),
        manifest=manifest,
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path / "wild_rna",
    )
    assert wild_res.returncode == 0, f"Wildlife RNA failed:\n{wild_res.stdout}\n{wild_res.stderr}"
    assert (wild_res.outdir / "report" / "cohort_report.html").is_file()
    _assert_offline_light_arial_html(
        wild_res.outdir / "report" / "cohort_report.html", expect_details=False
    )

    fq1 = _write_dummy_fastq_gz(tmp_path / "reads" / "GOOSE_R1.fastq.gz")
    fq2 = _write_dummy_fastq_gz(tmp_path / "reads" / "GOOSE_R2.fastq.gz")
    one_sheet = tmp_path / "one_wildlife_dna.csv"
    one_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"GOOSE,{fq1},{fq2},batch_one,Anser_anser,8843,L001,ATTACTCG,TATAGCCT,false,3",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    one_res = run_nextflow_stub(
        samplesheet=one_sheet,
        manifest=manifest,
        mode="wildlife",
        input_type="dna",
        tmp_path=tmp_path / "one_dna",
    )
    assert one_res.returncode == 0, (
        f"1-sample wildlife DNA failed:\n{one_res.stdout}\n{one_res.stderr}"
    )
    one_cohort = one_res.outdir / "report" / "cohort_report.html"
    assert one_cohort.is_file()
    c_text = _assert_offline_light_arial_html(one_cohort, expect_details=False)
    c_data = _extract_json_script(c_text, "pd-cohort-data")
    assert c_data["batch"]["n_comp"] == 1
    assert c_data["batch"]["n_ntcs"] == 0
    _assert_offline_light_arial_html(
        one_res.outdir / "report" / "GOOSE.sample_report.html", expect_details=True
    )
