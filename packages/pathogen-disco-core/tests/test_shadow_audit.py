"""Unit tests for v1.3.1 vs v2.0 shadow-mode delta audit (`consensus/shadow_audit.py`)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from pathogen_disco.cli import app
from pathogen_disco.consensus.shadow_audit import (
    _infer_v1_sample_id,
    emulate_pick_best,
    parse_v1_pipeline_summary,
    parse_v1_top10,
    run_shadow_audit,
)
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    ShadowDeltaCategory,
    TaxIDResolutionStatus,
    TaxonSummaryCall,
)

V1_65_COLS: tuple[str, ...] = (
    "contig_id",
    "flag",
    "coverage",
    "length",
    "reads_avg_fold",
    "reads_length_reads",
    "reads_plus_reads",
    "tpm_length_kal",
    "tpm_eff_length",
    "tpm_est_counts",
    "tpm_tpm",
    "nt_qlen",
    "nt_sseqid",
    "nt_stitle",
    "nt_pident",
    "nt_aln_len",
    "nt_evalue",
    "nt_bitscore",
    "nt_staxid",
    "nt_bits_per_bp",
    "nr_qlen",
    "nr_sseqid",
    "nr_stitle",
    "nr_pident",
    "nr_aln_len_aa",
    "nr_evalue",
    "nr_bitscore",
    "nr_staxid",
    "nr_bits_per_kbp",
    "nr_bits_per_bp",
    "nt_taxid",
    "nt_k",
    "nt_p",
    "nt_c",
    "nt_o",
    "nt_f",
    "nt_g",
    "nt_s",
    "nr_taxid",
    "nr_k",
    "nr_p",
    "nr_c",
    "nr_o",
    "nr_f",
    "nr_g",
    "nr_s",
    "lineage_consolidated",
    "hit_source",
    "hit_sseqid",
    "hit_stitle",
    "hit_staxid",
    "hit_bitscore",
    "hit_evalue",
    "hit_pident",
    "hit_qlen",
    "hit_bits_per_bp",
    "hit_k",
    "hit_p",
    "hit_c",
    "hit_o",
    "hit_f",
    "hit_g",
    "hit_s",
    "hit_name",
    "lineage_consolidated_hit",
)


def _write_v1_summary(path: Path, rows: list[dict[str, str]]) -> Path:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(V1_65_COLS), delimiter="\t")
        writer.writeheader()
        for row in rows:
            defaults = {c: "NA" for c in V1_65_COLS}
            defaults.update({"length": "1000", "tpm_tpm": "100.0"})
            defaults.update(row)
            writer.writerow(defaults)
    return path


def _make_v2_call(
    sample_id: str,
    *,
    taxid: int | None,
    scientific_name: str,
    rank: str = "species",
    kingdom_group: KingdomGroup = KingdomGroup.BACTERIA,
    confidence_tier: ConfidenceTier = ConfidenceTier.HIGH_CONFIDENCE,
    quarantine_status: QuarantineStatus = QuarantineStatus.CLEAN,
    evidence_basis: EvidenceBasis = EvidenceBasis.CONTIG_MULTI_MODALITY,
    assembly_status: str = "assembled",
    n_contigs: int = 1,
    unassembled_verified_reads: int = 0,
    total_reads_attributed: int = 100,
    unresolved_taxid_key: str | None = None,
    taxid_resolution_status: TaxIDResolutionStatus = TaxIDResolutionStatus.ACTIVE,
) -> dict[str, Any]:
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
        unassembled_verified_reads=unassembled_verified_reads,
        total_reads_attributed=total_reads_attributed,
    ).model_dump(mode="json")


def test_emulate_pick_best_tie_breaking_rules() -> None:
    """Emulates legacy merge_outputs.py:pick_best bitscore -> evalue -> pident -> prefer."""
    assert emulate_pick_best({"bitscore": 200}, None) == "nt"
    assert emulate_pick_best(None, {"bitscore": 200}) == "nr"
    assert emulate_pick_best(None, None) is None
    assert (
        emulate_pick_best(
            {"bitscore": 300, "evalue": 1e-5, "pident": 90},
            {"bitscore": 250, "evalue": 1e-9, "pident": 99},
        )
        == "nt"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 250, "evalue": 1e-5, "pident": 90},
            {"bitscore": 250, "evalue": 1e-10, "pident": 85},
        )
        == "nr"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 250, "evalue": 1e-5, "pident": 95},
            {"bitscore": 250, "evalue": 1e-5, "pident": 90},
        )
        == "nt"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 250, "evalue": 1e-5, "pident": 95},
            {"bitscore": 250, "evalue": 1e-5, "pident": 95},
            prefer="nt",
        )
        == "nt"
    )


def test_parse_v1_top10_awk_and_tabular_formats(tmp_path: Path) -> None:
    """Parses both real parse_mNGS.top10.awk output and tabular top10 test fixtures."""
    awk_top10 = tmp_path / "S1.pipeline-top10.tsv"
    awk_top10.write_text(
        "=== Global Metrics ===\n"
        "Total_Contigs\t2\n"
        "=== 1. Top 10 Contigs Overall (by TPM) ===\n"
        "ID: k141_1 | Kingdom: Bacteria | Length: 1500bp | TPM: 1200.5 | Hit: Klebsiella pneumoniae (nt) | Idnt: 99.8%\n"
        "=== 5. Top 10 Viral Contigs (by TPM) ===\n"
        "No explicitly annotated Viral contigs detected.\n",
        encoding="utf-8",
    )
    idx_awk = parse_v1_top10(awk_top10)
    assert "k141_1" in idx_awk.contig_ids
    assert "klebsiella pneumoniae" in idx_awk.taxon_names

    tab_top10 = tmp_path / "S2.pipeline-top10.tsv"
    tab_top10.write_text(
        "=== 1. Top 10 Contigs Overall (by TPM) ===\nk141_2\t5000.0\tHomo sapiens\n",
        encoding="utf-8",
    )
    idx_tab = parse_v1_top10(tab_top10)
    assert "k141_2" in idx_tab.contig_ids
    assert "homo sapiens" in idx_tab.taxon_names


def test_all_14_shadow_delta_categories_and_3x_unit_bug(tmp_path: Path) -> None:
    """Covers all 14 ShadowDeltaCategory classifications including 3x nr_bits_per_kbp bug."""
    v1_rows = [
        {
            "contig_id": "c_conc",
            "hit_source": "nt",
            "hit_staxid": "573",
            "hit_s": "Klebsiella pneumoniae",
            "hit_name": "Klebsiella pneumoniae",
        },
        {
            "contig_id": "c_occ",
            "hit_source": "nt",
            "hit_staxid": "5207",
            "hit_s": "Cryptococcus neoformans",
            "hit_name": "Cryptococcus neoformans",
            "tpm_tpm": "15.0",
        },
        {
            "contig_id": "c_vec",
            "hit_source": "nt",
            "hit_staxid": "10359",
            "hit_s": "Human betaherpesvirus 5",
            "hit_name": "Human betaherpesvirus 5",
        },
        {
            "contig_id": "c_kit",
            "hit_source": "nt",
            "hit_staxid": "329",
            "hit_s": "Ralstonia pickettii",
            "hit_name": "Ralstonia pickettii",
        },
        {
            "contig_id": "c_hop",
            "hit_source": "nt",
            "hit_staxid": "928303",
            "hit_s": "Hendra henipavirus",
            "hit_name": "Hendra henipavirus",
        },
        {
            "contig_id": "c_eve",
            "hit_source": "nt",
            "hit_staxid": "186762",
            "hit_s": "Borna disease virus 1",
            "hit_name": "Borna disease virus 1",
        },
        {
            "contig_id": "c_bleed",
            "hit_source": "nt",
            "hit_staxid": "746128",
            "hit_s": "Aspergillus fumigatus",
            "hit_name": "Aspergillus fumigatus",
        },
        {
            "contig_id": "c_db",
            "hit_source": "nt",
            "hit_staxid": "485",
            "hit_s": "Neisseria gonorrhoeae",
            "hit_name": "Neisseria gonorrhoeae",
        },
        {
            "contig_id": "c_chim",
            "hit_source": "nt",
            "hit_staxid": "11320",
            "hit_s": "Influenza A virus",
            "hit_name": "Influenza A virus",
        },
        {
            "contig_id": "c_unit",
            "length": "300",
            "nr_qlen": "100",
            "nr_bitscore": "200.0",
            "nr_bits_per_kbp": "2000.0",
            "nr_bits_per_bp": "2.0",
            "hit_source": "nr",
            "hit_staxid": "1313",
            "hit_s": "Streptococcus pneumoniae",
            "hit_name": "Streptococcus pneumoniae",
        },
        {
            "contig_id": "c_rank",
            "hit_source": "nt",
            "hit_staxid": "5476",
            "hit_s": "Candida albicans",
            "hit_name": "Candida albicans",
        },
        {
            "contig_id": "c_v1only",
            "hit_source": "nt",
            "hit_staxid": "999999",
            "hit_s": "Legacy phantom sp.",
            "hit_name": "Legacy phantom sp.",
        },
    ]
    v1_sum = _write_v1_summary(tmp_path / "S_ALL.pipeline-summary.tsv", v1_rows)
    v1_top10 = tmp_path / "S_ALL.pipeline-top10.tsv"
    v1_top10.write_text(
        "=== 1. Top 10 Contigs Overall (by TPM) ===\n"
        "c_conc\t1000.0\tKlebsiella pneumoniae\n"
        "c_vec\t900.0\tHuman betaherpesvirus 5\n"
        "c_kit\t800.0\tRalstonia pickettii\n"
        "c_hop\t700.0\tHendra henipavirus\n"
        "c_eve\t600.0\tBorna disease virus 1\n"
        "c_bleed\t500.0\tAspergillus fumigatus\n"
        "c_db\t400.0\tNeisseria gonorrhoeae\n"
        "c_chim\t300.0\tInfluenza A virus\n"
        "c_rank\t200.0\tCandida albicans\n",
        encoding="utf-8",
    )

    v2_rep = tmp_path / "S_ALL.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S_ALL",
                "status": "COMPLETED",
                "n_contigs": 12,
                "calls": [
                    _make_v2_call("S_ALL", taxid=573, scientific_name="Klebsiella pneumoniae"),
                    _make_v2_call(
                        "S_ALL",
                        taxid=5207,
                        scientific_name="Cryptococcus neoformans",
                        kingdom_group=KingdomGroup.FUNGI,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=1313,
                        scientific_name="Streptococcus pneumoniae",
                        evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=5475,
                        scientific_name="Candida",
                        rank="genus",
                        kingdom_group=KingdomGroup.FUNGI,
                        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                        evidence_basis=EvidenceBasis.RRNA_MARKER_ONLY,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=11072,
                        scientific_name="Japanese encephalitis virus",
                        kingdom_group=KingdomGroup.VIRUSES,
                        confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
                        evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
                        assembly_status="unassembled_read_rescue",
                        n_contigs=0,
                        unassembled_verified_reads=10,
                        total_reads_attributed=10,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=5833,
                        scientific_name="Plasmodium falciparum",
                        kingdom_group=KingdomGroup.EUK_PARASITE,
                    ),
                ],
                "quarantined_calls": [
                    _make_v2_call(
                        "S_ALL",
                        taxid=10359,
                        scientific_name="Human betaherpesvirus 5",
                        kingdom_group=KingdomGroup.VIRUSES,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=329,
                        scientific_name="Ralstonia pickettii",
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.LIKELY_KITOME,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=928303,
                        scientific_name="Hendra henipavirus",
                        kingdom_group=KingdomGroup.VIRUSES,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=186762,
                        scientific_name="Borna disease virus 1",
                        kingdom_group=KingdomGroup.VIRUSES,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.EVE_ARTIFACT,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=746128,
                        scientific_name="Aspergillus fumigatus",
                        kingdom_group=KingdomGroup.FUNGI,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.HOST_EXON_BLEED,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=485,
                        scientific_name="Neisseria gonorrhoeae",
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
                    ),
                    _make_v2_call(
                        "S_ALL",
                        taxid=11320,
                        scientific_name="Influenza A virus",
                        kingdom_group=KingdomGroup.VIRUSES,
                        confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                        quarantine_status=QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
                    ),
                ],
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "shadow_all"
    report = run_shadow_audit(
        v1_summary_paths=[v1_sum, v1_top10],
        v2_report_paths=[v2_rep],
        sample_id="S_ALL",
        out_dir=out_dir,
    )
    observed = {d["delta_category"] for d in report["deltas"]}
    expected = {cat.value for cat in ShadowDeltaCategory}
    assert observed == expected

    with (out_dir / "shadow_delta_report.tsv").open("r", encoding="utf-8") as fh:
        tsv_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(tsv_rows) == len(report["deltas"])


def test_semicolon_na_deleted_taxid_and_fail_loud_validation(tmp_path: Path) -> None:
    """Handles semicolon/NA staxids, DELETED:<id> matching, empty inputs, and malformed TSVs."""
    v1_sum = _write_v1_summary(
        tmp_path / "S_MIX.pipeline-summary.tsv",
        [
            {"contig_id": "c_na", "hit_staxid": "NA", "hit_name": "Unclassified"},
            {"contig_id": "c_blank", "hit_staxid": "", "hit_name": "Unclassified"},
            {
                "contig_id": "c_semi",
                "hit_staxid": "562;623",
                "hit_s": "Escherichia coli",
                "hit_name": "Escherichia coli",
            },
            {"contig_id": "c_del", "hit_staxid": "888888", "hit_name": "Unclassified"},
        ],
    )
    v2_rep = tmp_path / "S_MIX.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S_MIX",
                "status": "COMPLETED",
                "n_contigs": 4,
                "calls": [
                    _make_v2_call("S_MIX", taxid=562, scientific_name="Escherichia coli"),
                    _make_v2_call(
                        "S_MIX",
                        taxid=None,
                        unresolved_taxid_key="DELETED:888888",
                        taxid_resolution_status=TaxIDResolutionStatus.DELETED,
                        scientific_name="Deleted TaxID 888888",
                        kingdom_group=KingdomGroup.UNCLASSIFIED,
                        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                    ),
                ],
                "quarantined_calls": [],
            }
        ),
        encoding="utf-8",
    )
    out_dir = tmp_path / "shadow_mix"
    report = run_shadow_audit(
        v1_summary_paths=[v1_sum],
        v2_report_paths=[v2_rep],
        sample_id="S_MIX",
        out_dir=out_dir,
    )
    by_name = {d["scientific_name"]: d for d in report["deltas"]}
    assert by_name["Escherichia coli"]["delta_category"] == "CONCORDANT"
    assert by_name["Deleted TaxID 888888"]["delta_category"] == "RANK_REFINED"

    empty_v1 = _write_v1_summary(tmp_path / "empty.pipeline-summary.tsv", [])
    assert parse_v1_pipeline_summary(empty_v1) == []

    bad_v1 = tmp_path / "bad.pipeline-summary.tsv"
    bad_v1.write_text("contig_id\tflag\nc1\t1\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        parse_v1_pipeline_summary(bad_v1)

    ragged_v1 = tmp_path / "ragged.pipeline-summary.tsv"
    ragged_v1.write_text("contig_id\thit_staxid\nc1\t573\textra\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        parse_v1_pipeline_summary(ragged_v1)

    with pytest.raises(FileNotFoundError):
        run_shadow_audit(v1_summary_paths=[tmp_path / "missing.tsv"], out_dir=tmp_path / "err")


def test_shadow_audit_cli_integration(tmp_path: Path) -> None:
    """CLI `pathogen-disco shadow-audit` runs cleanly via Typer CliRunner."""
    v1_sum = _write_v1_summary(
        tmp_path / "SA.pipeline-summary.tsv",
        [
            {
                "contig_id": "c1",
                "hit_staxid": "573",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
            }
        ],
    )
    v2_rep = tmp_path / "SA.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "SA",
                "status": "COMPLETED",
                "n_contigs": 1,
                "calls": [_make_v2_call("SA", taxid=573, scientific_name="Klebsiella pneumoniae")],
                "quarantined_calls": [],
            }
        ),
        encoding="utf-8",
    )
    out_dir = tmp_path / "cli_shadow"
    runner = CliRunner()
    res = runner.invoke(
        app,
        [
            "shadow-audit",
            "--v1-summary",
            str(v1_sum),
            "--v2-report",
            str(v2_rep),
            "--out-dir",
            str(out_dir),
        ],
    )
    assert res.exit_code == 0, res.output
    assert (out_dir / "shadow_delta_report.json").is_file()
    assert (out_dir / "shadow_delta_report.tsv").is_file()


def test_bannerless_top10_awk_and_tabular_plus_generic_filename_pairing(tmp_path: Path) -> None:
    """Bannerless top10 files parse cleanly and generic v1 filenames pair to a single v2 sample."""
    bannerless_tab = tmp_path / "pipeline-top10.tsv"
    bannerless_tab.write_text(
        "c_in\t500.0\tKlebsiella pneumoniae\n",
        encoding="utf-8",
    )
    idx_tab = parse_v1_top10(bannerless_tab)
    assert "c_in" in idx_tab.contig_ids
    assert "klebsiella pneumoniae" in idx_tab.taxon_names

    bannerless_awk = tmp_path / "top10.tsv"
    bannerless_awk.write_text(
        "ID: c_awk | Hit: Streptococcus pneumoniae (nt)\n",
        encoding="utf-8",
    )
    idx_awk = parse_v1_top10(bannerless_awk)
    assert "c_awk" in idx_awk.contig_ids
    assert "streptococcus pneumoniae" in idx_awk.taxon_names

    for generic_name in (
        "pipeline-summary.tsv",
        "pipeline-top10.tsv",
        "pipeline-consolidated.tsv",
        "summary.tsv",
        "top10.tsv",
    ):
        assert _infer_v1_sample_id(tmp_path / generic_name) is None

    v1_sum = _write_v1_summary(
        tmp_path / "pipeline-summary.tsv",
        [
            {
                "contig_id": "c_in",
                "hit_source": "nt",
                "hit_staxid": "573",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
                "tpm_tpm": "500.0",
            },
            {
                "contig_id": "c_occ",
                "hit_source": "nt",
                "hit_staxid": "5207",
                "hit_s": "Cryptococcus neoformans",
                "hit_name": "Cryptococcus neoformans",
                "tpm_tpm": "NaN",
            },
        ],
    )
    v2_rep = tmp_path / "S1.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S1",
                "status": "COMPLETED",
                "n_contigs": 2,
                "calls": [
                    _make_v2_call("S1", taxid=573, scientific_name="Klebsiella pneumoniae"),
                    _make_v2_call(
                        "S1",
                        taxid=5207,
                        scientific_name="Cryptococcus neoformans",
                        kingdom_group=KingdomGroup.FUNGI,
                    ),
                ],
                "quarantined_calls": [],
            }
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "shadow_generic"
    report = run_shadow_audit(
        v1_summary_paths=[v1_sum, bannerless_tab],
        v2_report_paths=[v2_rep],
        sample_id=None,
        out_dir=out_dir,
    )
    assert report["samples_compared"] == ["S1"]
    by_taxid = {d["taxid"]: d for d in report["deltas"]}
    assert by_taxid[573]["delta_category"] == "CONCORDANT"
    assert by_taxid[5207]["delta_category"] == "RESCUED_FROM_TOP10_OCCLUSION"

    def _reject_nonfinite(constant: str) -> Any:
        raise ValueError(f"Non-standard JSON constant: {constant}")

    json.loads(
        (out_dir / "shadow_delta_report.json").read_text(encoding="utf-8"),
        parse_constant=_reject_nonfinite,
    )


def test_emulate_pick_best_nan_and_one_sided_metrics() -> None:
    """Rejects NaN/inf and honors one-sided bitscore/evalue/pident precedence per merge_outputs.py."""
    assert (
        emulate_pick_best(
            {"bitscore": 100, "evalue": 1e-5, "pident": 90},
            {"bitscore": None, "evalue": 1e-5, "pident": 90},
            prefer="nr",
        )
        == "nt"
    )
    assert (
        emulate_pick_best(
            {"bitscore": "NA", "evalue": "1e-5"},
            {"bitscore": "100"},
            prefer="nt",
        )
        == "nr"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 100, "evalue": 1e-5, "pident": 90},
            {"bitscore": "NaN", "evalue": 1e-5, "pident": 90},
            prefer="nr",
        )
        == "nt"
    )
    assert (
        emulate_pick_best(
            {"bitscore": float("inf"), "evalue": 1e-5, "pident": 90},
            {"bitscore": 100, "evalue": 1e-5, "pident": 90},
            prefer="nt",
        )
        == "nr"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 200, "evalue": None, "pident": 99},
            {"bitscore": 200, "evalue": 1e-4, "pident": 80},
            prefer="nt",
        )
        == "nr"
    )
    assert (
        emulate_pick_best(
            {"bitscore": 200, "evalue": 1e-5, "pident": 90},
            {"bitscore": 200, "evalue": 1e-5, "pident": None},
            prefer="nr",
        )
        == "nt"
    )


def test_bannerless_three_col_headered_top10_in_run_shadow_audit(tmp_path: Path) -> None:
    """Bannerless 3-column headered pipeline-top10.tsv routes as top10 and yields CONCORDANT."""
    v1_sum = _write_v1_summary(
        tmp_path / "S1.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_1",
                "hit_source": "nt",
                "hit_staxid": "573",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
                "tpm_tpm": "500.0",
            }
        ],
    )
    v1_top10 = tmp_path / "S1.pipeline-top10.tsv"
    v1_top10.write_text(
        "contig_id\ttpm\thit_name\nk141_1\t500.0\tKlebsiella pneumoniae\n",
        encoding="utf-8",
    )
    v2_rep = tmp_path / "S1.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S1",
                "status": "COMPLETED",
                "n_contigs": 1,
                "calls": [_make_v2_call("S1", taxid=573, scientific_name="Klebsiella pneumoniae")],
                "quarantined_calls": [],
            }
        ),
        encoding="utf-8",
    )

    report = run_shadow_audit(
        v1_summary_paths=[v1_sum, v1_top10],
        v2_report_paths=[v2_rep],
        sample_id="S1",
        out_dir=tmp_path / "shadow_headered_top10",
    )
    assert report["total_deltas"] == 1
    delta = report["deltas"][0]
    assert delta["v1_top10_included"] is True
    assert delta["delta_category"] == "CONCORDANT"


def test_malformed_three_col_summary_with_numeric_row_fails_loud(tmp_path: Path) -> None:
    """3-column malformed summary missing hit_staxid with numeric col2 fails loud in run_shadow_audit."""
    v1_valid = _write_v1_summary(
        tmp_path / "S1.pipeline-summary.tsv",
        [
            {
                "contig_id": "k141_1",
                "hit_source": "nt",
                "hit_staxid": "573",
                "hit_s": "Klebsiella pneumoniae",
                "hit_name": "Klebsiella pneumoniae",
                "tpm_tpm": "500.0",
            }
        ],
    )
    v2_rep = tmp_path / "S1.sample_report.json"
    v2_rep.write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "sample_id": "S1",
                "status": "COMPLETED",
                "n_contigs": 1,
                "calls": [_make_v2_call("S1", taxid=573, scientific_name="Klebsiella pneumoniae")],
                "quarantined_calls": [],
            }
        ),
        encoding="utf-8",
    )

    malformed_content = "contig_id\tlength\tnt_staxid\nk141_1\t1200\t573\n"
    for idx, filename in enumerate(("S2.pipeline-summary.tsv", "malformed_input.tsv")):
        bad_summary = tmp_path / filename
        bad_summary.write_text(malformed_content, encoding="utf-8")

        with pytest.raises(SchemaValidationError, match="hit_staxid"):
            run_shadow_audit(
                v1_summary_paths=[bad_summary],
                v2_report_paths=[v2_rep],
                sample_id="S1",
                out_dir=tmp_path / f"out_alone_{idx}",
            )

        with pytest.raises(SchemaValidationError, match="hit_staxid"):
            run_shadow_audit(
                v1_summary_paths=[v1_valid, bad_summary],
                v2_report_paths=[v2_rep],
                out_dir=tmp_path / f"out_paired_{idx}",
            )
