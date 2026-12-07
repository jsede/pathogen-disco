"""Unit tests for cohort-level batch-qc barrier (M3)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from tests.e2e.conftest import (
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    write_ani_matrix_tsv,
    write_batch_manifest_tsv,
    write_json,
)

from pathogen_disco.consensus.batch_qc import (
    _load_batch_manifest,
    _student_t_one_sided_pvalue,
    run_batch_qc,
)
from pathogen_disco.schemas.config import RunMode
from pathogen_disco.schemas.reports import ConfidenceTier, QuarantineStatus


def test_batch_qc_r_ntc_kitome_and_null_taxid_passthrough(tmp_path: Path) -> None:
    """R_NTC < 2.0 quarantines LIKELY_KITOME; 2..10 flags POSSIBLE_KITOME; >=10 CLEAN; None taxid safe."""
    s_tax = write_json(
        tmp_path / "S1.taxon.json",
        [
            make_taxon_summary_call(
                "S1", taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=45.0
            ),
            make_taxon_summary_call(
                "S1", taxid=1747, scientific_name="Cutibacterium acnes", rpm_total_reads=40.0
            ),
            make_taxon_summary_call(
                "S1", taxid=1313, scientific_name="Streptococcus pneumoniae", rpm_total_reads=500.0
            ),
            make_taxon_summary_call(
                "S1",
                taxid=11072,
                scientific_name="JEV",
                kingdom_group="viruses",
                rpm_total_reads=50.0,
            ),
            make_taxon_summary_call(
                "S1",
                taxid=None,
                unresolved_taxid_key="DELETED:888888",
                scientific_name="Deleted Taxon",
                kingdom_group="unclassified",
                confidence_tier="low_confidence_candidate",
                rpm_total_reads=5.0,
            ),
        ],
    )
    ntc_tax = write_json(
        tmp_path / "NTC.taxon.json",
        [
            make_taxon_summary_call(
                "NTC", taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=50.0
            ),
            make_taxon_summary_call(
                "NTC", taxid=1747, scientific_name="Cutibacterium acnes", rpm_total_reads=10.0
            ),
            make_taxon_summary_call(
                "NTC", taxid=1313, scientific_name="Streptococcus pneumoniae", rpm_total_reads=10.0
            ),
        ],
    )
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S1",
                "i7_index": "AAAA",
                "i5_index": "TTTT",
                "is_negative_control": False,
            },
            {
                "sample_id": "NTC",
                "i7_index": "CCCC",
                "i5_index": "GGGG",
                "is_negative_control": True,
            },
        ],
    )
    out_dir = tmp_path / "bqc_out"
    calls, _, summary = run_batch_qc(
        batch_id="B1",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[s_tax, ntc_tax],
        qc_status_paths=[
            write_json(tmp_path / "S1.qc.json", make_qc_status("S1")),
            write_json(tmp_path / "NTC.qc.json", make_qc_status("NTC")),
        ],
        batch_manifest_path=manifest,
        out_dir=out_dir,
    )
    assert summary["batch_incomplete"] is False
    s1_by_tid = {c.taxid: c for c in calls if c.sample_id == "S1"}
    assert s1_by_tid[329].quarantine_status == QuarantineStatus.LIKELY_KITOME
    assert s1_by_tid[329].batch_ntc_ratio == pytest.approx(0.9)
    assert s1_by_tid[1747].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert s1_by_tid[1747].batch_ntc_ratio == pytest.approx(4.0)
    assert s1_by_tid[1313].quarantine_status == QuarantineStatus.CLEAN
    assert s1_by_tid[1313].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    assert s1_by_tid[11072].quarantine_status == QuarantineStatus.CLEAN
    assert s1_by_tid[None].unresolved_taxid_key == "DELETED:888888"
    assert (out_dir / "S1.taxon_summary.json").is_file()
    assert (out_dir / "S1.host_qc.json").is_file()
    assert (out_dir / "batch_qc_summary.json").is_file()


def test_batch_qc_decontam_frequency_vs_positive_correlation(tmp_path: Path) -> None:
    """decontam catches inverse DNA-concentration correlation (p<0.05) across >=3 NTCs, skips true positive."""
    tax_paths: list[Path] = []
    qc_paths: list[Path] = []
    ctx_paths: list[Path] = []
    manifest_rows: list[dict[str, object]] = []

    for i in range(1, 4):
        sid = f"NTC_{i}"
        tax_paths.append(
            write_json(
                tmp_path / f"{sid}.taxon.json",
                [
                    make_taxon_summary_call(
                        sid, taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=10.0
                    )
                ],
            )
        )
        qc_paths.append(write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid)))
        ctx_paths.append(
            write_json(
                tmp_path / f"{sid}.ctx.json", make_sample_context(sid, is_negative_control=True)
            )
        )
        manifest_rows.append(
            {"sample_id": sid, "is_negative_control": True, "input_dna_rna_ng_ul": 0.05}
        )

    concs = [50.0, 20.0, 5.0, 1.0, 0.2]
    ral_rpms = [5.0, 12.0, 60.0, 250.0, 900.0]
    true_rpms = [800.0, 600.0, 400.0, 200.0, 100.0]  # Positive with conc -> NOT kitome
    for idx, (conc, ral_r, true_r) in enumerate(
        zip(concs, ral_rpms, true_rpms, strict=True), start=1
    ):
        sid = f"CSF_{idx}"
        tax_paths.append(
            write_json(
                tmp_path / f"{sid}.taxon.json",
                [
                    make_taxon_summary_call(
                        sid, taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=ral_r
                    ),
                    make_taxon_summary_call(
                        sid,
                        taxid=1313,
                        scientific_name="Streptococcus pneumoniae",
                        rpm_total_reads=true_r,
                    ),
                ],
            )
        )
        qc_paths.append(write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid)))
        ctx_paths.append(
            write_json(
                tmp_path / f"{sid}.ctx.json", make_sample_context(sid, specimen_class="sterile")
            )
        )
        manifest_rows.append(
            {"sample_id": sid, "is_negative_control": False, "input_dna_rna_ng_ul": conc}
        )

    calls, _, _ = run_batch_qc(
        batch_id="B_DEC",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        sample_context_paths=ctx_paths,
        batch_manifest_path=write_batch_manifest_tsv(tmp_path / "bm.tsv", manifest_rows),
    )
    csf5 = {c.taxid: c for c in calls if c.sample_id == "CSF_5"}
    # Even though CSF_5 has R_NTC=90.0 >= 10, decontam flags the inverse concentration contaminant
    assert csf5[329].quarantine_status == QuarantineStatus.LIKELY_KITOME
    assert "decontam_frequency_contaminant" in csf5[329].warnings
    assert csf5[1313].quarantine_status == QuarantineStatus.CLEAN


def test_batch_qc_fm_d3_and_fm_t2_5_raw_read_index_hopping_boundaries(tmp_path: Path) -> None:
    """Raw-read bleed b_raw (<=0.02 UDI, <=0.05 shared arm) + ANI >= 99.8% catches low-depth victim."""
    tax_paths = [
        write_json(
            tmp_path / "Donor.taxon.json",
            [
                make_taxon_summary_call(
                    "Donor",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=100_000,
                    rpm_total_reads=5000.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Victim_UDI.taxon.json",
            [
                make_taxon_summary_call(
                    "Victim_UDI",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=200,
                    rpm_total_reads=400.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Victim_Comb.taxon.json",
            [
                make_taxon_summary_call(
                    "Victim_Comb",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=3_500,
                    rpm_total_reads=350.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Outbreak_UDI.taxon.json",
            [
                make_taxon_summary_call(
                    "Outbreak_UDI",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=3_500,
                    rpm_total_reads=350.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Div_ANI.taxon.json",
            [
                make_taxon_summary_call(
                    "Div_ANI",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=200,
                    rpm_total_reads=400.0,
                )
            ],
        ),
    ]
    qc_paths = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Donor", "Victim_UDI", "Victim_Comb", "Outbreak_UDI", "Div_ANI")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_hop.tsv",
        [
            {"sample_id": "Donor", "flowcell_lane": "L001", "i7_index": "AAAA", "i5_index": "TTTT"},
            {
                "sample_id": "Victim_UDI",
                "flowcell_lane": "L001",
                "i7_index": "BBBB",
                "i5_index": "CCCC",
            },
            {
                "sample_id": "Victim_Comb",
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "DDDD",
            },
            {
                "sample_id": "Outbreak_UDI",
                "flowcell_lane": "L001",
                "i7_index": "EEEE",
                "i5_index": "FFFF",
            },
            {
                "sample_id": "Div_ANI",
                "flowcell_lane": "L001",
                "i7_index": "GGGG",
                "i5_index": "HHHH",
            },
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani.tsv",
        [
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Victim_UDI",
                "ani_pct": 99.8,
                "snp_diff": 0,
            },
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Victim_Comb",
                "ani_pct": 100.0,
                "snp_diff": 0,
            },
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Outbreak_UDI",
                "ani_pct": 100.0,
                "snp_diff": 0,
            },
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Div_ANI",
                "ani_pct": 99.7,
                "snp_diff": 2,
            },
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_HOP",
        mode=RunMode.WILDLIFE,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        batch_manifest_path=manifest,
        ani_matrix_path=ani,
    )
    by_sid = {c.sample_id: c for c in calls}
    assert by_sid["Victim_UDI"].quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
    assert by_sid["Victim_UDI"].batch_lane_max_ratio == pytest.approx(0.002)
    assert by_sid["Victim_Comb"].quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
    assert "shared_index_arm_with_donor:Donor" in by_sid["Victim_Comb"].warnings
    assert by_sid["Outbreak_UDI"].quarantine_status == QuarantineStatus.CLEAN
    assert by_sid["Div_ANI"].quarantine_status == QuarantineStatus.CLEAN


def test_batch_qc_partial_batch_controls_incomplete_and_coi_sex_propagation(tmp_path: Path) -> None:
    """Missing/failed sample requires allow_partial_batch; 0/failed clinical NTC caps HIGH->MODERATE; COI/sex propagate."""
    s1_tax = write_json(
        tmp_path / "S1.taxon.json",
        [make_taxon_summary_call("S1", taxid=573, confidence_tier="high_confidence")],
    )
    s1_qc = write_json(
        tmp_path / "S1.qc.json",
        make_qc_status("S1", qc_flags=["HOST_COI_MISMATCH", "SEX_DISCORDANCE"]),
    )
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_part.tsv",
        [
            {"sample_id": "S1", "status": "COMPLETED", "is_negative_control": False},
            {"sample_id": "NTC_FAIL", "status": "FAILED", "is_negative_control": True},
        ],
    )
    with pytest.raises(ValueError, match="Incomplete batch"):
        run_batch_qc(
            batch_id="B_PART",
            mode=RunMode.CLINICAL,
            taxon_summary_paths=[s1_tax],
            qc_status_paths=[s1_qc],
            batch_manifest_path=manifest,
            allow_partial_batch=False,
        )

    out_dir = tmp_path / "bqc_part"
    calls, qcs, summary = run_batch_qc(
        batch_id="B_PART",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[s1_tax],
        qc_status_paths=[s1_qc],
        batch_manifest_path=manifest,
        allow_partial_batch=True,
        out_dir=out_dir,
    )
    assert summary["batch_incomplete"] is True
    assert summary["controls_incomplete"] is True
    assert "S1" in summary["coi_mismatches"]
    assert "S1" in summary["sex_discordances"]
    assert qcs[0].can_certify_negative is False
    assert "BATCH_CONTROLS_INCOMPLETE" in qcs[0].qc_flags
    assert calls[0].confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE
    assert "BATCH_CONTROLS_INCOMPLETE" not in calls[0].qc_flags
    assert "BATCH_CONTROLS_INCOMPLETE" in calls[0].decision_trace
    written_summary = json.loads((out_dir / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert written_summary["coi_mismatches"] == ["S1"]


def test_student_t_extreme_tail_quadrature_and_decontam(tmp_path: Path) -> None:
    """Bounded Student-t quadrature accurately yields p < 1e-6 for df=3, t=900 and flags extreme decontam."""
    assert _student_t_one_sided_pvalue(900.0, 3) < 1e-6
    assert _student_t_one_sided_pvalue(800.0, 3) < 1e-6
    assert _student_t_one_sided_pvalue(1000.0, 3) < 1e-6
    assert _student_t_one_sided_pvalue(0.0, 3) == pytest.approx(0.5)

    # Near-perfect inverse concentration correlation (n=5 -> df=3, t ~ 900+)
    tax_paths: list[Path] = []
    qc_paths: list[Path] = []
    ctx_paths: list[Path] = []
    manifest_rows: list[dict[str, object]] = []
    for i in range(1, 4):
        sid = f"NTC_{i}"
        tax_paths.append(
            write_json(
                tmp_path / f"{sid}.taxon.json",
                [
                    make_taxon_summary_call(
                        sid, taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=1.0
                    )
                ],
            )
        )
        qc_paths.append(write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid)))
        ctx_paths.append(
            write_json(
                tmp_path / f"{sid}.ctx.json", make_sample_context(sid, is_negative_control=True)
            )
        )
        manifest_rows.append(
            {"sample_id": sid, "is_negative_control": True, "input_dna_rna_ng_ul": 0.05}
        )

    concs = [100.0, 10.0, 1.0, 0.1, 0.01]
    rpms = [10.0, 100.001, 999.9, 10001.0, 100000.0]  # Exact ~linear inverse log10 -> t >> 500
    for idx, (conc, rpm) in enumerate(zip(concs, rpms, strict=True), start=1):
        sid = f"S_{idx}"
        tax_paths.append(
            write_json(
                tmp_path / f"{sid}.taxon.json",
                [
                    make_taxon_summary_call(
                        sid, taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=rpm
                    )
                ],
            )
        )
        qc_paths.append(write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid)))
        ctx_paths.append(
            write_json(
                tmp_path / f"{sid}.ctx.json", make_sample_context(sid, specimen_class="sterile")
            )
        )
        manifest_rows.append(
            {"sample_id": sid, "is_negative_control": False, "input_dna_rna_ng_ul": conc}
        )

    calls, _, _ = run_batch_qc(
        batch_id="B_EXTREME_DEC",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        sample_context_paths=ctx_paths,
        batch_manifest_path=write_batch_manifest_tsv(tmp_path / "bm_ext.tsv", manifest_rows),
    )
    s1 = next(c for c in calls if c.sample_id == "S_1")
    assert s1.quarantine_status == QuarantineStatus.LIKELY_KITOME
    assert "decontam_frequency_contaminant" in s1.warnings


def test_multi_donor_index_hopping_no_shadowing(tmp_path: Path) -> None:
    """High-read divergent DonorA (ANI=95%) must not mask lower-read true hop DonorB (ANI=99.9%)."""
    tax_paths = [
        write_json(
            tmp_path / "DonorA.taxon.json",
            [
                make_taxon_summary_call(
                    "DonorA",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=100_000,
                    rpm_total_reads=5000.0,
                )
            ],
        ),
        write_json(
            tmp_path / "DonorB.taxon.json",
            [
                make_taxon_summary_call(
                    "DonorB",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=5_000,
                    rpm_total_reads=500.0,
                )
            ],
        ),
        write_json(
            tmp_path / "VictimS.taxon.json",
            [
                make_taxon_summary_call(
                    "VictimS",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=50,
                    rpm_total_reads=50.0,
                )
            ],
        ),
    ]
    qc_paths = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("DonorA", "DonorB", "VictimS")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_multi_donor.tsv",
        [
            {"sample_id": "DonorA", "flowcell_lane": "L1", "i7_index": "AAAA", "i5_index": "TTTT"},
            {"sample_id": "DonorB", "flowcell_lane": "L1", "i7_index": "CCCC", "i5_index": "GGGG"},
            {"sample_id": "VictimS", "flowcell_lane": "L1", "i7_index": "DDDD", "i5_index": "EEEE"},
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani_multi.tsv",
        [
            {
                "taxid": 12133,
                "sample_a": "DonorA",
                "sample_b": "VictimS",
                "ani_pct": 95.0,
                "snp_diff": 200,
            },
            {
                "taxid": 12133,
                "sample_a": "DonorB",
                "sample_b": "VictimS",
                "ani_pct": 99.9,
                "snp_diff": 1,
            },
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_MDONOR",
        mode=RunMode.WILDLIFE,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        batch_manifest_path=manifest,
        ani_matrix_path=ani,
    )
    vic = next(c for c in calls if c.sample_id == "VictimS")
    assert vic.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
    assert vic.donor_sample_id == "DonorB"
    assert vic.batch_lane_max_ratio == pytest.approx(0.01)


def test_r_ntc_preserves_upstream_vector_possible_kitome_demotes_and_unmatched_batch_id(
    tmp_path: Path,
) -> None:
    """R_NTC < 2.0 preserves PhiX174 quarantine; POSSIBLE_KITOME demotes HIGH->LOW; unmatched batch_id -> []."""
    s_tax = write_json(
        tmp_path / "S1.taxon.json",
        [
            {
                **make_taxon_summary_call(
                    "S1",
                    taxid=10847,
                    scientific_name="Enterobacteria phage phiX174",
                    kingdom_group="viruses",
                    confidence_tier="flagged_artifact_or_background",
                    quarantine_status="VECTOR_OR_SPIKEIN_ARTIFACT",
                    rpm_total_reads=100.0,
                ),
                "is_spikein_artifact": True,
            },
            make_taxon_summary_call(
                "S1",
                taxid=1747,
                scientific_name="Cutibacterium acnes",
                confidence_tier="high_confidence",
                rpm_total_reads=40.0,
            ),
        ],
    )
    ntc_tax = write_json(
        tmp_path / "NTC.taxon.json",
        [
            make_taxon_summary_call(
                "NTC",
                taxid=10847,
                scientific_name="Enterobacteria phage phiX174",
                kingdom_group="viruses",
                rpm_total_reads=200.0,
            ),
            make_taxon_summary_call(
                "NTC", taxid=1747, scientific_name="Cutibacterium acnes", rpm_total_reads=10.0
            ),
        ],
    )
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_prec.tsv",
        [
            {"sample_id": "S1", "batch_id": "B_CUR", "is_negative_control": False},
            {"sample_id": "NTC", "batch_id": "B_CUR", "is_negative_control": True},
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_CUR",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[s_tax, ntc_tax],
        qc_status_paths=[
            write_json(tmp_path / "S1.qc.json", make_qc_status("S1")),
            write_json(tmp_path / "NTC.qc.json", make_qc_status("NTC")),
        ],
        batch_manifest_path=manifest,
    )
    by_tid = {c.taxid: c for c in calls if c.sample_id == "S1"}
    assert by_tid[10847].quarantine_status == QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT
    assert "ntc_background_exceeded" in by_tid[10847].warnings
    assert by_tid[1747].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert by_tid[1747].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert by_tid[1747].call_tier == "POSSIBLE_KITOME_REVIEW"

    # Unmatched batch_id in manifest with batch_id column must return [] (not leak B_CUR rows)
    batch_col_manifest = tmp_path / "bm_with_batch_id.tsv"
    batch_col_manifest.write_text(
        "sample_id\tbatch_id\tis_negative_control\tstatus\n"
        "S1\tB_CUR\tfalse\tCOMPLETED\n"
        "NTC\tB_CUR\ttrue\tCOMPLETED\n",
        encoding="utf-8",
    )
    assert len(_load_batch_manifest(batch_col_manifest, "B_CUR")) == 2
    assert _load_batch_manifest(batch_col_manifest, "B_OTHER") == []


def test_batch_manifest_blank_batch_id_does_not_leak(tmp_path: Path) -> None:
    """When batch_id column is present, rows with blank batch_id must not leak across batches."""
    manifest = tmp_path / "bm_blank_leak.tsv"
    manifest.write_text(
        "sample_id\tbatch_id\tis_negative_control\tstatus\n"
        "OTHER_1\tBATCH_OTHER\tfalse\tCOMPLETED\n"
        "BLANK_ROW\t\tfalse\tCOMPLETED\n",
        encoding="utf-8",
    )
    assert _load_batch_manifest(manifest, "BATCH_TARGET") == []

    manifest_mixed = tmp_path / "bm_blank_mixed.tsv"
    manifest_mixed.write_text(
        "sample_id\tbatch_id\tis_negative_control\tstatus\n"
        "TARGET_1\tBATCH_TARGET\tfalse\tCOMPLETED\n"
        "BLANK_ROW\t\tfalse\tCOMPLETED\n",
        encoding="utf-8",
    )
    loaded = _load_batch_manifest(manifest_mixed, "BATCH_TARGET")
    assert [r.sample_id for r in loaded] == ["TARGET_1"]


def test_batch_manifest_all_blank_or_null_batch_id_does_not_leak(tmp_path: Path) -> None:
    """Manifests with a batch_id column/key whose rows are all blank/null must return []."""
    tsv_all_blank = tmp_path / "bm_all_blank.tsv"
    tsv_all_blank.write_text(
        "sample_id\tbatch_id\tis_negative_control\tstatus\n"
        "S_BLANK_1\t\tfalse\tCOMPLETED\n"
        "S_BLANK_2\t\ttrue\tCOMPLETED\n",
        encoding="utf-8",
    )
    assert _load_batch_manifest(tsv_all_blank, "BATCH_TARGET") == []

    json_all_null = tmp_path / "bm_all_null.json"
    json_all_null.write_text(
        json.dumps(
            [
                {
                    "sample_id": "S_NULL_1",
                    "batch_id": None,
                    "is_negative_control": False,
                    "status": "COMPLETED",
                },
                {
                    "sample_id": "S_NULL_2",
                    "batch_id": None,
                    "is_negative_control": True,
                    "status": "COMPLETED",
                },
            ]
        ),
        encoding="utf-8",
    )
    assert _load_batch_manifest(json_all_null, "BATCH_TARGET") == []

    tsv_no_batch_col = tmp_path / "bm_no_batch_col.tsv"
    tsv_no_batch_col.write_text(
        "sample_id\tis_negative_control\tstatus\n"
        "S_NOBATCH_1\tfalse\tCOMPLETED\n"
        "S_NOBATCH_2\ttrue\tCOMPLETED\n",
        encoding="utf-8",
    )
    assert [r.sample_id for r in _load_batch_manifest(tsv_no_batch_col, "BATCH_TARGET")] == [
        "S_NOBATCH_1",
        "S_NOBATCH_2",
    ]

    json_no_batch_key = tmp_path / "bm_no_batch_key.json"
    json_no_batch_key.write_text(
        json.dumps(
            [
                {"sample_id": "S_NOKEY_1", "is_negative_control": False, "status": "COMPLETED"},
                {"sample_id": "S_NOKEY_2", "is_negative_control": True, "status": "COMPLETED"},
            ]
        ),
        encoding="utf-8",
    )
    assert [r.sample_id for r in _load_batch_manifest(json_no_batch_key, "BATCH_TARGET")] == [
        "S_NOKEY_1",
        "S_NOKEY_2",
    ]


def test_index_hop_preserves_upstream_vector_quarantine(tmp_path: Path) -> None:
    """Gate 3 (INDEX_HOP_SUSPECT) must preserve VECTOR_OR_SPIKEIN_ARTIFACT while flagging CLEAN hops."""
    tax_paths = [
        write_json(
            tmp_path / "Donor.taxon.json",
            [
                make_taxon_summary_call(
                    "Donor",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=100_000,
                    rpm_total_reads=5000.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Victim_Vec.taxon.json",
            [
                {
                    **make_taxon_summary_call(
                        "Victim_Vec",
                        taxid=12133,
                        scientific_name="Nipah",
                        kingdom_group="viruses",
                        confidence_tier="flagged_artifact_or_background",
                        quarantine_status="VECTOR_OR_SPIKEIN_ARTIFACT",
                        total_reads_attributed=200,
                        rpm_total_reads=400.0,
                    ),
                    "is_univec_vector_artifact": True,
                }
            ],
        ),
        write_json(
            tmp_path / "Victim_Clean.taxon.json",
            [
                make_taxon_summary_call(
                    "Victim_Clean",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=200,
                    rpm_total_reads=400.0,
                )
            ],
        ),
    ]
    qc_paths = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Donor", "Victim_Vec", "Victim_Clean")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_hop_prec.tsv",
        [
            {"sample_id": "Donor", "flowcell_lane": "L001", "i7_index": "AAAA", "i5_index": "TTTT"},
            {
                "sample_id": "Victim_Vec",
                "flowcell_lane": "L001",
                "i7_index": "BBBB",
                "i5_index": "CCCC",
            },
            {
                "sample_id": "Victim_Clean",
                "flowcell_lane": "L001",
                "i7_index": "DDDD",
                "i5_index": "EEEE",
            },
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani_prec.tsv",
        [
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Victim_Vec",
                "ani_pct": 99.9,
                "snp_diff": 0,
            },
            {
                "taxid": 12133,
                "sample_a": "Donor",
                "sample_b": "Victim_Clean",
                "ani_pct": 99.9,
                "snp_diff": 0,
            },
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_HOP_PREC",
        mode=RunMode.WILDLIFE,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        batch_manifest_path=manifest,
        ani_matrix_path=ani,
    )
    by_sid = {c.sample_id: c for c in calls}
    vec = by_sid["Victim_Vec"]
    assert vec.quarantine_status == QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT
    assert vec.confidence_tier == ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
    assert vec.donor_sample_id is None
    assert "suspected_index_hopping_bleed" in vec.warnings

    clean = by_sid["Victim_Clean"]
    assert clean.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
    assert clean.donor_sample_id == "Donor"


def test_batch_qc_bom_manifest_and_ani_matrix(tmp_path: Path) -> None:
    """M1a: UTF-8 BOM on batch manifest CSV/TSV, JSON, and ANI matrix."""
    bom_csv = tmp_path / "bom_manifest.csv"
    bom_csv.write_bytes(
        b"\xef\xbb\xbf"
        + b"sample_id,batch_id,is_negative_control,status\nS1,B_BOM,false,COMPLETED\n"
    )
    loaded = _load_batch_manifest(bom_csv, "B_BOM")
    assert [r.sample_id for r in loaded] == ["S1"]

    bom_json = tmp_path / "bom_manifest.json"
    bom_json.write_bytes(
        b"\xef\xbb\xbf"
        + json.dumps([{"sample_id": "S2", "batch_id": "B_BOM", "status": "COMPLETED"}]).encode(
            "utf-8"
        )
    )
    assert [r.sample_id for r in _load_batch_manifest(bom_json, "B_BOM")] == ["S2"]

    bom_ani = tmp_path / "bom_ani.tsv"
    bom_ani.write_bytes(
        b"\xef\xbb\xbf" + b"taxid\tsample_a\tsample_b\tani_pct\n11072\tDonor\tVictim\t99.9\n"
    )
    from pathogen_disco.consensus.batch_qc import _load_ani_matrix

    lookup = _load_ani_matrix(bom_ani)
    assert lookup[(11072, "Donor", "Victim")] == pytest.approx(99.9)


def test_batch_qc_non_sterile_assembly_rescue_without_kitome_leak(tmp_path: Path) -> None:
    """P1 #10: non_sterile POSSIBLE_KITOME rescues only on strong assembly (>=20x NTC); LIKELY_KITOME & sterile never rescue."""
    ntc_tax = write_json(
        tmp_path / "Blank_1.taxon.json",
        [
            make_taxon_summary_call(
                "Blank_1",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                rpm_total_reads=4.26,
                total_assembled_bp=0,
                n_contigs=0,
                total_reads_attributed=10,
            ),
            make_taxon_summary_call(
                "Blank_1",
                taxid=1282,
                scientific_name="Staphylococcus epidermidis",
                rpm_total_reads=353.95,
                total_assembled_bp=363,
                n_contigs=1,
                total_reads_attributed=80,
            ),
            make_taxon_summary_call(
                "Blank_1",
                taxid=52022,
                scientific_name="Allomeiothermus",
                rpm_total_reads=15474.0,
                total_assembled_bp=1_180_000,
                n_contigs=50,
                total_reads_attributed=20_000,
            ),
            make_taxon_summary_call(
                "Blank_1",
                taxid=28449,
                scientific_name="Neisseria subflava",
                rpm_total_reads=12.15,
                total_assembled_bp=0,
                n_contigs=0,
                total_reads_attributed=25,
            ),
            make_taxon_summary_call(
                "Blank_1",
                taxid=1747,
                scientific_name="Cutibacterium acnes",
                rpm_total_reads=10.0,
                total_assembled_bp=300,
                n_contigs=1,
                total_reads_attributed=30,
            ),
        ],
    )
    ns_tax = write_json(
        tmp_path / "ICU_NS.taxon.json",
        [
            make_taxon_summary_call(
                "ICU_NS",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                confidence_tier="high_confidence",
                rpm_total_reads=28.97,
                total_assembled_bp=17_412,
                n_contigs=19,
                total_reads_attributed=1_023,
                extra={"specimen_class": "non_sterile"},
            ),
            make_taxon_summary_call(
                "ICU_NS",
                taxid=1282,
                scientific_name="Staphylococcus epidermidis",
                confidence_tier="high_confidence",
                rpm_total_reads=1327.31,
                total_assembled_bp=865_145,
                n_contigs=1_403,
                total_reads_attributed=49_835,
                extra={"specimen_class": "non_sterile"},
            ),
            # Fails 20 * max(300, 250) = 6000 bp threshold -> stays POSSIBLE_KITOME
            make_taxon_summary_call(
                "ICU_NS",
                taxid=1747,
                scientific_name="Cutibacterium acnes",
                confidence_tier="high_confidence",
                rpm_total_reads=40.0,
                total_assembled_bp=5_000,
                n_contigs=3,
                total_reads_attributed=1_000,
                extra={"specimen_class": "non_sterile"},
            ),
            # LIKELY_KITOME (r_ntc=0.87) with strong assembly -> NEVER rescued
            make_taxon_summary_call(
                "ICU_NS",
                taxid=28449,
                scientific_name="Neisseria subflava",
                confidence_tier="high_confidence",
                rpm_total_reads=10.57,
                total_assembled_bp=14_118,
                n_contigs=5,
                total_reads_attributed=1_121,
                extra={"specimen_class": "non_sterile"},
            ),
            # LIKELY_KITOME (r_ntc=0.9) -> NEVER rescued
            make_taxon_summary_call(
                "ICU_NS",
                taxid=52022,
                scientific_name="Allomeiothermus",
                confidence_tier="high_confidence",
                rpm_total_reads=13_926.6,
                total_assembled_bp=50_000,
                n_contigs=10,
                total_reads_attributed=5_000,
                extra={"specimen_class": "non_sterile"},
            ),
        ],
    )
    ns_low_tax = write_json(
        tmp_path / "ICU_NS_LOW.taxon.json",
        [
            # Fails min_bp (<5000)
            make_taxon_summary_call(
                "ICU_NS_LOW",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                confidence_tier="high_confidence",
                rpm_total_reads=25.0,
                total_assembled_bp=4_500,
                n_contigs=5,
                total_reads_attributed=1_200,
                extra={"specimen_class": "non_sterile"},
            ),
            # Fails min_contigs (<3)
            make_taxon_summary_call(
                "ICU_NS_LOW",
                taxid=28449,
                scientific_name="Neisseria subflava",
                confidence_tier="high_confidence",
                rpm_total_reads=60.0,
                total_assembled_bp=8_000,
                n_contigs=2,
                total_reads_attributed=1_500,
                extra={"specimen_class": "non_sterile"},
            ),
            # Fails min_reads (<1000)
            make_taxon_summary_call(
                "ICU_NS_LOW",
                taxid=1747,
                scientific_name="Cutibacterium acnes",
                confidence_tier="high_confidence",
                rpm_total_reads=40.0,
                total_assembled_bp=8_000,
                n_contigs=5,
                total_reads_attributed=900,
                extra={"specimen_class": "non_sterile"},
            ),
        ],
    )
    sterile_tax = write_json(
        tmp_path / "ICU_STERILE.taxon.json",
        [
            make_taxon_summary_call(
                "ICU_STERILE",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                confidence_tier="high_confidence",
                rpm_total_reads=28.97,
                total_assembled_bp=17_412,
                n_contigs=19,
                total_reads_attributed=1_023,
                extra={"specimen_class": "sterile"},
            ),
        ],
    )
    qc_paths = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Blank_1", "ICU_NS", "ICU_NS_LOW", "ICU_STERILE")
    ]
    ctx_paths = [
        write_json(
            tmp_path / "Blank_1.ctx.json",
            make_sample_context("Blank_1", is_negative_control=True, specimen_class="non_sterile"),
        ),
        write_json(
            tmp_path / "ICU_NS.ctx.json",
            make_sample_context("ICU_NS", specimen_class="non_sterile"),
        ),
        write_json(
            tmp_path / "ICU_NS_LOW.ctx.json",
            make_sample_context("ICU_NS_LOW", specimen_class="non_sterile"),
        ),
        write_json(
            tmp_path / "ICU_STERILE.ctx.json",
            make_sample_context("ICU_STERILE", specimen_class="sterile"),
        ),
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_ns_rescue.tsv",
        [
            {"sample_id": "Blank_1", "is_negative_control": True, "specimen_class": "non_sterile"},
            {"sample_id": "ICU_NS", "is_negative_control": False, "specimen_class": "non_sterile"},
            {
                "sample_id": "ICU_NS_LOW",
                "is_negative_control": False,
                "specimen_class": "non_sterile",
            },
            {
                "sample_id": "ICU_STERILE",
                "is_negative_control": False,
                "specimen_class": "sterile",
            },
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_NS_RESCUE",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=[ntc_tax, ns_tax, ns_low_tax, sterile_tax],
        qc_status_paths=qc_paths,
        sample_context_paths=ctx_paths,
        batch_manifest_path=manifest,
    )
    ns_calls = {c.taxid: c for c in calls if c.sample_id == "ICU_NS"}
    assert ns_calls[1313].quarantine_status == QuarantineStatus.CLEAN
    assert ns_calls[1313].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    assert "ntc_trace_rescued_by_assembly" in ns_calls[1313].warnings
    assert any(
        t.startswith("R_NTC_POSSIBLE_KITOME_RESCUED_BY_ASSEMBLY:")
        for t in ns_calls[1313].decision_trace
    )

    assert ns_calls[1282].quarantine_status == QuarantineStatus.CLEAN
    assert ns_calls[1282].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    assert "ntc_trace_rescued_by_assembly" in ns_calls[1282].warnings

    assert ns_calls[1747].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert ns_calls[28449].quarantine_status == QuarantineStatus.LIKELY_KITOME
    assert ns_calls[52022].quarantine_status == QuarantineStatus.LIKELY_KITOME

    ns_low_calls = {c.taxid: c for c in calls if c.sample_id == "ICU_NS_LOW"}
    assert ns_low_calls[1313].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert ns_low_calls[28449].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert ns_low_calls[1747].quarantine_status == QuarantineStatus.POSSIBLE_KITOME

    sterile_calls = {c.taxid: c for c in calls if c.sample_id == "ICU_STERILE"}
    assert sterile_calls[1313].quarantine_status == QuarantineStatus.POSSIBLE_KITOME
    assert sterile_calls[1313].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE


def test_batch_qc_shared_arm_unassembled_hop_without_ani_vs_udi_clean(tmp_path: Path) -> None:
    """P1 #10: shared-arm unassembled victim (ani_pct is None) <= 0.05 is INDEX_HOP_SUSPECT; UDI stays CLEAN."""
    tax_paths = [
        write_json(
            tmp_path / "Donor.taxon.json",
            [
                make_taxon_summary_call(
                    "Donor",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    total_reads_attributed=100_000,
                    rpm_total_reads=5000.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Victim_Comb_Unasm.taxon.json",
            [
                make_taxon_summary_call(
                    "Victim_Comb_Unasm",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    n_contigs=0,
                    total_assembled_bp=0,
                    assembly_status="unassembled_read_rescue",
                    evidence_basis="read_only_verified",
                    total_reads_attributed=3_500,
                    rpm_total_reads=350.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Outbreak_UDI_Unasm.taxon.json",
            [
                make_taxon_summary_call(
                    "Outbreak_UDI_Unasm",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    n_contigs=0,
                    total_assembled_bp=0,
                    assembly_status="unassembled_read_rescue",
                    evidence_basis="read_only_verified",
                    total_reads_attributed=1_500,
                    rpm_total_reads=150.0,
                )
            ],
        ),
        write_json(
            tmp_path / "Victim_Comb_Over_Ceiling.taxon.json",
            [
                make_taxon_summary_call(
                    "Victim_Comb_Over_Ceiling",
                    taxid=12133,
                    scientific_name="Nipah",
                    kingdom_group="viruses",
                    n_contigs=0,
                    total_assembled_bp=0,
                    assembly_status="unassembled_read_rescue",
                    evidence_basis="read_only_verified",
                    total_reads_attributed=6_000,
                    rpm_total_reads=600.0,
                )
            ],
        ),
    ]
    qc_paths = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in (
            "Donor",
            "Victim_Comb_Unasm",
            "Outbreak_UDI_Unasm",
            "Victim_Comb_Over_Ceiling",
        )
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "bm_unasm_hop.tsv",
        [
            {"sample_id": "Donor", "flowcell_lane": "L001", "i7_index": "AAAA", "i5_index": "TTTT"},
            {
                "sample_id": "Victim_Comb_Unasm",
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "DDDD",
            },
            {
                "sample_id": "Outbreak_UDI_Unasm",
                "flowcell_lane": "L001",
                "i7_index": "EEEE",
                "i5_index": "FFFF",
            },
            {
                "sample_id": "Victim_Comb_Over_Ceiling",
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "GGGG",
            },
        ],
    )
    calls, _, _ = run_batch_qc(
        batch_id="B_UNASM_HOP",
        mode=RunMode.CLINICAL,
        taxon_summary_paths=tax_paths,
        qc_status_paths=qc_paths,
        batch_manifest_path=manifest,
        ani_matrix_path=None,
    )
    by_sid = {c.sample_id: c for c in calls}
    vic = by_sid["Victim_Comb_Unasm"]
    assert vic.quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT
    assert vic.donor_sample_id == "Donor"
    assert "shared_index_arm_with_donor:Donor" in vic.warnings
    assert "unassembled_shared_arm_hop" in vic.warnings
    assert any("ani=NA" in t for t in vic.decision_trace)

    assert by_sid["Outbreak_UDI_Unasm"].quarantine_status == QuarantineStatus.CLEAN
    assert by_sid["Victim_Comb_Over_Ceiling"].quarantine_status == QuarantineStatus.CLEAN
