"""Unit tests for TaxDump loader, weighted TaxID-DAG LCA, and decision engine (M3)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import polars as pl
import pytest
from tests.e2e.conftest import (
    write_abundance_tsv,
    write_amrfinder_tsv,
    write_blastn_tsv,
    write_cdd_tsv,
    write_contaminant_blocklist_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_ictv_vmr_tsv,
    write_orf_map,
    write_per_base_coverage_tsv,
    write_rdna_tags_tsv,
    write_repeat_screen_tsv,
    write_taxdump,
    write_taxonomy_tsv,
    write_unassembled_tsv,
    write_univec_tsv,
)

from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.consensus.lca import (
    compute_hygiene_weight,
    compute_length_scaled_delta_b,
    merge_multi_hsp_hits,
    score_and_place_hits,
)
from pathogen_disco.consensus.taxdump import (
    ancestor_path,
    classify_kingdom_group,
    load_taxdump,
    normalize_rank,
    resolve_taxid,
    strict_lca,
)
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import (
    SchemaValidationError,
    read_blast_hits,
    read_diamond_hits,
)
from pathogen_disco.schemas.reports import (
    EMPTY_RUN_STATUS,
    ConfidenceTier,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    TaxIDResolutionStatus,
)


def test_taxdump_sha256_cache_invalidation_and_uniqueness(tmp_path: Path) -> None:
    """Content-hashed TaxDump cache invalidates on same-size edit; duplicate taxids fail loudly."""
    td1 = write_default_clinical_taxdump(tmp_path / "td1")
    ictv = write_ictv_vmr_tsv(
        tmp_path / "ictv.tsv",
        [{"Species": "Betacoronavirus pandemicum", "NCBI_TaxID": "3406825"}],
    )
    idx1 = load_taxdump(taxdump_dir=td1, ictv_vmr=ictv)
    idx1_cached = load_taxdump(taxdump_dir=td1, ictv_vmr=ictv)
    assert idx1 is idx1_cached
    assert idx1.ictv_binomials[3406825] == "Betacoronavirus pandemicum"

    td2 = tmp_path / "td2"
    write_default_clinical_taxdump(td2)
    old_bytes = (td2 / "merged.dmp").read_bytes()
    new_bytes = old_bytes.replace(b"999001", b"999005")
    assert len(old_bytes) == len(new_bytes)
    (td2 / "merged.dmp").write_bytes(new_bytes)

    idx2 = load_taxdump(taxdump_dir=td2, ictv_vmr=ictv)
    assert idx2.snapshot_sha256 != idx1.snapshot_sha256
    assert resolve_taxid(999005, idx2) == (3406825, TaxIDResolutionStatus.MERGED)
    assert resolve_taxid(999001, idx2) == (None, TaxIDResolutionStatus.MISSING_OR_ZERO)

    # Duplicate taxid in taxonomy_tsv raises SchemaValidationError
    dup_tsv = write_taxonomy_tsv(
        tmp_path / "dup.tsv",
        [
            {"taxid": 562, "domain": "Bacteria", "species": "Escherichia coli"},
            {"taxid": 562, "domain": "Bacteria", "species": "Escherichia coli"},
        ],
    )
    with pytest.raises(SchemaValidationError, match="Duplicate taxid"):
        load_taxdump(taxonomy_tsv=dup_tsv)


def test_taxdump_cycle_guard_rank_normalization_and_kingdom_groups(tmp_path: Path) -> None:
    """Cycle-guarded resolve_taxid, gap-safe LCA, post-2024 ranks, and parasite vs host bucketing."""
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (11118, 2559587, "family"),
            (694002, 11118, "genus"),
            (3406825, 694002, "species"),
            (131567, 1, "cellular root"),
            (2157, 131567, "superkingdom"),
            (2759, 131567, "domain"),
            (33208, 2759, "kingdom"),
            (6231, 33208, "phylum"),  # Nematoda under Metazoa -> EUK_PARASITE
            (6279, 6231, "species"),
            (9606, 33208, "species"),
            (4751, 2759, "kingdom"),
            (5476, 4751, "species"),
            (33090, 2759, "kingdom"),
            (4530, 33090, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (694002, "Betacoronavirus", "scientific name"),
            (3406825, "Betacoronavirus pandemicum", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2157, "Archaea", "scientific name"),
            (2759, "Eukaryota", "scientific name"),
            (33208, "Metazoa", "scientific name"),
            (6231, "Nematoda", "scientific name"),
            (6279, "Brugia malayi", "scientific name"),
            (9606, "Homo sapiens", "scientific name"),
            (4751, "Fungi", "scientific name"),
            (5476, "Candida albicans", "scientific name"),
            (33090, "Viridiplantae", "scientific name"),
            (4530, "Oryza sativa", "scientific name"),
        ],
        merged=[(999002, 999003), (999003, 999002), (999001, 3406825)],
        delnodes=[888888],
    )
    idx = load_taxdump(taxdump_dir=td)
    assert normalize_rank("superkingdom") == "domain"
    assert resolve_taxid(None, idx) == (None, TaxIDResolutionStatus.MISSING_OR_ZERO)
    assert resolve_taxid(0, idx) == (None, TaxIDResolutionStatus.MISSING_OR_ZERO)
    assert resolve_taxid(888888, idx) == (None, TaxIDResolutionStatus.DELETED)
    assert resolve_taxid(999002, idx) == (None, TaxIDResolutionStatus.DELETED)
    assert resolve_taxid(999001, idx) == (3406825, TaxIDResolutionStatus.MERGED)

    assert ancestor_path(3406825, idx) == (1, 10239, 2559587, 11118, 694002, 3406825)
    assert strict_lca([3406825, 694002], idx) == 694002
    assert classify_kingdom_group(3406825, idx) == KingdomGroup.VIRUSES
    assert classify_kingdom_group(2157, idx) == KingdomGroup.ARCHAEA
    assert classify_kingdom_group(6279, idx) == KingdomGroup.EUK_PARASITE
    assert classify_kingdom_group(9606, idx) == KingdomGroup.HOST_METAZOA
    assert classify_kingdom_group(5476, idx) == KingdomGroup.FUNGI
    assert classify_kingdom_group(4530, idx) == KingdomGroup.OTHER_EUK


def test_lca_multi_hsp_hygiene_and_length_scaled_delta_b(tmp_path: Path) -> None:
    """Multi-HSP merging, strictly positive w_hygiene, and length-scaled Delta_B."""
    cfg = RunConfig()
    assert compute_hygiene_weight("uncultured bacterium partial sequence", cfg) == 0.25
    assert compute_hygiene_weight("Klebsiella pneumoniae strain X", cfg) == 1.0
    assert compute_length_scaled_delta_b(1000.0, 500, cfg) == pytest.approx(100.0)
    assert compute_length_scaled_delta_b(35000.0, 20000, cfg) == pytest.approx(1050.0)

    blast = write_blastn_tsv(
        tmp_path / "hsp.tsv",
        [
            [
                "k_hsp",
                1000,
                "ACC1",
                "JEV",
                99.0,
                400,
                1,
                400,
                1,
                400,
                0.0,
                700.0,
                "11072",
                "Viruses",
            ],
            [
                "k_hsp",
                1000,
                "ACC1",
                "JEV",
                99.0,
                300,
                601,
                900,
                601,
                900,
                0.0,
                550.0,
                "11072",
                "Viruses",
            ],
            [
                "k_hsp",
                1000,
                "ACC1",
                "JEV",
                98.0,
                201,
                200,
                400,
                200,
                400,
                1e-100,
                300.0,
                "11072",
                "Viruses",
            ],
        ],
    )
    merged = merge_multi_hsp_hits(read_blast_hits(blast), modality="nt", config=cfg)
    assert len(merged) == 1
    assert merged[0].qcov_nr == pytest.approx(0.70)
    assert merged[0].S_nr == pytest.approx(1250.0)

    taxdump = load_taxdump(taxdump_dir=write_default_clinical_taxdump(tmp_path / "td"))
    recs = score_and_place_hits(
        "S_LCA",
        RunMode.CLINICAL,
        InputType.RNA,
        taxdump,
        blast_df=read_blast_hits(blast),
        config=cfg,
    )
    assert len(recs) == 1
    assert recs[0].final_taxid == 11072
    assert recs[0].nt_support_summary is not None
    assert recs[0].nt_support_summary["qcov_nr"] == pytest.approx(0.70)


def test_fm_a1_and_fm_a2_conserved_markers(tmp_path: Path) -> None:
    """FM-A1 (18S rRNA Candida genus cap) and FM-A2 (HSP70 cross-phylum Eukaryota cap)."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")

    # FM-A1
    blast_a1_rows = [
        [
            "k141_1",
            420,
            f"CA_{i}",
            "Candida albicans 18S ribosomal RNA gene",
            100.0,
            420,
            1,
            420,
            1,
            420,
            0.0,
            776.0,
            "5476",
            "Eukaryota",
        ]
        for i in range(1, 10)
    ]
    blast_a1_rows.append(
        [
            "k141_1",
            420,
            "CT_1",
            "Candida tropicalis 18S ribosomal RNA gene",
            100.0,
            420,
            1,
            420,
            1,
            420,
            0.0,
            776.0,
            "5482",
            "Eukaryota",
        ]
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
    recs_a1, calls_a1, _ = run_consensus(
        sample_id="S_A1",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[write_blastn_tsv(tmp_path / "b_a1.tsv", blast_a1_rows)],
        rdna_tags_path=rdna,
    )
    assert recs_a1[0].final_assignment == "Candida"
    assert recs_a1[0].final_rank == "genus"
    assert recs_a1[0].final_confidence == "low"
    assert recs_a1[0].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert "conserved_rrna_marker" in recs_a1[0].flags
    assert "uncorroborated_marker_only" in recs_a1[0].flags
    assert calls_a1[0].status == "marker_only_review"
    assert calls_a1[0].call_tier != "CONFIRMED_PATHOGEN"

    # FM-A2
    diamond_a2 = write_diamond_tsv(
        tmp_path / "d_a2.tsv",
        [
            [
                "k141_hsp70_1",
                150,
                "XP_5207",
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
                "k141_hsp70_1",
                150,
                "NP_9606",
                "heat shock 70 kDa protein [Homo sapiens]",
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
                "k141_hsp70_1",
                150,
                "XP_5865",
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
        ],
    )
    cdd_a2 = write_cdd_tsv(
        tmp_path / "cdd_a2.tsv",
        [["k141_hsp70_1", 1, 148, "pfam00012", "HSP70 heat shock protein", 1e-60, 210.0, 88.0]],
    )
    recs_a2, calls_a2, _ = run_consensus(
        sample_id="S_A2",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        diamond_paths=[diamond_a2],
        cdd_paths=[cdd_a2],
    )
    assert recs_a2[0].final_assignment == "Eukaryota"
    assert recs_a2[0].final_rank in {"domain", "none"}
    assert recs_a2[0].final_confidence == "low"
    assert "conserved_housekeeping_domain:pfam00012" in recs_a2[0].flags
    assert "cross_phylum_homology_tie" in recs_a2[0].flags
    assert all(c.taxid != 5207 for c in calls_a2)


def test_fm_b1_wildlife_host_exon_bleed_vs_nt_corroborated_parasite(tmp_path: Path) -> None:
    """FM-B1 quarantines uncorroborated nr eukaryote with 0.85x host hit; keeps NT-corroborated Apicomplexa."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    diamond = write_diamond_tsv(
        tmp_path / "d_b1.tsv",
        [
            [
                "k141_bat_exon_1",
                180,
                "XP_746128",
                "zinc finger [Aspergillus fumigatus]",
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
                "XP_59463",
                "zinc finger [Myotis lucifugus]",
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
                "k141_toxo_1",
                300,
                "XP_5811",
                "GRA1 [Toxoplasma gondii]",
                96.0,
                290,
                1,
                290,
                1,
                290,
                1e-130,
                520.0,
                "5811",
            ],
        ],
    )
    blast = write_blastn_tsv(
        tmp_path / "b_b1.tsv",
        [
            [
                "k141_toxo",
                1000,
                "XM_5811",
                "Toxoplasma gondii GRA1",
                98.5,
                950,
                1,
                950,
                1,
                950,
                0.0,
                1750.0,
                "5811",
                "Eukaryota",
            ]
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_B1",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
        expected_host_class="Mammalia",
    )
    by_cid = {r.contig_id: r for r in recs}
    bleed = by_cid["k141_bat_exon"]
    assert bleed.quarantine_status == QuarantineStatus.HOST_EXON_BLEED
    assert bleed.final_confidence == "low"
    assert "suspected_unsequenced_host_exon" in bleed.flags
    assert "diamond_only_eukaryote_uncorroborated" in bleed.flags
    assert bleed.call_tier == "QUARANTINED_HOST_BLEED"

    by_tid = {c.taxid: c for c in calls}
    assert by_tid[746128].reported_as_pathogen is False
    assert by_tid[5811].quarantine_status == QuarantineStatus.CLEAN
    assert by_tid[5811].call_tier == "CONFIRMED_PATHOGEN"


def test_fm_b2_and_fm_t2_3_eve_prf_exempt_and_orf_dedup(tmp_path: Path) -> None:
    """FM-B2 DNA Bornaviridae EVE vs Adenovirus; FM-T2-3 ORF dedup (2) and PRF CoV exemption."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_eve.tsv",
        [
            [
                "k141_bdv",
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
                "k141_bdv",
                900,
                "ACC_L1",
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
                "k141_adv",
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
        tmp_path / "d_eve.tsv",
        [
            [
                "k141_bdv_1",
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
                "k141_adv_1",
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
                "k141_adv_2",
                380,
                "YP_ADV2",
                "pol [Bat mastadenovirus]",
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
    _recs, calls, _ = run_consensus(
        sample_id="S_B2",
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
    )
    by_tid = {c.taxid: c for c in calls}
    assert by_tid[186762].call_tier == "SUSPECTED_EVE"
    assert by_tid[186762].quarantine_status == QuarantineStatus.EVE_ARTIFACT
    assert "rna_virus_in_dna_library_eve" in by_tid[186762].flags
    assert "host_viral_junction_eve_or_chimera" in by_tid[186762].flags
    assert by_tid[10535].call_tier == "CONFIRMED_VIRAL_DETECTION"
    assert by_tid[10535].final_confidence == "high"

    # FM-T2-3: raw overlapping ORFs deduplicated inside consensus + PRF CoV (0 stops) vs pseudogene (>=2 stops)
    orf_map = write_orf_map(
        tmp_path / "orf_t23.parquet",
        [
            {
                "orf_id": "k_ov_1",
                "prodigal_id": "1",
                "parent_contig": "k_ov",
                "orf_number": 1,
                "start": 100,
                "end": 1000,
                "strand": "+",
                "nt_length": 901,
                "aa_length_est": 300,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 60.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_ov_td",
                "prodigal_id": "2",
                "parent_contig": "k_ov",
                "orf_number": 2,
                "start": 102,
                "end": 1000,
                "strand": "+",
                "nt_length": 899,
                "aa_length_est": 299,
                "retained_for_diamond": True,
                "caller": "transdecoder",
                "score": 85.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_ov_3",
                "prodigal_id": "3",
                "parent_contig": "k_ov",
                "orf_number": 3,
                "start": 1020,
                "end": 1180,
                "strand": "+",
                "nt_length": 161,
                "aa_length_est": 53,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 35.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_cov_1",
                "prodigal_id": "4",
                "parent_contig": "k_cov",
                "orf_number": 1,
                "start": 1,
                "end": 8500,
                "strand": "+",
                "nt_length": 8500,
                "aa_length_est": 2833,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 400.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_pseudo_1",
                "prodigal_id": "5",
                "parent_contig": "k_pseudo",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 50.0,
                "has_internal_stop": True,
                "internal_stop_count": 3,
            },
        ],
        fmt="parquet",
        include_extended=True,
    )
    diamond_t23 = write_diamond_tsv(
        tmp_path / "d_t23.tsv",
        [
            [
                "k_ov_td",
                299,
                "YP_J1",
                "polyprotein [Japanese encephalitis virus]",
                96.0,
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
                "k_ov_3",
                53,
                "YP_J2",
                "NS5 [Japanese encephalitis virus]",
                95.0,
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
                "k_cov_1",
                2833,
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
            [
                "k_pseudo_1",
                300,
                "YP_ADV_PS",
                "hexon [Bat mastadenovirus]",
                85.0,
                280,
                1,
                280,
                1,
                280,
                1e-90,
                350.0,
                "10535",
            ],
        ],
    )
    abund_t23 = write_abundance_tsv(
        tmp_path / "ab_t23.tsv",
        [
            {
                "contig_id": "k_ov",
                "contig_len_bp": 1300,
                "mapped_reads": 50,
                "rpm_total_reads": 50.0,
                "tpm_nonhost": 50.0,
                "mean_depth": 5.0,
                "median_depth": 5.0,
                "coverage_breadth_pct": 90.0,
            },
            {
                "contig_id": "k_cov",
                "contig_len_bp": 8500,
                "mapped_reads": 200,
                "rpm_total_reads": 200.0,
                "tpm_nonhost": 200.0,
                "mean_depth": 20.0,
                "median_depth": 20.0,
                "coverage_breadth_pct": 95.0,
            },
            {
                "contig_id": "k_pseudo",
                "contig_len_bp": 900,
                "mapped_reads": 10,
                "rpm_total_reads": 10.0,
                "tpm_nonhost": 10.0,
                "mean_depth": 1.2,
                "median_depth": 1.2,
                "coverage_breadth_pct": 80.0,
            },
        ],
    )
    recs_23, calls_23, _ = run_consensus(
        sample_id="S_T23",
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[diamond_t23],
        abundance_path=abund_t23,
        host_autosomal_median_depth=1.0,
    )
    by_cid_23 = {r.contig_id: r for r in recs_23}
    by_tid_23 = {c.taxid: c for c in calls_23}
    assert by_tid_23[11072].n_distinct_orfs == 2
    assert by_cid_23["k_pseudo"].quarantine_status == QuarantineStatus.EVE_ARTIFACT
    # PRF CoV without internal stops in RNA mode is clean
    recs_23_rna, _, _ = run_consensus(
        sample_id="S_T23_RNA",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[diamond_t23],
    )
    cov_rna = next(r for r in recs_23_rna if r.contig_id == "k_cov")
    assert cov_rna.quarantine_status == QuarantineStatus.CLEAN
    assert cov_rna.confidence_tier in {
        ConfidenceTier.HIGH_CONFIDENCE,
        ConfidenceTier.MODERATE_CONFIDENCE,
    }


def test_fm_c1_c2_c3_and_t2_1_pre_quarantines(tmp_path: Path) -> None:
    """FM-C1 blocklist/repeat, FM-C2/T2-1 UniVec/AMR suppression vs plasmid, FM-C3 PhiX spike-in."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_c.tsv",
        [
            [
                "k_alu",
                380,
                "NZ_JABC01000099.1",
                "Neisseria gonorrhoeae",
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
                "k_alu",
                380,
                "CP068277.2",
                "Homo sapiens",
                91.0,
                375,
                1,
                375,
                1,
                375,
                1e-160,
                590.0,
                "9606",
                "Eukaryota",
            ],
            *[
                [
                    "k_pcdna",
                    1100,
                    f"VEC_{i}",
                    "Cloning vector pcDNA3.1",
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
            ],
            [
                "k_pcdna",
                1100,
                "CP_TEM",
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
                "k_kpc",
                2200,
                "CP_KPC2",
                "Klebsiella pneumoniae plasmid pKPC-2",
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
            [
                "k_phix",
                538,
                "NC_001422.1",
                "Enterobacteria phage phiX174",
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
                "k_jev",
                1200,
                "NC_001437.1",
                "Japanese encephalitis virus",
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
        ],
    )
    univec = write_univec_tsv(
        tmp_path / "uv.tsv", [["k_pcdna", "gnl|uv|U13850.1", 99.2, 540, 551, 1090, 0.0, 990.0]]
    )
    amr = write_amrfinder_tsv(
        tmp_path / "amr.tsv",
        [
            {"Contig id": "k_pcdna", "Gene symbol": "blaTEM-1"},
            {"Contig id": "k_kpc", "Gene symbol": "blaKPC-2"},
        ],
    )
    blocklist = write_contaminant_blocklist_tsv(
        tmp_path / "blk.tsv", [("NZ_JABC01000099.1", "human_alu")]
    )
    repeat = write_repeat_screen_tsv(
        tmp_path / "rep.tsv",
        [
            {
                "contig_id": "k_alu",
                "repeat_name": "AluSx",
                "repeat_family": "Dfam",
                "pident": 90.0,
                "aligned_bp": 375,
                "coverage_pct": 88.0,
            }
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_PRE",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        univec_path=univec,
        amrfinder_path=amr,
        contaminant_blocklist_path=blocklist,
        repeat_screen_path=repeat,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["k_alu"].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert by_cid["k_alu"].final_assignment != "Neisseria gonorrhoeae"
    assert "db_contaminant_or_host_repeat" in by_cid["k_alu"].flags

    assert by_cid["k_pcdna"].call_tier == "QUARANTINED_VECTOR_ARTIFACT"
    assert by_cid["k_pcdna"].amr_suppressed_vector is True
    assert by_cid["k_kpc"].call_tier == "CONFIRMED_PATHOGEN"
    assert by_cid["k_kpc"].amr_suppressed_vector is False
    assert by_cid["k_phix"].call_tier == "QUARANTINED_SPIKEIN_ARTIFACT"

    kp = next(c for c in calls if c.taxid == 573)
    assert "blaKPC-2" in kp.amr_genes
    assert "blaTEM-1" not in kp.amr_genes

    # FM-C3 in RNA mode: PhiX174 spike-in quarantined while JEV is CONFIRMED_PATHOGEN
    blast_c3 = write_blastn_tsv(
        tmp_path / "b_c3.tsv",
        [
            [
                "k_phix",
                538,
                "NC_001422.1",
                "Enterobacteria phage phiX174",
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
                "k_jev",
                1200,
                "NC_001437.1",
                "Japanese encephalitis virus",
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
        ],
    )
    _, calls_c3, _ = run_consensus(
        sample_id="S_C3",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_c3],
    )
    assert any(c.taxid == 10847 and c.call_tier == "QUARANTINED_SPIKEIN_ARTIFACT" for c in calls_c3)
    assert any(c.taxid == 11072 and c.call_tier == "CONFIRMED_PATHOGEN" for c in calls_c3)


def test_fm_d1_chimera_and_draft_gca_cap(tmp_path: Path) -> None:
    """FM-D1 spatial chimera detection/split rescue + <1000bp GCA_* draft-scaffold cap."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_d1.tsv",
        [
            [
                "k_chim",
                1600,
                "NC_FLU",
                "Influenza A virus PB2",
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
                "k_chim",
                1600,
                "NC_HS4",
                "Homo sapiens chr4",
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
            [
                "k_draft",
                650,
                "GCA_00123456.1",
                "Escherichia coli draft",
                99.0,
                650,
                1,
                650,
                1,
                650,
                0.0,
                1180.0,
                "562",
                "Bacteria",
            ],
        ],
    )
    cov = write_per_base_coverage_tsv(
        tmp_path / "cov.tsv",
        [
            {
                "contig_id": "k_chim",
                "start": 1,
                "end": 750,
                "median_depth": 120.0,
                "spanning_pairs": 0,
            },
            {
                "contig_id": "k_chim",
                "start": 751,
                "end": 1600,
                "median_depth": 4.0,
                "spanning_pairs": 0,
            },
        ],
    )
    recs, _calls, _ = run_consensus(
        sample_id="S_D1",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        per_base_coverage_path=cov,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["k_chim"].is_chimeric is True
    assert by_cid["k_chim"].call_tier == "QUARANTINED_CHIMERA"
    assert "coverage_breakpoint_detected" in by_cid["k_chim"].flags
    assert "cross_domain_chimeric_contig" in by_cid["k_chim"].flags
    daughter = next(r for r in recs if r.split_parent_contig_id == "k_chim")
    assert daughter.call_tier == "SPLIT_LOW_CONFIDENCE"
    assert daughter.final_taxid == 11320

    assert by_cid["k_draft"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert "unverified_draft_contig_only" in by_cid["k_draft"].warnings


def test_fm_d2_t2_4_unassembled_and_fm_e1_e2_e3_t2_2_t4_1(tmp_path: Path) -> None:
    """FM-D2/T2-4 unassembled rescue, FM-E1/E2/T4-1 chunk invariance, FM-E3 empty/AA-NT, FM-T2-2 long Delta_B."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")

    # Empty 0-contig contract (FM-E3 Sub B)
    empty_out = tmp_path / "empty_out"
    recs_e, calls_e, status_e = run_consensus(
        sample_id="S_EMPTY",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        out_dir=empty_out,
    )
    assert (recs_e, calls_e, status_e) == ([], [], EMPTY_RUN_STATUS)
    with (empty_out / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []
    assert (
        json.loads((empty_out / "taxon_summary.json").read_text(encoding="utf-8"))["status"]
        == EMPTY_RUN_STATUS
    )

    # Invalid 9-col BLAST schema (FM-E3 Sub A)
    bad_blast = tmp_path / "bad9.tsv"
    bad_blast.write_text("k1\t500\tacc\ttitle\t99.0\t500\t0.0\t900\t562\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError):
        read_blast_hits(bad_blast)

    # AA vs NT 3x fix (FM-E3 Sub C)
    orf_c = write_orf_map(
        tmp_path / "orf_c.parquet",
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
                "retained_for_diamond": True,
            }
        ],
        fmt="parquet",
    )
    diam_c = write_diamond_tsv(
        tmp_path / "d_c.tsv",
        [
            [
                "k_aa_1",
                100,
                "YP_1",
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
    recs_c, _, _ = run_consensus(
        sample_id="S_AA",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_c,
        diamond_paths=[diam_c],
    )
    assert recs_c[0].nr_support_summary is not None
    assert recs_c[0].nr_support_summary["qcov_nr"] == pytest.approx(0.90)
    assert recs_c[0].nr_support_summary["bits_per_kbp_nt"] == pytest.approx(666.67, abs=0.05)

    # FM-E1 + FM-E2 + FM-T2-2 + FM-T4-1 chunk permutation
    rows_a = [
        [
            "k_merged",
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
        [
            "k_semi",
            500,
            "ACC_SEMI",
            "EC/SF",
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
        ],
        [
            "k_long",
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
            "k_long",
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
        *[
            [
                "k_skew",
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
            for i in range(180)
        ],
        *[
            [
                "k_skew",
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
            for i in range(10)
        ],
        *[
            [
                "k_skew",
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
            for i in range(10)
        ],
    ]
    rows_b = list(reversed(rows_a))
    out_a = tmp_path / "out_a"
    out_b = tmp_path / "out_b"
    run_consensus(
        sample_id="S_INV",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[write_blastn_tsv(tmp_path / "ba.tsv", rows_a)],
        out_dir=out_a,
    )
    run_consensus(
        sample_id="S_INV",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[
            write_blastn_tsv(tmp_path / "bb1.tsv", rows_b[:100]),
            write_blastn_tsv(tmp_path / "bb2.tsv", rows_b[100:]),
        ],
        out_dir=out_b,
    )
    assert (out_a / "contig_calls.tsv").read_bytes() == (out_b / "contig_calls.tsv").read_bytes()
    assert (out_a / "taxon_summary.json").read_bytes() == (
        out_b / "taxon_summary.json"
    ).read_bytes()

    with (out_a / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        by_cid = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert by_cid["k_merged"]["final_taxid"] == "3406825"
    assert by_cid["k_del"]["final_name"] != "Escherichia coli"
    assert by_cid["k_semi"]["final_name"] == "Enterobacteriaceae"
    assert by_cid["k_skew"]["final_name"] == "Enterobacteriaceae"
    assert by_cid["k_skew"]["final_rank"] == "family"
    comp = json.loads(by_cid["k_long"]["competing_taxa"])
    assert any(
        c["taxid"] == 158836 and c["delta_bitscore_from_winner"] == pytest.approx(220.0)
        for c in comp
    )

    # FM-D2 + FM-T2-4 mate-exclusive sterile unassembled rescue
    blast_m = write_blastn_tsv(
        tmp_path / "bm.tsv",
        [
            [
                "k_210",
                210,
                "NC_JEV",
                "JEV",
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
    abund_m = write_abundance_tsv(
        tmp_path / "abm.tsv",
        [
            {
                "contig_id": "k_210",
                "contig_len_bp": 210,
                "mapped_reads": 3,
                "rpm_total_reads": 3.0,
                "tpm_nonhost": 10.0,
                "mean_depth": 2.0,
                "median_depth": 2.0,
                "coverage_breadth_pct": 100.0,
            }
        ],
    )
    unasm = write_unassembled_tsv(
        tmp_path / "unasm.tsv",
        [
            {
                "sample_id": "S_M",
                "taxid": 11072,
                "scientific_name": "JEV",
                "read_pairs": 2,
                "distinct_kmer_positions": 80,
                "read_dispersion_kmer_bins": 3,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 99.0,
                "rpm_total_reads": 2.0,
                "is_tier1_alert": True,
            },
            {
                "sample_id": "S_M",
                "taxid": 928303,
                "scientific_name": "Hendra",
                "read_pairs": 3,
                "distinct_kmer_positions": 70,
                "read_dispersion_kmer_bins": 3,
                "verified_by_alignment": True,
                "best_hit_taxid": 928303,
                "best_pident": 99.0,
                "rpm_total_reads": 3.0,
                "is_tier1_alert": True,
            },
            {
                "sample_id": "S_M",
                "taxid": 1280,
                "scientific_name": "S. aureus",
                "read_pairs": 4,
                "distinct_kmer_positions": 12,
                "read_dispersion_kmer_bins": 1,
                "verified_by_alignment": True,
                "best_hit_taxid": 1280,
                "best_pident": 99.0,
                "rpm_total_reads": 4.0,
                "is_tier1_alert": False,
            },
        ],
    )
    _, calls_m, _ = run_consensus(
        sample_id="S_M",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_m],
        abundance_path=abund_m,
        unassembled_path=unasm,
    )
    by_tid_m = {c.taxid: c for c in calls_m}
    assert by_tid_m[11072].total_reads_attributed == 5
    assert by_tid_m[928303].call_tier == "TRACE_ALERT_REVIEW"
    assert by_tid_m[1280].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert by_tid_m[1280].call_tier == "REJECTED_NTC_OR_CLONAL_STACK"
    assert "CLONAL_UNASSEMBLED_STACK" in by_tid_m[1280].warnings
    _ = pl.DataFrame()
    _ = read_diamond_hits


def test_orf_dedup_excludes_dropped_orf_diamond_and_cdd_hits(tmp_path: Path) -> None:
    """Dropped overlapping ORFs in orf_map must not vote in DIAMOND or inflate n_distinct_orfs."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    orf_map = write_orf_map(
        tmp_path / "orf_ov_both.parquet",
        [
            {
                "orf_id": "k_ov_1",
                "prodigal_id": "1",
                "parent_contig": "k_ov",
                "orf_number": 1,
                "start": 100,
                "end": 1000,
                "strand": "+",
                "nt_length": 901,
                "aa_length_est": 300,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 60.0,
            },
            {
                "orf_id": "k_ov_td",
                "prodigal_id": "2",
                "parent_contig": "k_ov",
                "orf_number": 2,
                "start": 102,
                "end": 1000,
                "strand": "+",
                "nt_length": 899,
                "aa_length_est": 299,
                "retained_for_diamond": True,
                "caller": "transdecoder",
                "score": 85.0,
            },
            {
                "orf_id": "k_ov_3",
                "prodigal_id": "3",
                "parent_contig": "k_ov",
                "orf_number": 3,
                "start": 1020,
                "end": 1180,
                "strand": "+",
                "nt_length": 161,
                "aa_length_est": 53,
                "retained_for_diamond": True,
                "caller": "pyrodigal",
                "score": 35.0,
            },
        ],
        fmt="parquet",
        include_extended=True,
    )
    # Both k_ov_1 (dropped) and k_ov_td (kept) have JEV hits; k_ov_3 has E. coli hit.
    # If k_ov_1 were not filtered, W_orf for 11072 would double (~0.934) and n_distinct_orfs would be 3.
    diamond = write_diamond_tsv(
        tmp_path / "d_ov_both.tsv",
        [
            [
                "k_ov_1",
                300,
                "YP_J1_DUP",
                "polyprotein [Japanese encephalitis virus]",
                96.0,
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
                "k_ov_td",
                299,
                "YP_J1",
                "polyprotein [Japanese encephalitis virus]",
                96.0,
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
                "k_ov_3",
                53,
                "WP_EC",
                "hypothetical [Escherichia coli]",
                95.0,
                50,
                1,
                50,
                1,
                50,
                1e-20,
                105.0,
                "562",
            ],
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd_ov.tsv",
        [["k_ov_1", 1, 150, "COG0050", "EF-Tu", 1e-50, 200.0, 80.0]],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_OV_BOTH",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    assert len(recs) == 1
    assert recs[0].support_fraction < 0.90
    assert recs[0].is_conserved_housekeeping is False
    jev_call = next(c for c in calls if c.taxid == 11072)
    assert jev_call.n_distinct_orfs == 2


def test_clinical_orf_thresholds_enforces_090_species_support(tmp_path: Path) -> None:
    """Clinical CONTIG_NR_ONLY contig with 0.87 support must NOT confirm at species (< 0.90)."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    orf_map = write_orf_map(
        tmp_path / "orf_clin.parquet",
        [
            {
                "orf_id": "k_c_1",
                "prodigal_id": "1",
                "parent_contig": "k_c",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "k_c_2",
                "prodigal_id": "2",
                "parent_contig": "k_c",
                "orf_number": 2,
                "start": 920,
                "end": 1070,
                "strand": "+",
                "nt_length": 151,
                "aa_length_est": 50,
                "retained_for_diamond": True,
            },
        ],
        fmt="parquet",
    )
    # 562 gets ~0.87 support (0.85 <= 0.87 < 0.90) vs 623: must collapse to family/genus, not species
    diamond = write_diamond_tsv(
        tmp_path / "d_clin.tsv",
        [
            [
                "k_c_1",
                300,
                "WP_562",
                "protein A [Escherichia coli]",
                99.0,
                290,
                1,
                290,
                1,
                290,
                1e-150,
                720.0,
                "562",
            ],
            [
                "k_c_2",
                50,
                "WP_623",
                "protein B [Shigella flexneri]",
                99.0,
                48,
                1,
                48,
                1,
                48,
                1e-30,
                150.0,
                "623",
            ],
        ],
    )
    recs, _, _ = run_consensus(
        sample_id="S_CLIN_NR",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[diamond],
    )
    assert len(recs) == 1
    assert 0.85 <= recs[0].support_fraction < 0.90 or recs[0].final_rank != "species"
    assert recs[0].final_rank != "species"
    assert recs[0].final_taxid != 562


def test_wildlife_novelty_step_up_nr_only_and_multi_modality(tmp_path: Path) -> None:
    """Wildlife divergent species calls (CONTIG_NR_ONLY 75% aa and MULTI 90% nt) step up to genus/family."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    orf_map = write_orf_map(
        tmp_path / "orf_nov.parquet",
        [
            {
                "orf_id": "k_nr_nov_1",
                "prodigal_id": "1",
                "parent_contig": "k_nr_nov",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "k_multi_nov_1",
                "prodigal_id": "2",
                "parent_contig": "k_multi_nov",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": True,
            },
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_nov.tsv",
        [
            [
                "k_nr_nov_1",
                400,
                "YP_JEV_DIV",
                "NS5 [Japanese encephalitis virus]",
                75.0,
                380,
                1,
                380,
                1,
                380,
                1e-100,
                420.0,
                "11072",
            ],
            [
                "k_multi_nov_1",
                400,
                "YP_COV_DIV",
                "ORF1b [Betacoronavirus pandemicum]",
                89.0,
                380,
                1,
                380,
                1,
                380,
                1e-120,
                500.0,
                "3406825",
            ],
        ],
    )
    blast = write_blastn_tsv(
        tmp_path / "b_nov.tsv",
        [
            [
                "k_multi_nov",
                1200,
                "NC_COV_DIV",
                "Betacoronavirus pandemicum isolate",
                90.0,
                1140,
                1,
                1140,
                1,
                1140,
                0.0,
                1500.0,
                "3406825",
                "Viruses",
            ],
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_WILD_NOV",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["k_nr_nov"].final_rank in {"genus", "family"}
    assert by_cid["k_nr_nov"].final_taxid != 11072
    assert "NOVEL_LINEAGE_CANDIDATE" in by_cid["k_nr_nov"].decision_trace
    assert by_cid["k_multi_nov"].final_rank in {"genus", "family"}
    assert by_cid["k_multi_nov"].final_taxid == 694002
    assert "NOVEL_LINEAGE_CANDIDATE" in by_cid["k_multi_nov"].decision_trace
    assert all(c.wildlife_novelty_flag == "NOVEL_LINEAGE_CANDIDATE" for c in calls)


def test_cross_modality_vector_dilution_and_patent_vector_quarantine(tmp_path: Path) -> None:
    """High-bitscore NR hit must not dilute NT vector top_band; patent vector titles quarantine."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_vec.tsv",
        [
            [
                "k_mixvec",
                1200,
                "VEC_PROM",
                "Cloning vector pcDNA3.1 promoter",
                99.5,
                160,
                1,
                160,
                1,
                160,
                1e-60,
                250.0,
                "32630",
                "other sequences",
            ],
            [
                "k_patvec",
                900,
                "PAT_VEC",
                "Sequence 1 from Patent US9876543 vector",
                99.0,
                900,
                1,
                900,
                1,
                900,
                0.0,
                1600.0,
                "12908",
                "other sequences",
            ],
            [
                "k_plasmid",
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
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_vec.tsv",
        [
            [
                "k_mixvec_1",
                300,
                "WP_TEM",
                "beta-lactamase TEM-1 [Klebsiella pneumoniae]",
                99.5,
                290,
                1,
                290,
                1,
                290,
                0.0,
                750.0,
                "573",
            ],
        ],
    )
    recs, _, _ = run_consensus(
        sample_id="S_MIXVEC",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["k_mixvec"].quarantine_status == QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT
    assert by_cid["k_mixvec"].amr_suppressed_vector is True
    assert by_cid["k_patvec"].quarantine_status == QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT
    assert by_cid["k_plasmid"].quarantine_status == QuarantineStatus.CLEAN
    assert by_cid["k_plasmid"].final_taxid == 573


def test_conserved_housekeeping_single_phylum_with_blastn_and_nr_only(tmp_path: Path) -> None:
    """Uncorroborated COG0050 caps single-phylum species to genus/family even with BLASTn; corroborated stays."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_hk.tsv",
        [
            [
                "k_hk_nt",
                1200,
                "CP_EC_EFTU",
                "Escherichia coli tufA",
                99.5,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2200.0,
                "562",
                "Bacteria",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_hk.tsv",
        [
            [
                "k_hk_nt_1",
                400,
                "WP_EFTU1",
                "elongation factor Tu [Escherichia coli]",
                99.5,
                390,
                1,
                390,
                1,
                390,
                0.0,
                780.0,
                "562",
            ],
            [
                "k_hk_nr_1",
                400,
                "WP_EFTU2",
                "elongation factor Tu [Escherichia coli]",
                99.5,
                390,
                1,
                390,
                1,
                390,
                0.0,
                780.0,
                "562",
            ],
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd_hk.tsv",
        [
            ["k_hk_nt_1", 1, 390, "COG0050", "EF-Tu elongation factor Tu", 0.0, 500.0, 95.0],
            ["k_hk_nr_1", 1, 390, "COG0050", "EF-Tu elongation factor Tu", 0.0, 500.0, 95.0],
        ],
    )
    recs, _, _ = run_consensus(
        sample_id="S_HK",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    by_cid = {r.contig_id: r for r in recs}
    for cid in ("k_hk_nt", "k_hk_nr"):
        rec = by_cid[cid]
        assert rec.is_conserved_housekeeping is True
        assert rec.final_rank in {"genus", "family"}
        assert rec.final_taxid != 562
        assert rec.confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
        assert "CONSERVED_LOCUS_SPECIES_CAP" in rec.decision_trace
        assert "conserved_housekeeping_domain:COG0050" in rec.warnings

    # When corroborated by a non-housekeeping E. coli contig, COG0050 is not capped
    blast_corr = write_blastn_tsv(
        tmp_path / "b_hk_corr.tsv",
        [
            [
                "k_hk_nt",
                1200,
                "CP_EC_EFTU",
                "Escherichia coli tufA",
                99.5,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2200.0,
                "562",
                "Bacteria",
            ],
            [
                "k_ec_main",
                2500,
                "CP_EC_MAIN",
                "Escherichia coli genomic DNA",
                99.8,
                2500,
                1,
                2500,
                1,
                2500,
                0.0,
                4500.0,
                "562",
                "Bacteria",
            ],
        ],
    )
    recs_corr, _, _ = run_consensus(
        sample_id="S_HK_CORR",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_corr],
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    by_cid_corr = {r.contig_id: r for r in recs_corr}
    assert by_cid_corr["k_hk_nt"].is_conserved_housekeeping is False
    assert by_cid_corr["k_hk_nt"].final_taxid == 562


def test_chimera_short_daughter_qcov_and_overlapping_arm_dedup(tmp_path: Path) -> None:
    """301 bp viral daughter on 2000 bp chimera rescues as SPLIT_LOW_CONFIDENCE; offset hits merge."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_chim_short.tsv",
        [
            [
                "k_cs",
                2000,
                "NC_HS",
                "Homo sapiens chr1",
                99.0,
                1650,
                1,
                1650,
                1,
                1650,
                0.0,
                3000.0,
                "9606",
                "Eukaryota",
            ],
            [
                "k_cs",
                2000,
                "NC_JEV",
                "Japanese encephalitis virus",
                99.0,
                301,
                1700,
                2000,
                1,
                301,
                1e-120,
                540.0,
                "11072",
                "Viruses",
            ],
            # Offset overlapping hits on the same non-host arm of k_ov_arm
            [
                "k_ov_arm",
                1600,
                "NC_HS2",
                "Homo sapiens chr2",
                99.0,
                740,
                1,
                740,
                1,
                740,
                0.0,
                1340.0,
                "9606",
                "Eukaryota",
            ],
            [
                "k_ov_arm",
                1600,
                "NC_FLU1",
                "Influenza A virus seg1",
                99.2,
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
                "k_ov_arm",
                1600,
                "NC_FLU2",
                "Influenza A virus seg1 var",
                98.5,
                844,
                755,
                1598,
                1,
                844,
                0.0,
                1500.0,
                "11320",
                "Viruses",
            ],
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "ab_chim.tsv",
        [
            {
                "contig_id": "k_cs",
                "contig_len_bp": 2000,
                "mapped_reads": 100,
                "rpm_total_reads": 100.0,
            },
            {
                "contig_id": "k_ov_arm",
                "contig_len_bp": 1600,
                "mapped_reads": 200,
                "rpm_total_reads": 200.0,
            },
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_CHIM_ADV",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        abundance_path=abund,
    )
    cs_daughters = [r for r in recs if r.split_parent_contig_id == "k_cs"]
    assert len(cs_daughters) == 1
    assert cs_daughters[0].final_taxid == 11072
    assert cs_daughters[0].contig_len_bp == 301
    assert cs_daughters[0].call_tier == "SPLIT_LOW_CONFIDENCE"

    ov_daughters = [r for r in recs if r.split_parent_contig_id == "k_ov_arm"]
    assert len(ov_daughters) == 1
    assert ov_daughters[0].final_taxid == 11320
    flu_call = next(c for c in calls if c.taxid == 11320)
    assert flu_call.n_contigs == 1


def test_diamond_multi_orf_shuffled_chunk_permutation_invariance(tmp_path: Path) -> None:
    """Shuffled multi-chunk DIAMOND + multi-ORF + flipped staxids produce byte-identical outputs."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    orf_map = write_orf_map(
        tmp_path / "orf_perm.parquet",
        [
            {
                "orf_id": "k_m_1",
                "prodigal_id": "1",
                "parent_contig": "k_m",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "k_m_2",
                "prodigal_id": "2",
                "parent_contig": "k_m",
                "orf_number": 2,
                "start": 920,
                "end": 1520,
                "strand": "+",
                "nt_length": 601,
                "aa_length_est": 200,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "k_tie_1",
                "prodigal_id": "3",
                "parent_contig": "k_tie",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
        ],
        fmt="parquet",
    )
    rows_a = [
        [
            "k_m_1",
            300,
            "YP_J1",
            "polyprotein [Japanese encephalitis virus]",
            98.0,
            290,
            1,
            290,
            1,
            290,
            1e-140,
            560.0,
            "11072",
        ],
        [
            "k_m_2",
            200,
            "YP_J2",
            "NS5 [Japanese encephalitis virus]",
            97.5,
            190,
            1,
            190,
            1,
            190,
            1e-90,
            380.0,
            "11072",
        ],
        [
            "k_tie_1",
            300,
            "WP_TIE",
            "porin [Enterobacteriaceae]",
            99.0,
            140,
            1,
            140,
            1,
            140,
            1e-80,
            290.0,
            "562;623",
        ],
        [
            "k_tie_1",
            300,
            "WP_TIE",
            "porin [Enterobacteriaceae]",
            99.0,
            140,
            160,
            299,
            160,
            299,
            1e-80,
            290.0,
            "623;562",
        ],
    ]
    rows_b = [
        rows_a[3].copy(),
        rows_a[1].copy(),
        rows_a[0].copy(),
        [
            "k_tie_1",
            300,
            "WP_TIE",
            "porin [Enterobacteriaceae]",
            99.0,
            140,
            1,
            140,
            1,
            140,
            1e-80,
            290.0,
            "623,562",
        ],
    ]
    out_1 = tmp_path / "perm_1"
    out_3 = tmp_path / "perm_3"
    run_consensus(
        sample_id="S_PERM_NR",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[write_diamond_tsv(tmp_path / "d_all.tsv", rows_a)],
        out_dir=out_1,
    )
    run_consensus(
        sample_id="S_PERM_NR",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[
            write_diamond_tsv(tmp_path / "d_c1.tsv", [rows_b[0]]),
            write_diamond_tsv(tmp_path / "d_c2.tsv", [rows_b[1], rows_b[2]]),
            write_diamond_tsv(tmp_path / "d_c3.tsv", [rows_b[3]]),
        ],
        out_dir=out_3,
    )
    assert (out_1 / "contig_calls.tsv").read_bytes() == (out_3 / "contig_calls.tsv").read_bytes()
    assert (out_1 / "taxon_summary.json").read_bytes() == (
        out_3 / "taxon_summary.json"
    ).read_bytes()


def test_cross_phylum_housekeeping_tie_not_stripped_by_same_domain_species(tmp_path: Path) -> None:
    """Same-domain clean E. coli (562) must NOT corroborate a COG0050 cross-phylum tie (562 vs 1423)."""
    td = write_taxdump(
        tmp_path / "td_6d",
        nodes=[
            (1, 1, "no rank"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (1224, 2, "phylum"),
            (543, 1224, "family"),
            (561, 543, "genus"),
            (562, 561, "species"),
            (1239, 2, "phylum"),
            (1423, 1239, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (1224, "Pseudomonadota", "scientific name"),
            (543, "Enterobacteriaceae", "scientific name"),
            (561, "Escherichia", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (1239, "Bacillota", "scientific name"),
            (1423, "Bacillus subtilis", "scientific name"),
        ],
    )
    blast = write_blastn_tsv(
        tmp_path / "b_6d.tsv",
        [
            [
                "k_ec_main",
                2500,
                "CP_EC_MAIN",
                "Escherichia coli genomic DNA",
                99.8,
                2500,
                1,
                2500,
                1,
                2500,
                0.0,
                4500.0,
                "562",
                "Bacteria",
            ],
            [
                "k_hk_ec",
                1200,
                "CP_EC_EFTU",
                "Escherichia coli tufA",
                99.5,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2200.0,
                "562",
                "Bacteria",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_6d.tsv",
        [
            [
                "k_hk_tie_1",
                400,
                "WP_EC",
                "elongation factor Tu [Escherichia coli]",
                96.0,
                390,
                1,
                390,
                1,
                390,
                0.0,
                780.0,
                "562",
            ],
            [
                "k_hk_tie_1",
                400,
                "WP_BS",
                "elongation factor Tu [Bacillus subtilis]",
                96.0,
                390,
                1,
                390,
                1,
                390,
                0.0,
                780.0,
                "1423",
            ],
            [
                "k_hk_ec_1",
                400,
                "WP_EC2",
                "elongation factor Tu [Escherichia coli]",
                99.5,
                390,
                1,
                390,
                1,
                390,
                0.0,
                780.0,
                "562",
            ],
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd_6d.tsv",
        [
            ["k_hk_tie_1", 1, 390, "COG0050", "EF-Tu elongation factor Tu", 0.0, 500.0, 95.0],
            ["k_hk_ec_1", 1, 390, "COG0050", "EF-Tu elongation factor Tu", 0.0, 500.0, 95.0],
        ],
    )
    recs, _, _ = run_consensus(
        sample_id="S_6D",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    by_cid = {r.contig_id: r for r in recs}
    tie_rec = by_cid["k_hk_tie"]
    assert tie_rec.is_conserved_housekeeping is True
    assert tie_rec.final_taxid == 2
    assert tie_rec.final_rank == "domain"
    assert tie_rec.confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert "conserved_housekeeping_domain:COG0050" in tie_rec.warnings
    assert "cross_phylum_homology_tie" in tie_rec.warnings

    corr_rec = by_cid["k_hk_ec"]
    assert corr_rec.is_conserved_housekeeping is False
    assert corr_rec.final_taxid == 562
    assert corr_rec.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE


def test_chimera_nr_only_daughter_rescue_and_aa_coords_preserved(tmp_path: Path) -> None:
    """2000 bp chimera (1..1650 human NT + 1700..2000 JEV NR-only) rescues NR daughter cleanly."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "b_8b.tsv",
        [
            [
                "k_cnr",
                2000,
                "NC_HS",
                "Homo sapiens chr1",
                99.0,
                1650,
                1,
                1650,
                1,
                1650,
                0.0,
                3000.0,
                "9606",
                "Eukaryota",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf_8b.parquet",
        [
            {
                "orf_id": "k_cnr_1",
                "prodigal_id": "1",
                "parent_contig": "k_cnr",
                "orf_number": 1,
                "start": 1700,
                "end": 2000,
                "strand": "+",
                "nt_length": 301,
                "aa_length_est": 100,
                "retained_for_diamond": True,
            },
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_8b.tsv",
        [
            [
                "k_cnr_1",
                100,
                "YP_JEV_NR",
                "NS5 [Japanese encephalitis virus]",
                96.0,
                95,
                1,
                95,
                1,
                95,
                1e-60,
                210.0,
                "11072",
            ],
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "ab_8b.tsv",
        [
            {
                "contig_id": "k_cnr",
                "contig_len_bp": 2000,
                "mapped_reads": 100,
                "rpm_total_reads": 100.0,
            },
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_8B",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        abundance_path=abund,
    )
    parent = next(r for r in recs if r.contig_id == "k_cnr")
    assert parent.quarantine_status == QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE
    assert parent.mapped_reads == 0

    daughters = [r for r in recs if r.split_parent_contig_id == "k_cnr"]
    assert len(daughters) == 1
    d = daughters[0]
    assert d.final_taxid == 11072
    assert d.contig_len_bp == 301
    assert d.call_tier == "SPLIT_LOW_CONFIDENCE"
    assert d.evidence_basis == EvidenceBasis.CONTIG_NR_ONLY
    assert d.nt_support_summary is None
    assert d.nr_support_summary is not None
    assert d.nr_support_summary["qcov_nr"] == pytest.approx(0.95)

    jev_call = next(c for c in calls if c.taxid == 11072)
    assert jev_call.evidence_basis == EvidenceBasis.CONTIG_NR_ONLY
    assert jev_call.n_contigs == 1


def test_wildlife_viral_housekeeping_step8_stays_low_confidence(tmp_path: Path) -> None:
    """Wildlife RNA viral contig with 2 ORFs carrying only PFAM00012 stays LOW_CONFIDENCE_CANDIDATE."""
    taxdump_dir = write_default_clinical_taxdump(tmp_path / "td")
    orf_map = write_orf_map(
        tmp_path / "orf_6f.parquet",
        [
            {
                "orf_id": "k_vhk_1",
                "prodigal_id": "1",
                "parent_contig": "k_vhk",
                "orf_number": 1,
                "start": 1,
                "end": 700,
                "strand": "+",
                "nt_length": 700,
                "aa_length_est": 233,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "k_vhk_2",
                "prodigal_id": "2",
                "parent_contig": "k_vhk",
                "orf_number": 2,
                "start": 710,
                "end": 1400,
                "strand": "+",
                "nt_length": 691,
                "aa_length_est": 230,
                "retained_for_diamond": True,
            },
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "d_6f.tsv",
        [
            [
                "k_vhk_1",
                233,
                "YP_HSP1",
                "HSP70-like protein [Japanese encephalitis virus]",
                90.0,
                220,
                1,
                220,
                1,
                220,
                1e-100,
                450.0,
                "11072",
            ],
            [
                "k_vhk_2",
                230,
                "YP_HSP2",
                "chaperone domain [Japanese encephalitis virus]",
                90.0,
                210,
                1,
                210,
                1,
                210,
                1e-80,
                350.0,
                "11072",
            ],
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd_6f.tsv",
        [
            ["k_vhk_1", 1, 220, "PFAM00012", "HSP70 heat shock protein", 1e-60, 210.0, 85.0],
        ],
    )
    recs, _, _ = run_consensus(
        sample_id="S_6F",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        taxdump_dir=taxdump_dir,
        orf_map_path=orf_map,
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    assert len(recs) == 1
    rec = recs[0]
    assert rec.is_conserved_housekeeping is True
    assert rec.final_rank == "genus"
    assert rec.final_taxid == 11051
    assert rec.confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert "conserved_housekeeping_domain:PFAM00012" in rec.warnings
    assert "NOVEL_LINEAGE_CANDIDATE" not in rec.decision_trace


def test_load_taxdump_bom_and_ictv_vmr_variant_headers(tmp_path: Path) -> None:
    """M1a: UTF-8 BOM on taxonomy_tsv & ictv_vmr, variant ICTV headers, and strict unexpected-header error."""
    tax_tsv = tmp_path / "taxonomy_bom.tsv"
    tax_tsv.write_bytes(
        b"\xef\xbb\xbf"
        + b"taxid\tdomain\tfamily\tgenus\tspecies\n"
        + b"11072\tViruses\tFlaviviridae\tOrthoflavivirus\tJapanese encephalitis virus\n"
    )
    ictv_variant = tmp_path / "ictv_variant.tsv"
    ictv_variant.write_bytes(
        b"\xef\xbb\xbf"
        + b"Virus NCBI TaxID\tICTV Species\n"
        + b"11072\tOrthoflavivirus japonicum\n"
    )
    idx = load_taxdump(taxonomy_tsv=tax_tsv, ictv_vmr=ictv_variant)
    assert idx.names[11072] == "Japanese encephalitis virus"
    assert idx.ictv_binomials[11072] == "Orthoflavivirus japonicum"

    bad_ictv = tmp_path / "ictv_bad.tsv"
    bad_ictv.write_text("Realm\tFamily\nRiboviria\tFlaviviridae\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="missing required TaxID or Species columns"):
        load_taxdump(taxonomy_tsv=tax_tsv, ictv_vmr=bad_ictv)


def test_load_taxdump_tsv_unmatched_quotes_and_large_fields(tmp_path: Path) -> None:
    """M1a r2: TSV taxonomy_tsv & ictv_vmr use QUOTE_NONE (no row swallowing on unmatched '\"') and raise field_size_limit."""
    large_species = "Virus_" + ("x" * 180_000)
    tax_tsv = tmp_path / "taxonomy_quotes.tsv"
    tax_tsv.write_text(
        "taxid\tdomain\tspecies\n"
        '99010\tViruses\t"Hypothetical virus\n'
        "99011\tViruses\tNormal virus\n"
        f"99012\tViruses\t{large_species}\n",
        encoding="utf-8",
    )
    ictv_tsv = tmp_path / "ictv_quotes.tsv"
    ictv_tsv.write_text(
        "NCBI TaxID\tICTV Species\n"
        '99010\t"Hypothetical virus binomial\n'
        "99011\tNormal virus binomial\n"
        f"99012\t{large_species}\n",
        encoding="utf-8",
    )
    idx = load_taxdump(taxonomy_tsv=tax_tsv, ictv_vmr=ictv_tsv)
    assert 99010 in idx.nodes
    assert 99011 in idx.nodes
    assert 99012 in idx.nodes
    assert idx.names[99010] == '"Hypothetical virus'
    assert idx.names[99011] == "Normal virus"
    assert idx.ictv_binomials[99010] == '"Hypothetical virus binomial'
    assert idx.ictv_binomials[99011] == "Normal virus binomial"
    assert idx.ictv_binomials[99012] == large_species

    # Comma-delimited ICTV CSV preserves standard CSV quoting
    ictv_csv = tmp_path / "ictv_quoted.csv"
    ictv_csv.write_text(
        'NCBI TaxID,ICTV Species\n"99010,99011","Quoted, Binomial"\n',
        encoding="utf-8",
    )
    idx_csv = load_taxdump(taxonomy_tsv=tax_tsv, ictv_vmr=ictv_csv)
    assert idx_csv.ictv_binomials[99010] == "Quoted, Binomial"
    assert idx_csv.ictv_binomials[99011] == "Quoted, Binomial"
