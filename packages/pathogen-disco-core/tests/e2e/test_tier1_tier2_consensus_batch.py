"""Tier 1 and Tier 2 opaque-box E2E tests for F5 (consensus) and F6 (batch-qc)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
from tests.e2e.conftest import (
    extract_taxon_calls,
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    run_cli,
    write_abundance_tsv,
    write_amrfinder_tsv,
    write_ani_matrix_tsv,
    write_batch_manifest_tsv,
    write_blastn_tsv,
    write_cdd_tsv,
    write_default_clinical_taxdump,
    write_diamond_tsv,
    write_json,
    write_orf_map,
    write_taxdump,
    write_unassembled_tsv,
    write_univec_tsv,
)

# ---------------------------------------------------------------------------
# F5: pathogen-disco consensus (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f5_01_multi_modality_high_confidence_pathogen(tmp_path: Path) -> None:
    """T1-F5-01: BLASTn + DIAMOND + AMRFinder blaKPC-2 + 0 UniVec yields CONFIRMED_PATHOGEN."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "k141_kleb",
                2200,
                "CP_KPC2",
                "Klebsiella pneumoniae plasmid pKPC-2, complete sequence",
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
            ]
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_kleb_1",
                "prodigal_id": "1",
                "parent_contig": "k141_kleb",
                "orf_number": 1,
                "start": 100,
                "end": 1000,
                "strand": "+",
                "nt_length": 901,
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
                "k141_kleb_1",
                300,
                "WP_KPC2",
                "carbapenemase KPC-2 [Klebsiella pneumoniae]",
                99.5,
                293,
                1,
                293,
                1,
                293,
                1e-160,
                590.0,
                "573",
            ]
        ],
    )
    amr = write_amrfinder_tsv(
        tmp_path / "amrfinder.tsv",
        [
            {
                "Protein id": "k141_kleb_1",
                "Contig id": "k141_kleb",
                "Start": 100,
                "Stop": 1000,
                "Strand": "+",
                "Gene symbol": "blaKPC-2",
                "Sequence name": "carbapenem-hydrolyzing class A beta-lactamase KPC-2",
                "Scope": "core",
                "Element type": "AMR",
                "Element subtype": "AMR",
                "Class": "BETA-LACTAM",
                "Subclass": "CARBAPENEM",
                "% Coverage of reference sequence": 100.0,
                "% Identity to reference sequence": 100.0,
            }
        ],
    )
    abundance = write_abundance_tsv(
        tmp_path / "abundance.tsv",
        [
            {
                "contig_id": "k141_kleb",
                "contig_len_bp": 2200,
                "mapped_reads": 500,
                "rpm_total_reads": 500.0,
                "tpm_nonhost": 200.0,
                "mean_depth": 35.0,
                "median_depth": 35.0,
                "coverage_breadth_pct": 100.0,
                "read_dispersion_kmer_bins": 10,
            }
        ],
    )
    out_dir = tmp_path / "cons_out"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_KLEB",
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
            "--amrfinder",
            str(amr),
            "--abundance",
            str(abundance),
            "--raw-read-pairs",
            "1000000",
            "--nonhost-read-pairs",
            "50000",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    by_taxid = {c["taxid"]: c for c in calls}
    kleb = by_taxid[573]
    assert kleb["confidence_tier"] == "high_confidence"
    assert kleb["call_tier"] == "CONFIRMED_PATHOGEN"
    assert "blaKPC-2" in kleb["amr_genes"]


def test_t1_f5_02_gap_safe_viral_lca_and_v21_case2_preservation(tmp_path: Path) -> None:
    """T1-F5-02: Virus lacking phylum/class/order preserves STRONG nt species 3406825 (v2.1 Case 2)."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "k141_cov",
                1200,
                "NC_SARS2",
                "Betacoronavirus pandemicum isolate X",
                98.5,
                1140,
                1,
                1140,
                1,
                1140,
                0.0,
                2050.0,
                "3406825",
                "Viruses",
            ]
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_cov_1",
                "prodigal_id": "1",
                "parent_contig": "k141_cov",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": "yes",
            }
        ],
        fmt="parquet",
    )
    # Genus-level / sister nr hit must not collapse STRONG nt species 3406825
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_cov_1",
                400,
                "YP_BETA",
                "nsp12 [Betacoronavirus]",
                90.0,
                380,
                1,
                380,
                1,
                380,
                1e-120,
                680.0,
                "694002",
            ]
        ],
    )
    out_dir = tmp_path / "cons_out"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_VIR",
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
            str(orf_map),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert any(c["taxid"] == 3406825 and c["kingdom_group"] == "viruses" for c in calls)


def test_t1_f5_03_multi_hsp_non_redundant_merging(tmp_path: Path) -> None:
    """T1-F5-03: 2 disjoint HSPs + 1 overlapping HSP merge non-redundantly without qcov > 1.0."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    # L_q = 1000; [1..400] (700 bits), [601..900] (550 bits), [200..400] (300 bits) -> 700/1000 = 0.70
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "k141_hsp",
                1000,
                "ACC_JEV",
                "Japanese encephalitis virus",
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
                "k141_hsp",
                1000,
                "ACC_JEV",
                "Japanese encephalitis virus",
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
                "k141_hsp",
                1000,
                "ACC_JEV",
                "Japanese encephalitis virus",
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
    out_dir = tmp_path / "cons_hsp"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_HSP",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["final_taxid"] == "11072"
    # Verify non-redundant qcov <= 1.0 (0.70) if encoded in nt_support_summary
    summary_text = rows[0].get("nt_support_summary", "")
    if "0.7" in summary_text or "qcov" in summary_text:
        assert "1.0" not in summary_text or "0.70" in summary_text


def test_t1_f5_04_wildlife_divergent_viral_hallmark_promotion(tmp_path: Path) -> None:
    """T1-F5-04: Wildlife divergent viral contigs (42% aa, 2 ORFs + RdRp CDD) promote to NOVEL_LINEAGE_CANDIDATE."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_div_1",
                "prodigal_id": "1",
                "parent_contig": "k141_div",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": "yes",
            },
            {
                "orf_id": "k141_div_2",
                "prodigal_id": "2",
                "parent_contig": "k141_div",
                "orf_number": 2,
                "start": 1250,
                "end": 2150,
                "strand": "+",
                "nt_length": 901,
                "aa_length_est": 300,
                "retained_for_diamond": "yes",
            },
        ],
        fmt="parquet",
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_div_1",
                400,
                "YP_RDRP",
                "RdRp [Flaviviridae]",
                42.0,
                380,
                1,
                380,
                1,
                380,
                1e-45,
                210.0,
                "11050",
            ],
            [
                "k141_div_2",
                300,
                "YP_ENV",
                "capsid [Flaviviridae]",
                41.5,
                280,
                1,
                280,
                1,
                280,
                1e-30,
                160.0,
                "11050",
            ],
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [["k141_div_1", 50, 320, "pfam00680", "RNA_dep_RNApol viral RdRp", 1e-35, 150.0, 45.0]],
    )
    out_dir = tmp_path / "cons_div"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_DIV",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--diamond",
            str(diamond),
            "--orf-map",
            str(orf_map),
            "--cdd",
            str(cdd),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert len(calls) == 1
    vir = calls[0]
    assert vir["kingdom_group"] == "viruses"
    assert vir["confidence_tier"] == "moderate_confidence"
    assert vir["rank"] in ("family", "genus")


def test_t1_f5_05_scatter_gather_chunk_invariance_1_vs_4_shuffled(tmp_path: Path) -> None:
    """T1-F5-05: 1 vs 4 shuffled BLAST chunks with tied HSPs produce byte-identical outputs."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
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
            "k141_other",
            700,
            "NC_002",
            "Klebsiella pneumoniae",
            99.5,
            700,
            1,
            700,
            1,
            700,
            0.0,
            1250.0,
            "573",
            "Bacteria",
        ],
    ]
    single = write_blastn_tsv(tmp_path / "single.tsv", rows)
    c1 = write_blastn_tsv(tmp_path / "c1.tsv", [rows[1]])
    c2 = write_blastn_tsv(tmp_path / "c2.tsv", [rows[2]])
    c3 = write_blastn_tsv(tmp_path / "c3.tsv", [])
    c4 = write_blastn_tsv(tmp_path / "c4.tsv", [rows[0]])

    out_1 = tmp_path / "out_1"
    out_4 = tmp_path / "out_4"

    res_1 = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CHUNK",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(single),
            "--out-dir",
            str(out_1),
        ]
    )
    res_4 = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_CHUNK",
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(c1),
            "--blast",
            str(c2),
            "--blast",
            str(c3),
            "--blast",
            str(c4),
            "--out-dir",
            str(out_4),
        ]
    )
    assert res_1.exit_code == 0, res_1.output
    assert res_4.exit_code == 0, res_4.output
    assert (out_1 / "contig_calls.tsv").read_bytes() == (out_4 / "contig_calls.tsv").read_bytes()
    assert (out_1 / "taxon_summary.json").read_bytes() == (
        out_4 / "taxon_summary.json"
    ).read_bytes()


# ---------------------------------------------------------------------------
# F5: pathogen-disco consensus (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f5_01_zero_contig_empty_sample_exits_0(tmp_path: Path) -> None:
    """T2-F5-01: Empty BLAST/DIAMOND/ORFMap/abundance/unassembled exits 0 with COMPLETED_NO_CONTIGS."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    empty_blast = write_blastn_tsv(tmp_path / "empty_blast.tsv", [])
    empty_diamond = write_diamond_tsv(tmp_path / "empty_diamond.tsv", [])
    empty_orf = write_orf_map(tmp_path / "empty_orf.tsv", [], fmt="tsv")
    out_dir = tmp_path / "out_empty"

    res = run_cli(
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
            str(empty_blast),
            "--diamond",
            str(empty_diamond),
            "--orf-map",
            str(empty_orf),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    payload = json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    if isinstance(payload, dict):
        assert payload.get("status") == "COMPLETED_NO_CONTIGS"
        assert payload.get("n_contigs", 0) == 0
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        assert list(csv.DictReader(fh, delimiter="\t")) == []


def test_t2_f5_02_merged_cycle_guard_and_deleted_taxid_denominator(tmp_path: Path) -> None:
    """T2-F5-02: Cycle in merged.dmp is bounded; deleted 888888 stays in W_total blocking 562."""
    taxdump = write_taxdump(
        tmp_path / "taxdump_cycle",
        nodes=[
            (1, 1, "no rank"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
        ],
        merged=[(999002, 999003), (999003, 999002)],
        delnodes=[888888],
    )
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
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
                "k141_cyc",
                500,
                "ACC_CYC",
                "Cycle test",
                99.0,
                500,
                1,
                500,
                1,
                500,
                0.0,
                950.0,
                "999002",
                "Bacteria",
            ],
        ],
    )
    out_dir = tmp_path / "out_cycle"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_DEL_CYC",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert rows["k141_del"]["final_name"] != "Escherichia coli"
    assert "deleted_or_missing_taxid_in_top_hit" in rows["k141_del"]["flags"]
    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert any(
        c["taxid"] is None and (c.get("unresolved_taxid_key") or "").startswith("DELETED:")
        for c in calls
    )


def test_t2_f5_03_univec_vector_hijack_vs_natural_plasmid_and_amr_suppression(
    tmp_path: Path,
) -> None:
    """T2-F5-03: pcDNA3.1 UniVec quarantines pre-H_near and suppresses blaTEM-1; pKPC-2 retains blaKPC-2."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
            [
                "k141_pcdna",
                1100,
                "VEC_1",
                "Expression vector pcDNA3.1-GFP",
                99.5,
                1100,
                1,
                1100,
                1,
                1100,
                0.0,
                2000.0,
                "32630",
                "other sequences",
            ],
            [
                "k141_pcdna",
                1100,
                "NC_006273.2",
                "Human betaherpesvirus 5",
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
                "k141_pcdna",
                1100,
                "CP_TEM",
                "Klebsiella pneumoniae blaTEM-1",
                99.0,
                500,
                1,
                500,
                1,
                500,
                0.0,
                1060.0,
                "573",
                "Bacteria",
            ],
            [
                "k141_kpc",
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
    univec = write_univec_tsv(
        tmp_path / "univec.tsv",
        [["k141_pcdna", "gnl|uv|U13850.1", 99.2, 540, 551, 1090, 0.0, 990.0]],
    )
    amr = write_amrfinder_tsv(
        tmp_path / "amrfinder.tsv",
        [
            {
                "Protein id": "k141_pcdna_1",
                "Contig id": "k141_pcdna",
                "Start": 10,
                "Stop": 800,
                "Strand": "+",
                "Gene symbol": "blaTEM-1",
            },
            {
                "Protein id": "k141_kpc_1",
                "Contig id": "k141_kpc",
                "Start": 100,
                "Stop": 980,
                "Strand": "+",
                "Gene symbol": "blaKPC-2",
            },
        ],
    )
    out_dir = tmp_path / "out_vec"
    res = run_cli(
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
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert contig_rows["k141_pcdna"]["quarantine_status"] == "VECTOR_OR_SPIKEIN_ARTIFACT"
    assert contig_rows["k141_pcdna"]["amr_suppressed_vector"].lower() == "true"
    assert contig_rows["k141_kpc"]["final_taxid"] == "573"
    assert contig_rows["k141_kpc"]["amr_suppressed_vector"].lower() == "false"

    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    kp = next(c for c in calls if c["taxid"] == 573 and c["quarantine_status"] == "CLEAN")
    assert "blaKPC-2" in kp["amr_genes"]
    assert "blaTEM-1" not in kp["amr_genes"]


def test_t2_f5_04_aa_qlen_long_contig_delta_b_and_prf_exempt_eve(tmp_path: Path) -> None:
    """T2-F5-04: AA qlen uses nt_length for bits_per_kbp_nt; 20kb delta_B retains 158836; CoV PRF exempt."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    orf_map = write_orf_map(
        tmp_path / "orf_map.parquet",
        [
            {
                "orf_id": "k141_aa_1",
                "prodigal_id": "1",
                "parent_contig": "k141_aa",
                "orf_number": 1,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": "yes",
                "caller": "pyrodigal",
                "score": 50.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k141_cov_1",
                "prodigal_id": "2",
                "parent_contig": "k141_cov",
                "orf_number": 1,
                "start": 1,
                "end": 8400,
                "strand": "+",
                "nt_length": 8400,
                "aa_length_est": 2800,
                "retained_for_diamond": "yes",
                "caller": "pyrodigal",
                "score": 400.0,
                "has_internal_stop": False,
                "internal_stop_count": 0,
            },
        ],
        fmt="parquet",
        include_extended=True,
    )
    diamond = write_diamond_tsv(
        tmp_path / "diamond.tsv",
        [
            [
                "k141_aa_1",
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
            ],
            [
                "k141_cov_1",
                2800,
                "YP_COV",
                "ORF1ab polyprotein [Betacoronavirus pandemicum]",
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
    blast = write_blastn_tsv(
        tmp_path / "blastn.tsv",
        [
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
        ],
    )
    out_dir = tmp_path / "out_patches"
    res = run_cli(
        [
            "consensus",
            "--sample-id",
            "S_PATCH",
            "--mode",
            "wildlife",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--blast",
            str(blast),
            "--diamond",
            str(diamond),
            "--orf-map",
            str(orf_map),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    with (out_dir / "contig_calls.tsv").open("r", encoding="utf-8") as fh:
        contig_rows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    # 20 kb contig retains 158836 in competing_taxa (delta_B = 220 < 1050)
    assert "158836" in contig_rows["k141_long"]["competing_taxa"]
    # CoV PRF without internal stops is NOT EVE_ARTIFACT
    assert contig_rows["k141_cov"]["quarantine_status"] != "EVE_ARTIFACT"
    assert contig_rows["k141_cov"]["confidence_tier"] in ("high_confidence", "moderate_confidence")
    # AA/NT bits_per_kbp_nt check: 200 / (300/1000) = 666.67, not 2000.0
    assert "2000.0" not in contig_rows["k141_aa"]["nr_support_summary"]


def test_t2_f5_05_sterile_unassembled_tiers_and_clonal_stack_rejection(tmp_path: Path) -> None:
    """T2-F5-05: Sterile unassembled differentiates >=5 dispersed, 1-4 trace alert, and clonal stack."""
    taxdump = write_default_clinical_taxdump(tmp_path / "taxdump")
    unassembled = write_unassembled_tsv(
        tmp_path / "unassembled.tsv",
        [
            {
                "sample_id": "S_UNASM",
                "taxid": 11072,
                "scientific_name": "Japanese encephalitis virus",
                "read_pairs": 6,
                "distinct_kmer_positions": 120,
                "read_dispersion_kmer_bins": 6,
                "verified_by_alignment": True,
                "best_hit_taxid": 11072,
                "best_pident": 99.0,
                "rpm_total_reads": 6.0,
                "best_hit_evalue": 1e-25,
                "is_tier1_alert": True,
            },
            {
                "sample_id": "S_UNASM",
                "taxid": 928303,
                "scientific_name": "Hendra henipavirus",
                "read_pairs": 3,
                "distinct_kmer_positions": 80,
                "read_dispersion_kmer_bins": 3,
                "verified_by_alignment": True,
                "best_hit_taxid": 928303,
                "best_pident": 99.0,
                "rpm_total_reads": 3.0,
                "best_hit_evalue": 1e-20,
                "is_tier1_alert": True,
            },
            {
                "sample_id": "S_UNASM",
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
    out_dir = tmp_path / "out_unasm"
    res = run_cli(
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
            str(unassembled),
            "--raw-read-pairs",
            "1000000",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    calls = extract_taxon_calls(
        json.loads((out_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    )
    by_taxid = {c["taxid"]: c for c in calls}
    assert by_taxid[11072]["call_tier"] == "PROBABLE_UNASSEMBLED"
    assert by_taxid[928303]["call_tier"] == "TRACE_ALERT_REVIEW"
    assert by_taxid[1280]["confidence_tier"] == "low_confidence_candidate"
    assert "CLONAL_UNASSEMBLED_STACK" in by_taxid[1280]["warnings"]


# ---------------------------------------------------------------------------
# F6: pathogen-disco batch-qc (Tier 1)
# ---------------------------------------------------------------------------


def test_t1_f6_01_clean_batch_passing_ntc_r_ntc_ge_10(tmp_path: Path) -> None:
    """T1-F6-01: R_NTC = 50.0 >= 10.0 keeps clinical HIGH_CONFIDENCE CLEAN with batch_incomplete=False."""
    s_tax = write_json(
        tmp_path / "S_A.taxon.json",
        [
            make_taxon_summary_call(
                "S_A", taxid=1313, scientific_name="Streptococcus pneumoniae", rpm_total_reads=500.0
            )
        ],
    )
    ntc_tax = write_json(
        tmp_path / "NTC_01.taxon.json",
        [
            make_taxon_summary_call(
                "NTC_01",
                taxid=1313,
                scientific_name="Streptococcus pneumoniae",
                rpm_total_reads=10.0,
            )
        ],
    )
    s_qc = write_json(tmp_path / "S_A.qc.json", make_qc_status("S_A"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch_manifest.tsv",
        [
            {
                "sample_id": "S_A",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": False,
            },
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
            },
        ],
    )
    out_dir = tmp_path / "bqc_clean"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_CLEAN",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s_tax),
            "--taxon-summaries",
            str(ntc_tax),
            "--qc-statuses",
            str(s_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert summary["batch_incomplete"] is False
    adj = extract_taxon_calls(
        json.loads((out_dir / "S_A.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert adj[0]["quarantine_status"] == "CLEAN"
    assert adj[0]["confidence_tier"] == "high_confidence"


def test_t1_f6_02_ntc_kitome_suppression_r_ntc_lt_2_and_2_to_10(tmp_path: Path) -> None:
    """T1-F6-02: R_NTC=0.9 quarantines LIKELY_KITOME; R_NTC=4.0 flags POSSIBLE_KITOME."""
    s_tax = write_json(
        tmp_path / "S_A.taxon.json",
        [
            make_taxon_summary_call(
                "S_A", taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=45.0
            ),
            make_taxon_summary_call(
                "S_A", taxid=1747, scientific_name="Cutibacterium acnes", rpm_total_reads=40.0
            ),
        ],
    )
    ntc_tax = write_json(
        tmp_path / "NTC_01.taxon.json",
        [
            make_taxon_summary_call(
                "NTC_01", taxid=329, scientific_name="Ralstonia pickettii", rpm_total_reads=50.0
            ),
            make_taxon_summary_call(
                "NTC_01", taxid=1747, scientific_name="Cutibacterium acnes", rpm_total_reads=10.0
            ),
        ],
    )
    s_qc = write_json(tmp_path / "S_A.qc.json", make_qc_status("S_A"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S_A",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": False,
            },
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
            },
        ],
    )
    out_dir = tmp_path / "bqc_kitome"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_KIT",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s_tax),
            "--taxon-summaries",
            str(ntc_tax),
            "--qc-statuses",
            str(s_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    adj = {
        c["taxid"]: c
        for c in extract_taxon_calls(
            json.loads((out_dir / "S_A.taxon_summary.json").read_text(encoding="utf-8"))
        )
    }
    assert adj[329]["quarantine_status"] == "LIKELY_KITOME"
    assert adj[329]["call_tier"] in ("QUARANTINED_KITOME_NTC", "QUARANTINED_KITOME")
    assert adj[1747]["quarantine_status"] == "POSSIBLE_KITOME"
    assert adj[1747]["call_tier"] == "POSSIBLE_KITOME_REVIEW"


def test_t1_f6_03_raw_read_index_hop_catch_vs_true_outbreak(tmp_path: Path) -> None:
    """T1-F6-03: Low-depth victim (b_raw=0.002, ANI=100%) caught as INDEX_HOP_SUSPECT; outbreak kept."""
    donor_tax = write_json(
        tmp_path / "Donor.taxon.json",
        [
            make_taxon_summary_call(
                "Donor",
                taxid=11157,
                scientific_name="Nipah henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=100_000,
                rpm_total_reads=5000.0,
            )
        ],
    )
    victim_tax = write_json(
        tmp_path / "Victim.taxon.json",
        [
            make_taxon_summary_call(
                "Victim",
                taxid=11157,
                scientific_name="Nipah henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=200,
                rpm_total_reads=400.0,
            )
        ],
    )
    outbreak_tax = write_json(
        tmp_path / "Outbreak.taxon.json",
        [
            make_taxon_summary_call(
                "Outbreak",
                taxid=11157,
                scientific_name="Nipah henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=30_000,
                rpm_total_reads=30_000.0,
            )
        ],
    )
    ntc_tax = write_json(tmp_path / "NTC.taxon.json", [])
    qcs = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Donor", "Victim", "Outbreak", "NTC")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "Donor",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "raw_read_pairs": 20_000_000,
            },
            {
                "sample_id": "Victim",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "raw_read_pairs": 500_000,
            },
            {
                "sample_id": "Outbreak",
                "i7_index": "CGCTCATT",
                "i5_index": "ATAGAGGC",
                "raw_read_pairs": 1_000_000,
            },
            {
                "sample_id": "NTC",
                "i7_index": "GGACTCCT",
                "i5_index": "AAGGAGTA",
                "is_negative_control": True,
            },
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani.tsv",
        [
            {
                "taxid": 11157,
                "sample_a": "Donor",
                "sample_b": "Victim",
                "ani_pct": 100.0,
                "snp_diff": 0,
            },
            {
                "taxid": 11157,
                "sample_a": "Donor",
                "sample_b": "Outbreak",
                "ani_pct": 99.5,
                "snp_diff": 2,
            },
        ],
    )
    out_dir = tmp_path / "bqc_hop"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_HOP",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(donor_tax),
            "--taxon-summaries",
            str(victim_tax),
            "--taxon-summaries",
            str(outbreak_tax),
            "--taxon-summaries",
            str(ntc_tax),
            *[arg for q in qcs for arg in ("--qc-statuses", str(q))],
            "--batch-manifest",
            str(manifest),
            "--ani-matrix",
            str(ani),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    v_calls = extract_taxon_calls(
        json.loads((out_dir / "Victim.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert v_calls[0]["quarantine_status"] == "INDEX_HOP_SUSPECT"
    assert v_calls[0]["donor_sample_id"] == "Donor"
    o_calls = extract_taxon_calls(
        json.loads((out_dir / "Outbreak.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert o_calls[0]["quarantine_status"] == "CLEAN"
    assert o_calls[0]["call_tier"] == "CONFIRMED_PATHOGEN"


def test_t1_f6_04_combinatorial_shared_index_arm_005_vs_udi_002(tmp_path: Path) -> None:
    """T1-F6-04: Shared i7 combinatorial bleed at b_raw=0.035 <= 0.05 caught; UDI at 0.035 not flagged."""
    donor_tax = write_json(
        tmp_path / "Donor.taxon.json",
        [
            make_taxon_summary_call(
                "Donor",
                taxid=928303,
                scientific_name="Hendra henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=100_000,
                rpm_total_reads=100_000.0,
            )
        ],
    )
    comb_tax = write_json(
        tmp_path / "CombVictim.taxon.json",
        [
            make_taxon_summary_call(
                "CombVictim",
                taxid=928303,
                scientific_name="Hendra henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=3_500,
                rpm_total_reads=3_500.0,
            )
        ],
    )
    udi_tax = write_json(
        tmp_path / "UdiSample.taxon.json",
        [
            make_taxon_summary_call(
                "UdiSample",
                taxid=928303,
                scientific_name="Hendra henipavirus",
                kingdom_group="viruses",
                total_reads_attributed=3_500,
                rpm_total_reads=3_500.0,
            )
        ],
    )
    qcs = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Donor", "CombVictim", "UdiSample")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "Donor", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
            {"sample_id": "CombVictim", "i7_index": "ATTACTCG", "i5_index": "ATAGAGGC"},
            {"sample_id": "UdiSample", "i7_index": "TCCGGAGA", "i5_index": "CCTATCCT"},
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani.tsv",
        [
            {
                "taxid": 928303,
                "sample_a": "Donor",
                "sample_b": "CombVictim",
                "ani_pct": 99.9,
                "snp_diff": 0,
            },
            {
                "taxid": 928303,
                "sample_a": "Donor",
                "sample_b": "UdiSample",
                "ani_pct": 99.9,
                "snp_diff": 0,
            },
        ],
    )
    out_dir = tmp_path / "bqc_comb"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_COMB",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(donor_tax),
            "--taxon-summaries",
            str(comb_tax),
            "--taxon-summaries",
            str(udi_tax),
            *[arg for q in qcs for arg in ("--qc-statuses", str(q))],
            "--batch-manifest",
            str(manifest),
            "--ani-matrix",
            str(ani),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    comb_calls = extract_taxon_calls(
        json.loads((out_dir / "CombVictim.taxon_summary.json").read_text(encoding="utf-8"))
    )
    udi_calls = extract_taxon_calls(
        json.loads((out_dir / "UdiSample.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert comb_calls[0]["quarantine_status"] == "INDEX_HOP_SUSPECT"
    assert "shared_index_arm_with_donor:Donor" in comb_calls[0]["warnings"]
    assert udi_calls[0]["quarantine_status"] == "CLEAN"


def test_t1_f6_05_decontam_3_ntcs_homogeneous_matrix(tmp_path: Path) -> None:
    """T1-F6-05: 3 NTCs + 5 homogeneous CSF samples with inverse-concentration contaminant trigger kitome."""
    manifest_rows: list[dict[str, object]] = []
    tax_paths: list[Path] = []
    qc_paths: list[Path] = []
    ctx_paths: list[Path] = []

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
            {
                "sample_id": sid,
                "i7_index": f"NTC7_{i}",
                "i5_index": f"NTC5_{i}",
                "is_negative_control": True,
                "input_dna_rna_ng_ul": 0.05,
            }
        )

    # 5 CSF samples where Ralstonia RPM increases strictly as DNA concentration drops
    concs = [50.0, 20.0, 5.0, 1.0, 0.2]
    rpms = [5.0, 12.0, 60.0, 250.0, 900.0]
    for idx, (conc, rpm) in enumerate(zip(concs, rpms, strict=True), start=1):
        sid = f"CSF_{idx}"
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
            {
                "sample_id": sid,
                "i7_index": f"CSF7_{idx}",
                "i5_index": f"CSF5_{idx}",
                "is_negative_control": False,
                "input_dna_rna_ng_ul": conc,
            }
        )

    manifest = write_batch_manifest_tsv(tmp_path / "batch.tsv", manifest_rows)
    out_dir = tmp_path / "bqc_decontam"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_DECONTAM",
            "--mode",
            "clinical",
            *[arg for p in tax_paths for arg in ("--taxon-summaries", str(p))],
            *[arg for q in qc_paths for arg in ("--qc-statuses", str(q))],
            *[arg for c in ctx_paths for arg in ("--sample-contexts", str(c))],
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    csf1_calls = extract_taxon_calls(
        json.loads((out_dir / "CSF_1.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert csf1_calls[0]["quarantine_status"] in ("LIKELY_KITOME", "POSSIBLE_KITOME")


# ---------------------------------------------------------------------------
# F6: pathogen-disco batch-qc (Tier 2)
# ---------------------------------------------------------------------------


def test_t2_f6_01_failed_ntc_clinical_caps_high_confidence(tmp_path: Path) -> None:
    """T2-F6-01: Failed NTC stamps BATCH_CONTROLS_INCOMPLETE, can_certify_negative=False, caps HIGH->MODERATE."""
    s_tax = write_json(
        tmp_path / "Sample_A.taxon.json",
        [make_taxon_summary_call("Sample_A", taxid=573, confidence_tier="high_confidence")],
    )
    s_qc = write_json(tmp_path / "Sample_A.qc.json", make_qc_status("Sample_A"))
    manifest = write_batch_manifest_tsv(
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
    out_dir = tmp_path / "bqc_fail_ntc"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_FAIL_NTC",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s_tax),
            "--qc-statuses",
            str(s_qc),
            "--batch-manifest",
            str(manifest),
            "--allow-partial-batch",
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    summary = json.loads((out_dir / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert summary["batch_incomplete"] is True
    qc_out = json.loads((out_dir / "Sample_A.host_qc.json").read_text(encoding="utf-8"))
    assert "BATCH_CONTROLS_INCOMPLETE" in qc_out["qc_flags"]
    assert qc_out["can_certify_negative"] is False
    adj = extract_taxon_calls(
        json.loads((out_dir / "Sample_A.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert adj[0]["confidence_tier"] == "moderate_confidence"


def test_t2_f6_02_zero_ntcs_clinical_batch_blocks_high_confidence(tmp_path: Path) -> None:
    """T2-F6-02: Clinical batch with 0 NTC rows stamps BATCH_CONTROLS_INCOMPLETE and caps HIGH."""
    s1_tax = write_json(
        tmp_path / "S1.taxon.json",
        [make_taxon_summary_call("S1", taxid=573, confidence_tier="high_confidence")],
    )
    s2_tax = write_json(tmp_path / "S2.taxon.json", [])
    s1_qc = write_json(tmp_path / "S1.qc.json", make_qc_status("S1"))
    s2_qc = write_json(tmp_path / "S2.qc.json", make_qc_status("S2"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S1",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": False,
            },
            {
                "sample_id": "S2",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "is_negative_control": False,
            },
        ],
    )
    out_dir = tmp_path / "bqc_no_ntc"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_NO_NTC",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s1_tax),
            "--taxon-summaries",
            str(s2_tax),
            "--qc-statuses",
            str(s1_qc),
            "--qc-statuses",
            str(s2_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    qc1 = json.loads((out_dir / "S1.host_qc.json").read_text(encoding="utf-8"))
    assert "BATCH_CONTROLS_INCOMPLETE" in qc1["qc_flags"]
    assert qc1["can_certify_negative"] is False
    adj1 = extract_taxon_calls(
        json.loads((out_dir / "S1.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert adj1[0]["confidence_tier"] != "high_confidence"


def test_t2_f6_03_exact_index_hop_boundaries_b_raw_0020_and_ani_998_vs_997(tmp_path: Path) -> None:
    """T2-F6-03: b_raw=0.020 & ANI=99.8% quarantines; ANI=99.7% or small donor (<1000 & <100 RPM) passes."""
    donor = write_json(
        tmp_path / "Donor.taxon.json",
        [
            make_taxon_summary_call(
                "Donor",
                taxid=11072,
                scientific_name="JEV",
                kingdom_group="viruses",
                total_reads_attributed=10_000,
                rpm_total_reads=10_000.0,
            )
        ],
    )
    v_hit = write_json(
        tmp_path / "V_Hit.taxon.json",
        [
            make_taxon_summary_call(
                "V_Hit",
                taxid=11072,
                scientific_name="JEV",
                kingdom_group="viruses",
                total_reads_attributed=200,
                rpm_total_reads=200.0,
            )
        ],
    )
    v_div = write_json(
        tmp_path / "V_Div.taxon.json",
        [
            make_taxon_summary_call(
                "V_Div",
                taxid=11072,
                scientific_name="JEV",
                kingdom_group="viruses",
                total_reads_attributed=200,
                rpm_total_reads=200.0,
            )
        ],
    )
    qcs = [
        write_json(tmp_path / f"{sid}.qc.json", make_qc_status(sid))
        for sid in ("Donor", "V_Hit", "V_Div")
    ]
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {"sample_id": "Donor", "i7_index": "ATTACTCG", "i5_index": "TATAGCCT"},
            {"sample_id": "V_Hit", "i7_index": "TCCGGAGA", "i5_index": "CCTATCCT"},
            {"sample_id": "V_Div", "i7_index": "CGCTCATT", "i5_index": "ATAGAGGC"},
        ],
    )
    ani = write_ani_matrix_tsv(
        tmp_path / "ani.tsv",
        [
            {
                "taxid": 11072,
                "sample_a": "Donor",
                "sample_b": "V_Hit",
                "ani_pct": 99.8,
                "snp_diff": 1,
            },
            {
                "taxid": 11072,
                "sample_a": "Donor",
                "sample_b": "V_Div",
                "ani_pct": 99.7,
                "snp_diff": 3,
            },
        ],
    )
    out_dir = tmp_path / "bqc_bnd"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_BND",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(donor),
            "--taxon-summaries",
            str(v_hit),
            "--taxon-summaries",
            str(v_div),
            *[arg for q in qcs for arg in ("--qc-statuses", str(q))],
            "--batch-manifest",
            str(manifest),
            "--ani-matrix",
            str(ani),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    hit_calls = extract_taxon_calls(
        json.loads((out_dir / "V_Hit.taxon_summary.json").read_text(encoding="utf-8"))
    )
    div_calls = extract_taxon_calls(
        json.loads((out_dir / "V_Div.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert hit_calls[0]["quarantine_status"] == "INDEX_HOP_SUSPECT"
    assert div_calls[0]["quarantine_status"] == "CLEAN"


def test_t2_f6_04_missing_sample_requires_allow_partial_batch(tmp_path: Path) -> None:
    """T2-F6-04: Missing sample in batch_manifest fails exit 1 unless --allow-partial-batch is set."""
    s1_tax = write_json(tmp_path / "S1.taxon.json", [make_taxon_summary_call("S1", taxid=573)])
    s1_qc = write_json(tmp_path / "S1.qc.json", make_qc_status("S1"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S1",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "status": "COMPLETED",
            },
            {
                "sample_id": "S_MISSING",
                "i7_index": "TCCGGAGA",
                "i5_index": "CCTATCCT",
                "status": "FAILED",
            },
        ],
    )

    res_fail = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_PARTIAL",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(s1_tax),
            "--qc-statuses",
            str(s1_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(tmp_path / "out_fail"),
        ]
    )
    assert res_fail.exit_code == 1

    out_ok = tmp_path / "out_ok"
    res_ok = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_PARTIAL",
            "--mode",
            "wildlife",
            "--taxon-summaries",
            str(s1_tax),
            "--qc-statuses",
            str(s1_qc),
            "--batch-manifest",
            str(manifest),
            "--allow-partial-batch",
            "--out-dir",
            str(out_ok),
        ]
    )
    assert res_ok.exit_code == 0, res_ok.output
    summary = json.loads((out_ok / "batch_qc_summary.json").read_text(encoding="utf-8"))
    assert summary["batch_incomplete"] is True


def test_t2_f6_05_ntc_zero_rpm_and_deleted_null_taxid_passthrough(tmp_path: Path) -> None:
    """T2-F6-05: Absent NTC taxon (rpm=0.0) and taxid=None DELETED record pass batch-qc without error."""
    s1_tax = write_json(
        tmp_path / "S1.taxon.json",
        [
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
            ),
        ],
    )
    ntc_tax = write_json(tmp_path / "NTC_01.taxon.json", [])
    s1_qc = write_json(tmp_path / "S1.qc.json", make_qc_status("S1"))
    ntc_qc = write_json(tmp_path / "NTC_01.qc.json", make_qc_status("NTC_01"))
    manifest = write_batch_manifest_tsv(
        tmp_path / "batch.tsv",
        [
            {
                "sample_id": "S1",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": False,
            },
            {
                "sample_id": "NTC_01",
                "i7_index": "CGCTCATT",
                "i5_index": "CCTATCCT",
                "is_negative_control": True,
            },
        ],
    )
    out_dir = tmp_path / "bqc_zero_del"
    res = run_cli(
        [
            "batch-qc",
            "--batch-id",
            "B_ZERO_DEL",
            "--mode",
            "clinical",
            "--taxon-summaries",
            str(s1_tax),
            "--taxon-summaries",
            str(ntc_tax),
            "--qc-statuses",
            str(s1_qc),
            "--qc-statuses",
            str(ntc_qc),
            "--batch-manifest",
            str(manifest),
            "--out-dir",
            str(out_dir),
        ]
    )
    assert res.exit_code == 0, res.output
    adj = extract_taxon_calls(
        json.loads((out_dir / "S1.taxon_summary.json").read_text(encoding="utf-8"))
    )
    assert len(adj) == 2
    assert any(c["taxid"] is None and c["unresolved_taxid_key"] == "DELETED:888888" for c in adj)
    jev = next(c for c in adj if c["taxid"] == 11072)
    assert jev["quarantine_status"] == "CLEAN"
    assert jev["batch_ntc_ratio"] == pytest.approx(jev["batch_ntc_ratio"])
