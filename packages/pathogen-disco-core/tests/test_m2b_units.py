"""M2b unit and integration tests for Features 5-8."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import polars as pl
import pytest
from tests.e2e.conftest import (
    make_provenance_bundle,
    make_qc_status,
    make_sample_context,
    make_taxon_summary_call,
    validate_report_html,
    write_json,
    write_taxdump,
)

from pathogen_disco.consensus.batch_qc import run_batch_qc
from pathogen_disco.consensus.cdd_resolver import (
    is_viral_hallmark_cdd,
    load_cdd_id_table,
    resolve_cdd_hits,
    summarize_taxon_cdd_domains,
)
from pathogen_disco.consensus.decision_engine import (
    _reconcile_modalities,
    _write_contig_outputs,
    place_modality_hits,
    run_consensus,
)
from pathogen_disco.consensus.taxdump import load_taxdump, subgenus_of
from pathogen_disco.qc.read_retention import evaluate_read_retention
from pathogen_disco.reporting.exporter import (
    ORGANISM_SUMMARY_COLS,
    _is_commensal_or_background,
    _is_tier1_alert,
    run_report,
)
from pathogen_disco.schemas import (
    CALL_TIER_ALIASES,
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    InputType,
    KingdomGroup,
    QCStatus,
    QuarantineStatus,
    RunConfig,
    RunMode,
    SpecimenClass,
    TaxonSummaryCall,
    compute_call_tier,
)
from pathogen_disco.schemas.evidence import (
    ABUNDANCE_COLS,
    BLAST_OUTFMT6_COLS,
    CDD_OUTFMT6_COLS,
    DIAMOND_OUTFMT6_COLS,
    ORF_MAP_COLS,
    UNASSEMBLED_COLS,
)


def _write_tsv(
    path: Path, cols: list[str], rows: list[dict[str, Any]], *, header: bool = True
) -> Path:
    lines = ["\t".join(cols)] if header else []
    for row in rows:
        lines.append("\t".join("" if row.get(c) is None else str(row.get(c)) for c in cols))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _write_m2b_taxdump(tmp_path: Path) -> Path:
    return write_taxdump(
        tmp_path / "taxdump_m2b",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (11118, 2559587, "family"),
            (694002, 11118, "genus"),
            (2509511, 694002, "subgenus"),
            (2697049, 2509511, "species"),
            (1928434, 694002, "species"),
            (11050, 2559587, "family"),
            (11051, 11050, "genus"),
            (11072, 11051, "species"),
            (11052, 11051, "species"),
            (11158, 2559587, "family"),
            (3052225, 11158, "genus"),
            (928303, 3052225, "species"),
            (178830, 2559587, "family"),
            (186762, 178830, "species"),
            (2732007, 10239, "realm"),
            (10508, 2732007, "family"),
            (10509, 10508, "genus"),
            (10535, 10509, "species"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (1224, 2, "phylum"),
            (543, 1224, "family"),
            (561, 543, "genus"),
            (562, 561, "species"),
            (1747, 2, "species"),
            (2759, 131567, "domain"),
            (5794, 2759, "phylum"),
            (5820, 5794, "genus"),
            (5833, 5820, "species"),
            (5811, 5794, "species"),
            (33208, 2759, "kingdom"),
            (9606, 33208, "species"),
            (40674, 33208, "class"),
            (9402, 40674, "species"),
            (33090, 2759, "kingdom"),
            (4530, 33090, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (694002, "Betacoronavirus", "scientific name"),
            (2509511, "Sarbecovirus", "scientific name"),
            (2697049, "Severe acute respiratory syndrome coronavirus 2", "scientific name"),
            (1928434, "Betacoronavirus sp.", "scientific name"),
            (11050, "Flaviviridae", "scientific name"),
            (11051, "Orthoflavivirus", "scientific name"),
            (11072, "Japanese encephalitis virus", "scientific name"),
            (11052, "Dengue virus", "scientific name"),
            (11158, "Paramyxoviridae", "scientific name"),
            (3052225, "Henipavirus", "scientific name"),
            (928303, "Hendra henipavirus", "scientific name"),
            (178830, "Bornaviridae", "scientific name"),
            (186762, "Borna disease virus 1", "scientific name"),
            (2732007, "Varidnaviria", "scientific name"),
            (10508, "Adenoviridae", "scientific name"),
            (10509, "Mastadenovirus", "scientific name"),
            (10535, "Bat mastadenovirus", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (1224, "Pseudomonadota", "scientific name"),
            (543, "Enterobacteriaceae", "scientific name"),
            (561, "Escherichia", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (1747, "Cutibacterium acnes", "scientific name"),
            (2759, "Eukaryota", "scientific name"),
            (5794, "Apicomplexa", "scientific name"),
            (5820, "Plasmodium", "scientific name"),
            (5833, "Plasmodium falciparum", "scientific name"),
            (5811, "Toxoplasma gondii", "scientific name"),
            (33208, "Metazoa", "scientific name"),
            (9606, "Homo sapiens", "scientific name"),
            (40674, "Mammalia", "scientific name"),
            (9402, "Pteropus", "scientific name"),
            (33090, "Viridiplantae", "scientific name"),
            (4530, "Oryza sativa", "scientific name"),
        ],
    )


def test_fail_closed_tier1_and_mode_specimen_call_tier_matrix() -> None:
    """CALL_TIER_ALIASES, fail-closed TRACE_ALERT_REVIEW, OTHER_EUK/UNCLASSIFIED, and wildlife vs clinical."""
    assert "LOW_CONFIDENCE_READ_CANDIDATE" not in CALL_TIER_ALIASES

    # 1-4 unassembled reads without watchlist verification stay LOW_CONFIDENCE_READ_CANDIDATE
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            kingdom_group=KingdomGroup.VIRUSES,
            total_reads_attributed=2,
            is_tier1_alert=False,
        )
        == "LOW_CONFIDENCE_READ_CANDIDATE"
    )
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            kingdom_group=KingdomGroup.VIRUSES,
            total_reads_attributed=2,
            is_tier1_alert=True,
        )
        == "TRACE_ALERT_REVIEW"
    )

    # OTHER_EUK -> BACKGROUND_EUKARYOTE, UNCLASSIFIED -> UNCLASSIFIED_BACKGROUND
    euk_call = TaxonSummaryCall(
        sample_id="S1",
        taxid=4530,
        scientific_name="Oryza sativa",
        rank="species",
        kingdom_group=KingdomGroup.OTHER_EUK,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        mode=RunMode.WILDLIFE,
    )
    assert euk_call.call_tier == "BACKGROUND_EUKARYOTE"
    assert euk_call.reported_as_pathogen is False

    uncl_call = TaxonSummaryCall(
        sample_id="S1",
        taxid=None,
        unresolved_taxid_key="UNRESOLVED:k1",
        scientific_name="Unclassified",
        rank="no rank",
        kingdom_group=KingdomGroup.UNCLASSIFIED,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.NO_HIT,
        mode=RunMode.CLINICAL,
    )
    assert uncl_call.call_tier == "UNCLASSIFIED_BACKGROUND"
    assert uncl_call.reported_as_pathogen is False

    # Wildlife separates commensal/environmental bacteria from viral/parasite/curated pathogens
    wild_bac = TaxonSummaryCall(
        sample_id="S1",
        taxid=562,
        scientific_name="Escherichia coli",
        rank="species",
        kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        mode=RunMode.WILDLIFE,
    )
    assert wild_bac.call_tier == "DETECTED_ORGANISM"
    assert wild_bac.reported_as_pathogen is False

    wild_comm = wild_bac.model_copy(update={"clinical_context_flag": "COMMENSAL_FLORA"})
    assert wild_comm.call_tier == "COMMENSAL_BACKGROUND"
    assert wild_comm.reported_as_pathogen is False

    wild_curated = wild_bac.model_copy(update={"is_curated_pathogen": True})
    assert wild_curated.call_tier == "CONFIRMED_PATHOGEN"
    assert wild_curated.reported_as_pathogen is True

    clin_non_sterile = wild_bac.model_copy(
        update={"mode": RunMode.CLINICAL, "specimen_class": SpecimenClass.NON_STERILE}
    )
    assert clin_non_sterile.call_tier == "DETECTED_ORGANISM"
    assert clin_non_sterile.reported_as_pathogen is False

    clin_sterile = wild_bac.model_copy(
        update={"mode": RunMode.CLINICAL, "specimen_class": SpecimenClass.STERILE}
    )
    assert clin_sterile.call_tier == "CONFIRMED_PATHOGEN"
    assert clin_sterile.reported_as_pathogen is True

    wild_div_virus = TaxonSummaryCall(
        sample_id="S1",
        taxid=2559587,
        scientific_name="Riboviria",
        rank="realm",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
        hallmark_domains=["RdRp"],
        decision_trace=["DIVERGENT_VIRAL_HALLMARK"],
        mode=RunMode.WILDLIFE,
    )
    assert wild_div_virus.call_tier == "DIVERGENT_VIRAL_CANDIDATE"
    assert wild_div_virus.reported_as_pathogen is True

    # Backward-compat alias for estimated_genome_breadth_pct -> max_contig_coverage_breadth_pct
    legacy_call = TaxonSummaryCall.model_validate(
        {
            "sample_id": "S_LEG",
            "taxid": 562,
            "scientific_name": "Escherichia coli",
            "rank": "species",
            "kingdom_group": "bacteria",
            "confidence_tier": "high_confidence",
            "evidence_basis": "contig_multi_modality",
            "estimated_genome_breadth_pct": 12.5,
        }
    )
    assert legacy_call.max_contig_coverage_breadth_pct == pytest.approx(12.5)
    assert legacy_call.estimated_genome_breadth_pct == pytest.approx(12.5)


def test_cdd_regex_polishes_mapping_and_k_capping(tmp_path: Path) -> None:
    """CDD resolver polishes (antiviral, E. coli abbrev, protease), gnl|CDD|*, and K=15/5 capping."""
    cdd_tbl = tmp_path / "cddid_all.tbl"
    lines = [
        "10001\tpfam00680\tViral_RdRp\tRNA-dependent RNA polymerase [Viruses]\t300",
        "10002\tcd00099\tAntiviral_ISG\tHost antiviral response protein\t200",
        "10003\tpfam00001\tEcoli_Chaperone\tE. coli DnaK; cellular protein\t250",
        "10004\tpfam00548\tViral_Ubi_Prot\tUbiquitin-specific protease 14\t180",
        "10005\tpfam00240\tUbiquitin\tUbiquitin family\t76",
    ]
    for i in range(1, 20):
        lines.append(
            f"{20000 + i}\tpfam{9000 + i}\tViralDom{i}\tViral capsid protein {i} [Viruses]\t100"
        )
    cdd_tbl.write_text("\n".join(lines) + "\n", encoding="utf-8")

    rows: list[dict[str, Any]] = [
        {
            "qseqid": "c1_1",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|10001",
            "stitle": "-",
            "evalue": 1e-20,
            "bitscore": 95.0,
        },
        {
            "qseqid": "c1_2",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|10002",
            "stitle": "-",
            "evalue": 1e-20,
            "bitscore": 90.0,
        },
        {
            "qseqid": "c1_3",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|10003",
            "stitle": "-",
            "evalue": 1e-20,
            "bitscore": 85.0,
        },
        {
            "qseqid": "c1_4",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|10004",
            "stitle": "-",
            "evalue": 1e-20,
            "bitscore": 80.0,
        },
        {
            "qseqid": "c1_5",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|10005",
            "stitle": "-",
            "evalue": 1e-20,
            "bitscore": 80.0,
        },
        {
            "qseqid": "c1_6",
            "qstart": 1,
            "qend": 100,
            "sseqid": "pfam00012",
            "stitle": "HSP70 chaperone",
            "evalue": 1e-20,
            "bitscore": 110.0,
        },
    ]
    for i in range(1, 20):
        rows.append(
            {
                "qseqid": f"c1_{6 + i}",
                "qstart": 1,
                "qend": 100,
                "sseqid": f"gnl|CDD|{20000 + i}",
                "stitle": "-",
                "evalue": 1e-10,
                "bitscore": 50.0 + i,
            }
        )

    cdd_map = load_cdd_id_table(cdd_tbl)
    resolved = resolve_cdd_hits(rows, cdd_id_map=cdd_map)
    by_acc = {r.accession: r for r in resolved}
    assert by_acc["pfam00680"].label == "pfam00680|Viral_RdRp"
    assert by_acc["pfam00680"].is_viral_hallmark is True
    assert by_acc["cd00099"].is_viral_hallmark is False  # antiviral excluded
    assert by_acc["pfam00001"].is_housekeeping is False  # E. coli abbrev not split into host
    assert (
        by_acc["pfam00548"].is_housekeeping is False
    )  # ubiquitin-specific protease excluded from HK
    assert by_acc["pfam00240"].is_housekeeping is True  # conserved Ubiquitin IS housekeeping
    assert by_acc["pfam00012"].label == "pfam00012"
    assert by_acc["pfam00012"].is_housekeeping is True

    virus_summary = summarize_taxon_cdd_domains(resolved, is_viral=True)
    assert len(virus_summary.hallmark_domains) == 15
    assert virus_summary.total_unique_domains == 25
    assert "pfam00012" not in virus_summary.hallmark_domains
    assert "pfam00240|Ubiquitin" not in virus_summary.hallmark_domains

    bac_summary = summarize_taxon_cdd_domains(resolved, is_viral=False)
    assert len(bac_summary.hallmark_domains) == 5
    assert bac_summary.total_unique_domains == 25


def test_taxdump_subgenus_and_ictv_subgenus(tmp_path: Path) -> None:
    """subgenus_of resolves both TaxDump subgenus nodes and ICTV VMR Subgenus column."""
    td = _write_m2b_taxdump(tmp_path)
    ictv = tmp_path / "ictv.tsv"
    ictv.write_text(
        "Species\tTaxID\tSubgenus\tGenus\tFamily\n"
        "Betacoronavirus sp.\t1928434\tMerbecovirus\tBetacoronavirus\tCoronaviridae\n",
        encoding="utf-8",
    )
    taxdump = load_taxdump(taxdump_dir=td, ictv_vmr=ictv)
    assert subgenus_of(2697049, taxdump) == "Sarbecovirus"
    assert subgenus_of(1928434, taxdump) == "Merbecovirus"
    assert subgenus_of(562, taxdump) is None


def test_decision_engine_m2b_accuracy_fixes(tmp_path: Path) -> None:
    """Covers fail-closed Tier-1, HOST_EXON_BLEED, PRF stops, Virus-vs-Virus, chimeric reads, RNA rRNA, no_hit, RPM."""
    td = _write_m2b_taxdump(tmp_path)
    out_dir = tmp_path / "cons_out"

    # Contigs covered:
    # - k_euk: CONTIG_NR_ONLY eukaryote without host window -> NOT HOST_EXON_BLEED, LOW_CONFIDENCE_CANDIDATE
    # - k_prf: RNA virus (SARS-CoV-2, Sarbecovirus) in DNA mode with 2 internal stops -> PRF exempt!
    # - k_virus_div: Virus-vs-Virus NT(Dengue 11052) vs NR(JEV 11072) -> INTRA_VIRAL_LINEAGE_DISAGREEMENT
    # - k_chim: chimeric host (9402 Pteropus) + virus (10535 Bat adenovirus) -> proportional reads, unique daughters
    # - k_rrna: RNA mode contig with n_orfs=1 + NR/NT 12S mitochondrial ribosomal RNA -> rRNA flagged
    # - k_nohit: contig with abundance only (no BLAST/DIAMOND/CDD) -> NO_HIT 1:1 retained
    blast = _write_tsv(
        tmp_path / "blastn.tsv",
        BLAST_OUTFMT6_COLS,
        [
            {
                "qseqid": "k_virus_div",
                "qlen": 900,
                "sseqid": "DEN_REF_1",
                "stitle": "Dengue virus polyprotein",
                "pident": 95.0,
                "length": 600,
                "qstart": 1,
                "qend": 600,
                "sstart": 1,
                "send": 600,
                "evalue": 1e-30,
                "bitscore": 900.0,
                "staxids": "11052",
                "sskingdoms": "Viruses",
            },
            {
                "qseqid": "k_chim",
                "qlen": 2000,
                "sseqid": "BAC_ECOLI_1",
                "stitle": "Escherichia coli genomic sequence",
                "pident": 99.0,
                "length": 900,
                "qstart": 1,
                "qend": 900,
                "sstart": 1,
                "send": 900,
                "evalue": 0.0,
                "bitscore": 1600.0,
                "staxids": "562",
                "sskingdoms": "Bacteria",
            },
            {
                "qseqid": "k_chim",
                "qlen": 2000,
                "sseqid": "ADV_REF_1",
                "stitle": "Bat mastadenovirus hexon gene",
                "pident": 95.0,
                "length": 900,
                "qstart": 1101,
                "qend": 2000,
                "sstart": 1,
                "send": 900,
                "evalue": 0.0,
                "bitscore": 1400.0,
                "staxids": "10535",
                "sskingdoms": "Viruses",
            },
            {
                "qseqid": "k_rrna",
                "qlen": 600,
                "sseqid": "MT_12S_1",
                "stitle": "Pteropus 12S ribosomal RNA gene, mitochondrial",
                "pident": 99.0,
                "length": 550,
                "qstart": 1,
                "qend": 550,
                "sstart": 1,
                "send": 550,
                "evalue": 0.0,
                "bitscore": 900.0,
                "staxids": "9402",
                "sskingdoms": "Eukaryota",
            },
        ],
        header=False,
    )
    diamond = _write_tsv(
        tmp_path / "diamond.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "k_euk_1",
                "qlen": 300,
                "sseqid": "PLANT_1",
                "stitle": "Oryza hypothetical protein",
                "pident": 82.0,
                "length": 250,
                "qstart": 1,
                "qend": 250,
                "sstart": 1,
                "send": 250,
                "evalue": 1e-40,
                "bitscore": 300.0,
                "staxids": "4530",
            },
            {
                "qseqid": "k_prf_1",
                "qlen": 350,
                "sseqid": "YP_009724389.1",
                "stitle": "ORF1ab polyprotein [SARS-CoV-2]",
                "pident": 96.0,
                "length": 340,
                "qstart": 1,
                "qend": 340,
                "sstart": 1,
                "send": 340,
                "evalue": 1e-90,
                "bitscore": 650.0,
                "staxids": "2697049",
            },
            {
                "qseqid": "k_virus_div_1",
                "qlen": 300,
                "sseqid": "JEV_REF_1",
                "stitle": "Japanese encephalitis virus NS5",
                "pident": 95.0,
                "length": 290,
                "qstart": 1,
                "qend": 290,
                "sstart": 1,
                "send": 290,
                "evalue": 1e-50,
                "bitscore": 550.0,
                "staxids": "11072",
            },
        ],
        header=False,
    )
    cdd = _write_tsv(
        tmp_path / "cdd.tsv",
        CDD_OUTFMT6_COLS,
        [
            {
                "qseqid": "k_prf_1",
                "qstart": 1,
                "qend": 250,
                "sseqid": "pfam00680",
                "stitle": "RNA-dependent RNA polymerase [Coronaviridae]",
                "evalue": 1e-30,
                "bitscore": 200.0,
                "pident": 85.0,
            },
            {
                "qseqid": "k_virus_div_1",
                "qstart": 1,
                "qend": 240,
                "sseqid": "pfam00680",
                "stitle": "RNA-dependent RNA polymerase [Flaviviridae]",
                "evalue": 1e-25,
                "bitscore": 180.0,
                "pident": 80.0,
            },
        ],
        header=False,
    )
    orf_path = tmp_path / "orf_map.parquet"
    orf_cols = [*ORF_MAP_COLS, "internal_stop_count"]
    pl.DataFrame(
        [
            {
                "orf_id": "k_euk_1",
                "prodigal_id": "1",
                "parent_contig": "k_euk",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_prf_1",
                "prodigal_id": "1",
                "parent_contig": "k_prf",
                "orf_number": 1,
                "start": 1,
                "end": 1050,
                "strand": "+",
                "nt_length": 1050,
                "aa_length_est": 350,
                "retained_for_diamond": True,
                "internal_stop_count": 2,
            },
            {
                "orf_id": "k_virus_div_1",
                "prodigal_id": "1",
                "parent_contig": "k_virus_div",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
                "internal_stop_count": 0,
            },
            {
                "orf_id": "k_rrna_1",
                "prodigal_id": "1",
                "parent_contig": "k_rrna",
                "orf_number": 1,
                "start": 1,
                "end": 300,
                "strand": "+",
                "nt_length": 300,
                "aa_length_est": 100,
                "retained_for_diamond": True,
                "internal_stop_count": 0,
            },
        ],
        schema={
            c: (
                pl.Int64
                if c
                in {
                    "orf_number",
                    "start",
                    "end",
                    "nt_length",
                    "aa_length_est",
                    "internal_stop_count",
                }
                else (pl.Boolean if c == "retained_for_diamond" else pl.Utf8)
            )
            for c in orf_cols
        },
    ).write_parquet(orf_path)

    abundance = _write_tsv(
        tmp_path / "abundance.tsv",
        ABUNDANCE_COLS,
        [
            {
                "contig_id": "k_euk",
                "contig_len_bp": 950,
                "mapped_reads": 60,
                "rpm_total_reads": 60_000.0,
                "tpm_nonhost": 50.0,
                "mean_depth": 10.0,
                "median_depth": 10.0,
                "coverage_breadth_pct": 85.0,
            },
            {
                "contig_id": "k_prf",
                "contig_len_bp": 1200,
                "mapped_reads": 80,
                "rpm_total_reads": 80_000.0,
                "tpm_nonhost": 100.0,
                "mean_depth": 20.0,
                "median_depth": 20.0,
                "coverage_breadth_pct": 92.0,
            },
            {
                "contig_id": "k_virus_div",
                "contig_len_bp": 1000,
                "mapped_reads": 50,
                "rpm_total_reads": 50_000.0,
                "tpm_nonhost": 70.0,
                "mean_depth": 12.0,
                "median_depth": 12.0,
                "coverage_breadth_pct": 80.0,
            },
            {
                "contig_id": "k_chim",
                "contig_len_bp": 2000,
                "mapped_reads": 101,
                "rpm_total_reads": 101_000.0,
                "tpm_nonhost": 80.0,
                "mean_depth": 15.0,
                "median_depth": 15.0,
                "coverage_breadth_pct": 90.0,
            },
            {
                "contig_id": "k_rrna",
                "contig_len_bp": 600,
                "mapped_reads": 40,
                "rpm_total_reads": 40_000.0,
                "tpm_nonhost": 30.0,
                "mean_depth": 8.0,
                "median_depth": 8.0,
                "coverage_breadth_pct": 75.0,
            },
            {
                "contig_id": "k_nohit",
                "contig_len_bp": 450,
                "mapped_reads": 20,
                "rpm_total_reads": 20_000.0,
                "tpm_nonhost": 10.0,
                "mean_depth": 4.0,
                "median_depth": 4.0,
                "coverage_breadth_pct": 60.0,
            },
        ],
    )
    unasm = _write_tsv(
        tmp_path / "unassembled.tsv",
        UNASSEMBLED_COLS,
        [
            {
                "sample_id": "S_M2B",
                "taxid": 5833,  # Plasmodium falciparum (NOT on narrow custom watchlist below!)
                "scientific_name": "Plasmodium falciparum",
                "read_pairs": 2,
                "distinct_kmer_positions": 250,
                "read_dispersion_kmer_bins": 3,
                "verified_by_alignment": "true",
                "best_hit_taxid": 5833,
                "best_pident": 99.0,
                "rpm_total_reads": 999.0,
            }
        ],
    )

    records, calls, _ = run_consensus(
        sample_id="S_M2B",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.UNSPECIFIED,
        raw_read_pairs=500,  # denominator = 2 * 500 = 1000
        nonhost_read_pairs=400,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        cdd_paths=[cdd],
        orf_map_path=orf_path,
        abundance_path=abundance,
        unassembled_path=unasm,
        expected_host_class="Mammalia",
        tier1_watchlist_taxids=[928303],  # Hendra only; 5833 not included
        out_dir=out_dir,
    )

    rec_by_cid = {r.contig_id: r for r in records}
    assert len(records) == len(rec_by_cid)  # unique contig IDs

    # 1. Uncorroborated eukaryote without host bleed -> NOT HOST_EXON_BLEED
    assert rec_by_cid["k_euk"].quarantine_status == QuarantineStatus.CLEAN
    assert rec_by_cid["k_euk"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert "diamond_only_eukaryote_uncorroborated" in rec_by_cid["k_euk"].warnings

    # 2. PRF exemption for Sarbecovirus (2697049) with 2 stops (no pseudogenized_internal_stops even in DNA mode)
    assert rec_by_cid["k_prf"].subgenus == "Sarbecovirus"
    assert rec_by_cid["k_prf"].top_reference_accession == "YP_009724389.1"
    assert rec_by_cid["k_prf"].top_reference_title == "ORF1ab polyprotein [SARS-CoV-2]"
    assert "pseudogenized_internal_stops" not in rec_by_cid["k_prf"].eve_risk_flags
    assert rec_by_cid["k_prf"].quarantine_status == QuarantineStatus.CLEAN
    rec_dna_prf, _, _ = run_consensus(
        sample_id="S_DNA_PRF",
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.UNSPECIFIED,
        raw_read_pairs=500,
        nonhost_read_pairs=400,
        taxdump_dir=td,
        diamond_paths=[diamond],
        cdd_paths=[cdd],
        orf_map_path=orf_path,
        expected_host_class="Mammalia",
    )
    prf_dna_rec = next(r for r in rec_dna_prf if r.contig_id == "k_prf")
    assert "rna_virus_in_dna_library_eve" in prf_dna_rec.eve_risk_flags
    assert "pseudogenized_internal_stops" not in prf_dna_rec.eve_risk_flags

    # Also verify host_in_window=True DOES trigger HOST_EXON_BLEED
    dmnd_bleed = _write_tsv(
        tmp_path / "dmnd_bleed.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "k_bleed_1",
                "qlen": 300,
                "sseqid": "FUNGI_1",
                "stitle": "Toxoplasma protein",
                "pident": 82.0,
                "length": 250,
                "qstart": 1,
                "qend": 250,
                "sstart": 1,
                "send": 250,
                "evalue": 1e-40,
                "bitscore": 300.0,
                "staxids": "5811",
            },
            {
                "qseqid": "k_bleed_1",
                "qlen": 300,
                "sseqid": "HOST_EXON_1",
                "stitle": "Pteropus exon",
                "pident": 80.0,
                "length": 240,
                "qstart": 1,
                "qend": 240,
                "sstart": 1,
                "send": 240,
                "evalue": 1e-35,
                "bitscore": 280.0,
                "staxids": "9402",
            },
        ],
        header=False,
    )
    rec_bleed, _, _ = run_consensus(
        sample_id="S_BLEED",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.UNSPECIFIED,
        raw_read_pairs=500,
        nonhost_read_pairs=400,
        taxdump_dir=td,
        diamond_paths=[dmnd_bleed],
        expected_host_class="Mammalia",
    )
    assert rec_bleed[0].quarantine_status == QuarantineStatus.HOST_EXON_BLEED

    # 3. Virus-vs-Virus disagreement -> INTRA_VIRAL_LINEAGE_DISAGREEMENT (not PROPHAGE, not CONFLICT_CROSS_KINGDOM)
    vdiv = rec_by_cid["k_virus_div"]
    assert "INTRA_VIRAL_LINEAGE_DISAGREEMENT" in vdiv.decision_trace
    assert "PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT" not in vdiv.decision_trace
    assert "CONFLICT_CROSS_KINGDOM" not in vdiv.decision_trace
    assert vdiv.quarantine_status == QuarantineStatus.CLEAN

    # 4. Chimeric split daughters: proportional reads sum <= 101 and unique IDs
    daughters = [r for r in records if r.split_parent_contig_id == "k_chim"]
    assert len(daughters) == 2
    assert 0 < sum(d.mapped_reads for d in daughters) <= 101

    # 5. RNA mode residual 12S mt-rRNA flagged even when n_orfs > 0
    assert rec_by_cid["k_rrna"].is_rrna_or_its_locus is True
    assert rec_by_cid["k_rrna"].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert "conserved_rrna_marker" in rec_by_cid["k_rrna"].warnings

    # 6. no_hit contig retained 1:1
    assert rec_by_cid["k_nohit"].evidence_basis == EvidenceBasis.NO_HIT
    assert rec_by_cid["k_nohit"].final_kingdom_group == KingdomGroup.UNCLASSIFIED

    # 7. Unified RPM denominator (2 * 500 = 1000) and fail-closed Tier-1 on non-watchlist read-only taxon
    call_5833 = next(c for c in calls if c.taxid == 5833)
    assert call_5833.is_tier1_alert is False
    assert call_5833.call_tier == "LOW_CONFIDENCE_READ_CANDIDATE"
    assert "HIGH_CONSEQUENCE_TRACE_ALERT" not in call_5833.decision_trace
    assert call_5833.rpm_total_reads == pytest.approx(4000.0)  # (2*2) / (2*500) * 1e6

    call_euk = next(c for c in calls if c.taxid == 4530)
    assert call_euk.rpm_total_reads == pytest.approx(60_000.0)  # 60 / 1000 * 1e6
    assert call_euk.max_contig_coverage_breadth_pct == pytest.approx(85.0)
    assert call_euk.call_tier == "BACKGROUND_EUKARYOTE"


def test_higher_rank_virus_and_catchall_multi_lineage_warning(tmp_path: Path) -> None:
    """Realm/subgenus viral promotion and catch-all `* sp.` multi-lineage divergence warning."""
    td = _write_m2b_taxdump(tmp_path)
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig()

    # Higher-rank viral placement (Riboviria realm 2559587) with viral hallmark CDD promotes cleanly
    diamond = _write_tsv(
        tmp_path / "dmnd_realm.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_div_1",
                "qlen": 300,
                "sseqid": "DIV_1",
                "stitle": "RdRp [Riboviria]",
                "pident": 68.0,
                "length": 260,
                "qstart": 1,
                "qend": 260,
                "sstart": 1,
                "send": 260,
                "evalue": 1e-35,
                "bitscore": 250.0,
                "staxids": "2559587",
            }
        ],
        header=False,
    )
    cdd = _write_tsv(
        tmp_path / "cdd_realm.tsv",
        CDD_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_div_1",
                "qstart": 1,
                "qend": 220,
                "sseqid": "pfam00680",
                "stitle": "Viral RNA-dependent RNA polymerase",
                "evalue": 1e-22,
                "bitscore": 160.0,
                "pident": 72.0,
            }
        ],
        header=False,
    )
    recs, calls, _ = run_consensus(
        sample_id="S_DIV",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.UNSPECIFIED,
        raw_read_pairs=1000,
        nonhost_read_pairs=800,
        taxdump_dir=td,
        diamond_paths=[diamond],
        cdd_paths=[cdd],
    )
    assert len(recs) == 1
    assert recs[0].confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE
    assert "DIVERGENT_VIRAL_HALLMARK" in recs[0].decision_trace
    assert calls[0].call_tier == "DIVERGENT_VIRAL_CANDIDATE"
    assert calls[0].reported_as_pathogen is True

    # Catch-all `* sp.` (1928434 Betacoronavirus sp.) with 2 distinct high-bitscore accessions warns
    dmnd_multi = _write_tsv(
        tmp_path / "dmnd_sp.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_sp1_1",
                "qlen": 300,
                "sseqid": "ACC_LINEAGE_A.1",
                "stitle": "ORF1ab [Betacoronavirus sp.]",
                "pident": 98.0,
                "length": 280,
                "qstart": 1,
                "qend": 280,
                "sstart": 1,
                "send": 280,
                "evalue": 1e-80,
                "bitscore": 600.0,
                "staxids": "1928434",
            },
            {
                "qseqid": "ctg_sp2_1",
                "qlen": 300,
                "sseqid": "ACC_LINEAGE_B.1",
                "stitle": "ORF1ab [Betacoronavirus sp.]",
                "pident": 86.0,
                "length": 280,
                "qstart": 1,
                "qend": 280,
                "sstart": 1,
                "send": 280,
                "evalue": 1e-45,
                "bitscore": 360.0,
                "staxids": "1928434",
            },
        ],
        header=False,
    )
    _, sp_calls, _ = run_consensus(
        sample_id="S_SP",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.UNSPECIFIED,
        raw_read_pairs=1000,
        nonhost_read_pairs=800,
        taxdump_dir=td,
        diamond_paths=[dmnd_multi],
    )
    assert "multi_lineage_divergence_under_catchall_taxid" in sp_calls[0].warnings

    # Also verify _reconcile_modalities emits PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT for Bacteria+Virus+CDD
    from tests.test_m2a_units import _make_merged_hit

    p_bac = place_modality_hits(
        [_make_merged_hit(modality="nt", sseqid="BAC_1", stitle="E. coli", taxids=(562,))],
        modality="nt",
        taxdump=taxdump,
        mode=RunMode.WILDLIFE,
        config=cfg,
    )
    p_vir = place_modality_hits(
        [_make_merged_hit(modality="nr", sseqid="VIR_1", stitle="AdV", taxids=(10535,))],
        modality="nr",
        taxdump=taxdump,
        mode=RunMode.WILDLIFE,
        config=cfg,
    )
    assert p_bac is not None and p_vir is not None
    reconciled, _, _, rec_trace = _reconcile_modalities(
        p_bac,
        p_vir,
        contig_cdd_rows=[
            {"sseqid": "pfam00680", "stitle": "Viral RdRp", "evalue": 1e-10, "bitscore": 80.0}
        ],
        taxdump=taxdump,
    )
    assert "PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT" in rec_trace
    assert reconciled.best_taxid == 1  # strict_lca(Bacteria, Viruses) == root


def test_batch_qc_no_ntc_ratio_envelope_and_no_sample_qc_flag_leak(tmp_path: Path) -> None:
    """0 NTCs -> batch_ntc_ratio=None, envelope preserved, and qc.qc_flags not copied to calls."""
    tax_path = write_json(
        tmp_path / "S1.taxon_summary.json",
        {
            "sample_id": "S1",
            "status": "ok",
            "n_contigs": 1,
            "calls": [
                make_taxon_summary_call(
                    "S1",
                    taxid=10535,
                    scientific_name="Bat mastadenovirus",
                    kingdom_group="viruses",
                    extra={"mode": "wildlife"},
                )
            ],
        },
    )
    qc_path = write_json(
        tmp_path / "S1.host_qc.json",
        make_qc_status("S1", qc_flags=["RIBO_DEPLETION_FAILURE"], can_certify_negative=False),
    )
    ctx_path = write_json(tmp_path / "S1.ctx.json", make_sample_context("S1", mode="wildlife"))
    manifest = tmp_path / "batch_manifest.tsv"
    manifest.write_text(
        "sample_id\ti7_index\ti5_index\tis_negative_control\tdna_concentration_ng_ul\n"
        "S1\tATCACG\tCGATGT\tfalse\t5.0\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "bqc_out"
    calls, qcs, summary = run_batch_qc(
        batch_id="B_NONTCS",
        mode=RunMode.WILDLIFE,
        taxon_summary_paths=[tax_path],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        batch_manifest_path=manifest,
        allow_partial_batch=True,
        out_dir=out_dir,
    )
    assert summary["n_ntcs"] == 0
    assert calls[0].batch_ntc_ratio is None
    assert "RIBO_DEPLETION_FAILURE" in qcs[0].qc_flags
    assert "RIBO_DEPLETION_FAILURE" not in calls[0].qc_flags
    assert "BATCH_CONTROLS_INCOMPLETE" not in calls[0].qc_flags
    written = json.loads((out_dir / "S1.taxon_summary.json").read_text(encoding="utf-8"))
    assert isinstance(written, dict)
    assert written["status"] == "ok"
    assert written["n_contigs"] == 1
    assert len(written["calls"]) == 1
    assert written["calls"][0]["batch_ntc_ratio"] is None


def test_exporter_m2b_banners_sex_na_columns_and_segregation(tmp_path: Path) -> None:
    """Exporter segregates background tiers, renders wildlife amber advisory, N/A sex, and new cols."""
    calls = [
        make_taxon_summary_call(
            "S_EXP",
            taxid=2697049,
            scientific_name="Severe acute respiratory syndrome coronavirus 2",
            rank="species",
            kingdom_group="viruses",
            confidence_tier="high_confidence",
            extra={
                "mode": "wildlife",
                "is_tier1_alert": True,
                "subgenus": "Sarbecovirus",
                "total_unique_domains": 18,
                "top_reference_accession": "NC_045512.2",
                "top_reference_title": "SARS-CoV-2 isolate Wuhan-Hu-1",
            },
            hallmark_domains=["pfam00680|Viral_RdRp"],
        ),
        make_taxon_summary_call(
            "S_EXP",
            taxid=928303,
            scientific_name="Hendra henipavirus",
            rank="species",
            kingdom_group="viruses",
            confidence_tier="low_confidence_candidate",
            evidence_basis="read_only_verified",
            total_reads_attributed=2,
            extra={"mode": "wildlife", "is_tier1_alert": True},
        ),
        make_taxon_summary_call(
            "S_EXP",
            taxid=562,
            scientific_name="Escherichia coli",
            rank="species",
            kingdom_group="bacteria",
            confidence_tier="high_confidence",
            extra={"mode": "wildlife"},
        ),
        make_taxon_summary_call(
            "S_EXP",
            taxid=4530,
            scientific_name="Oryza sativa",
            rank="species",
            kingdom_group="other_eukaryota",
            confidence_tier="high_confidence",
            extra={"mode": "wildlife"},
        ),
    ]
    # Verify _is_tier1_alert & _is_commensal_or_background helpers
    model_calls = [TaxonSummaryCall.model_validate(c) for c in calls]
    assert _is_tier1_alert(model_calls[0]) is True  # P0 #2: assembled is_tier1_alert=True counts as Tier-1 alert
    assert _is_tier1_alert(model_calls[1]) is True  # TRACE_ALERT_REVIEW -> Tier-1 Alert Review
    assert _is_commensal_or_background(model_calls[2]) is True  # DETECTED_ORGANISM
    assert _is_commensal_or_background(model_calls[3]) is True  # BACKGROUND_EUKARYOTE

    tax_path = write_json(tmp_path / "S_EXP.taxon.json", calls)
    qc_path = write_json(
        tmp_path / "S_EXP.qc.json",
        QCStatus(
            sample_id="S_EXP",
            genetic_sex_call="SEX_CHECK_UNSUPPORTED",
            sex_concordant=None,
            ribo_depletion_status="FAIL",
            qc_flags=["RIBO_DEPLETION_FAILURE"],
            can_certify_negative=False,
        ).model_dump(mode="json"),
    )
    ctx_path = write_json(
        tmp_path / "S_EXP.ctx.json", make_sample_context("S_EXP", mode="wildlife")
    )
    prov_path = write_json(
        tmp_path / "prov.json",
        make_provenance_bundle(mode="wildlife", batch_incomplete=False),
    )

    out_dir = tmp_path / "rep_m2b"
    artifacts = run_report(
        taxon_summary_paths=[tax_path],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        provenance_path=prov_path,
        out_dir=out_dir,
    )
    html_path = next(p for p in artifacts.values() if p.name.endswith(".sample_report.html"))
    html_text = validate_report_html(
        html_path,
        expect_invalidity_banner=False,
        expect_wildlife_advisory=True,
    )
    assert "concordant: N/A" in html_text
    assert "Subgenus: Sarbecovirus" in html_text
    assert "NC_045512.2" in html_text
    assert "18 total domains" in html_text

    # M4 Hero Spotlight + 5-tab JSON segregation: SARS-CoV-2 in Viruses (tab 0),
    # Hendra in Viruses + Tier-1 Alert Review, E. coli and Oryza sativa in Commensals/Background (tab 3)
    hero_idx = html_text.find("Hero Viral Discovery Spotlight")
    tabs_idx = html_text.find('id="pd-tabs"')
    assert hero_idx != -1 and tabs_idx != -1 and hero_idx < tabs_idx
    assert "Tier-1 High-Consequence Alert Review" in html_text[:hero_idx]
    assert "Severe acute respiratory syndrome coronavirus 2" in html_text[hero_idx:tabs_idx]
    assert "Escherichia coli" not in html_text[hero_idx:tabs_idx]
    assert "Oryza sativa" not in html_text[hero_idx:tabs_idx]
    m_pd = re.search(
        r'<script id="pd-data" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m_pd is not None
    pd_data = json.loads(m_pd.group(1))
    by_name = {c["name"]: c for c in pd_data["calls"]}
    assert by_name["Severe acute respiratory syndrome coronavirus 2"]["tab"] == 0
    assert by_name["Hendra henipavirus"]["tab"] == 0
    assert by_name["Hendra henipavirus"].get("t1") is True
    assert by_name["Escherichia coli"]["tab"] == 3
    assert by_name["Oryza sativa"]["tab"] == 3

    org_tsv = (out_dir / "organism_summary.tsv").read_text(encoding="utf-8")
    header = org_tsv.splitlines()[0].split("\t")
    assert header == list(ORGANISM_SUMMARY_COLS)
    assert "subgenus" in header
    assert "total_unique_domains" in header
    assert "top_reference_accession" in header
    assert "top_reference_title" in header
    assert "max_contig_coverage_breadth_pct" in header


def test_exporter_wildlife_low_nonrrna_depth_advisory_banner(tmp_path: Path) -> None:
    """Wildlife RNA 150k non-rRNA pairs (can_certify_negative=True) triggers amber advisory banner."""
    rrna_json = write_json(
        tmp_path / "rrna_stats.json",
        {
            "post_complexity_pairs": 200_000,
            "rrna_pairs": 50_000,
            "nonrrna_pairs": 150_000,
            "rrna_total_pct": 25.0,
        },
    )
    qc = evaluate_read_retention(
        sample_id="S_ADV",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        rrna_stats=rrna_json,
    )
    assert qc.can_certify_negative is True
    assert "LOW_NONRRNA_DEPTH_ADVISORY" in qc.qc_flags

    tax_path = write_json(
        tmp_path / "S_ADV.taxon.json",
        [
            make_taxon_summary_call(
                "S_ADV",
                taxid=10535,
                scientific_name="Bat mastadenovirus",
                rank="species",
                kingdom_group="viruses",
                confidence_tier="high_confidence",
                extra={"mode": "wildlife"},
            )
        ],
    )
    qc_path = write_json(tmp_path / "S_ADV.qc.json", qc.model_dump(mode="json"))
    ctx_path = write_json(
        tmp_path / "S_ADV.ctx.json",
        make_sample_context("S_ADV", mode="wildlife", input_type="rna"),
    )
    prov_path = write_json(
        tmp_path / "prov.json",
        make_provenance_bundle(mode="wildlife", input_type="rna", batch_incomplete=False),
    )

    out_dir = tmp_path / "rep_adv"
    artifacts = run_report(
        taxon_summary_paths=[tax_path],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        provenance_path=prov_path,
        out_dir=out_dir,
    )
    html_path = next(p for p in artifacts.values() if p.name.endswith(".sample_report.html"))
    html_text = validate_report_html(
        html_path,
        expect_invalidity_banner=False,
        expect_wildlife_advisory=True,
    )
    assert "Negative-Result Invalidity Banner" not in html_text
    assert "Wildlife QC Sensitivity Advisory" in html_text
    assert "LOW_NONRRNA_DEPTH_ADVISORY" in html_text
    assert "Valid with sensitivity advisory" in html_text


def test_exporter_contig_calls_tsv_roundtrip_with_none_m2b_fields(tmp_path: Path) -> None:
    """ContigDecisionRecord with None mode/subgenus/top_reference survives TSV -> run_report."""
    contig_rec = ContigDecisionRecord(
        sample_id="S_CONTIG_RT",
        contig_id="c_rt_1",
        contig_len_bp=1200,
        mapped_reads=40,
        rpm_total_reads=40.0,
        final_taxid=10535,
        final_name="Bat mastadenovirus",
        final_rank="species",
        final_kingdom_group=KingdomGroup.VIRUSES,
        subgenus=None,
        top_reference_accession=None,
        top_reference_title=None,
        confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        support_fraction=1.0,
        mode=None,
        specimen_class=SpecimenClass.UNSPECIFIED,
        is_curated_pathogen=False,
        is_tier1_alert=False,
    )
    cons_dir = tmp_path / "cons_rt"
    _write_contig_outputs(cons_dir, [contig_rec])

    tax_path = write_json(
        tmp_path / "S_CONTIG_RT.taxon.json",
        [
            make_taxon_summary_call(
                "S_CONTIG_RT",
                taxid=10535,
                scientific_name="Bat mastadenovirus",
                rank="species",
                kingdom_group="viruses",
                confidence_tier="high_confidence",
            )
        ],
    )
    qc_path = write_json(tmp_path / "S_CONTIG_RT.qc.json", make_qc_status("S_CONTIG_RT"))
    ctx_path = write_json(
        tmp_path / "S_CONTIG_RT.ctx.json",
        make_sample_context("S_CONTIG_RT", mode="clinical", input_type="rna"),
    )
    prov_path = write_json(
        tmp_path / "prov_rt.json",
        make_provenance_bundle(mode="clinical", input_type="rna"),
    )

    out_dir = tmp_path / "rep_rt"
    artifacts = run_report(
        taxon_summary_paths=[tax_path],
        contig_decision_paths=[cons_dir / "contig_calls.tsv"],
        qc_status_paths=[qc_path],
        sample_context_paths=[ctx_path],
        provenance_path=prov_path,
        out_dir=out_dir,
    )
    assert any(p.name.endswith(".sample_report.html") for p in artifacts.values())


def test_has_viral_hallmark_tokens_excludes_pglycoprotein_and_housekeeping() -> None:
    """Cellular/non-viral/housekeeping tokens stay LOW_CONFIDENCE_CANDIDATE; real viral CDD labels promote."""
    for dom in (
        "pfam00001|P-glycoprotein",
        "pfam00001|P_glycoprotein",
        "pfam00012|HSP70",
        "COG0085|RpoB",
        "COG0050|EF-Tu",
        "COG0459|GroEL",
        "pfam00270|DEAD-box helicase",
        "non-viral helicase",
        "non viral helicase",
        "COG0513|SrmB, Superfamily II DNA and RNA helicase",
    ):
        call = TaxonSummaryCall(
            sample_id="S_PGP",
            taxid=10239,
            scientific_name="Viruses",
            rank="superkingdom",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            hallmark_domains=[dom],
            mode=RunMode.WILDLIFE,
        )
        assert call.call_tier == "LOW_CONFIDENCE_CANDIDATE", f"Unexpected promotion for {dom}"
        assert call.reported_as_pathogen is False

    for dom in (
        "cd22649|DEXSMc_CoV_Nsp13",
        "CoV_PLpro|papain-like protease, deubiquitinating",
        "pfam00680|Viral_RdRp",
        "cd21596|batCoV-HKU9-like_RdRp",
        "SARS-CoV-2 Spike glycoprotein",
        "viral RNA helicase",
    ):
        viral_call = TaxonSummaryCall(
            sample_id="S_PGP",
            taxid=10239,
            scientific_name="Viruses",
            rank="superkingdom",
            kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            hallmark_domains=[dom],
            mode=RunMode.WILDLIFE,
        )
        assert viral_call.call_tier == "DIVERGENT_VIRAL_CANDIDATE", f"Missed promotion for {dom}"
        assert viral_call.reported_as_pathogen is True

    # Keep consensus/cdd_resolver.py aligned on short acc|short_name and non-viral/compound helicases
    assert is_viral_hallmark_cdd("cd22649", "DEXSMc_CoV_Nsp13", "") is True
    assert (
        is_viral_hallmark_cdd(
            "cd21688",
            "CoV_PLPro",
            "Coronavirus (CoV) papain-like protease (PLPro). Cleaves ubiquitin-like modifiers.",
        )
        is True
    )
    assert is_viral_hallmark_cdd("", "", "non-viral helicase") is False
    assert is_viral_hallmark_cdd("", "", "non viral helicase") is False
    assert is_viral_hallmark_cdd("COG0513", "SrmB", "Superfamily II DNA and RNA helicase") is False


def test_unassembled_unverified_and_clonal_watchlist_rows_not_tier1_alert(
    tmp_path: Path,
) -> None:
    """Unverified (READ_ONLY_KMER) or clonal-stack unassembled watchlist rows have is_tier1_alert=False."""
    taxdump_dir = _write_m2b_taxdump(tmp_path)
    blast_tsv = _write_tsv(tmp_path / "blast.tsv", BLAST_OUTFMT6_COLS, [])
    diamond_tsv = _write_tsv(tmp_path / "diamond.tsv", DIAMOND_OUTFMT6_COLS, [])
    abund_tsv = _write_tsv(tmp_path / "abund.tsv", ABUNDANCE_COLS, [])
    orf_tsv = _write_tsv(tmp_path / "orf.tsv", ORF_MAP_COLS, [])
    cdd_tsv = _write_tsv(tmp_path / "cdd.tsv", CDD_OUTFMT6_COLS, [])
    unasm_tsv = _write_tsv(
        tmp_path / "unasm.tsv",
        UNASSEMBLED_COLS,
        [
            {
                "sample_id": "S_U1",
                "taxid": 928303,  # Hendra henipavirus (watchlist), unverified
                "scientific_name": "Hendra henipavirus",
                "read_pairs": 3,
                "distinct_kmer_positions": 90,
                "read_dispersion_kmer_bins": 5,
                "verified_by_alignment": "false",
                "best_hit_taxid": 0,
                "best_pident": 0.0,
                "rpm_total_reads": 3.0,
            },
            {
                "sample_id": "S_U1",
                "taxid": 2697049,  # SARS-CoV-2 (watchlist), verified but clonal stack
                "scientific_name": "Severe acute respiratory syndrome coronavirus 2",
                "read_pairs": 3,
                "distinct_kmer_positions": 2,
                "read_dispersion_kmer_bins": 1,
                "verified_by_alignment": "true",
                "best_hit_taxid": 2697049,
                "best_pident": 99.0,
                "rpm_total_reads": 3.0,
            },
        ],
    )
    _, taxon_calls, _ = run_consensus(
        sample_id="S_U1",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_tsv],
        diamond_paths=[diamond_tsv],
        orf_map_path=orf_tsv,
        cdd_paths=[cdd_tsv],
        abundance_path=abund_tsv,
        unassembled_path=unasm_tsv,
        raw_read_pairs=1_000_000,
    )
    by_tid = {c.taxid: c for c in taxon_calls}
    assert by_tid[928303].evidence_basis == EvidenceBasis.READ_ONLY_KMER
    assert by_tid[928303].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert by_tid[928303].is_tier1_alert is False
    assert by_tid[928303].is_curated_pathogen is False
    assert by_tid[928303].unassembled_verified_reads == 0
    assert by_tid[928303].total_reads_attributed == 0
    assert by_tid[928303].rpm_total_reads == 0.0
    assert by_tid[2697049].quarantine_status == QuarantineStatus.CLONAL_STACK_ARTIFACT
    assert by_tid[2697049].is_tier1_alert is False
    assert by_tid[2697049].is_curated_pathogen is False
    assert by_tid[2697049].unassembled_verified_reads == 3


def test_clinical_short_contig_cap_does_not_downgrade_primary_viral_genome(
    tmp_path: Path,
) -> None:
    """Short <300bp viral fragment with strong nr does not downgrade primary ~8kb genome to DIVERGENT."""
    taxdump_dir = _write_m2b_taxdump(tmp_path)
    blast_tsv = _write_tsv(
        tmp_path / "blast_short.tsv",
        BLAST_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_genome",
                "qlen": 8033,
                "sseqid": "AB983594.1",
                "stitle": "Saffold virus complete genome",
                "pident": 90.85,
                "length": 7800,
                "qstart": 1,
                "qend": 7800,
                "sstart": 1,
                "send": 7800,
                "evalue": 0.0,
                "bitscore": 11000.0,
                "staxids": "2697049;1928434",
                "sskingdoms": "Viruses",
            },
            {
                "qseqid": "ctg_short",
                "qlen": 229,
                "sseqid": "AB983594.2",
                "stitle": "Saffold virus short fragment",
                "pident": 99.1,
                "length": 229,
                "qstart": 1,
                "qend": 229,
                "sstart": 100,
                "send": 328,
                "evalue": 1e-100,
                "bitscore": 410.0,
                "staxids": "2697049;1928434",
                "sskingdoms": "Viruses",
            },
        ],
    )
    diamond_tsv = _write_tsv(
        tmp_path / "diamond_short.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_genome_1",
                "qlen": 2000,
                "sseqid": "YP_001.1",
                "stitle": "polyprotein [Betacoronavirus]",
                "pident": 89.9,
                "length": 1900,
                "qstart": 1,
                "qend": 1900,
                "sstart": 1,
                "send": 1900,
                "evalue": 0.0,
                "bitscore": 2500.0,
                "staxids": "694002",
            },
            {
                "qseqid": "ctg_short_1",
                "qlen": 75,
                "sseqid": "YP_001.1",
                "stitle": "polyprotein fragment [Betacoronavirus]",
                "pident": 100.0,
                "length": 75,
                "qstart": 1,
                "qend": 75,
                "sstart": 1,
                "send": 75,
                "evalue": 1e-35,
                "bitscore": 160.0,
                "staxids": "694002",
            },
        ],
    )
    abund_tsv = _write_tsv(
        tmp_path / "abund_short.tsv",
        ABUNDANCE_COLS,
        [
            {
                "contig_id": "ctg_genome",
                "contig_len_bp": 8033,
                "mapped_reads": 10000,
                "rpm_total_reads": 100000.0,
                "tpm_nonhost": 50000.0,
                "mean_depth": 120.0,
                "median_depth": 115.0,
                "coverage_breadth_pct": 99.6,
            },
            {
                "contig_id": "ctg_short",
                "contig_len_bp": 229,
                "mapped_reads": 4,
                "rpm_total_reads": 40.0,
                "tpm_nonhost": 50.0,
                "mean_depth": 2.0,
                "median_depth": 2.0,
                "coverage_breadth_pct": 100.0,
            },
        ],
    )
    orf_tsv = _write_tsv(
        tmp_path / "orf_short.tsv",
        ORF_MAP_COLS,
        [
            {
                "orf_id": "ctg_genome_1",
                "prodigal_id": "ctg_genome_1",
                "parent_contig": "ctg_genome",
                "orf_number": 1,
                "start": 1,
                "end": 6000,
                "strand": "+",
                "nt_length": 6000,
                "aa_length_est": 2000,
                "retained_for_diamond": "true",
            },
            {
                "orf_id": "ctg_short_1",
                "prodigal_id": "ctg_short_1",
                "parent_contig": "ctg_short",
                "orf_number": 1,
                "start": 1,
                "end": 225,
                "strand": "+",
                "nt_length": 225,
                "aa_length_est": 75,
                "retained_for_diamond": "true",
            },
        ],
    )
    cdd_tsv = _write_tsv(tmp_path / "cdd_short.tsv", CDD_OUTFMT6_COLS, [])
    contig_recs, taxon_calls, _ = run_consensus(
        sample_id="S_CLIN",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_tsv],
        diamond_paths=[diamond_tsv],
        orf_map_path=orf_tsv,
        cdd_paths=[cdd_tsv],
        abundance_path=abund_tsv,
        raw_read_pairs=100_000,
        nonhost_read_pairs=80_000,
    )
    by_cid = {r.contig_id: r for r in contig_recs}
    assert by_cid["ctg_genome"].confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE
    assert "CLINICAL_SHORT_CONTIG_CAP" in by_cid["ctg_short"].decision_trace
    assert "DIVERGENT_VIRAL_HALLMARK" not in by_cid["ctg_short"].decision_trace
    v_call = next(c for c in taxon_calls if c.taxid == 694002)
    assert v_call.confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE
    assert "DIVERGENT_VIRAL_HALLMARK" not in v_call.decision_trace
    assert v_call.call_tier == "PROBABLE_VIRAL_CANDIDATE"


def test_round2_p1_unverified_kmer_no_merge_split_override_short_guard_fasta_sort_and_git_commit(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """R2 P1/P2 regressions: unverified merge skip, split-daughter override, short/10239 viral guard, FASTA sort, git_commit."""
    from pathogen_disco.consensus.decision_engine import _write_viral_and_pathogen_contigs_fasta
    from pathogen_disco.preflight.checks import _get_git_commit
    from pathogen_disco.schemas.reports import ContigDecisionRecord, compute_call_tier

    # 1. P1 #5: taxon with derived_from_chimeric_split warning but is_split_daughter=False is NOT SPLIT_LOW_CONFIDENCE
    tier_mixed = compute_call_tier(
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        kingdom_group=KingdomGroup.VIRUSES,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        warnings=["derived_from_chimeric_split"],
        is_split_daughter=False,
        mode=RunMode.WILDLIFE,
        specimen_class=SpecimenClass.NON_STERILE,
        has_viral_hallmark=True,
    )
    assert tier_mixed == "DIVERGENT_VIRAL_CANDIDATE"

    tier_all_split = compute_call_tier(
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        kingdom_group=KingdomGroup.VIRUSES,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        warnings=["derived_from_chimeric_split"],
        is_split_daughter=True,
        mode=RunMode.WILDLIFE,
        specimen_class=SpecimenClass.NON_STERILE,
        has_viral_hallmark=True,
    )
    assert tier_all_split == "SPLIT_LOW_CONFIDENCE"

    # 2. P2 short-contig guard: CLINICAL_SHORT_CONTIG_CAP blocks has_viral_hallmark elevation
    tier_short = compute_call_tier(
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        kingdom_group=KingdomGroup.VIRUSES,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
        decision_trace=["CLINICAL_SHORT_CONTIG_CAP"],
        mode=RunMode.CLINICAL,
        specimen_class=SpecimenClass.NON_STERILE,
        has_viral_hallmark=True,
    )
    assert tier_short == "LOW_CONFIDENCE_CANDIDATE"

    # 3. P1 #4: READ_ONLY_KMER never promotes in compute_call_tier and never adds reads to assembled CLEAN calls
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            kingdom_group=KingdomGroup.BACTERIA,
            evidence_basis=EvidenceBasis.READ_ONLY_KMER,
            is_tier1_alert=True,
            is_curated_pathogen=True,
        )
        == "LOW_CONFIDENCE_READ_CANDIDATE"
    )

    taxdump_dir = _write_m2b_taxdump(tmp_path)
    blast_tsv = _write_tsv(
        tmp_path / "blast_r2.tsv",
        BLAST_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_cov",
                "sseqid": "NC_045512.2",
                "pident": 99.0,
                "length": 1200,
                "mismatch": 5,
                "gapopen": 0,
                "qstart": 1,
                "qend": 1200,
                "sstart": 1,
                "send": 1200,
                "evalue": 1e-180,
                "bitscore": 2100.0,
                "qlen": 1200,
                "slen": 29903,
                "staxids": "2697049",
                "stitle": "SARS-CoV-2",
            }
        ],
    )
    # Root 10239 (Viruses) phage fragment hitting nr alone without viral CDD hallmark
    diamond_tsv = _write_tsv(
        tmp_path / "diamond_r2.tsv",
        DIAMOND_OUTFMT6_COLS,
        [
            {
                "qseqid": "ctg_phage_1",
                "sseqid": "WP_PHAGE",
                "pident": 65.0,
                "length": 200,
                "mismatch": 60,
                "gapopen": 1,
                "qstart": 1,
                "qend": 200,
                "sstart": 1,
                "send": 200,
                "evalue": 1e-40,
                "bitscore": 220.0,
                "qlen": 200,
                "slen": 300,
                "staxids": "10239",
                "stitle": "hypothetical phage protein [Viruses]",
            }
        ],
    )
    abund_tsv = _write_tsv(
        tmp_path / "abund_r2.tsv",
        ABUNDANCE_COLS,
        [
            {
                "contig_id": "ctg_cov",
                "contig_len_bp": 1200,
                "mapped_reads": 100,
                "rpm_total_reads": 1000.0,
                "tpm_nonhost": 500.0,
                "mean_depth": 12.0,
                "median_depth": 12.0,
                "coverage_breadth_pct": 99.0,
            },
            {
                "contig_id": "ctg_phage",
                "contig_len_bp": 700,
                "mapped_reads": 10,
                "rpm_total_reads": 100.0,
                "tpm_nonhost": 50.0,
                "mean_depth": 2.0,
                "median_depth": 2.0,
                "coverage_breadth_pct": 90.0,
            },
        ],
    )
    orf_tsv = _write_tsv(
        tmp_path / "orf_r2.tsv",
        ORF_MAP_COLS,
        [
            {
                "orf_id": "ctg_phage_1",
                "prodigal_id": "ctg_phage_1",
                "parent_contig": "ctg_phage",
                "orf_number": 1,
                "start": 1,
                "end": 600,
                "strand": "+",
                "nt_length": 600,
                "aa_length_est": 200,
                "retained_for_diamond": "true",
            }
        ],
    )
    cdd_tsv = _write_tsv(tmp_path / "cdd_r2.tsv", CDD_OUTFMT6_COLS, [])
    unasm_tsv = _write_tsv(
        tmp_path / "unasm_r2.tsv",
        UNASSEMBLED_COLS,
        [
            {
                "sample_id": "S_R2",
                "taxid": 2697049,
                "scientific_name": "Severe acute respiratory syndrome coronavirus 2",
                "read_pairs": 50,
                "distinct_kmer_positions": 500,
                "read_dispersion_kmer_bins": 5,
                "verified_by_alignment": "false",
                "best_hit_taxid": 0,
                "best_pident": 0.0,
                "rpm_total_reads": 500.0,
            }
        ],
    )
    _, calls_r2, _ = run_consensus(
        sample_id="S_R2",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=taxdump_dir,
        blast_paths=[blast_tsv],
        diamond_paths=[diamond_tsv],
        orf_map_path=orf_tsv,
        cdd_paths=[cdd_tsv],
        abundance_path=abund_tsv,
        unassembled_path=unasm_tsv,
        raw_read_pairs=100_000,
        nonhost_read_pairs=80_000,
    )
    cov_call = next(c for c in calls_r2 if c.taxid == 2697049)
    assert cov_call.assembly_status == "assembled"
    assert cov_call.total_reads_attributed == 100
    assert cov_call.rpm_total_reads == pytest.approx(1000.0)
    assert cov_call.unassembled_verified_reads == 0

    # Root 10239 without viral CDD hallmarks stays LOW_CONFIDENCE_CANDIDATE (not DIVERGENT_VIRAL_CANDIDATE)
    root_v = next(c for c in calls_r2 if c.taxid == 10239)
    assert root_v.call_tier == "LOW_CONFIDENCE_CANDIDATE"

    # 4. P2 FASTA sort order: tier priority first, then descending contig length
    fa_dir = tmp_path / "fa_sort"
    recs = [
        ContigDecisionRecord(
            sample_id="S",
            contig_id="c_low_long",
            contig_len_bp=3000,
            mapped_reads=10,
            rpm_total_reads=10.0,
            final_taxid=10239,
            final_name="Viruses",
            final_rank="no rank",
            final_kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_NR_ONLY,
            support_fraction=0.7,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ),
        ContigDecisionRecord(
            sample_id="S",
            contig_id="c_conf_short",
            contig_len_bp=800,
            mapped_reads=50,
            rpm_total_reads=50.0,
            final_taxid=2697049,
            final_name="SARS-CoV-2",
            final_rank="species",
            final_kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            support_fraction=0.99,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ),
        ContigDecisionRecord(
            sample_id="S",
            contig_id="c_conf_long",
            contig_len_bp=2500,
            mapped_reads=200,
            rpm_total_reads=200.0,
            final_taxid=2697049,
            final_name="SARS-CoV-2",
            final_rank="species",
            final_kingdom_group=KingdomGroup.VIRUSES,
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            support_fraction=0.99,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        ),
    ]
    _write_viral_and_pathogen_contigs_fasta(
        fa_dir,
        contigs_by_id={
            "c_low_long": "A" * 100,
            "c_conf_short": "C" * 100,
            "c_conf_long": "G" * 100,
        },
        records=recs,
    )
    headers = [
        ln.split("|")[0][1:]
        for ln in (fa_dir / "viral_and_pathogen_contigs.fa")
        .read_text(encoding="utf-8")
        .splitlines()
        if ln.startswith(">")
    ]
    assert headers == ["c_conf_long", "c_conf_short", "c_low_long"]

    # 5. P2 PATHOGEN_DISCO_GIT_COMMIT env var precedence
    monkeypatch.setenv("PATHOGEN_DISCO_GIT_COMMIT", "deadbeef1234567890")
    assert _get_git_commit() == "deadbeef1234567890"
