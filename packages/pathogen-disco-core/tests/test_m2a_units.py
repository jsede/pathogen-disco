"""Comprehensive unit and regression tests for Milestone M2a."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import polars as pl
import pytest
from pydantic import ValidationError
from tests.e2e.conftest import write_taxdump

from pathogen_disco.consensus.cdd_resolver import (
    CddIdEntry,
    ResolvedCddDomain,
    filter_non_overlapping_cdd_per_orf,
    is_housekeeping_cdd,
    is_viral_hallmark_cdd,
    load_cdd_id_table,
    parse_cdd_stitle,
    resolve_cdd_hits,
    summarize_taxon_cdd_domains,
)
from pathogen_disco.consensus.decision_engine import _reconcile_modalities
from pathogen_disco.consensus.lca import (
    MergedHit,
    ModalityPlacement,
    check_pre_quarantine,
    place_modality_hits,
    score_and_place_hits,
)
from pathogen_disco.consensus.taxdump import (
    compile_watchlist_taxids,
    load_taxdump,
    match_taxid_against_watchlist,
)
from pathogen_disco.qc.read_retention import evaluate_read_retention
from pathogen_disco.qc.sex_check import evaluate_sex_check
from pathogen_disco.schemas import (
    DEFAULT_TIER1_WATCHLIST_VERSION,
    DatabaseManifest,
    InputType,
    ManifestOverride,
    RunConfig,
    RunMode,
    Tier1WatchlistConfig,
    Tier1WatchlistEntry,
    apply_manifest_override,
    compute_manifest_sha256,
    default_gadi_manifest,
    default_tier1_watchlist_config,
    default_tier1_watchlist_entries,
    load_manifest,
)
from pathogen_disco.schemas.manifest import HostSpec


def _make_merged_hit(
    *,
    qseqid: str = "contig_1",
    contig_id: str = "contig_1",
    modality: str = "nt",
    qlen_raw: int = 1000,
    qlen_nt: int = 1000,
    sseqid: str = "ACC_1",
    stitle: str = "Natural organism sequence",
    pident: float = 99.0,
    aln_len: int = 900,
    evalue: float = 0.0,
    bitscore: float = 1000.0,
    taxids: tuple[int, ...] = (562,),
) -> MergedHit:
    return MergedHit(
        qseqid=qseqid,
        contig_id=contig_id,
        modality=modality,
        qlen_raw=qlen_raw,
        qlen_nt=qlen_nt,
        sseqid=sseqid,
        stitle=stitle,
        pident=pident,
        aln_len=aln_len,
        qstart=1,
        qend=aln_len,
        sstart=1,
        send=aln_len,
        evalue=evalue,
        S_nr=bitscore,
        qcov_nr=min(1.0, aln_len / max(1, qlen_raw)),
        canonical_staxids=";".join(str(t) for t in sorted(taxids)),
        parsed_taxids=tuple(sorted(taxids)),
        w_hygiene=1.0,
        W_hit=bitscore,
        intervals=((1, aln_len, bitscore),),
    )


# ---------------------------------------------------------------------------
# Item 2: Tier-1 Watchlist schema, manifests, overrides, and TaxDump matching
# ---------------------------------------------------------------------------


def test_tier1_watchlist_defaults_and_validation() -> None:
    entries = default_tier1_watchlist_entries()
    assert len(entries) == 59
    cfg = default_tier1_watchlist_config()
    assert cfg.version == DEFAULT_TIER1_WATCHLIST_VERSION
    assert cfg.source == "pathogen-disco-curated-default"
    assert cfg.match_descendants is True
    assert len(cfg.taxids) == 59
    assert 1980418 not in cfg.taxids
    assert {11584, 2733256, 11589, 11244} & cfg.taxids == {11584, 2733256, 11589}
    assert 11266 in cfg.taxids
    assert 3052225 in cfg.taxids
    assert 1392 in cfg.taxids
    assert 5833 in cfg.taxids
    assert 3044782 in cfg.taxids
    assert 29459 in cfg.taxids
    assert 235 in cfg.taxids
    assert 5693 in cfg.taxids
    assert 498019 in cfg.taxids
    for removed_broad_tid in (234, 419475, 571256, 5820, 208452, 5690, 11050):
        assert removed_broad_tid not in cfg.taxids
    assert cfg.entry_by_taxid[11158].scientific_name == "Paramyxoviridae"

    # Duplicate TaxID rejected
    with pytest.raises(ValidationError, match="Duplicate TaxID"):
        Tier1WatchlistConfig(
            entries=[
                Tier1WatchlistEntry(
                    taxid=1392, scientific_name="Bacillus anthracis", category="bacteria"
                ),
                Tier1WatchlistEntry(
                    taxid=1392, scientific_name="B. anthracis dup", category="bacteria"
                ),
            ]
        )

    # Empty text / invalid taxid rejected
    with pytest.raises(ValidationError):
        Tier1WatchlistEntry(taxid=0, scientific_name="Invalid", category="virus")
    with pytest.raises(ValidationError):
        Tier1WatchlistEntry(taxid=1392, scientific_name="   ", category="bacteria")
    with pytest.raises(ValidationError):
        Tier1WatchlistConfig(version="  ", entries=[])


def test_manifests_pin_tier1_watchlist_and_override_updates_sha() -> None:
    repo_root = Path(__file__).resolve().parents[3]
    for name in ("db_manifest.yaml", "mini_manifest.yaml"):
        manifest, sha = load_manifest(repo_root / name)
        assert manifest.tier1_watchlist.version == DEFAULT_TIER1_WATCHLIST_VERSION
        assert len(manifest.tier1_watchlist.entries) == 59
        assert 11118 in manifest.tier1_watchlist.taxids
        assert 1980418 not in manifest.tier1_watchlist.taxids
        assert {11584, 2733256, 11589}.issubset(manifest.tier1_watchlist.taxids)
        assert len(sha) == 64

    default_m = default_gadi_manifest()
    assert len(default_m.tier1_watchlist.entries) == 59
    assert isinstance(default_m, DatabaseManifest)

    sha_before = compute_manifest_sha256(default_m)
    override = ManifestOverride(
        override_reason="Custom surveillance watchlist update",
        tier1_watchlist={
            "version": "2026.11.2-custom",
            "match_descendants": False,
            "entries": [
                {
                    "taxid": 2697049,
                    "scientific_name": "Severe acute respiratory syndrome coronavirus 2",
                    "rank": "species",
                    "category": "virus",
                }
            ],
        },
    )
    patched = apply_manifest_override(default_m, override)
    assert patched.tier1_watchlist.version == "2026.11.2-custom"
    assert patched.tier1_watchlist.match_descendants is False
    assert patched.tier1_watchlist.taxids == frozenset({2697049})
    assert "Custom surveillance watchlist update" in patched.override_reasons
    assert compute_manifest_sha256(patched) != sha_before


def test_taxdump_watchlist_lineage_matching_fail_closed(tmp_path: Path) -> None:
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (2559587, 10239, "realm"),
            (11118, 2559587, "family"),
            (694002, 11118, "genus"),
            (1928434, 694002, "species"),
            (3418604, 694002, "species"),
            (2697049, 3418604, "isolate"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (2559587, "Riboviria", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (694002, "Betacoronavirus", "scientific name"),
            (1928434, "Betacoronavirus sp.", "scientific name"),
            (3418604, "Betacoronavirus pandemicum", "scientific name"),
            (2697049, "Severe acute respiratory syndrome coronavirus 2", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
        ],
        merged=[(999111, 2697049), (999222, 11118)],
        delnodes=[888111],
    )
    index = load_taxdump(taxdump_dir=td)
    wl_ids = [11118, 3418604, 999222, 888111]
    compiled = compile_watchlist_taxids(wl_ids, index)
    # Exact active 11118 preferred over merged 999222; deleted 888111 excluded
    assert compiled[11118] == 11118
    assert compiled[3418604] == 3418604
    assert 888111 not in compiled

    # Descendant match returns most-specific watchlist ancestor
    assert match_taxid_against_watchlist(2697049, index, compiled) == 3418604
    assert match_taxid_against_watchlist(1928434, index, compiled) == 11118
    # Merged candidate TaxID resolves and matches
    assert match_taxid_against_watchlist(999111, index, wl_ids) == 3418604
    # Exact-only mode rejects descendants
    assert match_taxid_against_watchlist(2697049, index, compiled, match_descendants=False) is None
    assert (
        match_taxid_against_watchlist(3418604, index, compiled, match_descendants=False) == 3418604
    )
    # Non-watchlist and invalid/deleted/missing fail closed
    assert match_taxid_against_watchlist(562, index, compiled) is None
    assert match_taxid_against_watchlist(888111, index, compiled) is None
    assert match_taxid_against_watchlist(777777, index, compiled) is None
    assert match_taxid_against_watchlist(0, index, compiled) is None
    assert match_taxid_against_watchlist(-5, index, compiled) is None
    assert match_taxid_against_watchlist(None, index, compiled) is None


# ---------------------------------------------------------------------------
# Item 3: CDD Domain Resolver
# ---------------------------------------------------------------------------


def test_cdd_stitle_parsing_and_table_fallback(tmp_path: Path) -> None:
    # 3-part stitle with commas inside description
    pssm, acc, short, desc = parse_cdd_stitle(
        "gnl|CDD|466799",
        "cd07781, ASKHA_NBD_FGGY_L-RBK, nucleotide-binding domain (NBD), EC 2.7.1.16, ribulokinase",
    )
    assert pssm == 466799
    assert acc == "cd07781"
    assert short == "ASKHA_NBD_FGGY_L-RBK"
    assert desc == "nucleotide-binding domain (NBD), EC 2.7.1.16, ribulokinase"

    # Colon-separated stub format
    pssm_s, acc_s, short_s, desc_s = parse_cdd_stitle(
        "pfam00680",
        "RdRP_1: RNA-dependent RNA polymerase",
    )
    assert pssm_s is None
    assert acc_s == "pfam00680"
    assert short_s == "RdRP_1"
    assert desc_s == "RNA-dependent RNA polymerase"

    # Free-text test title
    _, acc_f, short_f, desc_f = parse_cdd_stitle("pfam00012", "HSP70 heat shock protein")
    assert acc_f == "pfam00012"
    assert short_f == ""
    assert desc_f == "HSP70 heat shock protein"

    # cddid_all.tbl.gz fallback for missing/NA stitle
    tbl_gz = tmp_path / "cddid_all.tbl.gz"
    with gzip.open(tbl_gz, "wt", encoding="utf-8") as fh:
        fh.write("# comment line\n")
        fh.write("438019\tcd23169\tps-ssRNAv-Picornavirales\tPicornavirales RdRp core\t312\n")
    id_map = load_cdd_id_table(tbl_gz)
    assert id_map[438019] == CddIdEntry(
        pssm_id=438019,
        accession="cd23169",
        short_name="ps-ssRNAv-Picornavirales",
        description="Picornavirales RdRp core",
        pssm_length=312,
    )
    pssm_m, acc_m, short_m, desc_m = parse_cdd_stitle("gnl|CDD|438019", "N/A", cdd_id_map=id_map)
    assert (pssm_m, acc_m, short_m, desc_m) == (
        438019,
        "cd23169",
        "ps-ssRNAv-Picornavirales",
        "Picornavirales RdRp core",
    )


def test_cdd_per_orf_overlap_housekeeping_hallmarks_and_summary() -> None:
    # Exact 50% overlap suppressed, 49% retained, separate ORF retained
    rows = [
        {
            "qseqid": "c1_1",
            "qstart": 1,
            "qend": 100,
            "sseqid": "gnl|CDD|438019",
            "stitle": "cd23169, ps-ssRNAv-Picornavirales, viral RdRp",
            "evalue": 1e-80,
            "bitscore": 300.0,
            "pident": 65.0,
        },
        {
            # Overlaps 50 / 100 = 0.50 -> suppressed
            "qseqid": "c1_1",
            "qstart": 51,
            "qend": 150,
            "sseqid": "gnl|CDD|279072",
            "stitle": "pfam00680, RdRP_1, RNA dependent RNA polymerase",
            "evalue": 1e-40,
            "bitscore": 180.0,
            "pident": 40.0,
        },
        {
            # Overlaps 49 / 100 = 0.49 -> retained
            "qseqid": "c1_1",
            "qstart": 52,
            "qend": 151,
            "sseqid": "gnl|CDD|394869",
            "stitle": "cd21518, betaCoV_Nsp2_HKU9-like, Nsp2 domain",
            "evalue": 1e-25,
            "bitscore": 120.0,
            "pident": 35.0,
        },
        {
            # Housekeeping via gnl|CDD|* raw_sseqid
            "qseqid": "c1_2",
            "qstart": 10,
            "qend": 210,
            "sseqid": "gnl|CDD|214451",
            "stitle": "PFAM00012, HSP70, Hsp70 protein",
            "evalue": 1e-90,
            "bitscore": 350.0,
            "pident": 85.0,
        },
    ]
    resolved = resolve_cdd_hits(pl.DataFrame(rows), overlap_threshold=0.50)
    assert [r.accession for r in resolved] == ["cd23169", "cd21518", "PFAM00012"]
    assert resolved[0].is_viral_hallmark is True
    assert resolved[0].label == "cd23169|ps-ssRNAv-Picornavirales"
    assert resolved[2].is_housekeeping is True
    assert is_housekeeping_cdd("PF00012", raw_sseqid="gnl|CDD|999") is True
    assert is_viral_hallmark_cdd("cd07781", "ASKHA_NBD", "ribulokinase") is False
    assert is_viral_hallmark_cdd("pfam01234", "MTase", "methyltransferase") is False

    with pytest.raises(ValueError, match="overlap_threshold"):
        filter_non_overlapping_cdd_per_orf(resolved, overlap_threshold=0.0)

    # Prioritization & K=15 / K=5 slicing with total_unique_domains before slice
    many_domains: list[ResolvedCddDomain] = [
        ResolvedCddDomain(
            qseqid=f"c_{i}",
            qstart=1,
            qend=100,
            raw_sseqid=f"gnl|CDD|{1000 + i}",
            pssm_id=1000 + i,
            accession=f"PRK{10000 + i}",
            short_name=f"PRK{10000 + i}",  # identical to acc -> label falls back to acc
            description="metabolic enzyme",
            evalue=1e-50,
            bitscore=500.0 - i,
            pident=70.0,
            is_housekeeping=False,
            is_viral_hallmark=False,
        )
        for i in range(18)
    ]
    many_domains.append(
        ResolvedCddDomain(
            qseqid="c_v",
            qstart=1,
            qend=100,
            raw_sseqid="gnl|CDD|438019",
            pssm_id=438019,
            accession="cd23169",
            short_name="ps-ssRNAv-Picornavirales",
            description="viral RdRp",
            evalue=1e-20,
            bitscore=90.0,  # lower bitscore than PRK*, yet viral hallmark must rank first
            pident=40.0,
            is_housekeeping=False,
            is_viral_hallmark=True,
        )
    )
    viral_sum = summarize_taxon_cdd_domains(many_domains, is_viral=True)
    assert viral_sum.total_unique_domains == 19
    assert len(viral_sum.hallmark_domains) == 15
    assert viral_sum.hallmark_domains[0] == "cd23169|ps-ssRNAv-Picornavirales"
    assert viral_sum.hallmark_domains[1] == "PRK10000"

    nonviral_sum = summarize_taxon_cdd_domains(many_domains, is_viral=False)
    assert nonviral_sum.total_unique_domains == 19
    assert len(nonviral_sum.hallmark_domains) == 5


def test_cdd_housekeeping_and_nonviral_exclusions_and_null_and_versioned_pfam() -> None:
    # 1. COG0085 (RpoB) must be housekeeping=True, viral_hallmark=False, and not outrank PRK*
    rpob_rows = [
        {
            "qseqid": "b1_1",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|1",
            "stitle": "PRK00001, RecA, recombinase A",
            "evalue": 1e-90,
            "bitscore": 400.0,
            "pident": 90.0,
        },
        {
            "qseqid": "b1_2",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|2",
            "stitle": "PRK00002, GyrB, DNA gyrase subunit B",
            "evalue": 1e-80,
            "bitscore": 350.0,
            "pident": 85.0,
        },
        {
            "qseqid": "b1_3",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|3",
            "stitle": "PRK00003, DnaK, chaperone",
            "evalue": 1e-70,
            "bitscore": 300.0,
            "pident": 80.0,
        },
        {
            "qseqid": "b1_4",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|4",
            "stitle": "PRK00004, GroEL, chaperonin",
            "evalue": 1e-60,
            "bitscore": 250.0,
            "pident": 75.0,
        },
        {
            "qseqid": "b1_5",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|5",
            "stitle": "PRK00005, SecA, translocase",
            "evalue": 1e-50,
            "bitscore": 200.0,
            "pident": 70.0,
        },
        {
            "qseqid": "b1_6",
            "qstart": 1,
            "qend": 200,
            "sseqid": "gnl|CDD|223163",
            "stitle": "COG0085, RpoB, DNA-directed RNA polymerase subunit beta",
            "evalue": 1e-20,
            "bitscore": 90.0,
            "pident": 50.0,
        },
    ]
    resolved_rpob = resolve_cdd_hits(rpob_rows)
    cog0085 = [d for d in resolved_rpob if d.accession == "COG0085"]
    assert len(cog0085) == 1
    assert cog0085[0].is_housekeeping is True
    assert cog0085[0].is_viral_hallmark is False
    summary_rpob = summarize_taxon_cdd_domains(resolved_rpob, is_viral=False)
    assert summary_rpob.hallmark_domains == [
        "PRK00001|RecA",
        "PRK00002|GyrB",
        "PRK00003|DnaK",
        "PRK00004|GroEL",
        "PRK00005|SecA",
    ]
    assert "COG0085|RpoB" not in summary_rpob.hallmark_domains

    # 2. cd01699 paired with beta-lactamase -> False; viral/RdRp/missing -> True
    assert is_viral_hallmark_cdd("cd01699", "", "beta-lactamase") is False
    assert is_viral_hallmark_cdd("cd01699", "beta-lactamase", "") is False
    assert is_viral_hallmark_cdd("cd01699", "ps-ssRNAv_RdRp-like", "viral RdRp") is True
    assert is_viral_hallmark_cdd("cd01699", "", "") is True

    # 3. Genuine viral hallmarks remain True
    assert is_viral_hallmark_cdd("pfam00680", "RdRP_1", "RNA dependent RNA polymerase") is True
    assert is_viral_hallmark_cdd("cd23169", "ps-ssRNAv-Enterovirus", "RdRp") is True
    assert is_viral_hallmark_cdd("pfam00940", "Corona_nucleoca", "nucleocapsid") is True
    assert is_viral_hallmark_cdd("cd23180", "Dicistroviridae_RdRp", "RdRp") is True
    assert is_viral_hallmark_cdd("cd00205", "rhv_like", "picornavirus capsid") is True
    assert is_viral_hallmark_cdd("pfam00910", "RNA_helicase", "viral RNA helicase") is True
    assert is_viral_hallmark_cdd("pfam00978", "Viral_pol", "viral polymerase") is True
    assert is_viral_hallmark_cdd("pfam01660", "Viral_rep", "viral replicase") is True
    assert is_viral_hallmark_cdd("pfam01601", "Corona_S2", "spike glycoprotein") is True
    assert is_viral_hallmark_cdd("pfam00872", "Flavi_E", "envelope glycoprotein") is True

    # 4. Explicit non-viral cellular polymerases/enzymes/titles return False
    for acc, short, desc in [
        ("PRK00555", "RpoA", "DNA-directed RNA polymerase subunit alpha"),
        ("cd00001", "PolC", "DNA polymerase III"),
        ("cd00002", "RpoC", "RNA polymerase subunit beta'"),
        ("pfam00144", "Beta-lactamase", "class A beta-lactamase"),
        ("pfam00578", "Cell_env", "cell envelope biogenesis protein"),
        ("pfam01234", "OMP", "outer membrane envelope protein"),
        ("pfam00270", "DEAD", "DEAD-box helicase"),
        ("cd00079", "DEXDc", "ATP-dependent RNA helicase"),
        ("cd01234", "DnaB", "replicative DNA helicase"),
        ("pfam01609", "DDE_Tnp_1", "transposase helicase"),
        ("COG0582", "Int", "site-specific recombinase integrase"),
        ("cd00046", "SF2-N", "N-terminal DEAD/H-box helicase domain of superfamily 2 helicases."),
        (
            "cd00797",
            "INT_RitB_C_like",
            "C-terminal catalytic domain of recombinase RitB, a component of the recombinase trio.",
        ),
    ]:
        assert is_viral_hallmark_cdd(acc, short, desc) is False, f"Expected False for {acc}/{desc}"

    # 5. Versioned Pfam tokens match CONSERVED_HOUSEKEEPING_DOMAINS
    assert is_housekeeping_cdd("PFAM00091.25", "Tubulin_test", "uncharacterized") is True
    assert is_housekeeping_cdd("PF00091.25", "Tubulin_test", "uncharacterized") is True
    assert is_viral_hallmark_cdd("PFAM00091.25", "Tubulin_test", "viral polymerase") is False

    # 6. None numeric fields in resolve_cdd_hits do not raise TypeError
    null_resolved = resolve_cdd_hits(
        [
            {
                "qseqid": "orf_null",
                "qstart": None,
                "qend": None,
                "sseqid": "gnl|CDD|438019",
                "stitle": "cd23169, ps-ssRNAv-Picornavirales, viral RdRp",
                "evalue": None,
                "bitscore": None,
                "pident": None,
            }
        ]
    )
    assert len(null_resolved) == 1
    assert null_resolved[0].qstart == 0
    assert null_resolved[0].qend == 0
    assert null_resolved[0].evalue == 0.0
    assert null_resolved[0].bitscore == 0.0
    assert null_resolved[0].pident == 0.0
    assert null_resolved[0].is_viral_hallmark is True


def test_cdd_viral_families_and_description_essay_isolation() -> None:
    # 1. Genuine viral polymerases, helicases, reverse transcriptases, and retroviral integrases
    #    must remain viral hallmarks even when multi-sentence essays mention cellular homologs.
    viral_cases = [
        (
            "cd22649",
            "DEXSMc_CoV_Nsp13",
            "DEXSM-box helicase domain of coronavirus Nsp13 helicase.  Helicases catalyze the "
            "NTP-dependent unwinding of nucleic acid duplexes and carry a DEAD-box helicase domain.",
        ),
        (
            "cd01645",
            "RT_Rtv",
            "RT_Rtv: Reverse transcriptases (RTs) from retroviruses (Rtvs).  Multifunctional "
            "enzymes with RNA-directed DNA polymerase and DNA directed DNA polymerase activities.",
        ),
        (
            "pfam00665",
            "rve",
            "Integrase core domain.  Integrase mediates integration of a DNA copy of the viral "
            "genome into the host chromosome.",
        ),
        ("cd00797", "rve_HIV_1", "HIV-1 integrase catalytic core domain"),
        ("cd05535", "POLBc_viral", "Viral family B DNA polymerase catalytic domain"),
        ("pfam03175", "DNA_pol_B_2", "Adenovirus DNA polymerase family B"),
        ("pfam00336", "RVT_1", "Reverse transcriptase (RNA-dependent DNA polymerase)"),
        ("pfam00519", "PPV_E1_C", "Papillomavirus E1 ATP-dependent DNA helicase"),
        ("pfam00705", "Large_T_Ag", "Polyomavirus large T antigen ATP-dependent DNA helicase"),
        ("cd00046", "DEXHc_Flavi_NS3", "Flavivirus NS3 DEAD/DEAH-box helicase"),
        ("PHA02755", "NPH_II", "ATP-dependent RNA helicase NPH-II"),
        ("PHA02528", "43", "DNA polymerase; Provisional."),
        ("PHA02523", "43B", "DNA polymerase subunit B; Provisional."),
        ("NF038380", "phage_DpoZ_1", "aminoadenine-incorporating DNA polymerase DpoZ."),
    ]
    for acc, short, desc in viral_cases:
        assert is_housekeeping_cdd(acc, short, desc) is False, (
            f"HK False expected for {acc}|{short}"
        )
        assert is_viral_hallmark_cdd(acc, short, desc) is True, (
            f"VH True expected for {acc}|{short}"
        )

    # 2. Viral PLPro/Ubl and Macro domains must NOT be flagged housekeeping via ubiquitin/histone essays
    non_hk_viral_or_macro = [
        ("cd21732", "betaCoV_PLPro", "betacoronavirus papain-like protease cleaving ubiquitin"),
        (
            "cd21688",
            "CoV_PLPro",
            "Coronavirus (CoV) papain-like protease (PLPro).  Cleaves ubiquitin-like modifiers.",
        ),
        (
            "cd21467",
            "Ubl1_cv_Nsp3_N-like",
            "first ubiquitin-like (Ubl) domain located at the N-terminus of coronavirus SARS-CoV "
            "non-structural protein 3 (Nsp3) and related proteins.",
        ),
        (
            "cd02907",
            "Macro_Af1521_BAL-like",
            "macrodomain, Af1521-like family.  Macrodomains are found in diverse proteins like "
            "histone macroH2A and PARPs.",
        ),
        (
            "pfam01661",
            "Macro",
            "Macro domain.  This domain is found at the C-terminus of the macro-H2A histone protein.",
        ),
    ]
    for acc, short, desc in non_hk_viral_or_macro:
        assert is_housekeeping_cdd(acc, short, desc) is False, (
            f"HK False expected for {acc}|{short}"
        )

    # Genuine cellular ubiquitin and histone remain housekeeping=True
    assert is_housekeeping_cdd("PFAM00240", "ubiquitin", "Ubiquitin family") is True
    assert is_housekeeping_cdd("cd00001", "UBQ", "ubiquitin monomer") is True
    assert is_housekeeping_cdd("pfam00125", "Histone", "Core histone H2A/H2B/H3/H4") is True

    # 3. Bacterial COG envelope tags, P-glycoprotein, sentence-2 capsid mentions, envelope stress,
    #    sigma factors, synaptic vesicle glycoprotein, and flavin proteins must NOT be viral hallmarks
    non_viral_essay_cases = [
        (
            "COG1127",
            "MlaF",
            "ATPase subunit MlaF of the ABC-type intermembrane phospholipid transporter Mla "
            "[Cell wall/membrane/envelope biogenesis].",
        ),
        (
            "COG1136",
            "LolD",
            "ABC-type lipoprotein export system, ATPase component "
            "[Cell wall/membrane/envelope biogenesis].",
        ),
        (
            "COG0860",
            "AmiC",
            "N-acetylmuramoyl-L-alanine amidase [Cell wall/membrane/envelope biogenesis].",
        ),
        (
            "cd03265",
            "ABC_DrrA",
            "Daunorubicin/doxorubicin resistance ATP-binding protein.  DrrA shares sequence "
            "similarity with multidrug resistance P-glycoprotein.",
        ),
        (
            "cd03237",
            "ABC_RNaseL_inhibitor_domain2",
            "The ATP-binding cassette domain 2 of RNase L inhibitor.  RNase L inhibitor (RLI) "
            "is a key enzyme in ribosomal biogenesis and assembly of HIV capsids.",
        ),
        ("PRK10955", "PRK10955", "envelope stress response regulator transcription factor CpxR."),
        (
            "cd17316",
            "MFS_SV2_like",
            "Metazoan Synaptic vesicle glycoprotein 2 (SV2) and related small molecule transporters.",
        ),
        (
            "TIGR02937",
            "RNA_polymerase_sigma_factor",
            "RNA polymerase sigma factor, sigma-70 family.",
        ),
        ("pfam01613", "Flavin_Reduct", "Flavin reductase like domain."),
        (
            "COG0582",
            "FimB",
            "Integrase/recombinase, includes phage integrase [Mobilome: prophages, transposons].",
        ),
    ]
    for acc, short, desc in non_viral_essay_cases:
        assert is_viral_hallmark_cdd(acc, short, desc) is False, (
            f"VH False expected for {acc}|{short}"
        )


# ---------------------------------------------------------------------------
# Item 4: LCA check_pre_quarantine & ModalityPlacement top_accession / top_title
# ---------------------------------------------------------------------------


def test_lca_pre_quarantine_modality_isolation_and_natural_protection(tmp_path: Path) -> None:
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (11118, 10239, "family"),
            (1928434, 11118, "species"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),
            (28384, 1, "no rank"),
            (32630, 28384, "no rank"),
            (10847, 10239, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (1928434, "Betacoronavirus sp.", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
            (28384, "other sequences", "scientific name"),
            (32630, "synthetic construct", "scientific name"),
            (10847, "Escherichia virus phiX174", "scientific name"),
        ],
        merged=[(999326, 32630)],
    )
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig()
    assert cfg.synthetic_natural_protect_frac == pytest.approx(0.95)

    # 1. Natural nt hit + higher-bitscore nr synthetic 32630 -> NOT quarantined
    nt_nat = _make_merged_hit(
        modality="nt",
        sseqid="PV683364.1",
        stitle="Betacoronavirus sp. ARRED001",
        bitscore=1000.0,
        taxids=(1928434,),
    )
    nr_syn = _make_merged_hit(
        modality="nr",
        sseqid="7VCM_A",
        stitle="synthetic construct Spike fusion",
        bitscore=1500.0,
        taxids=(32630,),
    )
    assert check_pre_quarantine(
        [nt_nat, nr_syn], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (
        None,
        None,
        None,
    )

    # 2. Natural nt hit >= 0.95 * b_max_nt protects against synthetic nt hit
    nt_syn_1000 = _make_merged_hit(
        modality="nt",
        sseqid="VEC_1",
        stitle="synthetic construct",
        bitscore=1000.0,
        taxids=(32630,),
    )
    nt_nat_960 = _make_merged_hit(
        modality="nt",
        sseqid="CP_1",
        stitle="Escherichia coli chromosome",
        bitscore=960.0,
        taxids=(562,),
    )
    assert check_pre_quarantine(
        [nt_syn_1000, nt_nat_960], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (None, None, None)

    # 3. Natural nt hit < 0.95 * b_max_nt does NOT protect against synthetic nt hit
    nt_nat_900 = _make_merged_hit(
        modality="nt",
        sseqid="CP_1",
        stitle="Escherichia coli chromosome",
        bitscore=900.0,
        taxids=(562,),
    )
    assert check_pre_quarantine(
        [nt_syn_1000, nt_nat_900], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == ("vector", 32630, "synthetic construct")

    # 4. has_univec_hit=True still quarantines even with strong natural nt hit (k141_pcdna)
    assert check_pre_quarantine([nt_nat], taxdump=taxdump, config=cfg, has_univec_hit=True) == (
        "vector",
        32630,
        "synthetic construct",
    )

    # 5. nr-only natural >= 0.95 * b_max_nr protects; nr-only synthetic without natural quarantines
    nr_nat_960 = _make_merged_hit(
        modality="nr", sseqid="WP_1", stitle="E. coli protein", bitscore=960.0, taxids=(562,)
    )
    nr_syn_1000 = _make_merged_hit(
        modality="nr",
        sseqid="SYN_1",
        stitle="synthetic construct",
        bitscore=1000.0,
        taxids=(32630,),
    )
    assert check_pre_quarantine(
        [nr_syn_1000, nr_nat_960], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (None, None, None)
    nr_nat_800 = _make_merged_hit(
        modality="nr", sseqid="WP_2", stitle="E. coli protein", bitscore=800.0, taxids=(562,)
    )
    assert check_pre_quarantine(
        [nr_syn_1000, nr_nat_800], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == ("vector", 32630, "synthetic construct")

    # 6. Natural bacterial plasmid protected
    nt_plasmid = _make_merged_hit(
        modality="nt",
        sseqid="CP_PLAS",
        stitle="Escherichia coli plasmid pKPC",
        bitscore=2000.0,
        taxids=(562,),
    )
    assert check_pre_quarantine(
        [nt_plasmid], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (None, None, None)

    # 7. Merged synthetic TaxID (999326 -> 32630) without vector title is quarantined
    nt_merged_syn = _make_merged_hit(
        modality="nt",
        sseqid="SYN_MERGED",
        stitle="hypothetical protein",
        bitscore=1000.0,
        taxids=(999326,),
    )
    assert check_pre_quarantine(
        [nt_merged_syn], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == ("vector", 32630, "synthetic construct")

    # 8. Unannotated hit (parsed_taxids=()) cannot falsely shield a synthetic/vector hit
    nt_unannotated = _make_merged_hit(
        modality="nt",
        sseqid="UNANN_1",
        stitle="uncharacterized sequence",
        bitscore=980.0,
        taxids=(),
    )
    assert check_pre_quarantine(
        [nt_unannotated, nt_syn_1000], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == ("vector", 32630, "synthetic construct")


def test_modality_placement_top_accession_and_top_title(tmp_path: Path) -> None:
    td = write_taxdump(
        tmp_path / "td",
        nodes=[
            (1, 1, "no rank"),
            (10239, 1, "acellular root"),
            (11118, 10239, "family"),
            (1928434, 11118, "species"),
            (131567, 1, "cellular root"),
            (2, 131567, "domain"),
            (562, 2, "species"),
        ],
        names=[
            (1, "root", "scientific name"),
            (10239, "Viruses", "scientific name"),
            (11118, "Coronaviridae", "scientific name"),
            (1928434, "Betacoronavirus sp.", "scientific name"),
            (131567, "cellular organisms", "scientific name"),
            (2, "Bacteria", "scientific name"),
            (562, "Escherichia coli", "scientific name"),
        ],
    )
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig()

    nt_hit = _make_merged_hit(
        modality="nt",
        sseqid="PV683364.1",
        stitle="Betacoronavirus sp. isolate ARRED001_51-16-57",
        bitscore=1200.0,
        taxids=(1928434,),
    )
    nr_hit = _make_merged_hit(
        qseqid="contig_1_1",
        contig_id="contig_1",
        modality="nr",
        qlen_raw=300,
        qlen_nt=1000,
        sseqid="XUM38453.1",
        stitle="ORF1a polyprotein [Betacoronavirus sp.]",
        bitscore=600.0,
        aln_len=280,
        taxids=(1928434,),
    )

    p_nt = place_modality_hits(
        [nt_hit], modality="nt", taxdump=taxdump, mode=RunMode.WILDLIFE, config=cfg
    )
    assert p_nt is not None
    assert p_nt.top_accession == "PV683364.1"
    assert p_nt.top_title == "Betacoronavirus sp. isolate ARRED001_51-16-57"

    p_nr = place_modality_hits(
        [nr_hit],
        modality="nr",
        taxdump=taxdump,
        mode=RunMode.WILDLIFE,
        config=cfg,
        orf_collapse_mode=True,
    )
    assert p_nr is not None
    assert p_nr.top_accession == "XUM38453.1"
    assert p_nr.top_title == "ORF1a polyprotein [Betacoronavirus sp.]"

    # Cross-modality "multi" reconciliation preserves top_accession/top_title
    p_bac = place_modality_hits(
        [_make_merged_hit(modality="nr", sseqid="WP_562", stitle="E. coli protein", taxids=(562,))],
        modality="nr",
        taxdump=taxdump,
        mode=RunMode.WILDLIFE,
        config=cfg,
        orf_collapse_mode=False,
    )
    assert p_bac is not None
    reconciled, _, _, _ = _reconcile_modalities(p_nt, p_bac, contig_cdd_rows=[], taxdump=taxdump)
    assert isinstance(reconciled, ModalityPlacement)
    assert reconciled.modality == "multi"
    assert reconciled.top_accession == "PV683364.1"
    assert reconciled.top_title == "Betacoronavirus sp. isolate ARRED001_51-16-57"

    # score_and_place_hits with conflict creates "multi" cleanly
    blast_df = pl.DataFrame(
        [
            {
                "qseqid": "c1",
                "qlen": 1000,
                "sseqid": "PV683364.1",
                "stitle": "Betacoronavirus sp.",
                "pident": 98.0,
                "length": 900,
                "qstart": 1,
                "qend": 900,
                "sstart": 1,
                "send": 900,
                "evalue": 0.0,
                "bitscore": 1200.0,
                "staxids": "1928434",
            }
        ]
    )
    diamond_df = pl.DataFrame(
        [
            {
                "qseqid": "c1_1",
                "qlen_aa": 300,
                "sseqid": "WP_562",
                "stitle": "E. coli protein",
                "pident": 98.0,
                "length": 280,
                "qstart": 1,
                "qend": 280,
                "sstart": 1,
                "send": 280,
                "evalue": 1e-100,
                "bitscore": 600.0,
                "staxids": "562",
            }
        ]
    )
    recs = score_and_place_hits(
        "S_MULTI",
        RunMode.WILDLIFE,
        InputType.RNA,
        taxdump,
        blast_df=blast_df,
        diamond_df=diamond_df,
        config=cfg,
    )
    assert len(recs) == 1
    assert recs[0].final_taxid == 1


# ---------------------------------------------------------------------------
# Item 5: Wildlife Depth Thresholds & sex_check.tsv Unquoted Empty Cells
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("nonrrna", "expected_flags", "expected_certify"),
    [
        (260_112, [], True),
        (250_000, [], True),
        (249_999, ["LOW_NONRRNA_DEPTH_ADVISORY"], True),
        (100_000, ["LOW_NONRRNA_DEPTH_ADVISORY"], True),
        (99_999, ["INSUFFICIENT_NONRRNA_DEPTH"], False),
    ],
)
def test_wildlife_nonrrna_depth_boundaries(
    tmp_path: Path, nonrrna: int, expected_flags: list[str], expected_certify: bool
) -> None:
    stats = tmp_path / f"rrna_{nonrrna}.json"
    stats.write_text(
        json.dumps(
            {
                "post_complexity_pairs": nonrrna + 15_933,
                "rrna_pairs": 15_933,
                "nonrrna_pairs": nonrrna,
                "rrna_total_pct": 5.77,
            }
        ),
        encoding="utf-8",
    )
    qc = evaluate_read_retention("S_WILD", RunMode.WILDLIFE, InputType.RNA, rrna_stats=stats)
    assert qc.qc_flags == expected_flags
    assert qc.can_certify_negative is expected_certify


def test_clinical_nonrrna_depth_threshold_unchanged(tmp_path: Path) -> None:
    stats = tmp_path / "rrna_clin.json"
    stats.write_text(
        json.dumps(
            {"post_complexity_pairs": 1_010_000, "rrna_pairs": 10_001, "nonrrna_pairs": 999_999}
        ),
        encoding="utf-8",
    )
    qc = evaluate_read_retention("S_CLIN", RunMode.CLINICAL, InputType.RNA, rrna_stats=stats)
    assert "INSUFFICIENT_NONRRNA_DEPTH" in qc.qc_flags
    assert qc.can_certify_negative is False


def test_sex_check_unsupported_writes_unquoted_empty_cells(tmp_path: Path) -> None:
    pileup = tmp_path / "host_pileup.tsv"
    pileup.write_text(
        "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev\n"
        "NW_001\t10.0\t1000\t0.5\t80.0\t800\t50\t50\t0.5\t10\t1.0\n",
        encoding="utf-8",
    )
    host_spec = HostSpec(
        host_taxid=9402,
        assembly="ASM32557v1",
        accession="GCF_000325575.1",
        fcs_screened=True,
        hostile_masked_bowtie2_prefix="/tmp/Pteropus_alecto_masked",
        expected_host_class="Mammalia",
        sex_system=None,
        chrX=None,
        chrY=None,
        sex_check_supported=False,
    )
    sex_df, meta = evaluate_sex_check("Bat_RNA_BC01E03", InputType.RNA, host_spec, pileup)
    assert meta["genetic_sex_call"] == "SEX_CHECK_UNSUPPORTED"
    out_tsv = tmp_path / "sex_check.tsv"
    sex_df.write_csv(out_tsv, separator="\t")
    tsv_text = out_tsv.read_text(encoding="utf-8")
    assert '""' not in tsv_text
    lines = tsv_text.splitlines()
    assert len(lines) == 2
    assert lines[1].startswith("Bat_RNA_BC01E03\t9402\t\trna\t\t\t0\t0\t100\t")
