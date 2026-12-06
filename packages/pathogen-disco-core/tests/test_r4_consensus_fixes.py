"""Round 4 TDD regression suite for consensus, LCA, TaxDump, schemas, manifests, and Nextflow wrappers."""

from __future__ import annotations

from pathlib import Path

from tests.e2e.conftest import (
    write_abundance_tsv,
    write_blastn_tsv,
    write_cdd_tsv,
    write_diamond_tsv,
    write_orf_map,
    write_per_base_coverage_tsv,
    write_rdna_tags_tsv,
    write_taxdump,
)

from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.consensus.lca import (
    MergedHit,
    check_pre_quarantine,
    place_modality_hits,
)
from pathogen_disco.consensus.taxdump import load_taxdump
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import read_contaminant_blocklist
from pathogen_disco.schemas.manifest import (
    default_tier1_watchlist_entries,
    load_manifest,
)
from pathogen_disco.schemas.reports import (
    ConfidenceTier,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    compute_call_tier,
)

REPO_ROOT = Path(__file__).resolve().parents[3]


def _write_r4_taxdump(base_dir: Path) -> Path:
    """Build a self-contained TaxDump covering all R4 consensus test lineages."""
    nodes = [
        (1, 1, "no rank"),
        (131567, 1, "cellular root"),
        (10239, 1, "acellular root"),
        (28384, 1, "no rank"),
        (32630, 28384, "no rank"),
        (12908, 1, "no rank"),
        # Viral realms / families / genera / species
        (2559587, 10239, "realm"),  # Riboviria
        (2731341, 10239, "realm"),  # Duplodnaviria
        (2731619, 2731341, "class"),  # Caudoviricetes
        (2832643, 2731619, "species"),  # Caudoviricetes sp.
        (2303580, 2731619, "species"),  # unclassified Oshimavirus
        (2731342, 10239, "realm"),  # Monodnaviria
        (2732419, 2731342, "order"),  # Tubulavirales
        (10860, 2732419, "family"),  # Inoviridae
        (2219103, 10860, "species"),  # Inoviridae sp.
        (12429, 10239, "no rank"),  # unclassified viruses
        (12333, 10239, "no rank"),  # unclassified bacterial viruses
        (10847, 10239, "species"),  # PhiX174
        # Pneumoviridae / RSV-A
        (11244, 2559587, "family"),  # Pneumoviridae
        (1868215, 11244, "genus"),  # Orthopneumovirus
        (3049954, 1868215, "species"),  # Orthopneumovirus hominis (RSV-A)
        # Herpesviridae / HCMV / HHV-7
        (10292, 2731341, "family"),  # Orthoherpesviridae
        (10358, 10292, "genus"),  # Cytomegalovirus
        (3050295, 10358, "species"),  # Cytomegalovirus humanbeta5 (HCMV)
        (10359, 3050295, "strain"),  # HHV-5 strain
        (3050298, 10292, "species"),  # Roseolovirus humanbeta7 (HHV-7)
        # Orthomyxoviridae / Flu C
        (11308, 2559587, "family"),  # Orthomyxoviridae
        (197913, 11308, "genus"),  # Gammainfluenzavirus
        (2955935, 197913, "species"),  # Gammainfluenzavirus influenzae
        (11552, 2955935, "strain"),  # Influenza C virus
        (2025146, 2955935, "strain"),
        # Phenuiviridae (Coguvirus vs Phlebovirus)
        (1980418, 2559587, "family"),  # Phenuiviridae
        (11584, 1980418, "genus"),  # Phlebovirus
        (11585, 11584, "species"),  # Rift Valley fever phlebovirus
        (2733256, 1980418, "genus"),  # Bandavirus
        (11589, 1980418, "genus"),  # Uukuvirus
        (2733257, 1980418, "genus"),  # Coguvirus
        (2034157, 2733257, "species"),  # Watermelon crinkle leaf-associated virus 2
        # Coronaviridae
        (11118, 2559587, "family"),
        (694002, 11118, "genus"),
        (3418604, 694002, "species"),
        (2697049, 3418604, "isolate"),
        # Bacteria
        (2, 131567, "domain"),
        (1224, 2, "phylum"),  # Pseudomonadota
        (543, 1224, "family"),  # Enterobacteriaceae
        (613, 543, "genus"),  # Serratia
        (615, 613, "species"),  # Serratia marcescens
        (544, 543, "genus"),  # Citrobacter
        (546, 544, "species"),  # Citrobacter freundii
        (286, 1224, "genus"),  # Pseudomonas
        (287, 286, "species"),  # Pseudomonas aeruginosa
        (561, 543, "genus"),  # Escherichia
        (562, 561, "species"),  # Escherichia coli
        (632, 543, "species"),  # Yersinia pestis
        (201174, 2, "phylum"),  # Actinomycetota
        (1773, 201174, "species"),  # Mycobacterium tuberculosis
        (1239, 2, "phylum"),  # Bacillota
        (1386, 1239, "genus"),  # Bacillus
        (1408, 1386, "species"),  # Bacillus intestinalis
        (1392, 1386, "species"),  # Bacillus anthracis
        (1639, 1239, "species"),  # Listeria monocytogenes
        (487, 1224, "species"),  # Neisseria meningitidis
        # Eukaryota: Host, Fungi, Parasites
        (2759, 131567, "domain"),
        (33208, 2759, "kingdom"),  # Metazoa
        (9606, 33208, "species"),  # Homo sapiens
        (4751, 2759, "kingdom"),  # Fungi
        (4932, 4751, "species"),  # Saccharomyces cerevisiae
        (5207, 4751, "species"),  # Cryptococcus neoformans
        (199306, 4751, "species"),  # Coccidioides posadasii
        # Parasite clades
        (5794, 2759, "phylum"),  # Apicomplexa
        (5820, 5794, "genus"),  # Plasmodium
        (5833, 5820, "species"),  # Plasmodium falciparum
        (5752, 2759, "phylum"),  # Percolozoa
        (5761, 5752, "genus"),  # Naegleria
        (5763, 5761, "species"),  # Naegleria fowleri
        (5762, 5761, "species"),  # Naegleria gruberi
        (33682, 2759, "phylum"),  # Euglenozoa
        (5653, 33682, "class"),  # Kinetoplastea
        (75057, 5653, "genus"),  # Bodo
        (75058, 75057, "species"),  # Bodo saltans
        (554915, 2759, "phylum"),  # Amoebozoa
        (218658, 554915, "genus"),  # Vexillifera
        (218659, 218658, "species"),  # Vexillifera sp.
        (6157, 33208, "phylum"),  # Platyhelminthes
        (6181, 6157, "genus"),  # Schistosoma
        (6183, 6181, "species"),  # Schistosoma mansoni
        (100600, 6157, "genus"),  # Trichobilharzia
        (100601, 100600, "species"),  # Trichobilharzia regenti
        (6231, 33208, "phylum"),  # Nematoda
        (51030, 6231, "genus"),  # Necator
        (51031, 51030, "species"),  # Necator americanus
        (6292, 6231, "genus"),  # Wuchereria
        (6293, 6292, "species"),  # Wuchereria bancrofti
    ]
    names = [
        (1, "root", "scientific name"),
        (131567, "cellular organisms", "scientific name"),
        (10239, "Viruses", "scientific name"),
        (28384, "other sequences", "scientific name"),
        (32630, "synthetic construct", "scientific name"),
        (12908, "unclassified sequences", "scientific name"),
        (2559587, "Riboviria", "scientific name"),
        (2731341, "Duplodnaviria", "scientific name"),
        (2731619, "Caudoviricetes", "scientific name"),
        (2832643, "Caudoviricetes sp.", "scientific name"),
        (2303580, "unclassified Oshimavirus", "scientific name"),
        (2731342, "Monodnaviria", "scientific name"),
        (2732419, "Tubulavirales", "scientific name"),
        (10860, "Inoviridae", "scientific name"),
        (2219103, "Inoviridae sp.", "scientific name"),
        (12429, "unclassified viruses", "scientific name"),
        (12333, "unclassified bacterial viruses", "scientific name"),
        (10847, "Escherichia virus phiX174", "scientific name"),
        (11244, "Pneumoviridae", "scientific name"),
        (1868215, "Orthopneumovirus", "scientific name"),
        (3049954, "Orthopneumovirus hominis", "scientific name"),
        (10292, "Orthoherpesviridae", "scientific name"),
        (10358, "Cytomegalovirus", "scientific name"),
        (3050295, "Cytomegalovirus humanbeta5", "scientific name"),
        (10359, "Human betaherpesvirus 5", "scientific name"),
        (3050298, "Roseolovirus humanbeta7", "scientific name"),
        (11308, "Orthomyxoviridae", "scientific name"),
        (197913, "Gammainfluenzavirus", "scientific name"),
        (2955935, "Gammainfluenzavirus influenzae", "scientific name"),
        (11552, "Influenza C virus", "scientific name"),
        (2025146, "Influenza C virus C/Ann Arbor/1/50", "scientific name"),
        (1980418, "Phenuiviridae", "scientific name"),
        (11584, "Phlebovirus", "scientific name"),
        (11585, "Rift Valley fever phlebovirus", "scientific name"),
        (2733256, "Bandavirus", "scientific name"),
        (11589, "Uukuvirus", "scientific name"),
        (2733257, "Coguvirus", "scientific name"),
        (2034157, "Watermelon crinkle leaf-associated virus 2", "scientific name"),
        (11118, "Coronaviridae", "scientific name"),
        (694002, "Betacoronavirus", "scientific name"),
        (3418604, "Betacoronavirus pandemicum", "scientific name"),
        (2697049, "Severe acute respiratory syndrome coronavirus 2", "scientific name"),
        (2, "Bacteria", "scientific name"),
        (1224, "Pseudomonadota", "scientific name"),
        (543, "Enterobacteriaceae", "scientific name"),
        (613, "Serratia", "scientific name"),
        (615, "Serratia marcescens", "scientific name"),
        (544, "Citrobacter", "scientific name"),
        (546, "Citrobacter freundii", "scientific name"),
        (286, "Pseudomonas", "scientific name"),
        (287, "Pseudomonas aeruginosa", "scientific name"),
        (561, "Escherichia", "scientific name"),
        (562, "Escherichia coli", "scientific name"),
        (632, "Yersinia pestis", "scientific name"),
        (201174, "Actinomycetota", "scientific name"),
        (1773, "Mycobacterium tuberculosis", "scientific name"),
        (1239, "Bacillota", "scientific name"),
        (1386, "Bacillus", "scientific name"),
        (1408, "Bacillus intestinalis", "scientific name"),
        (1392, "Bacillus anthracis", "scientific name"),
        (1639, "Listeria monocytogenes", "scientific name"),
        (487, "Neisseria meningitidis", "scientific name"),
        (2759, "Eukaryota", "scientific name"),
        (33208, "Metazoa", "scientific name"),
        (9606, "Homo sapiens", "scientific name"),
        (4751, "Fungi", "scientific name"),
        (4932, "Saccharomyces cerevisiae", "scientific name"),
        (5207, "Cryptococcus neoformans", "scientific name"),
        (199306, "Coccidioides posadasii", "scientific name"),
        (5794, "Apicomplexa", "scientific name"),
        (5820, "Plasmodium", "scientific name"),
        (5833, "Plasmodium falciparum", "scientific name"),
        (5752, "Percolozoa", "scientific name"),
        (5761, "Naegleria", "scientific name"),
        (5763, "Naegleria fowleri", "scientific name"),
        (5762, "Naegleria gruberi", "scientific name"),
        (33682, "Euglenozoa", "scientific name"),
        (5653, "Kinetoplastea", "scientific name"),
        (75057, "Bodo", "scientific name"),
        (75058, "Bodo saltans", "scientific name"),
        (554915, "Amoebozoa", "scientific name"),
        (218658, "Vexillifera", "scientific name"),
        (218659, "Vexillifera sp.", "scientific name"),
        (6157, "Platyhelminthes", "scientific name"),
        (6181, "Schistosoma", "scientific name"),
        (6183, "Schistosoma mansoni", "scientific name"),
        (100600, "Trichobilharzia", "scientific name"),
        (100601, "Trichobilharzia regenti", "scientific name"),
        (6231, "Nematoda", "scientific name"),
        (51030, "Necator", "scientific name"),
        (51031, "Necator americanus", "scientific name"),
        (6292, "Wuchereria", "scientific name"),
        (6293, "Wuchereria bancrofti", "scientific name"),
    ]
    return write_taxdump(base_dir, nodes=nodes, names=names)


def _make_hit(
    *,
    modality: str,
    sseqid: str,
    stitle: str,
    bitscore: float,
    taxids: tuple[int, ...],
    pident: float = 99.0,
    qlen_raw: int = 1000,
    aln_len: int = 1000,
    qcov_nr: float | None = None,
) -> MergedHit:
    qcov = qcov_nr if qcov_nr is not None else min(1.0, aln_len / max(1, qlen_raw))
    return MergedHit(
        qseqid="q1",
        contig_id="c1",
        modality=modality,
        qlen_raw=qlen_raw,
        qlen_nt=qlen_raw if modality == "nt" else 3 * qlen_raw,
        sseqid=sseqid,
        stitle=stitle,
        pident=pident,
        aln_len=aln_len,
        qstart=1,
        qend=aln_len,
        sstart=1,
        send=aln_len,
        evalue=1e-30,
        S_nr=bitscore,
        qcov_nr=qcov,
        canonical_staxids=";".join(str(t) for t in sorted(taxids)),
        parsed_taxids=tuple(sorted(taxids)),
        w_hygiene=1.0,
        W_hit=bitscore,
        intervals=((1, aln_len, bitscore),),
    )


def test_p0_1_blocklist_pipe_normalized_and_builtin_fallback(tmp_path: Path) -> None:
    """conf/contaminant_blocklist.tsv parses cleanly (no # comments) and pipe-normalized + built-in fallback block contaminants."""
    blk_path = REPO_ROOT / "conf" / "contaminant_blocklist.tsv"
    assert blk_path.is_file(), "Missing conf/contaminant_blocklist.tsv"
    raw_lines = [ln for ln in blk_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert not any(ln.lstrip().startswith("#") for ln in raw_lines)
    blk_df = read_contaminant_blocklist(blk_path)
    accs = set(blk_df["accession"].to_list())
    assert {"OD957322.1", "OD957740.1", "MBX4378110.1", "ETN79591.1", "VDP97579.1"}.issubset(accs)

    td = _write_r4_taxdump(tmp_path / "td")
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig(mode=RunMode.CLINICAL, input_type=InputType.DNA)

    # place_modality_hits normalizes gi|...|emb|OD957740.1| against OD957740.1
    pipe_hit = _make_hit(
        modality="nt",
        sseqid="gi|2031940710|emb|OD957740.1|",
        stitle="Naegleria fowleri genome assembly",
        bitscore=905.0,
        taxids=(5763,),
        qlen_raw=520,
        aln_len=520,
    )
    assert (
        place_modality_hits(
            [pipe_hit],
            modality="nt",
            taxdump=taxdump,
            mode=RunMode.CLINICAL,
            config=cfg,
            blocked_accessions=frozenset({"OD957740.1"}),
        )
        is None
    )

    # run_consensus WITHOUT explicit --contaminant-blocklist uses built-in fallback for all 5 accessions
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "c_gaatg",
                520,
                "gi|2031940710|emb|OD957740.1|",
                "Naegleria fowleri scaffold",
                98.8,
                520,
                1,
                520,
                1,
                520,
                0.0,
                905.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_dyz2",
                627,
                "gi|2031938016|emb|OD957322.1|",
                "Naegleria fowleri scaffold",
                97.5,
                620,
                1,
                620,
                1,
                620,
                0.0,
                1010.0,
                "5763",
                "Eukaryota",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_mtb_1",
                111,
                "MBX4378110.1",
                "hypothetical protein [Mycobacterium tuberculosis]",
                95.2,
                63,
                1,
                63,
                1,
                63,
                1e-28,
                129.0,
                "1773",
            ],
            [
                "c_nec_1",
                110,
                "ETN79591.1",
                "protein rep [Necator americanus]",
                82.5,
                105,
                1,
                105,
                1,
                105,
                1e-40,
                174.0,
                "51031",
            ],
            [
                "c_tri_1",
                57,
                "VDP97579.1",
                "unnamed protein [Trichobilharzia regenti]",
                56.1,
                41,
                1,
                41,
                1,
                41,
                1e-6,
                51.2,
                "100601",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_mtb_1",
                "prodigal_id": "1",
                "parent_contig": "c_mtb",
                "orf_number": 1,
                "start": 1,
                "end": 333,
                "strand": "+",
                "nt_length": 333,
                "aa_length_est": 111,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_nec_1",
                "prodigal_id": "1",
                "parent_contig": "c_nec",
                "orf_number": 1,
                "start": 1,
                "end": 330,
                "strand": "+",
                "nt_length": 330,
                "aa_length_est": 110,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_tri_1",
                "prodigal_id": "1",
                "parent_contig": "c_tri",
                "orf_number": 1,
                "start": 1,
                "end": 171,
                "strand": "+",
                "nt_length": 171,
                "aa_length_est": 57,
                "retained_for_diamond": True,
            },
        ],
    )
    recs, calls, _ = run_consensus(
        sample_id="S_BLK",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
    )
    by_cid = {r.contig_id: r for r in recs}
    for cid in ("c_gaatg", "c_dyz2", "c_mtb", "c_nec", "c_tri"):
        assert by_cid[cid].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
        assert by_cid[cid].is_tier1_alert is False
    assert all(c.reported_as_pathogen is False for c in calls)


def test_p0_1_algo_tandem_repeat_and_nt_only_parasite_gate(tmp_path: Path) -> None:
    """Algorithmic repeat filter quarantines (GAATG)n & DYZ2 without blocklist; contig_nt_only caps 0-ORF <2kb parasite."""
    td = _write_r4_taxdump(tmp_path / "td")
    contigs_fa = tmp_path / "contigs.fa"
    # Realistic noisy (GAATG)n 520bp satellite & DYZ2-like low-entropy repeat
    gaatg_seq = ("GAATG" * 80) + ("AATGG" * 24)
    dyz2_seq = ("ATTCCATTCCATTCGATTCCATTCG" * 25)[:627]
    # Unmasked non-repeat short (<2kb) Naegleria contig (high entropy, 0 ORFs)
    import random

    rng = random.Random(42)
    nonrep_seq = "".join(rng.choices("ACGT", k=500))
    # 3000bp high-entropy P. falciparum contig (must stay CONFIRMED_PATHOGEN)
    pf_seq = "".join(rng.choices("ACGT", k=3000))
    # Dummy repetitive sequence WITH NR hit (like test_m3a) must NOT be quarantined
    dummy_nr_seq = "ATGC" * 300

    contigs_fa.write_text(
        f">c_gaatg\n{gaatg_seq}\n"
        f">c_dyz2\n{dyz2_seq}\n"
        f">c_naeg_short\n{nonrep_seq}\n"
        f">c_pf_long\n{pf_seq}\n"
        f">c_dummy_nr\n{dummy_nr_seq}\n",
        encoding="utf-8",
    )

    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "c_gaatg",
                len(gaatg_seq),
                "NEW_UNBLOCKED_1.1",
                "Naegleria fowleri unscreened scaffold",
                99.0,
                len(gaatg_seq),
                1,
                len(gaatg_seq),
                1,
                len(gaatg_seq),
                0.0,
                920.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_dyz2",
                len(dyz2_seq),
                "NEW_UNBLOCKED_2.1",
                "Naegleria fowleri unscreened scaffold",
                98.0,
                len(dyz2_seq),
                1,
                len(dyz2_seq),
                1,
                len(dyz2_seq),
                0.0,
                1050.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_naeg_short",
                len(nonrep_seq),
                "NEW_UNBLOCKED_3.1",
                "Naegleria fowleri scaffold",
                99.0,
                len(nonrep_seq),
                1,
                len(nonrep_seq),
                1,
                len(nonrep_seq),
                0.0,
                950.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_pf_long",
                len(pf_seq),
                "NC_PF_1.1",
                "Plasmodium falciparum chromosome 1",
                99.5,
                len(pf_seq),
                1,
                len(pf_seq),
                1,
                len(pf_seq),
                0.0,
                5500.0,
                "5833",
                "Eukaryota",
            ],
            [
                "c_dummy_nr",
                len(dummy_nr_seq),
                "NC_JEV",
                "Serratia marcescens chromosome",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2100.0,
                "615",
                "Bacteria",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_dummy_nr_1",
                400,
                "WP_SER",
                "polymerase [Serratia marcescens]",
                99.0,
                390,
                1,
                390,
                1,
                390,
                0.0,
                750.0,
                "615",
            ]
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_dummy_nr_1",
                "prodigal_id": "1",
                "parent_contig": "c_dummy_nr",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": True,
            }
        ],
    )

    recs, calls, _ = run_consensus(
        sample_id="S_REP",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        contigs_path=contigs_fa,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["c_gaatg"].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert by_cid["c_gaatg"].is_tier1_alert is False
    assert by_cid["c_dyz2"].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
    assert by_cid["c_dyz2"].is_tier1_alert is False

    # Short non-repeat 0-ORF contig_nt_only parasite is capped and NOT Tier-1 alert
    assert by_cid["c_naeg_short"].quarantine_status == QuarantineStatus.CLEAN
    assert by_cid["c_naeg_short"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert by_cid["c_naeg_short"].is_tier1_alert is False
    assert "UNCORROBORATED_NT_ONLY_PARASITE_CAP" in by_cid["c_naeg_short"].decision_trace

    # 3200bp P. falciparum remains CONFIRMED_PATHOGEN
    pf_call = next(c for c in calls if c.taxid == 5833)
    assert pf_call.call_tier == "CONFIRMED_PATHOGEN"
    assert pf_call.is_tier1_alert is True

    # Dummy repeat WITH NR protein hit stays CLEAN
    assert by_cid["c_dummy_nr"].quarantine_status == QuarantineStatus.CLEAN
    assert by_cid["c_dummy_nr"].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE


def test_p0_3_and_p0_5_no_single_daughter_false_splits_and_rdna_inheritance(tmp_path: Path) -> None:
    """Secondary NR hit inside bacterial contig does NOT create 1-daughter split; real 2-daughter & Host+Virus split and inherit rdna_tags."""
    td = _write_r4_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            # 1. Bacterial contig with full-length Serratia NT & secondary embedded non-bacterial NR hit -> NO split!
            [
                "c_bact",
                5000,
                "CP_SER",
                "Serratia marcescens chromosome",
                99.5,
                4900,
                1,
                4900,
                1,
                4900,
                0.0,
                8800.0,
                "615",
                "Bacteria",
            ],
            # 2. Genuine 2-daughter chimera: Bacteria (1..1000) + Virus (1050..2050)
            [
                "c_chim2",
                2050,
                "CP_ECOLI",
                "Escherichia coli 16S ribosomal RNA",
                99.0,
                1000,
                1,
                1000,
                1,
                1000,
                0.0,
                1800.0,
                "562",
                "Bacteria",
            ],
            [
                "c_chim2",
                2050,
                "NC_FLU",
                "Influenza C virus segment",
                99.0,
                1000,
                1050,
                2050,
                1,
                1000,
                0.0,
                1800.0,
                "2955935",
                "Viruses",
            ],
            # 3. Genuine Host+Virus chimera -> still emits 1 viral daughter!
            [
                "c_hv",
                1600,
                "NC_HUM",
                "Homo sapiens chromosome 1",
                99.5,
                750,
                1,
                750,
                1,
                750,
                0.0,
                1300.0,
                "9606",
                "Eukaryota",
            ],
            [
                "c_hv",
                1600,
                "NC_FLU_HV",
                "Influenza C virus segment",
                99.0,
                850,
                751,
                1600,
                1,
                850,
                0.0,
                1450.0,
                "2955935",
                "Viruses",
            ],
            # 4. Large coding fungal chromosome (7487 bp) with small rDNA edge (25.8% < 40%) stays uncapped!
            [
                "c_crypt_chr",
                7487,
                "CP_CRYPT",
                "Cryptococcus neoformans chromosome 1",
                99.5,
                7400,
                1,
                7400,
                1,
                7400,
                0.0,
                13000.0,
                "5207",
                "Fungi",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            # ORF on c_bact has strong Serratia hit (bs=800) AND weak secondary fungal hit (bs=110 < 0.90*800)
            [
                "c_bact_1",
                300,
                "WP_SER_1",
                "membrane protein [Serratia marcescens]",
                99.0,
                290,
                1,
                290,
                1,
                290,
                0.0,
                800.0,
                "615",
            ],
            [
                "c_bact_1",
                300,
                "XP_FUN_SEC",
                "uncharacterized protein [Saccharomyces cerevisiae]",
                62.0,
                120,
                1,
                120,
                1,
                120,
                1e-20,
                110.0,
                "4932",
            ],
            # Another ORF on c_bact with fungal hit on overlapping region of bacterial NT
            [
                "c_bact_2",
                120,
                "XP_FUN_2",
                "uncharacterized protein [Saccharomyces cerevisiae]",
                65.0,
                110,
                1,
                110,
                1,
                110,
                1e-22,
                115.0,
                "4932",
            ],
            # Coding ORFs on c_crypt_chr
            [
                "c_crypt_chr_1",
                300,
                "XP_CR1",
                "hypothetical protein [Cryptococcus neoformans]",
                98.0,
                290,
                1,
                290,
                1,
                290,
                0.0,
                500.0,
                "5207",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_bact_1",
                "prodigal_id": "1",
                "parent_contig": "c_bact",
                "orf_number": 1,
                "start": 100,
                "end": 999,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_bact_2",
                "prodigal_id": "2",
                "parent_contig": "c_bact",
                "orf_number": 2,
                "start": 1200,
                "end": 1559,
                "strand": "+",
                "nt_length": 360,
                "aa_length_est": 120,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_crypt_chr_1",
                "prodigal_id": "1",
                "parent_contig": "c_crypt_chr",
                "orf_number": 1,
                "start": 3000,
                "end": 3899,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
        ],
    )
    rdna = write_rdna_tags_tsv(
        tmp_path / "rdna.tsv",
        [
            # c_chim2 has 900bp 16S rRNA (only 43.9% of parent, 90% of bacterial daughter 1..1000!)
            {
                "contig_id": "c_chim2",
                "marker_type": "16S_rRNA",
                "aligned_bp": 900,
                "contig_cov_frac": 0.439,
                "pident": 95.0,
            },
            # c_crypt_chr has 1934bp rRNA (< 40% of 7487bp chromosome -> 0.258)
            {
                "contig_id": "c_crypt_chr",
                "marker_type": "16S_rRNA",
                "aligned_bp": 1815,
                "contig_cov_frac": 0.2424,
                "pident": 95.0,
            },
            {
                "contig_id": "c_crypt_chr",
                "marker_type": "5S_rRNA",
                "aligned_bp": 119,
                "contig_cov_frac": 0.0159,
                "pident": 95.0,
            },
        ],
    )
    cov = write_per_base_coverage_tsv(
        tmp_path / "cov.tsv",
        [
            {"contig_id": "c_hv", "start": 1, "end": 750, "median_depth": 100.0, "spanning_pairs": 0},
            {"contig_id": "c_hv", "start": 751, "end": 1600, "median_depth": 5.0, "spanning_pairs": 0},
        ],
    )

    recs, _calls, _ = run_consensus(
        sample_id="S_CHIM",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        rdna_tags_path=rdna,
        per_base_coverage_path=cov,
    )
    by_cid = {r.contig_id: r for r in recs}

    # c_bact must NOT split
    assert by_cid["c_bact"].is_chimeric_suspect is False
    assert by_cid["c_bact"].quarantine_status == QuarantineStatus.CLEAN
    assert not [r for r in recs if r.split_parent_contig_id == "c_bact"]

    # c_chim2 emits 2 daughters; bacterial daughter inherits rRNA marker & caps to genus 561
    chim2_daughters = [r for r in recs if r.split_parent_contig_id == "c_chim2"]
    assert len(chim2_daughters) == 2
    bact_d = next(r for r in chim2_daughters if r.final_kingdom_group == KingdomGroup.BACTERIA)
    assert bact_d.is_rrna_or_its_locus is True
    assert bact_d.evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert bact_d.final_taxid == 561
    vir_d = next(r for r in chim2_daughters if r.final_kingdom_group == KingdomGroup.VIRUSES)
    assert vir_d.is_rrna_or_its_locus is False
    assert vir_d.final_taxid == 2955935

    # Host+Virus chimera still rescues its 1 viral daughter
    hv_daughters = [r for r in recs if r.split_parent_contig_id == "c_hv"]
    assert len(hv_daughters) == 1
    assert hv_daughters[0].final_taxid == 2955935

    # Large coding contig with 25.8% rRNA (< 0.40) stays uncapped!
    assert by_cid["c_crypt_chr"].is_rrna_or_its_locus is False
    assert by_cid["c_crypt_chr"].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE


def test_p0_4_spikein_regex_and_pre_quarantine_guard(tmp_path: Path) -> None:
    """ERCC-1..8 DNA repair genes and weak secondary microarray spike-in hits stay CLEAN; real PhiX174/ERCC-00002 quarantine."""
    td = _write_r4_taxdump(tmp_path / "td")
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig()

    # 1. Eukaryotic ERCC-3/ERCC-5 DNA repair gene (Zymo_1_DNA__contig_13411 / 2674) -> CLEAN
    ercc5_hit = _make_hit(
        modality="nr",
        sseqid="XP_CRYPT_ERCC5",
        stitle="DNA excision repair protein ERCC-5 [Cryptococcus neoformans]",
        bitscore=561.0,
        taxids=(5207,),
        pident=99.0,
        qlen_raw=600,
        aln_len=580,
    )
    assert check_pre_quarantine([ercc5_hit], taxdump=taxdump, config=cfg, has_univec_hit=False) == (
        None,
        None,
        None,
    )

    # 2. Yeast chr V (bs=5958) with secondary pNIAysic-4 microarray spike-in (bs=713, qcov=0.12) -> CLEAN
    yeast_hit = _make_hit(
        modality="nt",
        sseqid="NC_YEAST_5",
        stitle="Saccharomyces cerevisiae chromosome V",
        bitscore=5958.0,
        taxids=(4932,),
        pident=99.8,
        qlen_raw=3271,
        aln_len=3271,
    )
    pn_hit = _make_hit(
        modality="nt",
        sseqid="DQ023290.1",
        stitle="Microarray spike-in control plasmid pNIAysic-4",
        bitscore=713.0,
        taxids=(32630,),
        pident=98.0,
        qlen_raw=3271,
        aln_len=393,
    )
    assert check_pre_quarantine(
        [yeast_hit, pn_hit], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (None, None, None)

    # 3. Bacillus intestinalis (bs=651) with natural-protecting score vs secondary EF011062.1 spike-in (bs=634) -> CLEAN
    bac_hit = _make_hit(
        modality="nt",
        sseqid="CP_BAC",
        stitle="Bacillus intestinalis chromosome",
        bitscore=651.0,
        taxids=(1408,),
        pident=99.0,
        qlen_raw=358,
        aln_len=355,
    )
    ef_hit = _make_hit(
        modality="nt",
        sseqid="EF011062.1",
        stitle="Synthetic construct spike-in microarray control",
        bitscore=634.0,
        taxids=(32630,),
        pident=97.0,
        qlen_raw=358,
        aln_len=350,
    )
    assert check_pre_quarantine(
        [bac_hit, ef_hit], taxdump=taxdump, config=cfg, has_univec_hit=False
    ) == (None, None, None)

    # 4. Real ERCC-00002 & PhiX174 (top band, qcov>=0.50, pident>=95) -> spikein quarantine
    ercc2_hit = _make_hit(
        modality="nt",
        sseqid="ERCC-00002",
        stitle="ERCC RNA spike-in control ERCC-00002",
        bitscore=1000.0,
        taxids=(32630,),
        pident=99.5,
        qlen_raw=500,
        aln_len=500,
    )
    assert check_pre_quarantine([ercc2_hit], taxdump=taxdump, config=cfg, has_univec_hit=False)[0] == "spikein"

    phix_hit = _make_hit(
        modality="nt",
        sseqid="NC_001422.1",
        stitle="Enterobacteria phage phiX174",
        bitscore=995.0,
        taxids=(10847,),
        pident=100.0,
        qlen_raw=538,
        aln_len=538,
    )
    assert check_pre_quarantine([phix_hit], taxdump=taxdump, config=cfg, has_univec_hit=False) == (
        "spikein",
        10847,
        "Escherichia virus phiX174",
    )


def test_p0_5_mode_aware_euk_parasite_shadow_orf_rrna_and_nr_only_gate(tmp_path: Path) -> None:
    """Mode-aware clinical parasite allowlist, shadow-ORF rRNA fallback, and contig_nr_only quality/competitor gate."""
    td = _write_r4_taxdump(tmp_path / "td")

    # Direct compute_call_tier checks: clinical demotes Bodo (75058), preserves P. falciparum (5833); wildlife preserves both
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            kingdom_group=KingdomGroup.EUK_PARASITE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            taxid=75058,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        )
        == "DETECTED_ORGANISM"
    )
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            kingdom_group=KingdomGroup.EUK_PARASITE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            taxid=75058,
            mode=RunMode.WILDLIFE,
            specimen_class=SpecimenClass.NON_STERILE,
        )
        == "CONFIRMED_PATHOGEN"
    )
    assert (
        compute_call_tier(
            confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
            quarantine_status=QuarantineStatus.CLEAN,
            kingdom_group=KingdomGroup.EUK_PARASITE,
            evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
            taxid=5833,
            mode=RunMode.CLINICAL,
            specimen_class=SpecimenClass.NON_STERILE,
        )
        == "CONFIRMED_PATHOGEN"
    )

    # Full run_consensus:
    # - c_bodo_28s: 529bp Bodo saltans 28S rRNA WITH 1 weak shadow ORF (bs=91.7)
    # - c_tri_weak: 419bp Trichobilharzia contig_nr_only (bs=51.2 < 100)
    # - c_wuch_comp: 383bp Wuchereria contig_nr_only (bs=126 vs Bacillus competitor bs=91.7 >= 0.65*126)
    # - c_mtb_comp: 819bp M. tuberculosis contig_nr_only (63aa aln => cov=0.231 < 0.40, bacterial competitor + sub-floor NT)
    # - c_vex: 1200bp Vexillifera multi-mod (non-human protist)
    # - c_schisto: 2500bp S. mansoni multi-mod (clinical human parasite, NOT Tier-1)
    # - c_pf: 2500bp P. falciparum multi-mod (clinical human parasite + Tier-1)
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "c_bodo_28s",
                529,
                "FJ176704.1",
                "Bodo saltans 28S ribosomal RNA gene",
                97.14,
                529,
                1,
                529,
                1,
                529,
                0.0,
                881.0,
                "75058",
                "Eukaryota",
            ],
            [
                "c_mtb_comp",
                819,
                "CP_BAC_SUB",
                "Serratia marcescens subfloor hit",
                85.0,
                95,
                1,
                95,
                1,
                95,
                1e-12,
                76.8,
                "615",
                "Bacteria",
            ],
            [
                "c_vex",
                1200,
                "XM_VEX",
                "Vexillifera sp. mRNA",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2000.0,
                "218659",
                "Eukaryota",
            ],
            [
                "c_schisto",
                2500,
                "XM_SCH",
                "Schistosoma mansoni mRNA",
                99.0,
                2400,
                1,
                2400,
                1,
                2400,
                0.0,
                4000.0,
                "6183",
                "Eukaryota",
            ],
            [
                "c_pf",
                2500,
                "NC_PF",
                "Plasmodium falciparum mRNA",
                99.5,
                2400,
                1,
                2400,
                1,
                2400,
                0.0,
                4100.0,
                "5833",
                "Eukaryota",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_bodo_28s_1",
                176,
                "XP_BODO_SHAD",
                "hypothetical protein [Bodo saltans]",
                80.0,
                67,
                1,
                67,
                1,
                67,
                1e-15,
                91.7,
                "75058",
            ],
            [
                "c_tri_weak_1",
                57,
                "XP_TRI_ALT",
                "hypothetical protein [Trichobilharzia regenti]",
                56.1,
                41,
                1,
                41,
                1,
                41,
                1e-6,
                51.2,
                "100601",
            ],
            [
                "c_wuch_comp_1",
                126,
                "VDM09664.1",
                "unnamed protein product [Wuchereria bancrofti]",
                92.0,
                122,
                1,
                122,
                1,
                122,
                1e-33,
                126.0,
                "6293",
            ],
            [
                "c_wuch_comp_1",
                126,
                "WP_257142871.1",
                "ATP-binding protein [Bacillus anthracis]",
                65.0,
                120,
                1,
                120,
                1,
                120,
                1e-20,
                91.7,
                "1392",
            ],
            [
                "c_mtb_comp_1",
                111,
                "ALT_MTB_NR",
                "hypothetical protein [Mycobacterium tuberculosis]",
                95.2,
                63,
                1,
                63,
                1,
                63,
                1e-28,
                129.0,
                "1773",
            ],
            [
                "c_mtb_comp_1",
                111,
                "SDQ15117.1",
                "hypothetical protein [Serratia marcescens]",
                70.0,
                84,
                1,
                84,
                1,
                84,
                1e-15,
                84.3,
                "615",
            ],
            [
                "c_vex_1",
                400,
                "XP_VEX",
                "actin-like [Vexillifera sp.]",
                98.0,
                380,
                1,
                380,
                1,
                380,
                0.0,
                700.0,
                "218659",
            ],
            [
                "c_schisto_1",
                800,
                "XP_SCH",
                "tegument protein [Schistosoma mansoni]",
                98.0,
                780,
                1,
                780,
                1,
                780,
                0.0,
                1400.0,
                "6183",
            ],
            [
                "c_pf_1",
                800,
                "XP_PF",
                "MSP1 [Plasmodium falciparum]",
                99.0,
                780,
                1,
                780,
                1,
                780,
                0.0,
                1450.0,
                "5833",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_bodo_28s_1",
                "prodigal_id": "1",
                "parent_contig": "c_bodo_28s",
                "orf_number": 1,
                "start": 1,
                "end": 528,
                "strand": "+",
                "nt_length": 528,
                "aa_length_est": 176,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_tri_weak_1",
                "prodigal_id": "1",
                "parent_contig": "c_tri_weak",
                "orf_number": 1,
                "start": 1,
                "end": 171,
                "strand": "+",
                "nt_length": 171,
                "aa_length_est": 57,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_wuch_comp_1",
                "prodigal_id": "1",
                "parent_contig": "c_wuch_comp",
                "orf_number": 1,
                "start": 1,
                "end": 378,
                "strand": "+",
                "nt_length": 378,
                "aa_length_est": 126,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_mtb_comp_1",
                "prodigal_id": "1",
                "parent_contig": "c_mtb_comp",
                "orf_number": 1,
                "start": 1,
                "end": 333,
                "strand": "+",
                "nt_length": 333,
                "aa_length_est": 111,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_vex_1",
                "prodigal_id": "1",
                "parent_contig": "c_vex",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_schisto_1",
                "prodigal_id": "1",
                "parent_contig": "c_schisto",
                "orf_number": 1,
                "start": 1,
                "end": 2400,
                "strand": "+",
                "nt_length": 2400,
                "aa_length_est": 800,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_pf_1",
                "prodigal_id": "1",
                "parent_contig": "c_pf",
                "orf_number": 1,
                "start": 1,
                "end": 2400,
                "strand": "+",
                "nt_length": 2400,
                "aa_length_est": 800,
                "retained_for_diamond": True,
            },
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {"contig_id": "c_bodo_28s", "contig_len_bp": 529, "mapped_reads": 20, "rpm_total_reads": 20.0},
            {"contig_id": "c_tri_weak", "contig_len_bp": 419, "mapped_reads": 10, "rpm_total_reads": 10.0},
            {"contig_id": "c_wuch_comp", "contig_len_bp": 383, "mapped_reads": 10, "rpm_total_reads": 10.0},
            {"contig_id": "c_mtb_comp", "contig_len_bp": 819, "mapped_reads": 10, "rpm_total_reads": 10.0},
            {"contig_id": "c_vex", "contig_len_bp": 1200, "mapped_reads": 50, "rpm_total_reads": 50.0},
            {"contig_id": "c_schisto", "contig_len_bp": 2500, "mapped_reads": 100, "rpm_total_reads": 100.0},
            {"contig_id": "c_pf", "contig_len_bp": 2500, "mapped_reads": 100, "rpm_total_reads": 100.0},
        ],
    )

    clin_recs, clin_calls, _ = run_consensus(
        sample_id="S_CLIN",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        abundance_path=abund,
    )
    clin_by_cid = {r.contig_id: r for r in clin_recs}
    assert clin_by_cid["c_bodo_28s"].is_rrna_or_its_locus is True
    assert clin_by_cid["c_bodo_28s"].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert clin_by_cid["c_bodo_28s"].final_taxid == 75057

    assert clin_by_cid["c_tri_weak"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert clin_by_cid["c_wuch_comp"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert clin_by_cid["c_mtb_comp"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert clin_by_cid["c_mtb_comp"].is_tier1_alert is False

    clin_by_tid = {c.taxid: c for c in clin_calls}
    assert clin_by_tid[75057].reported_as_pathogen is False
    assert clin_by_cid["c_tri_weak"].final_taxid == 100600
    assert clin_by_tid[100600].reported_as_pathogen is False
    assert "CLINICAL_NR_ONLY_QUALITY_CAP" in clin_by_cid["c_wuch_comp"].decision_trace
    assert clin_by_cid["c_wuch_comp"].final_taxid in {6292, 6293}
    assert clin_by_tid[clin_by_cid["c_wuch_comp"].final_taxid].reported_as_pathogen is False
    assert clin_by_tid[1773].reported_as_pathogen is False
    assert clin_by_tid[1773].is_tier1_alert is False
    assert clin_by_tid[218659].call_tier == "DETECTED_ORGANISM"
    assert clin_by_tid[218659].reported_as_pathogen is False

    assert clin_by_tid[6183].call_tier == "CONFIRMED_PATHOGEN"
    assert clin_by_tid[6183].reported_as_pathogen is True
    assert clin_by_tid[6183].is_curated_pathogen is True
    assert clin_by_tid[6183].is_tier1_alert is False

    assert clin_by_tid[5833].call_tier == "CONFIRMED_PATHOGEN"
    assert clin_by_tid[5833].reported_as_pathogen is True
    assert clin_by_tid[5833].is_curated_pathogen is True
    assert clin_by_tid[5833].is_tier1_alert is True

    # Wildlife mode preserves broad EUK_PARASITE discovery
    _wild_recs, wild_calls, _ = run_consensus(
        sample_id="S_WILD",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        abundance_path=abund,
    )
    wild_by_tid = {c.taxid: c for c in wild_calls}
    assert wild_by_tid[218659].call_tier == "CONFIRMED_PATHOGEN"
    assert wild_by_tid[218659].reported_as_pathogen is True


def test_p2_17_intra_kingdom_conflict_and_viral_nr_species_consolidation(tmp_path: Path) -> None:
    """Bacteria+Bacteria mismatch gets INTRA_KINGDOM_LINEAGE_DISAGREEMENT (not CONFLICT_CROSS_KINGDOM); Flu C p_nr refines genus p_nt to 2955935."""
    td = _write_r4_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            # Bacteria NT (Citrobacter freundii) vs Bacteria NR (Pseudomonas aeruginosa) -> intra-kingdom LCA Enterobacterales/Pseudomonadota
            [
                "c_bact_dis",
                900,
                "CP_CIT",
                "Citrobacter freundii chromosome",
                99.0,
                900,
                1,
                900,
                1,
                900,
                0.0,
                1600.0,
                "546",
                "Bacteria",
            ],
            # Flu C HE gene: 96.54% (< 97.0%) -> p_nt stops at genus 197913 (strong_nt=True)
            [
                "c_fluc_9",
                934,
                "NC_FLUC_HE",
                "Influenza C virus HE gene",
                96.54,
                934,
                1,
                934,
                1,
                934,
                0.0,
                1539.0,
                "11552",
                "Viruses",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_bact_dis_1",
                300,
                "WP_PAE",
                "membrane protein [Pseudomonas aeruginosa]",
                98.0,
                290,
                1,
                290,
                1,
                290,
                0.0,
                550.0,
                "287",
            ],
            [
                "c_fluc_9_1",
                300,
                "YP_FLUC_HE",
                "HE protein [Gammainfluenzavirus influenzae]",
                95.1,
                290,
                1,
                290,
                1,
                290,
                0.0,
                523.0,
                "2025146",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_bact_dis_1",
                "prodigal_id": "1",
                "parent_contig": "c_bact_dis",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_fluc_9_1",
                "prodigal_id": "1",
                "parent_contig": "c_fluc_9",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
        ],
    )

    recs, _calls, _ = run_consensus(
        sample_id="S_P2",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
    )
    by_cid = {r.contig_id: r for r in recs}

    assert "INTRA_KINGDOM_LINEAGE_DISAGREEMENT" in by_cid["c_bact_dis"].decision_trace
    assert "CONFLICT_CROSS_KINGDOM" not in by_cid["c_bact_dis"].decision_trace

    assert by_cid["c_fluc_9"].final_taxid == 2955935
    assert "VIRAL_NR_SPECIES_CONSOLIDATED" in by_cid["c_fluc_9"].decision_trace
    assert by_cid["c_fluc_9"].confidence_tier == ConfidenceTier.HIGH_CONFIDENCE


def test_p1_8_short_cap_curated_decoupling_viral_rescue_and_phage_suppression(
    tmp_path: Path,
) -> None:
    """Short-contig cap strips at max_bp>=300; RSV-A 240bp & HCMV 34r/30b rescue with is_curated_pathogen=True, is_tier1_alert=False; phages suppressed in clinical."""
    td = _write_r4_taxdump(tmp_path / "td")
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            # RSV-A 240bp multi-mod + Pneumovirus_M2 + 21 verified reads -> PROBABLE_VIRAL_CANDIDATE
            [
                "c_rsv",
                240,
                "NC_RSV",
                "Human orthopneumovirus A M2",
                99.57,
                240,
                1,
                240,
                1,
                240,
                1e-100,
                430.0,
                "3049954",
                "Viruses",
            ],
            # Multi-contig coronavirus with one 220bp fragment and one 2500bp contig -> strip CLINICAL_SHORT_CONTIG_CAP at taxon level
            [
                "c_cov_short",
                220,
                "NC_COV1",
                "Betacoronavirus fragment",
                99.0,
                220,
                1,
                220,
                1,
                220,
                1e-80,
                380.0,
                "694002",
                "Viruses",
            ],
            [
                "c_cov_long",
                2500,
                "NC_COV2",
                "Betacoronavirus genome",
                98.5,
                2500,
                1,
                2500,
                1,
                2500,
                0.0,
                4200.0,
                "694002",
                "Viruses",
            ],
            # Clinical bacteriophages (Caudoviricetes 2832643, Inoviridae 2219103)
            [
                "c_caudo",
                1200,
                "NC_PHAGE1",
                "Caudoviricetes sp. isolate 1",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2100.0,
                "2832643",
                "Viruses",
            ],
            [
                "c_ino",
                1000,
                "NC_INO",
                "Inoviridae sp. isolate 1",
                99.0,
                1000,
                1,
                1000,
                1,
                1000,
                0.0,
                1800.0,
                "2219103",
                "Viruses",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_rsv_1",
                80,
                "YP_RSV_M2",
                "M2-1 [Orthopneumovirus hominis]",
                97.4,
                77,
                1,
                77,
                1,
                77,
                1e-35,
                150.0,
                "3049954",
            ],
            # Catch-all unclassified virus 12429 without viral CDD hallmark
            [
                "c_uncvir_1",
                200,
                "YP_UNC",
                "Circular genetic element sp.",
                70.0,
                180,
                1,
                180,
                1,
                180,
                1e-40,
                210.0,
                "12429",
            ],
            # Oshimavirus phage 2303580
            [
                "c_oshi_1",
                300,
                "YP_OSHI",
                "phage tail protein [unclassified Oshimavirus]",
                99.0,
                290,
                1,
                290,
                1,
                290,
                0.0,
                550.0,
                "2303580",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_rsv_1",
                "prodigal_id": "1",
                "parent_contig": "c_rsv",
                "orf_number": 1,
                "start": 1,
                "end": 240,
                "strand": "+",
                "nt_length": 240,
                "aa_length_est": 80,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_uncvir_1",
                "prodigal_id": "1",
                "parent_contig": "c_uncvir",
                "orf_number": 1,
                "start": 1,
                "end": 600,
                "strand": "+",
                "nt_length": 600,
                "aa_length_est": 200,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_oshi_1",
                "prodigal_id": "1",
                "parent_contig": "c_oshi",
                "orf_number": 1,
                "start": 1,
                "end": 900,
                "strand": "+",
                "nt_length": 900,
                "aa_length_est": 300,
                "retained_for_diamond": True,
            },
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [["c_rsv_1", 1, 77, "pfam06436", "pfam06436, Pneumovirus_M2, Pneumovirus M2", 1e-20, 110.0, 95.0]],
    )
    abund = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {"contig_id": "c_rsv", "contig_len_bp": 240, "mapped_reads": 12, "rpm_total_reads": 12.0},
            {"contig_id": "c_cov_short", "contig_len_bp": 220, "mapped_reads": 5, "rpm_total_reads": 5.0},
            {"contig_id": "c_cov_long", "contig_len_bp": 2500, "mapped_reads": 100, "rpm_total_reads": 100.0},
            {"contig_id": "c_caudo", "contig_len_bp": 1200, "mapped_reads": 50, "rpm_total_reads": 50.0},
            {"contig_id": "c_ino", "contig_len_bp": 1000, "mapped_reads": 50, "rpm_total_reads": 50.0},
            {"contig_id": "c_uncvir", "contig_len_bp": 600, "mapped_reads": 20, "rpm_total_reads": 20.0},
            {"contig_id": "c_oshi", "contig_len_bp": 900, "mapped_reads": 30, "rpm_total_reads": 30.0},
        ],
    )
    unasm = tmp_path / "unasm.tsv"
    unasm.write_text(
        "\n".join(
            [
                "\t".join(
                    [
                        "sample_id",
                        "taxid",
                        "scientific_name",
                        "read_pairs",
                        "distinct_kmer_positions",
                        "read_dispersion_kmer_bins",
                        "verified_by_alignment",
                        "best_hit_taxid",
                        "best_pident",
                        "rpm_total_reads",
                        "reads_sampled_for_verify",
                        "reads_aligned",
                        "reads_taxon_confirmed",
                        "verified_fraction",
                        "best_hit_evalue",
                        "is_tier1_alert",
                    ]
                ),
                # RSV-A 21 pairs / 18 bins / 19/19 confirmed
                "S_VIR\t3049954\tOrthopneumovirus hominis\t21\t900\t18\ttrue\t3049954\t100.0\t21.0\t19\t19\t19\t1.0\t1e-20\tfalse",
                # HCMV 34 pairs / 30 bins / 30/30 confirmed (ICU001_1_RNA parity)
                "S_VIR\t3050295\tCytomegalovirus humanbeta5\t34\t2355\t30\ttrue\t10359\t100.0\t1.06\t30\t30\t30\t1.0\t1e-20\tfalse",
                # HHV-7 6 pairs / 6 bins -> stays LOW_CONFIDENCE_READ_CANDIDATE
                "S_VIR\t3050298\tRoseolovirus humanbeta7\t6\t120\t6\ttrue\t3050298\t100.0\t0.2\t6\t6\t6\t1.0\t1e-20\tfalse",
                # 1-read Coccidioides / N. meningitidis FP rows -> non-sterile Tier-1 gate rejects
                "S_VIR\t199306\tCoccidioides posadasii\t81\t300\t54\ttrue\t199306\t99.0\t1.0\t3\t3\t1\t0.3333\t1e-20\ttrue",
                "S_VIR\t487\tNeisseria meningitidis\t1\t25\t2\ttrue\t487\t100.0\t0.1\t1\t1\t1\t1.0\t1e-20\ttrue",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    _recs, clin_calls, _ = run_consensus(
        sample_id="S_VIR",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        cdd_paths=[cdd],
        abundance_path=abund,
        unassembled_path=unasm,
    )
    by_tid = {c.taxid: c for c in clin_calls}

    # RSV-A rescued cleanly, curated=True, tier1=False
    rsv = by_tid[3049954]
    assert rsv.call_tier == "PROBABLE_VIRAL_CANDIDATE"
    assert rsv.reported_as_pathogen is True
    assert rsv.is_curated_pathogen is True
    assert rsv.is_tier1_alert is False

    # Multi-contig CoV strips CLINICAL_SHORT_CONTIG_CAP at taxon level
    cov = by_tid[694002]
    assert "CLINICAL_SHORT_CONTIG_CAP" not in cov.decision_trace

    # HCMV 34r/30b rescued cleanly, curated=True, tier1=False
    hcmv = by_tid[3050295]
    assert hcmv.call_tier == "PROBABLE_UNASSEMBLED"
    assert hcmv.reported_as_pathogen is True
    assert hcmv.is_curated_pathogen is True
    assert hcmv.is_tier1_alert is False

    # HHV-7 6r/6b stays LOW_CONFIDENCE_READ_CANDIDATE
    hhv7 = by_tid[3050298]
    assert hhv7.call_tier == "LOW_CONFIDENCE_READ_CANDIDATE"
    assert hhv7.reported_as_pathogen is False

    # Unassembled non-sterile Tier-1 gate suppresses 1/3 Coccidioides & 1-read N. meningitidis
    assert by_tid[199306].is_tier1_alert is False
    assert by_tid[199306].call_tier == "LOW_CONFIDENCE_READ_CANDIDATE"
    assert by_tid[487].is_tier1_alert is False
    assert by_tid[487].call_tier == "LOW_CONFIDENCE_READ_CANDIDATE"

    # Unclassified 12429 without viral CDD stays LOW_CONFIDENCE_CANDIDATE
    assert by_tid[12429].call_tier == "LOW_CONFIDENCE_CANDIDATE"
    assert by_tid[12429].reported_as_pathogen is False

    # Bacteriophages suppressed in CLINICAL mode
    for ptid in (2832643, 2219103, 2303580):
        assert by_tid[ptid].reported_as_pathogen is False
        assert by_tid[ptid].is_curated_pathogen is False

    # Wildlife mode keeps phages & divergent viruses reported
    _w_recs, wild_calls, _ = run_consensus(
        sample_id="S_WILD_V",
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        cdd_paths=[cdd],
        abundance_path=abund,
        unassembled_path=unasm,
    )
    wild_by_tid = {c.taxid: c for c in wild_calls}
    for ptid in (2832643, 2219103, 2303580):
        assert wild_by_tid[ptid].reported_as_pathogen is True


def test_p2_17b_manifest_phenuiviridae_narrowing_and_nf_wrappers() -> None:
    """Watchlist replaces Phenuiviridae (1980418) with 11584/2733256/11589 (59 entries); rdna_tag.nf fails loudly without --reject 0.10, unassembled_verify.nf passes --max-target-seqs 100, and consensus.nf falls back to conf/contaminant_blocklist.tsv."""
    entries = default_tier1_watchlist_entries()
    assert len(entries) == 59
    tids = {e.taxid for e in entries}
    assert 1980418 not in tids
    assert 11244 not in tids
    assert {11584, 2733256, 11589}.issubset(tids)

    for rel in ("db_manifest.yaml", "mini_manifest.yaml"):
        manifest, _ = load_manifest(REPO_ROOT / rel)
        assert len(manifest.tier1_watchlist.entries) == 59
        assert 1980418 not in manifest.tier1_watchlist.taxids
        assert {11584, 2733256, 11589}.issubset(manifest.tier1_watchlist.taxids)

    rdna_nf = (REPO_ROOT / "modules" / "local" / "rdna_tag.nf").read_text(encoding="utf-8")
    assert "--reject" not in rdna_nf
    assert "2>/dev/null || true" not in rdna_nf
    assert 'ordered = ("bac", "arc", "fun", "euk", "mito")' in rdna_nf
    assert "product=([^;]+)" in rdna_nf

    unasm_nf = (REPO_ROOT / "modules" / "local" / "unassembled_verify.nf").read_text(
        encoding="utf-8"
    )
    assert "--max-target-seqs 100" in unasm_nf

    cons_nf = (REPO_ROOT / "modules" / "local" / "consensus.nf").read_text(encoding="utf-8")
    assert cons_nf.count("${projectDir}/conf/contaminant_blocklist.tsv") >= 2


def test_r4_polya_viral_multikb_coding_and_localized_homopolymer_protection(
    tmp_path: Path,
) -> None:
    """Poly-A viral RNA, multi-kb coding fungal contigs, and localized homopolymers stay CLEAN; pure homopolymers/repeats quarantine."""
    import random

    td = _write_r4_taxdump(tmp_path / "td")
    rng = random.Random(12345)

    # 1. 1,225 bp SARS-CoV-2 Spike contig (1,200 bp high-complexity coding + 25-nt 3' poly-A tail)
    sc2_seq = "".join(rng.choices("ACGT", k=1200)) + ("A" * 25)
    # 2. 4,500 bp multi-kb S. cerevisiae coding contig with internal 26-bp homopolymer
    scer_seq = (
        "".join(rng.choices("ACGT", k=1500))
        + ("A" * 26)
        + "".join(rng.choices("ACGT", k=2974))
    )
    # 3. 500 bp high-complexity contig_nt_only C. neoformans contig with localized 22-bp homopolymer (< 20%)
    crypt_seq = (
        "".join(rng.choices("ACGT", k=240))
        + ("A" * 22)
        + "".join(rng.choices("ACGT", k=238))
    )
    # 4. Genuine pure-homopolymer / poly-A artifact contig
    pure_polya_seq = ("A" * 80) + ("CGTACGTACG" * 4)
    # 5. (GAATG)n & DYZ2 satellite artifact contigs
    gaatg_seq = ("GAATG" * 80) + ("AATGG" * 24)
    dyz2_seq = ("ATTCCATTCCATTCGATTCCATTCG" * 25)[:627]

    contigs_fa = tmp_path / "contigs.fa"
    contigs_fa.write_text(
        f">c_sc2\n{sc2_seq}\n"
        f">c_scer\n{scer_seq}\n"
        f">c_crypt_hp22\n{crypt_seq}\n"
        f">c_pure_polya\n{pure_polya_seq}\n"
        f">c_gaatg\n{gaatg_seq}\n"
        f">c_dyz2\n{dyz2_seq}\n",
        encoding="utf-8",
    )

    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "c_sc2",
                len(sc2_seq),
                "NC_045512.2",
                "Severe acute respiratory syndrome coronavirus 2 isolate Wuhan-Hu-1, complete genome",
                99.8,
                1200,
                1,
                1200,
                21563,
                22762,
                0.0,
                2200.0,
                "2697049",
                "Viruses",
            ],
            [
                "c_scer",
                len(scer_seq),
                "NC_001133.9",
                "Saccharomyces cerevisiae S288C chromosome I",
                99.5,
                4450,
                1,
                4450,
                1,
                4450,
                0.0,
                8200.0,
                "4932",
                "Fungi",
            ],
            [
                "c_crypt_hp22",
                len(crypt_seq),
                "NC_006670.1",
                "Cryptococcus neoformans var. grubii chromosome 1",
                99.4,
                478,
                1,
                478,
                1,
                478,
                0.0,
                880.0,
                "5207",
                "Fungi",
            ],
            [
                "c_pure_polya",
                len(pure_polya_seq),
                "NEW_POLY_1.1",
                "Naegleria fowleri unscreened polyA scaffold",
                98.0,
                120,
                1,
                120,
                1,
                120,
                1e-30,
                200.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_gaatg",
                len(gaatg_seq),
                "NEW_GAATG_1.1",
                "Naegleria fowleri unscreened scaffold",
                99.0,
                len(gaatg_seq),
                1,
                len(gaatg_seq),
                1,
                len(gaatg_seq),
                0.0,
                920.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_dyz2",
                len(dyz2_seq),
                "NEW_DYZ2_1.1",
                "Naegleria fowleri unscreened scaffold",
                98.0,
                len(dyz2_seq),
                1,
                len(dyz2_seq),
                1,
                len(dyz2_seq),
                0.0,
                1050.0,
                "5763",
                "Eukaryota",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_sc2_1",
                400,
                "YP_009724390.1",
                "surface glycoprotein [Severe acute respiratory syndrome coronavirus 2]",
                99.5,
                395,
                1,
                395,
                1,
                395,
                0.0,
                750.0,
                "2697049",
            ],
            [
                "c_scer_1",
                800,
                "NP_009500.1",
                "translation initiation factor eIF4E [Saccharomyces cerevisiae]",
                99.2,
                790,
                1,
                790,
                1,
                790,
                0.0,
                1500.0,
                "4932",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_sc2_1",
                "prodigal_id": "1",
                "parent_contig": "c_sc2",
                "orf_number": 1,
                "start": 1,
                "end": 1200,
                "strand": "+",
                "nt_length": 1200,
                "aa_length_est": 400,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_scer_1",
                "prodigal_id": "1",
                "parent_contig": "c_scer",
                "orf_number": 1,
                "start": 1,
                "end": 2400,
                "strand": "+",
                "nt_length": 2400,
                "aa_length_est": 800,
                "retained_for_diamond": True,
            },
        ],
    )
    cdd = write_cdd_tsv(
        tmp_path / "cdd.tsv",
        [
            ["c_sc2_1", 1, 390, "pfam01601", "pfam01601, Corona_S2, Coronavirus S2 glycoprotein", 1e-80, 320.0, 95.0],
            ["c_scer_1", 1, 300, "COG5053", "COG5053, CDC33, Translation initiation factor 4E", 1e-60, 250.0, 90.0],
        ],
    )
    abund = write_abundance_tsv(
        tmp_path / "abund.tsv",
        [
            {"contig_id": "c_sc2", "contig_len_bp": len(sc2_seq), "mapped_reads": 50, "rpm_total_reads": 50.0},
            {"contig_id": "c_scer", "contig_len_bp": len(scer_seq), "mapped_reads": 100, "rpm_total_reads": 100.0},
            {"contig_id": "c_crypt_hp22", "contig_len_bp": len(crypt_seq), "mapped_reads": 25, "rpm_total_reads": 25.0},
            {"contig_id": "c_pure_polya", "contig_len_bp": len(pure_polya_seq), "mapped_reads": 10, "rpm_total_reads": 10.0},
            {"contig_id": "c_gaatg", "contig_len_bp": len(gaatg_seq), "mapped_reads": 10, "rpm_total_reads": 10.0},
            {"contig_id": "c_dyz2", "contig_len_bp": len(dyz2_seq), "mapped_reads": 10, "rpm_total_reads": 10.0},
        ],
    )

    recs, calls, _ = run_consensus(
        sample_id="S_POLYA",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
        cdd_paths=[cdd],
        abundance_path=abund,
        contigs_path=contigs_fa,
    )
    by_cid = {r.contig_id: r for r in recs}
    by_tid = {c.taxid: c for c in calls}

    # SARS-CoV-2 Spike with 25-nt poly-A tail stays CLEAN / HIGH_CONFIDENCE / Tier-1
    sc2_rec = by_cid["c_sc2"]
    assert sc2_rec.quarantine_status == QuarantineStatus.CLEAN
    assert sc2_rec.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    assert sc2_rec.is_tier1_alert is True
    assert sc2_rec.final_taxid == 3418604
    sc2_call = by_tid[3418604]
    assert sc2_call.reported_as_pathogen is True
    assert sc2_call.is_tier1_alert is True
    assert sc2_call.call_tier == "CONFIRMED_VIRAL_DETECTION"

    # Multi-kb S. cerevisiae coding contig with 26-bp homopolymer stays CLEAN / HIGH_CONFIDENCE
    scer_rec = by_cid["c_scer"]
    assert scer_rec.quarantine_status == QuarantineStatus.CLEAN
    assert scer_rec.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE

    # 500 bp high-complexity contig_nt_only C. neoformans with 22-bp homopolymer (< 20%) stays CLEAN
    crypt_rec = by_cid["c_crypt_hp22"]
    assert crypt_rec.quarantine_status == QuarantineStatus.CLEAN
    assert crypt_rec.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE
    assert crypt_rec.is_tier1_alert is True

    # Pure homopolymer & satellite repeats still quarantine
    for art_cid in ("c_pure_polya", "c_gaatg", "c_dyz2"):
        assert by_cid[art_cid].quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
        assert by_cid[art_cid].is_tier1_alert is False


def test_r4_spatial_chimera_same_start_embedded_orf(tmp_path: Path) -> None:
    """Same-start embedded ORFs must NOT suppress dominant parent spans in _detect_spatial_chimera or create false splits."""
    from pathogen_disco.consensus.decision_engine import _detect_spatial_chimera

    td = _write_r4_taxdump(tmp_path / "td")
    taxdump = load_taxdump(taxdump_dir=td)
    cfg = RunConfig(mode=RunMode.CLINICAL, input_type=InputType.RNA)

    # 1. Non-chimeric 5,000 bp S. marcescens contig with same-start ORF 1 (1..350 fungal) and ORF 2 (4000..4350 viral)
    nt_nonchim = [
        MergedHit(
            "c_bact",
            "c_bact",
            "nt",
            5000,
            5000,
            "CP_SER",
            "Serratia marcescens chromosome",
            99.5,
            5000,
            1,
            5000,
            1,
            5000,
            0.0,
            9000.0,
            1.0,
            "615",
            (615,),
            1.0,
            9000.0,
            ((1, 5000, 9000.0),),
        )
    ]
    nr_nonchim = [
        MergedHit(
            "o1",
            "c_bact",
            "nr",
            116,
            350,
            "XP_FUN",
            "Saccharomyces cerevisiae protein",
            70.0,
            110,
            1,
            110,
            1,
            110,
            1e-20,
            150.0,
            0.95,
            "4932",
            (4932,),
            1.0,
            140.0,
            ((1, 110, 150.0),),
        ),
        MergedHit(
            "o2",
            "c_bact",
            "nr",
            116,
            350,
            "YP_FLU",
            "Influenza C protein",
            70.0,
            110,
            1,
            110,
            1,
            110,
            1e-20,
            150.0,
            0.95,
            "2955935",
            (2955935,),
            1.0,
            140.0,
            ((1, 110, 150.0),),
        ),
    ]
    is_chim, _has_bp, segs = _detect_spatial_chimera(
        "c_bact",
        5000,
        nt_nonchim,
        nr_nonchim,
        {"o1": (1, 350), "o2": (4000, 4350)},
        [],
        taxdump,
        cfg,
        InputType.RNA,
    )
    assert is_chim is False
    assert segs == []

    # 2. True 6,100 bp Bacteria (100..5000) + Virus (5200..6000) chimera with same-start embedded ORF 1 (100..400 HOST_METAZOA)
    nt_chim = [
        MergedHit(
            "c_chim",
            "c_chim",
            "nt",
            6100,
            6100,
            "CP_SER",
            "Serratia marcescens chromosome",
            99.5,
            4901,
            100,
            5000,
            1,
            4901,
            0.0,
            9000.0,
            0.80,
            "615",
            (615,),
            1.0,
            9000.0,
            ((100, 5000, 9000.0),),
        ),
        MergedHit(
            "c_chim",
            "c_chim",
            "nt",
            6100,
            6100,
            "NC_FLU",
            "Influenza C virus segment",
            99.0,
            801,
            5200,
            6000,
            1,
            801,
            0.0,
            1500.0,
            0.13,
            "2955935",
            (2955935,),
            1.0,
            1500.0,
            ((5200, 6000, 1500.0),),
        ),
    ]
    nr_chim = [
        MergedHit(
            "o_host",
            "c_chim",
            "nr",
            100,
            301,
            "NP_HOST",
            "Homo sapiens protein",
            85.0,
            95,
            1,
            95,
            1,
            95,
            1e-20,
            150.0,
            0.95,
            "9606",
            (9606,),
            1.0,
            150.0,
            ((1, 95, 150.0),),
        ),
        MergedHit(
            "o_vir",
            "c_chim",
            "nr",
            250,
            750,
            "YP_FLU",
            "Influenza C protein",
            95.0,
            240,
            1,
            240,
            1,
            240,
            1e-80,
            500.0,
            0.96,
            "2955935",
            (2955935,),
            1.0,
            500.0,
            ((1, 240, 500.0),),
        ),
    ]
    is_chim2, _has_bp2, segs2 = _detect_spatial_chimera(
        "c_chim",
        6100,
        nt_chim,
        nr_chim,
        {"o_host": (100, 400), "o_vir": (5200, 5949)},
        [],
        taxdump,
        cfg,
        InputType.RNA,
    )
    assert is_chim2 is True
    assert [(s, e) for s, e, _nt, _nr in segs2] == [(100, 5000), (5200, 6000)]

    # End-to-end run_consensus confirms non-chimeric stays CLEAN and chimera produces both daughters
    blast = write_blastn_tsv(
        tmp_path / "blast.tsv",
        [
            [
                "c_bact",
                5000,
                "CP_SER",
                "Serratia marcescens chromosome",
                99.5,
                5000,
                1,
                5000,
                1,
                5000,
                0.0,
                9000.0,
                "615",
                "Bacteria",
            ],
            [
                "c_chim",
                6100,
                "CP_SER",
                "Serratia marcescens chromosome",
                99.5,
                4901,
                100,
                5000,
                1,
                4901,
                0.0,
                9000.0,
                "615",
                "Bacteria",
            ],
            [
                "c_chim",
                6100,
                "NC_FLU",
                "Influenza C virus segment",
                99.0,
                801,
                5200,
                6000,
                1,
                801,
                0.0,
                1500.0,
                "2955935",
                "Viruses",
            ],
        ],
    )
    diamond = write_diamond_tsv(
        tmp_path / "dmnd.tsv",
        [
            [
                "c_bact_1",
                116,
                "XP_FUN",
                "protein [Saccharomyces cerevisiae]",
                70.0,
                110,
                1,
                110,
                1,
                110,
                1e-20,
                150.0,
                "4932",
            ],
            [
                "c_bact_2",
                116,
                "YP_FLU",
                "protein [Influenza C virus]",
                70.0,
                110,
                1,
                110,
                1,
                110,
                1e-20,
                150.0,
                "2955935",
            ],
            [
                "c_chim_1",
                100,
                "NP_HOST",
                "protein [Homo sapiens]",
                85.0,
                95,
                1,
                95,
                1,
                95,
                1e-20,
                150.0,
                "9606",
            ],
            [
                "c_chim_2",
                900,
                "WP_SER",
                "polymerase [Serratia marcescens]",
                99.0,
                880,
                1,
                880,
                1,
                880,
                0.0,
                1800.0,
                "615",
            ],
            [
                "c_chim_3",
                250,
                "YP_FLU",
                "protein [Influenza C virus]",
                95.0,
                240,
                1,
                240,
                1,
                240,
                1e-80,
                500.0,
                "2955935",
            ],
        ],
    )
    orf_map = write_orf_map(
        tmp_path / "orf.tsv",
        [
            {
                "orf_id": "c_bact_1",
                "prodigal_id": "1",
                "parent_contig": "c_bact",
                "orf_number": 1,
                "start": 1,
                "end": 350,
                "strand": "+",
                "nt_length": 350,
                "aa_length_est": 116,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_bact_2",
                "prodigal_id": "2",
                "parent_contig": "c_bact",
                "orf_number": 2,
                "start": 4000,
                "end": 4350,
                "strand": "+",
                "nt_length": 350,
                "aa_length_est": 116,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_chim_1",
                "prodigal_id": "1",
                "parent_contig": "c_chim",
                "orf_number": 1,
                "start": 100,
                "end": 400,
                "strand": "+",
                "nt_length": 301,
                "aa_length_est": 100,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_chim_2",
                "prodigal_id": "2",
                "parent_contig": "c_chim",
                "orf_number": 2,
                "start": 1000,
                "end": 3699,
                "strand": "+",
                "nt_length": 2700,
                "aa_length_est": 900,
                "retained_for_diamond": True,
            },
            {
                "orf_id": "c_chim_3",
                "prodigal_id": "3",
                "parent_contig": "c_chim",
                "orf_number": 3,
                "start": 5200,
                "end": 5949,
                "strand": "+",
                "nt_length": 750,
                "aa_length_est": 250,
                "retained_for_diamond": True,
            },
        ],
    )
    recs, _calls, _ = run_consensus(
        sample_id="S_SS_CHIM",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast],
        diamond_paths=[diamond],
        orf_map_path=orf_map,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["c_bact"].quarantine_status == QuarantineStatus.CLEAN
    assert not [r for r in recs if r.split_parent_contig_id == "c_bact"]
    chim_daughters = [r for r in recs if r.split_parent_contig_id == "c_chim"]
    assert len(chim_daughters) == 2
    assert {r.final_taxid for r in chim_daughters} == {615, 2955935}


def test_r4_corroborated_euk_parasite_excludes_rrna_top_dominant_and_weak_nr_only(
    tmp_path: Path,
) -> None:
    """rrna_top_dominant and low-quality CONTIG_NR_ONLY contigs must NOT corroborate < 2 kb 0-ORF contig_nt_only parasite scaffolds."""
    td = _write_r4_taxdump(tmp_path / "td")

    # Case A: < 2 kb 0-ORF contig_nt_only N. fowleri + rrna_top_dominant N. fowleri (1 of 2 top NT hits has 18S rRNA)
    blast_a = write_blastn_tsv(
        tmp_path / "blast_a.tsv",
        [
            [
                "c_naeg_short",
                500,
                "NEW_NAEG_SHORT.1",
                "Naegleria fowleri scaffold",
                99.0,
                500,
                1,
                500,
                1,
                500,
                0.0,
                950.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_naeg_rrna_mix",
                1200,
                "AF_NAEG_18S.1",
                "Naegleria fowleri 18S ribosomal RNA gene",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2100.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_naeg_rrna_mix",
                1200,
                "CP_NAEG_SCAFF.1",
                "Naegleria fowleri unannotated genomic contig",
                99.0,
                1200,
                1,
                1200,
                1,
                1200,
                0.0,
                2100.0,
                "5763",
                "Eukaryota",
            ],
        ],
    )
    recs_a, _calls_a, _ = run_consensus(
        sample_id="S_RRNA_PAR",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast_a],
    )
    by_a = {r.contig_id: r for r in recs_a}
    assert by_a["c_naeg_rrna_mix"].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert by_a["c_naeg_short"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert by_a["c_naeg_short"].is_tier1_alert is False
    assert "UNCORROBORATED_NT_ONLY_PARASITE_CAP" in by_a["c_naeg_short"].decision_trace

    # Case B: < 2 kb 0-ORF contig_nt_only N. fowleri + low-quality CONTIG_NR_ONLY (bs=85.0 < 100) N. fowleri
    blast_b = write_blastn_tsv(
        tmp_path / "blast_b.tsv",
        [
            [
                "c_naeg_short",
                500,
                "NEW_NAEG_SHORT.1",
                "Naegleria fowleri scaffold",
                99.0,
                500,
                1,
                500,
                1,
                500,
                0.0,
                950.0,
                "5763",
                "Eukaryota",
            ],
        ],
    )
    diamond_b = write_diamond_tsv(
        tmp_path / "dmnd_b.tsv",
        [
            [
                "c_naeg_weak_nr_1",
                200,
                "XP_NAEG_WEAK",
                "hypothetical protein [Naegleria fowleri]",
                75.0,
                180,
                1,
                180,
                1,
                180,
                1e-15,
                85.0,
                "5763",
            ],
        ],
    )
    orf_b = write_orf_map(
        tmp_path / "orf_b.tsv",
        [
            {
                "orf_id": "c_naeg_weak_nr_1",
                "prodigal_id": "1",
                "parent_contig": "c_naeg_weak_nr",
                "orf_number": 1,
                "start": 1,
                "end": 600,
                "strand": "+",
                "nt_length": 600,
                "aa_length_est": 200,
                "retained_for_diamond": True,
            },
        ],
    )
    recs_b, _calls_b, _ = run_consensus(
        sample_id="S_NR_WEAK_PAR",
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast_b],
        diamond_paths=[diamond_b],
        orf_map_path=orf_b,
    )
    by_b = {r.contig_id: r for r in recs_b}
    assert "CLINICAL_NR_ONLY_QUALITY_CAP" in by_b["c_naeg_weak_nr"].decision_trace
    assert by_b["c_naeg_short"].confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
    assert by_b["c_naeg_short"].is_tier1_alert is False
    assert "UNCORROBORATED_NT_ONLY_PARASITE_CAP" in by_b["c_naeg_short"].decision_trace


def test_r4_verify_unassembled_stage3_diamond_max_target_seqs_100(tmp_path: Path) -> None:
    """verify_unassembled.py passes --max-target-seqs 100 in Stage 3 diamond blastx fallback."""
    import os
    import subprocess
    import sys

    td = _write_r4_taxdump(tmp_path / "td")
    nt_dir = tmp_path / "nt"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")
    dmnd_db = tmp_path / "nr.dmnd"
    dmnd_db.write_text("stub", encoding="utf-8")

    cand_tsv = tmp_path / "cand.tsv"
    cand_tsv.write_text(
        "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\tmean_k2_conf\tpriority_tier\tis_tier1_candidate\n"
        "632\tYersinia pestis\t4\t100\t4\t4.0\t3\t0.9\t1\ttrue\n",
        encoding="utf-8",
    )
    cand_fa = tmp_path / "cand.fa"
    cand_fa.write_text(
        "\n".join(
            f">yp_{i}|k2_taxid=632|k2_conf=0.90\n{'ACGT' * 20}" for i in range(3)
        )
        + "\n",
        encoding="utf-8",
    )

    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir()
    dmnd_args_log = tmp_path / "dmnd_args.txt"
    blastn_bin = mock_bin / "blastn"
    blastn_bin.write_text("#!/usr/bin/env python3\n", encoding="utf-8")
    blastn_bin.chmod(0o755)
    dmnd_bin = mock_bin / "diamond"
    dmnd_bin.write_text(
        f"""#!/usr/bin/env python3
import sys
from pathlib import Path

Path({str(dmnd_args_log)!r}).write_text(" ".join(sys.argv[1:]), encoding="utf-8")
for i in range(3):
    print(f"yp_{{i}}|k2_taxid=632|k2_conf=0.90\\t632\\t99.0\\t1e-20\\t100.0")
""",
        encoding="utf-8",
    )
    dmnd_bin.chmod(0o755)

    env = os.environ.copy()
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"
    out_tsv = tmp_path / "ev.tsv"
    subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "bin" / "verify_unassembled.py"),
            "--sample-id",
            "S_DMND",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--taxdump-dir",
            str(td),
            "--nt-prefix",
            str(nt_dir / "core_nt"),
            "--dmnd-db",
            str(dmnd_db),
            "--unasm_verify_dmnd_fallback",
            "true",
            "--out",
            str(out_tsv),
        ],
        env=env,
        check=True,
    )
    logged = dmnd_args_log.read_text(encoding="utf-8")
    assert "--max-target-seqs 100" in logged


def test_r4_rdna_tags_fun_arc_and_euk_subunits_accepted_by_core(tmp_path: Path) -> None:
    """barrnap 1.10.5 fun/arc marker types (18S_rRNA, 28S_rRNA, 5.8S_rRNA, fun_rRNA, arc_rRNA) load via read_rdna_tags and flag is_rrna_or_its_locus in consensus."""
    from pathogen_disco.schemas import read_rdna_tags

    td = _write_r4_taxdump(tmp_path / "td")
    rdna_path = tmp_path / "fun_arc.rdna_tags.tsv"
    rdna_path.write_text(
        "\n".join(
            [
                "contig_id\tmarker_type\taligned_bp\tcontig_cov_frac\tpident",
                "c_fun_18s\t18S_rRNA\t550\t0.9167\t95.0",
                "c_fun_28s\t28S_rRNA\t420\t0.7000\t95.0",
                "c_fun_58s\t5.8S_rRNA\t155\t0.5167\t95.0",
                "c_fun_fb\tfun_rRNA\t300\t0.6000\t95.0",
                "c_arc_fb\tarc_rRNA\t350\t0.7000\t95.0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    df = read_rdna_tags(rdna_path)
    assert df.height == 5
    assert set(df["marker_type"].to_list()) == {
        "18S_rRNA",
        "28S_rRNA",
        "5.8S_rRNA",
        "fun_rRNA",
        "arc_rRNA",
    }

    blast_path = write_blastn_tsv(
        tmp_path / "blast_fun.tsv",
        [
            [
                "c_fun_18s",
                600,
                "NAEG_UNANN.1",
                "Naegleria fowleri genomic scaffold",
                99.5,
                600,
                1,
                600,
                1,
                600,
                0.0,
                1100.0,
                "5763",
                "Eukaryota",
            ],
            [
                "c_fun_58s",
                300,
                "CRYPTO_UNANN.1",
                "Cryptococcus neoformans scaffold",
                99.0,
                300,
                1,
                300,
                1,
                300,
                0.0,
                550.0,
                "5207",
                "Eukaryota",
            ],
        ],
    )
    recs, _calls, _ = run_consensus(
        sample_id="S_FUN_ARC_RRNA",
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.NON_STERILE,
        taxdump_dir=td,
        blast_paths=[blast_path],
        rdna_tags_path=rdna_path,
    )
    by_cid = {r.contig_id: r for r in recs}
    assert by_cid["c_fun_18s"].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert by_cid["c_fun_18s"].is_rrna_or_its_locus is True
    assert by_cid["c_fun_18s"].is_tier1_alert is False
    assert by_cid["c_fun_58s"].evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
    assert by_cid["c_fun_58s"].is_rrna_or_its_locus is True
