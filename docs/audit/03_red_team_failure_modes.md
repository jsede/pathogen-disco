# Adversarial Red-Team Failure Mode Analysis & `pytest` Fixture Specifications (`pathogen-disco` v1.3.1 → v2.0)

> **Scope & Phase 0 Audit Notice:** This document is a Phase 0 adversarial red-team review of `Base_scripts/` (`v1.3.1`), unreleased consensus helper prototypes in `Base_scripts/helper_scripts/`, and the Wave 1 v2.0 redesign specifications in `docs/audit/02_scientific_review_and_decision_engine_spec.md` (Track 2) and `docs/audit/04_gadi_hpc_architecture_rfc.md` (Track 4), cross-checked against `docs/audit/01_legacy_code_forensics.md` (Track 1). It provides deterministic architectural guardrails and Markdown-only `pytest` fixture specifications for the `pathogen-disco` v2.0 redesign. All `Base_scripts/` citations reflect exact filenames, function names, and 1-based line numbers verified directly against the repository at inspection time.

---

## 1. Red-Team Methodology & 2×2×4 Threat Matrix

### 1.1 Adversarial Audit Methodology

`pathogen-disco` v1.3.1 is a linear PBS Pro batch pipeline (`submit_pathogen-disco.v1.3.1.sh` lines 13–38) executing six coupled stages (`A-filter`, `B-assemble`, `C-blast`, `D-diamond`, `F-orf-cdd`, `E-summary`, plus `X-check-sex`) using a single host-centric configuration (`config_pathogen-disco.v1.3.1.sh` lines 31–61). Crucially, v1.3.1 has **no sample-type (`clinical` vs. `wildlife`) or nucleic-acid (`rna` vs. `dna`) mode separation**, **no read-level pathogen rescue into the final summary**, **no database-pollution or vector decontamination**, **no chimera splitting**, **no batch-level index-hopping/kitome decontamination**, and **no TaxID normalization**.

Our red-team methodology tests v1.3.1—and anticipates naive v2.0 fixes—across five orthogonal failure axes:
1. **Sequence-conservation & homology traps (Category A):** Universal markers (16S/18S/28S rRNA, ITS, tRNA) and ultra-conserved housekeeping proteins (EF-Tu, *rpoB*, actin, tubulin, GAPDH, HSP70) causing cross-kingdom or false-species calls.
2. **Host, EVE, and eukaryotic bleed (Category B):** Unsequenced wildlife exons, integrated Endogenous Viral Elements (EVEs)/proviruses in DNA libraries, and over-aggressive Bowtie2/HPRC host subtraction stripping genuine eukaryotic or viral pathogens.
3. **Database pollution & synthetic artifacts (Category C):** Human/mouse/vector contamination embedded in GenBank `nt`/`nr` microbial records, cloning/expression vectors (CMV/SV40 promoters, *ampR*/*kanR*, tags), PhiX174 spike-ins, ERCC controls, adapter read-through, and poly-A/homopolymers.
4. **Assembly, library & batch artifacts (Category D):** MEGAHIT cross-kingdom/host-pathogen chimeras, low-abundance (1–50 reads) clinical organisms failing `--min-contig-len 300`, Illumina ExAmp index hopping across multiplexed clinical/wildlife batches, RNA ribo-depletion failure vs. DNA false-positive rRNA QC failure, and sample swaps/sex mismatches in `metacoxi` and `X-check-sex`.
5. **Pipeline, parser & TaxID edge cases (Category E):** Merged/deleted NCBI TaxIDs (`merged.dmp`, `delnodes.dmp`), tied BLAST/DIAMOND bitscores and semicolon-delimited `staxids`, 9-column vs. 13/14-column schema mismatches, AA `qlen` vs. NT `qlen_nt` miscalculation, empty-input crashes under `set -euo pipefail`, and `parse_mNGS.top10.awk` TPM truncation/lumped `Eukaryota` masking true pathogens.

### 1.2 The 2×2 (`clinical`/`wildlife` × `rna`/`dna`) × 4-Kingdom Threat Matrix

Each cell maps the dominant failure modes (FM-IDs defined in Section 2) and why a naive "one-size-fits-all" threshold breaks at least one quadrant:

| Quadrant (`--mode` × `--input_type`) | Viruses | Bacteria | Fungi | Eukaryotic Parasites (Protozoa / Helminths) |
|---|---|---|---|---|
| **`clinical` × `rna`** *(e.g., human CSF/BAL metatranscriptomics)* | **FM-B2** (transcribed HERVs/EVEs), **FM-C2** (CMV/SV40 vector promoters), **FM-C3** (PhiX/ERCC/poly-A), **FM-D2** (1–50 read neurotropic RNA viruses dropped by MEGAHIT), **FM-D3** (index hopping from positive controls), **FM-D4** (ribo-depletion failure flooding rRNA) | **FM-A1** (leaked 16S/23S rRNA misclassified as *M. tuberculosis*/*B. anthracis*), **FM-A2** (EF-Tu/*rpoB*/*groEL* false species), **FM-C1** (kitome bacteria + human DNA in bacterial GenBank), **FM-D2** (low-read fastidious bacteria in CSF), **FM-D3** (kitome/bleed) | **FM-A1** (18S/28S/ITS conserved fungal rRNA misidentifying *Candida*/*Aspergillus*), **FM-A2** (actin/tubulin/HSP70 matching human host), **FM-B3** (HPRC/Bowtie2 stripping conserved fungal exons), **FM-D4** (28S/18S ribo-depletion failure), **FM-E4** (lumped `Eukaryota` Top-10 hiding fungi behind host/diet) | **FM-A1** (18S/28S conserved apicomplexan/kinetoplastid rRNA), **FM-A2** (tubulin/GAPDH/HSP70 cross-reactivity with human), **FM-B3** (Bowtie2 `--very-sensitive-local` / HPRC stripping conserved protozoan genes), **FM-D2** (low-titer *Toxoplasma*/*Naegleria* in CSF), **FM-E4** (TPM Top-10 hiding parasites) |
| **`clinical` × `dna`** *(e.g., human plasma cfDNA / tissue DNA)* | **FM-B2** (CRITICAL: integrated HHV-6 ciHHV-6, HERVs, proviruses indistinguishable from active DNA viremia), **FM-C2** (plasmid/adenoviral/lentiviral vector promoters), **FM-C3** (PhiX174 spike-in), **FM-D2** (low-titer HSV/CMV/JCV cfDNA) | **FM-A1** (CRITICAL: `A-filter.pbs` strips 16S rRNA in DNA mode!), **FM-A2** (16S/EF-Tu/*rpoB* false species), **FM-C1** (human repeats in GenBank bacterial genomes), **FM-D1** (prophage-bacteria chimeras), **FM-D3** (index hopping) | **FM-A1** (`A-filter.pbs` strips 18S/28S/5.8S rDNA!), **FM-B1/C1** (human repeats inside fungal/parasite GenBank entries), **FM-D2** (low-burden *Aspergillus*/*Mucorales* cfDNA), **FM-E4** (Top-10 `Eukaryota` occlusion) | **FM-A1** (`A-filter.pbs` strips 18S/28S rDNA!), **FM-C1** (human DNA misannotated in *Plasmodium*/*Toxoplasma*/*Trichomonas* GenBank contigs), **FM-B3** (over-depletion of conserved ATPase/histone/HSP genes), **FM-E4** |
| **`wildlife` × `rna`** *(e.g., non-model bat/avian/marsupial swab/tissue RNA)* | **FM-B2** (transcribed bat/avian EVEs e.g. bornavirus/filovirus-like EVEs), **FM-B3** (`HPRC_db` + wrong host config), **FM-C3** (poly-A/PhiX), **FM-D1** (host-virus RNA chimeras), **FM-D4** (divergent host rRNA leaking past SortMeRNA), **FM-D5** (`metacoxi` COI mismatch & `X-check-sex` ZW/XY inversion) | **FM-A1** (16S/23S conserved species inflation), **FM-A2** (housekeeping HGT/conservation), **FM-B1** (bacterial-like wildlife symbiont vs. host contamination), **FM-D3** (field-batch index hopping), **FM-E1** (novel/merged TaxIDs) | **FM-B1** (CRITICAL: unsequenced bat/bird exons hitting fungal `nr` proteins!), **FM-A2** (actin/tubulin/HSP70/EF-1α wildlife exons hitting fungi), **FM-D1** (host-fungus chimeras), **FM-E4** (Top-10 `Eukaryota` filled with unremoved wildlife host contigs) | **FM-B1** (CRITICAL: unsequenced wildlife host exons mimicking Apicomplexa/Nematoda/Platyhelminthes in `nr`/`nt`!), **FM-A1** (18S/28S leaking past SortMeRNA), **FM-D5** (`metacoxi` detecting blood-meal/parasite COI vs. host swap), **FM-E3** (Prodigal prokaryotic ORF finder fragmenting eukaryotic introns) |
| **`wildlife` × `dna`** *(e.g., wildlife tissue/fecal/ectoparasite DNA)* | **FM-B2** (CRITICAL: germline EVEs/ERVs at 1× host ploidy coverage mimicking novel DNA/RNA-derived viruses), **FM-C1** (viral-like sequences inside host/bacterial assemblies), **FM-D1** (host-EVE chimeric contigs), **FM-D5** (ZW avian sexing inverted in `X-check-sex`) | **FM-A1** (16S stripped by SortMeRNA in DNA mode!), **FM-A2** (housekeeping genes), **FM-C1** (misannotated microbial GenBank contigs), **FM-D1** (chimeric MAG-like contigs), **FM-E2** (tied scores across 200+ taxa truncated at `-max_target_seqs 50`) | **FM-B1** (CRITICAL: unsequenced wildlife introns/exons hitting fungal `nr`!), **FM-A1** (18S/28S stripped by SortMeRNA, ITS1/2 leaking to `core_nt` causing false species), **FM-E3** (Prodigal failure on spliced fungal genes) | **FM-B1** (CRITICAL: unsequenced wildlife host exons mimicking metazoan/protozoan parasites in `nr`/`nt`), **FM-B3** (`HPRC_db` + Bowtie2 stripping conserved parasite genes), **FM-D5** (COI profile mixing host + helminth/arthropod vector), **FM-E4** (lumped `Eukaryota` Top-10) |

---

## 2. Failure Mode Catalogue & Deterministic v2.0 Guardrails

Each failure mode below documents: **(a)** biological/technical mechanism with literature citations; **(b)** exact `Base_scripts/` v1.3.1 behavior (file, function, 1-based line numbers); **(c)** anticipated pitfalls in naive v2.0 redesigns (including gaps observed in `pathogen_disco_taxonomy_consensus*.py`); **(d)** deterministic v2.0 guardrail / acceptance criterion; and **(e)** a self-contained reproducible `pytest` fixture specification (Markdown only).

---

### Category A — Cross-Kingdom False Positives

#### FM-A1: Conserved 16S / 18S / 28S rRNA & ITS False Species Calls (and DNA rRNA Stripping)

##### (a) Biological / Technical Mechanism
Ribosomal RNA operons (16S/23S in prokaryotes; 18S/5.8S/28S and ITS1/ITS2 in eukaryotes) contain hyper-conserved stem regions (>97–100% identity across entire genera, families, or even phyla) interleaved with variable loops [1, 2]. Short Illumina reads (50–150 bp) or short assembled contigs (300–600 bp) spanning conserved helices match hundreds of taxa in NCBI `core_nt` with identical bitscores; moreover, rRNA operons exist in high copy number (10–10,000 copies/cell), creating isolated depth/TPM spikes while the rest of the organism's genome has zero coverage [1, 3]. Conversely, in `--input_type dna` metagenomes, unconditionally discarding rRNA reads before assembly eliminates diagnostic bacterial 16S and eukaryotic 18S/28S marker loci when nuclear genome coverage is low.

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Unconditional rRNA stripping regardless of RNA/DNA input:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 97–120 run `sortmerna --paired_in --out2 --num_alignments 1` against 8 SILVA/Rfam FASTA databases (`rfam-5.8s-database-id98.fasta`, `rfam-5s-database-id98.fasta`, `silva-arc-16s-id95.fasta`, `silva-arc-23s-id98.fasta`, `silva-bac-16s-id90.fasta`, `silva-bac-23s-id98.fasta`, `silva-euk-18s-id95.fasta`, `silva-euk-28s-id98.fasta`, lines 99–106). Because `--paired_in` is set (line 97), if **either** R1 or R2 aligns to any rRNA reference (at 90%–98% cluster ID), **both** mates are routed to `rRNA` (`lines 109, 117–118`) and permanently excluded from `nonrRNA` (`lines 110, 119–120`), host removal, MEGAHIT assembly (`pathogen-disco.v1.3.1-B-assemble.pbs` lines 55–56), BLASTn, and DIAMOND.
2. **Eukaryotic 18S/28S dropped into a bacterial 16S Kraken2 DB:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 136–145 classify the separated `rRNA` reads solely against `${db}/kraken2/16S_SILVA138_db`, which lacks fungal/parasitic 18S/28S/5.8S sequences and is never merged into `E-summary.pbs`.
3. **Leaked rRNA / ITS fragments trigger false species calls:** Any rRNA/ITS fragment that leaks past SortMeRNA (e.g., ITS1/ITS2 spacers, 18S–ITS1 junction contigs, or divergent rRNA <90–95% identity to SortMeRNA representative clusters) is assembled by MEGAHIT and queried via `blastn -db core_nt -max_target_seqs 50 -max_hsps 1` (`pathogen-disco.v1.3.1-C-blast.pbs` lines 44–51).
4. **Arbitrary single-taxid selection:** `pathogen-disco.v1.3.1-E-summary.pbs` lines 77–78 (`split($9, tx, /;/); tid=tx[1]`) and line 84 pick a single winning hit by `bitscore > evalue > pident` (first-seen tie-break), while `helper_scripts/merge_outputs.py` line 128 (`str.split(";").str[0]`) discards secondary `staxids`. Thus a conserved 18S/16S contig matching 50 species at equal bitscore is reported as a single arbitrary species.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Greedy rank walk in `pathogen_disco_taxonomy_consensus_v2.1_lineage.py`):** In `weighted_consensus_for_hits` (lines 670–683), the script loops `for rank in RANKS_SPECIFIC_TO_BROAD` (`species` → `domain`) and stops at the first rank achieving `top_fraction >= 0.85` (`species_support_nt`, line 122). On a conserved 16S/18S contig where `-max_target_seqs 50` returned 45 *Escherichia coli* entries (because *E. coli* is over-represented in `core_nt`) and 5 *Shigella*/*Salmonella* entries at identical bitscore, *E. coli* receives `45/50 = 0.90 >= 0.85` and is called **species = *Escherichia coli***! Even worse, `confidence_from_hit_assignment` (lines 530–537) only checks `lca_agrees` for `"high"` (line 531), so it still assigns **`confidence = "medium"`** (line 533) despite `strict_lca_from_evidence` collapsing to `Enterobacteriaceae` (family)!
- **Pitfall 2 (Blindly disabling SortMeRNA in `dna` mode without marker tagging):** Simply skipping SortMeRNA in `--input_type dna` lets high-copy 16S/18S/ITS contigs enter `blastn` and trigger inflated TPM/species-level pathogen calls unless rRNA/ITS contigs are explicitly tagged as **marker-only** (`conserved_marker_only`) and capped at genus/family LCA when non-marker genome coverage is absent.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Mode-aware rRNA routing:**
   - `--input_type rna`: Run SortMeRNA **on reads**, retain rRNA summary metrics (see FM-D4), and still screen leaked assembled contigs for rRNA/ITS features (Infernal/Barrnap or SILVA/Rfam k-mer/BLAST mask).
   - `--input_type dna`: **Do NOT discard rRNA reads** before assembly; instead, tag contigs with >=40% aligned length to rRNA/ITS references (`is_rrna_marker = True`).
2. **Conserved-marker rank & support cap:** Any contig flagged `is_rrna_marker = True` (16S/18S/23S/28S/5.8S/ITS):
   - **MUST NOT** receive `final_confidence = "high"` or a `species`-rank call solely from rRNA/ITS unless corroborated by >=1 non-rRNA/non-housekeeping single-copy/genomic contig of the same species in the sample (or `pident >= 99.5%` across full-length V1–V9 / ITS1–ITS2 with strict LCA agreement at species).
   - Database bias immunity: Collapse identical-bitscore / near-tied hits **per unique `(species_taxid)`** (take max support per taxid, NOT sum over duplicate GenBank submissions of *E. coli*!) before computing weighted support, and require `strict_lca_rank` to gate `final_rank` whenever `n_competing_taxa >= 3` within `0.98 * best_bitscore`.
   - Pathogen Decision Engine status for isolated rRNA-only hits without non-marker genomic support: `marker_only_ambiguous` / `low` confidence, maximum rank `genus` (or `lca_rank` if broader).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_a1_conserved_rrna_species_inflation`)
```markdown
### Fixture: `fm_a1_conserved_18s_rrna_fixture`
- **Target behavior**: A 420 bp conserved eukaryotic 18S rRNA V4-V5 contig (`contig_18s_1`) aligns at 100% identity (`bitscore=776`, `evalue=0.0`, `length=420`) to 9 GenBank accessions of *Candida albicans* (TaxID `5476`) and 1 accession of *Candida tropicalis* (TaxID `5482`) — simulating database submission skew on an identical conserved 18S helix — with zero non-rRNA *Candida* contigs in the sample.
- **Mode / CLI Flags**: `--mode clinical --input_type dna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `contigs.fa`: `>k141_1 flag=1 multi=250.0 len=420` (420 bp synthetic sequence matching conserved fungal 18S region + tagged `is_rrna_marker=True` by marker screen).
  - `blastn_nt.tsv` (14-col outfmt 6): 10 rows for `k141_1`, `qlen=420`, `pident=100.0`, `length=420`, `qstart=1`, `qend=420`, `sstart=500`, `send=919`, `evalue=0.0`, `bitscore=776`:
    - Rows 1–9: `staxids=5476`, `stitle="Candida albicans isolate X 18S ribosomal RNA gene"`, `sskingdoms=Eukaryota`
    - Row 10: `staxids=5482`, `stitle="Candida tropicalis isolate Y 18S ribosomal RNA gene"`, `sskingdoms=Eukaryota`
  - `diamond_nr.tsv`: empty (rRNA is non-coding).
  - `orf_map.tsv`: empty for `k141_1`.
  - `taxonomy.tsv`:
    - `5476\tEukaryota\tAscomycota\tSaccharomycetes\tSaccharomycetales\tDebaryomycetaceae\tCandida\tCandida albicans`
    - `5482\tEukaryota\tAscomycota\tSaccharomycetes\tSaccharomycetales\tDebaryomycetaceae\tCandida\tCandida tropicalis`
- **Expected v2.0 Decision Engine Output**:
  - Per-contig consensus: `final_assignment == "Candida"`, `final_rank == "genus"`, `final_confidence == "low"` (capped because `is_rrna_marker=True` and deduplicated taxid support is 50%/50% between `5476` and `5482`), `flags` contains `"conserved_rrna_marker"` and `"uncorroborated_marker_only"`.
  - Organism-level report: `status == "marker_only_review"`, `reported_species is None`, `reported_genus == "Candida"`.
- **Exact `assert` Invariants**:
  ```python
  assert row["final_rank"] != "species"
  assert row["final_confidence"] == "low"
  assert row["final_assignment"] == "Candida"
  assert "conserved_rrna_marker" in row["flags"]
  assert "uncorroborated_marker_only" in row["flags"]
  assert organism_summary["5476"]["call_tier"] != "CONFIRMED_PATHOGEN"
  ```
```

---

#### FM-A2: tRNA & Conserved Housekeeping Genes (*EF-Tu*, *rpoB*, Actin, Tubulin, GAPDH, HSP70)

##### (a) Biological / Technical Mechanism
Transfer RNAs (tRNAs, 73–95 nt) and core housekeeping proteins—bacterial elongation factor Tu (*tuf*/*EF-Tu*), RNA polymerase beta subunit (*rpoB*), chaperonin *groEL*, and eukaryotic actin, $\alpha$/$\beta$-tubulin, GAPDH, and HSP70—share >70–95% amino acid identity across genera, families, and even kingdoms (e.g., bacterial *groEL*/HSP70 vs. eukaryotic mitochondrial/cytosolic HSP70; human vs. fungal/apicomplexan actin and tubulin) [1, 4]. When short contigs (300–600 bp) span a single conserved domain (e.g., an HSP70 ATPase domain or *tuf* GTPase domain), local alignment tools (`blastn`, `diamond blastp`, `rpsblast`) assign high bitscores across divergent taxa, creating cross-kingdom false positives (host housekeeping mRNA hitting *Candida*/*Plasmodium* HSP70, or commensal bacterial *tuf* hitting *Rickettsia*/*Burkholderia*) [1, 4].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **CDD domain data completely disconnected from classification:** `pathogen-disco.v1.3.1-F-orf-cdd.pbs` lines 35–42 run `rpsblast -db cdd` on `orfs_aa.fa`, producing `${i}_nonhost.contigs.orfs_aa.rpsblast.cdd.output`. However, `submit_pathogen-disco.v1.3.1.sh` line 33 sets `JOB_E` dependency only on `afterok:$JOB_C:$JOB_D` (omitting `$JOB_F`), and `pathogen-disco.v1.3.1-E-summary.pbs` never reads the CDD output. Thus conserved housekeeping domains (e.g., `cd00086` tubulin, `PLN00024` actin, `COG0050` EF-Tu, `pfam00012` HSP70) are never flagged.
2. **Single-ORF / best-bitscore winner-take-all:** `pathogen-disco.v1.3.1-E-summary.pbs` lines 102–119 collapse all DIAMOND hits to a single highest-bitscore ORF per contig, and `helper_scripts/parse_mNGS.top10.awk` lines 52–80 pick whichever of `nt` or `nr` has the higher raw bitscore. A 350 bp contig encoding a conserved actin or HSP70 domain from an unsequenced host or commensal bacterium can therefore receive a pathogen species name if that pathogen has the top single bitscore.
3. **Weak penalty in `v2.1_lineage.py`:** `pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 549–585 (`make_hit_warning`) only emits `many_competing_near_best_hits` if `len(near_hits) >= 20 and support_fraction < 0.80` (line 570). If `len(near_hits) == 50` (capped by `--max-target-seqs 50`, `D-diamond.pbs` line 49) and 46 of them belong to one well-sampled species/genus or the hits fall just outside `rel_bitscore = 0.90`, `weighted_consensus_for_hits` calls a specific taxon with `medium` or `high` confidence.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Blacklisting housekeeping genes completely):** Simply deleting all contigs matching *rpoB*, *EF-Tu*, GAPDH, or HSP70 causes false negatives when those genes are legitimate genomic fragments of a true pathogen (e.g., *rpoB* carrying rifampicin-resistance mutations in *M. tuberculosis*).
- **Pitfall 2 (Relying on `nt`/`nr` bitscore alone without CDD functional context):** A conserved eukaryotic housekeeping ORF (e.g., wildlife host $\beta$-tubulin) aligns in `nr` at 98% identity to multiple fungal/parasite species with `evalue=1e-90` while having zero `nt` hits (if the host isn't in `nt`), causing `reconcile_one` (`v2.1_lineage.py` lines 1349–1359 `diamond_only`) to emit a `high`/`medium` confidence fungal or parasite call!

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **CDD/Pfam conserved-housekeeping annotation (`F-orf-cdd` integration):** Integrate `rpsblast`/CDD domain calls into the v2.0 Decision Engine. Maintain a curated `CONSERVED_HOUSEKEEPING_DOMAINS` table (tRNA, EF-Tu/`COG0050`, *rpoB*/`COG0085`, *groEL*/`COG0459`, HSP70/`pfam00012`, actin/`pfam00022`, tubulin/`pfam00091`, GAPDH/`pfam02800`, ubiquitin/`pfam00240`, histones).
2. **Housekeeping-only species & confidence gate:**
   - When all classified ORFs on a contig map exclusively to `CONSERVED_HOUSEKEEPING_DOMAINS` (or tRNA) **and** `nt` has either no hit or competing multi-taxa hits within `0.95 * best_bitscore`:
     - Enforce **taxid-deduplicated LCA** across all hits within `0.90 * best_bitscore` (expanded from 0.90 only if `n_hits < 50`, and raise `--max-target-seqs` to `>= 250` or use DIAMOND `--top 10` % bitscore range so top-50 database saturation cannot truncate competing taxa!).
     - Cap contig-level rank at **`genus` (if `nt_pident >= 98%` and `nt_qcov >= 0.80`)** or **`lca_rank` (family/order/kingdom)** otherwise; **never** promote an organism to `CONFIRMED_PATHOGEN` based solely on conserved housekeeping/tRNA contigs without >=1 taxon-specific non-housekeeping locus (e.g., viral RdRp/capsid, virulence factor, unique metabolic/structural gene).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_a2_housekeeping_hsp70_cross_kingdom`)
```markdown
### Fixture: `fm_a2_conserved_housekeeping_hsp70`
- **Target behavior**: A 450 bp wildlife RNA contig (`k141_hsp70`) from an unsequenced host (*Myotis* bat) encodes a 150 aa conserved HSP70 nucleotide-binding domain (`pfam00012`). It has no `blastn` hit in `core_nt` (host transcript absent from `nt`), while `diamond blastp` matches fungal *Cryptococcus neoformans* HSP70 (94% AA id) and mammalian/protozoan HSP70 (92–93% AA id, within 0.94 of best bitscore).
- **Mode / CLI Flags**: `--mode wildlife --input_type rna --host Pteropus_alecto`
- **Synthetic Inputs**:
  - `blastn_nt.tsv`: empty for `k141_hsp70`.
  - `diamond_nr.tsv` (13-col outfmt 6, `qseqid=k141_hsp70_1`, `qlen=150`):
    - Hit 1: `sseqid=XP_567890.1`, `stitle="heat shock 70 kDa protein [Cryptococcus neoformans]"`, `pident=94.0`, `length=148`, `evalue=1e-85`, `bitscore=290`, `staxids=5207`
    - Hit 2: `sseqid=NP_005336.3`, `stitle="heat shock 70 kDa protein 1A [Homo sapiens]"`, `pident=93.3`, `length=148`, `evalue=1e-83`, `bitscore=284`, `staxids=9606`
    - Hit 3: `sseqid=XP_001609123.1`, `stitle="HSP70 [Babesia bovis]"`, `pident=92.0`, `length=148`, `evalue=1e-80`, `bitscore=276`, `staxids=5865`
  - `orf_map.tsv`: `k141_hsp70_1\t1\tk141_hsp70\t1\t1\t450\t+\t450\t150\tyes`
  - `cdd.tsv`: `k141_hsp70_1\t1\t148\tpfam00012\tHSP70 heat shock protein\t1e-60\t210\t88.0`
  - `taxonomy.tsv`: lineages for `5207` (Fungi/*Cryptococcus neoformans*), `9606` (Metazoa/*Homo sapiens*), `5865` (Apicomplexa/*Babesia bovis*).
- **Expected v2.0 Decision Engine Output**:
  - `final_assignment == "Eukaryota"`, `final_rank == "domain"`, `final_confidence == "low"`, `flags` contains `"conserved_housekeeping_domain:pfam00012"` and `"cross_phylum_homology_tie"`.
  - Organism summary MUST NOT report *Cryptococcus neoformans* or *Babesia bovis* as a detected pathogen.
- **Exact `assert` Invariants**:
  ```python
  assert row["final_rank"] in ("domain", "none")
  assert row["final_assignment"] != "Cryptococcus neoformans"
  assert row["final_confidence"] == "low"
  assert "conserved_housekeeping_domain:pfam00012" in row["flags"]
  assert "5207" not in reported_pathogen_taxids
  ```
```

---

### Category B — Host / EVE / Eukaryotic Bleed

#### FM-B1: Unsequenced / Non-Model Wildlife Host Exons Mimicking Fungi or Eukaryotic Parasites

##### (a) Biological / Technical Mechanism
In wildlife pathogen discovery (`--mode wildlife`), the sampled animal frequently lacks a reference genome (or has a fragmented draft assembly missing 10–30% of exons/UTRs, or a closely related proxy host is configured). Unmapped host mRNA or genomic exon fragments pass host subtraction and are translated/queried against `nr` (`clustered_nr`) and `nt`. Because Fungi and Metazoa are sister opisthokont clades and many eukaryotic housekeeping/signaling proteins (kinases, helicases, zinc fingers, collagens, proteasome subunits, cytochrome/mitochondrial proteins) are conserved across eukaryotes while unrepresented in `core_nt` for non-model mammals/birds/reptiles, `diamond blastp` matches fungal, protozoan, or helminth proteins in `nr` (especially when vertebrate homologs are missing from `clustered_nr` clusters or score slightly lower due to annotation gaps) [1, 4].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Rigid, 11-host config with no wildlife proxy/unsequenced handling:** `config_pathogen-disco.v1.3.1.sh` lines 38–48 hardcode 11 host Bowtie2 indices; if a non-model species (e.g., an unsequenced bat or passerine) is run against a proxy (`Pteropus_alecto` or `Anser_anser`), divergent host exons fail Bowtie2 `--very-sensitive-local` (`pathogen-disco.v1.3.1-A-filter.pbs` lines 256–257) and pass to MEGAHIT.
2. **Unconditional human HPRC Kraken2 on wildlife:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 280–285 run `kraken2 --db HPRC_db` even for non-human hosts, which removes exact 31-mer matches to human but misses divergent wildlife coding exons with synonymous SNPs.
3. **Prokaryotic Prodigal fragments eukaryotic ORFs:** `pathogen-disco.v1.3.1-B-assemble.pbs` line 70 runs `prodigal -p meta` (prokaryotic gene caller) on eukaryotic wildlife contigs, generating fragmented/frame-shifted short ORFs (50–120 aa) that can match fungal/parasite domains in `clustered_nr` with `evalue < 1e-5` (`D-diamond.pbs` line 48).
4. **Diamond-only fallback promotes eukaryotic mimics:** In `pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 1349–1359 (`reconcile_one`), if `nt_classified` is False (host genome not in `core_nt`) and `diamond` hits a fungal or protozoan protein with `nr_conf == "medium"` or `"high"`, `final_method` becomes `"diamond_only"` with `final_confidence == "medium"` or `"high"`—promoting a wildlife host exon directly into a fungal/parasite call!
5. **No vertebrate/metazoan vs. fungal/parasite distinction in `E-summary.pbs` / `parse_mNGS.top10.awk`:** `parse_mNGS.top10.awk` line 104 buckets all `Eukaryota` together (`best_k ~ /Eukaryota/`), mixing host exons, fungi, and parasites.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Trusting `diamond_only` calls for Eukaryota):** Allowing `diamond_only` assignments (without `nt` nucleotide support or host-clade exclusion) to report `Fungi` or `Metazoa`/`Apicomplexa`/`Nematoda` at species/genus level in `--mode wildlife` causes massive false-positive fungal/parasite alerts whenever an unsequenced host exon hits `nr`.
- **Pitfall 2 (Filtering all Metazoa hits unconditionally):** In `--mode wildlife`, blindly discarding all `Metazoa` contigs would discard true **helminth** (Nematoda, Platyhelminthes) and **arthropod** ectoparasite signals! Host filtering must distinguish **host-class/order clade** (e.g., Mammalia/Aves/Reptilia/Actinopterygii matching `expected_host_class`) from target parasite phyla (Apicomplexa, Euglenozoa, Nematoda, Platyhelminthes).

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Six-frame / Eukaryotic-aware host-exon screen in `--mode wildlife`:** Before accepting any non-viral `Eukaryota` call, screen candidate contigs with `blastx`/`diamond blastx` (6-frame, avoiding Prodigal intron/frameshift bias) against a curated **Vertebrate/Metazoan Host-Class Protein Panel** (or check `diamond` near-best hits within `0.85 * best_bitscore`, not just `0.90`, for any `Chordata` / `expected_host_phylum` hit!).
2. **Mandatory `diamond_only` eukaryotic quarantine rule:**
   - Any contig assigned to `Fungi` or `Eukaryotic Parasites` via `diamond_only` (zero qualifying `core_nt` support) **or** where `Chordata`/`Metazoa` (host phylum) appears within `0.85 * best_bitscore` in `nr`:
     - **MUST** be flagged `suspected_unsequenced_host_exon`, capped at `final_confidence = "low"`, and quarantined from `CONFIRMED_PATHOGEN` / `PROBABLE_PATHOGEN`.
   - True fungal/parasite promotion in `--mode wildlife` requires **either** (i) `nt_pident >= 90%` & `nt_qcov >= 0.50` to a verified fungal/parasite locus (with no host-clade hit within `0.90 * best_bitscore` and no human/host GenBank contamination flag), **or** (ii) >=2 independent contigs including a non-housekeeping, clade-specific fungal/parasite marker (e.g., chitin synthase, ergosterol biosynthesis, apicoplast gene, kinetoplastid maxicircle/minicircle, ITS with non-host structure).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_b1_wildlife_unsequenced_host_exon`)
```markdown
### Fixture: `fm_b1_wildlife_unsequenced_host_exon`
- **Target behavior**: A 600 bp contig (`k141_bat_exon`) from an unsequenced microbat (*Chalinolobus gouldii*, host config proxy `Pteropus_alecto`) has no `blastn` hit in `core_nt` (genome unsequenced), while Prodigal/DIAMOND hits *Aspergillus fumigatus* zinc-finger protein at `bitscore=210, pident=78.0%` and *Myotis lucifugus* (bat) at `bitscore=195, pident=75.0%` (ratio `195/210 = 0.928`, or `182/210 = 0.867` below `0.90` `nr_rel_bitscore`!).
- **Mode / CLI Flags**: `--mode wildlife --input_type rna --host Pteropus_alecto --expected-host-class Mammalia`
- **Synthetic Inputs**:
  - `blastn_nt.tsv`: empty for `k141_bat_exon`.
  - `diamond_nr.tsv` (`qseqid=k141_bat_exon_1`, `qlen=180`):
    - Hit 1: `sseqid=XP_751001.1`, `stitle="C2H2 zinc finger protein [Aspergillus fumigatus]"`, `pident=78.0`, `length=160`, `evalue=2e-55`, `bitscore=210`, `staxids=746128`
    - Hit 2: `sseqid=XP_006090001.1`, `stitle="zinc finger protein 123 [Myotis lucifugus]"`, `pident=75.0`, `length=158`, `evalue=1e-48`, `bitscore=182`, `staxids=59463`
  - `orf_map.tsv`: `k141_bat_exon_1\t1\tk141_bat_exon\t1\t1\t540\t+\t540\t180\tyes`
  - `taxonomy.tsv`: `746128` (Fungi/*Aspergillus fumigatus*) and `59463` (Chordata/Mammalia/*Myotis lucifugus*).
- **Expected v2.0 Decision Engine Output**:
  - Even though Hit 2 (`bitscore=182`) is `< 0.90 * 210` (`189`), the expanded host-bleed window (`>= 0.85 * 210 = 178.5`) detects `Mammalia` (`59463`), AND `nt` has zero fungal nucleotide evidence (`diamond_only`).
  - `final_confidence == "low"`, `flags` contains `"suspected_unsequenced_host_exon"` and `"diamond_only_eukaryote_uncorroborated"`.
  - Organism summary quarantines *Aspergillus fumigatus* (`call_tier == "QUARANTINED_HOST_BLEED"`).
- **Exact `assert` Invariants**:
  ```python
  assert row["final_confidence"] == "low"
  assert "suspected_unsequenced_host_exon" in row["flags"]
  assert organism_summary["746128"]["call_tier"] == "QUARANTINED_HOST_BLEED"
  assert organism_summary["746128"]["reported_as_pathogen"] is False
  ```
```

---

#### FM-B2: Endogenous Viral Elements (EVEs) & Integrated Proviruses in DNA (and Transcribed EVEs in RNA)

##### (a) Biological / Technical Mechanism
Endogenous Viral Elements (EVEs)—both retroviral (ERVs/HERVs) and non-retroviral integrated viral sequences (e.g., endogenous bornaviruses, filoviruses, circoviruses, parvoviruses, and chromosomally integrated HHV-6 / ciHHV-6)—are embedded in germline chromosomes of humans and wildlife (bats, rodents, birds, arthropods) [5, 6]. In `--input_type dna`, sequencing total tissue/blood DNA captures integrated host EVEs at uniform ~1× diploid host depth, often with flanking host genomic DNA, frameshifts/internal stop codons ("genomic fossils"), or absence of active viral transcripts [5, 6]. Conversely, in `--input_type rna`, some EVEs are transcriptionally active from host promoters [5], whereas genuine exogenous DNA viruses (e.g., Adenovirus, Parvovirus, Circovirus, Herpesvirus) in `--input_type dna` lack flanking host chromosomes (unless actively integrating), show variable/elevated copy number relative to host single-copy genes, and maintain intact ORFs.

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **No DNA vs. RNA viral interpretation logic:** Neither `config_pathogen-disco.v1.3.1.sh`, `A-filter.pbs`, `E-summary.pbs`, nor `parse_mNGS.top10.awk` distinguishes `--input_type dna` from `--input_type rna`. An RNA-virus family hit (e.g., *Bornaviridae*, *Filoviridae*, *Flaviviridae*, *Retroviridae*) appearing in a **DNA-only** library (`--input_type dna`) is biologically impossible as a free replicating RNA genome unless reverse-transcribed/integrated as a DNA EVE—yet v1.3.1 reports it identically in `=== 5. Top 10 Viral Contigs (by TPM) ===` (`parse_mNGS.top10.awk` lines 180–189)!
2. **Host depletion may miss divergent wildlife EVEs or strip junction reads:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 256–270 use `bowtie2 --very-sensitive-local` + `samtools fastq -f 13`: if the wildlife host isn't the exact reference, EVEs pass straight into `assemble_nonhost`; if an exogenous integrating virus or EVE sits next to a host repeat, `-f 13` drops paired reads only when both mates fail to map.
3. **Viral override in `v2.1_lineage.py` actively hides host-EVE junctions!** Look at `pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 1275–1298 (`reconcile_one`): when `nt_viral != nr_viral` (e.g., one portion/ORF is viral and the other is host/bacterial!), lines 1277–1287 unconditionally prefer `nt_viral` if `nt_conf in ["medium", "high"]` (intended for prophages, though even there it emits `possible_phage_or_prophage_nt_with_bacterial_protein_hits`), and `collapse_orfs_to_contigs` (lines 844–850) allows a single dominant viral ORF (`dominance >= 0.70`) to label an entire contig as viral even when a flanking ORF is mammalian/host!
4. **No stop-codon/pseudogene check:** Prodigal (`B-assemble.pbs` line 70) silently splits a disrupted/pseudogenized EVE (containing internal stop codons) into two separate short ORFs `_1` and `_2`, hiding the frameshift/pseudogenization signature of an ancient EVE!

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Suppressing all RNA-virus hits in DNA mode without flagging EVEs):** Silently dropping RNA-virus hits in `--input_type dna` loses useful EVE/retrovirus discovery metadata; they should be **explicitly classified as `SUSPECTED_EVE_DNA`** (or `RETROVIRAL_PROVIAL_ELEMENT`), not silently deleted or falsely promoted as active exogenous RNA-virus infection.
- **Pitfall 2 (Filtering all Herpesvirus/Retrovirus hits as EVEs):** Genuine active exogenous DNA viruses (HSV-1, CMV, Adenovirus, Parvovirus B19, Hepatitis B) in `--input_type dna` MUST NOT be falsely discarded as EVEs; EVE classification must require objective structural/genomic evidence (RNA-virus realm `Riboviria` in a DNA library without reverse-transcriptase vector, OR flanking host sequence/transposon/LTR on the same contig, OR disrupted pseudogenized ORF with internal stops/frameshifts, OR uniform 1× host-ploidy depth).

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Input-type viral plausibility gate (`--input_type dna` vs `rna`):**
   - In `--input_type dna`, any viral contig whose ICTV lineage is a **non-retroviral RNA virus (`Riboviria` excluding `Pararnavirae`/`Retroviridae`)** MUST be flagged `rna_virus_in_dna_library_eve` and assigned `call_tier = "SUSPECTED_EVE"` (never `CONFIRMED_ACTIVE_VIRUS`).
2. **Host-junction & pseudogene EVE detector (both `dna` and `rna`):**
   - Inspect multi-HSP BLASTn (`-max_hsps >= 5`, NOT `-max_hsps 1`) and per-ORF DIAMOND/CDD results across the contig:
     - If a contig contains **both** a viral interval/ORF and a host/eukaryotic/transposon (`LINE`/`SINE`/`LTR`/`ERV`) interval/ORF (separated by <500 bp on the same contig) → flag `host_viral_junction_eve_or_chimera` and quarantine as `SUSPECTED_EVE` (or `CHIMERIC_CONTIG` if coverage steps >5× across junction).
     - If a viral alignment spans >=2 disrupted/frameshifted ORFs in the same viral gene with internal stop codons (`pseudogenized_viral_orf`) and contig depth matches host single-copy median (`0.5×–2.0×` host autosomal depth when available) → flag `pseudogenized_eve_candidate`, cap `final_confidence = "low"`.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_b2_eve_in_dna_library`)
```markdown
### Fixture: `fm_b2_eve_in_dna_library`
- **Target behavior**:
  - Case 1 (Non-retroviral RNA virus in DNA library): A 900 bp contig (`k141_bornavirus_eve`) in a `--input_type dna` wildlife bat tissue sample matches *Borna disease virus 1* (`Riboviria`, TaxID `186762`, `bitscore=620, pident=81%, qcov=0.75`) in `blastn`/`diamond`, with internal stop codons splitting the nucleoprotein alignment into two fragmented ORFs and flanking bat LINE-1 sequence at bases 700–900.
  - Case 2 (Genuine exogenous DNA virus control): A 2,400 bp contig (`k141_adenovirus`) in the same `--input_type dna` sample matches *Bat mastadenovirus* (`Varidnaviria`/`Adenoviridae`, TaxID `10535`, `bitscore=3200, pident=96%, qcov=0.98`) with 2 intact ORFs, no host flanking region, and 45× coverage.
- **Mode / CLI Flags**: `--mode wildlife --input_type dna --host Pteropus_alecto`
- **Synthetic Inputs**:
  - `blastn_nt.tsv` (multi-HSP):
    - `k141_bornavirus_eve`: HSP1 `qstart=1, qend=650, bitscore=620, pident=81.0, staxids=186762`; HSP2 `qstart=680, qend=900, bitscore=380, pident=92.0, staxids=9407` (*Pteropus alecto* LINE-1).
    - `k141_adenovirus`: HSP1 `qstart=1, qend=2400, bitscore=3200, pident=96.0, staxids=10535`.
  - `diamond_nr.tsv`: `k141_bornavirus_eve_1` -> `186762` (`qcov=0.95, bitscore=240`); `k141_adenovirus_1` & `_2` -> `10535` (`bitscore=600, 580`).
  - `taxonomy.tsv`: `186762` (Viruses/*Riboviria*/Bornaviridae/*Orthobornavirus*/*Borna disease virus 1*), `9407` (Eukaryota/Mammalia/*Pteropus alecto*), `10535` (Viruses/*Varidnaviria*/Adenoviridae/*Mastadenovirus*).
- **Expected v2.0 Decision Engine Output**:
  - `k141_bornavirus_eve`: `call_tier == "SUSPECTED_EVE"`, `final_confidence == "low"`, `flags` includes `"rna_virus_in_dna_library_eve"` and `"host_viral_junction_eve_or_chimera"`.
  - `k141_adenovirus`: `call_tier == "CONFIRMED_PATHOGEN"`, `final_confidence == "high"`, `final_assignment == "Bat mastadenovirus"` (must NOT be suppressed!).
- **Exact `assert` Invariants**:
  ```python
  assert eve_row["call_tier"] == "SUSPECTED_EVE"
  assert eve_row["final_confidence"] == "low"
  assert "rna_virus_in_dna_library_eve" in eve_row["flags"]
  assert "host_viral_junction_eve_or_chimera" in eve_row["flags"]
  assert adeno_row["call_tier"] == "CONFIRMED_PATHOGEN"
  assert adeno_row["final_confidence"] == "high"
  ```
```

---

#### FM-B3: Over-Aggressive Host Depletion Stripping Genuine Fungal, Parasite, or Conserved Pathogen Reads

##### (a) Biological / Technical Mechanism
Human and vertebrate host genomes share ultra-conserved eukaryotic orthologs with fungal and protozoan/helminth pathogens (e.g., $\alpha$/$\beta$-tubulin, actin, ubiquitin, histones, HSP70/HSP90, calmodulin, mitochondrial 12S/16S/COI regions, and rRNA repeats) as well as embedded endogenous retroviral/bacterial-contamination segments inside non-curated draft wildlife host genomes (`GCA_*` assemblies in `config_pathogen-disco.v1.3.1.sh` lines 38–48). Using `--very-sensitive-local` in Bowtie2 (which permits short 20 bp local seeds and soft-clipping of mismatches at both ends) plus paired-mate exclusion (`-f 13`), followed by k-mer classification against a 47-genome human pangenome (`HPRC_db`), can strip genuine *Candida*, *Aspergillus*, *Toxoplasma*, *Plasmodium*, or *Leishmania* reads—and if a wildlife draft host genome (`GCA_*`) contains misassembled bacterial/viral contigs, host depletion removes the pathogen itself!

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Local soft-clipped Bowtie2 host alignment:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 256–260 run `bowtie2 -x "${db2}/bowtie2/${host}/${host}" --very-sensitive-local`. Unlike `--end-to-end`, `--very-sensitive-local` triggers an alignment whenever a local ~22–30 bp seed matches with high local score even if 70% of the 150 bp read is divergent fungal/parasite sequence!
2. **All-or-nothing mate-pair drop (`-f 13`):** Lines 266–270 extract unmapped pairs using `samtools fastq -n -f 13 -F 256` (`0x1 | 0x4 | 0x8`). If R1 hits a short conserved 28 bp exon/motif locally while R2 is uniquely *Aspergillus* or *Toxoplasma*, **both R1 and R2 are discarded**!
3. **Unconditional HPRC Kraken2 filter:** Lines 280–285 run `kraken2 --db "${db}/kraken2/HPRC_db"` and keep only `--unclassified-out`, discarding any read with even a single 31-mer hit to the Human Pangenome Reference Consortium DB—even in wildlife samples or eukaryotic parasite targets where conserved histone/actin/ubiquitin 31-mers overlap.
4. **No pathogen-rescue or host-DB contamination audit:** Read pairs removed by host depletion are never audited for conserved eukaryotic pathogen rescue, and `config_pathogen-disco.v1.3.1.sh` lines 38–41, 43–44, and 48 include unscreened GenBank draft assemblies (`GCA_*`, e.g., `GCA_964211835.1`, `GCA_040207695.1`, `GCA_009823435.2`, `GCA_041053225.1`; while line 45 uses RefSeq `GCF_000325575.1`) that have not been validated as free of bacterial/viral contaminants [7].

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Switching to `--end-to-end` without sensitivity tuning):** Blindly changing Bowtie2 to strict `--end-to-end` globally leaks 5–20% more host adapter-clipped or spliced mRNA reads (spanning exon-exon splice junctions!) in `--input_type rna` samples, flooding MEGAHIT with host mRNA.
- **Pitfall 2 (Disabling host depletion altogether for fungi/parasites):** Skipping host depletion causes massive compute blowup and assembly chimeras in 99%-host clinical CSF/blood. Instead, host depletion must use **junction-aware/end-to-end or minimum aligned-fraction/identity gating** plus **contaminant-scrubbed host references** and **targeted decoy-protected pathogen preservation**.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Strict alignment-coverage host filter (replacing unconstrained `--very-sensitive-local`):**
   - For `--input_type dna`: Use Bowtie2 `--end-to-end` (or require aligned length `>= 0.70 * read_length` AND `NM / aligned_len <= 0.08` via BAM CIGAR/NM filter) before declaring a read "host".
   - For `--input_type rna`: Align against a splice-aware host index (`HISAT2`/`STAR`) or retain `--very-sensitive-local` **ONLY** if `aligned_len >= 0.65 * read_len` OR spliced across known host exons; discard local alignments `< 50 bp` aligned length!
   - **Pair retention:** Discard a pair as host only if **both** mates meet host alignment criteria (or one mate meets strict >=90% end-to-end host match and the other mate is low-quality/adapter); if one mate matches host weakly (<70% aligned) and the other mate does not map to host, keep as `host_junction_or_conserved_candidate` for downstream classification.
2. **Host-reference FCS pre-audit & Kraken2 HPRC gating:**
   - All host reference indices (`db2/bowtie2/${host}`) MUST pass NCBI FCS-GX / UniVec contaminant screening before deployment.
   - `HPRC_db` Kraken2 depletion MUST require `>= 3` distinct 31-mer hits (`--minimum-hit-groups 3`) or be skipped in `--mode wildlife` unless human contamination QC is explicitly requested as a post-assembly tag rather than pre-assembly hard drop.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_b3_over_aggressive_host_depletion`)
```markdown
### Fixture: `fm_b3_over_aggressive_host_depletion`
- **Target behavior**: Simulate 20 synthetic paired-end 150 bp reads from *Toxoplasma gondii* (TaxID `5811`) dense granule/surface antigen (`GRA1`) and conserved $\beta$-tubulin (`TUB1`) genes, where `TUB1` shares a 32 bp exact match (1× 31-mer) and a 38 bp local Bowtie2 alignment (`AS` local match on bases 1–38, 112 bp soft-clipped mismatch) against `Homo_sapiens` chromosome 6, while R2 has 0% host identity.
- **Mode / CLI Flags**: `--mode clinical --input_type rna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `reads_R1.fastq` / `reads_R2.fastq`: 10 pairs from *T. gondii* `TUB1` (38 bp local host similarity at 5' end of R1; remaining 112 bp of R1 and all 150 bp of R2 specific to `5811`) + 10 pairs from *T. gondii* `GRA1` (0 bp host similarity) + 50 pairs pure *Homo sapiens* `ACTB` (150 bp 100% match).
  - Simulated host alignment BAM (`host_mapped.bam`):
    - Pure *H. sapiens* pairs: R1 & R2 `CIGAR=150M`, `NM:i:0`, `aligned_fraction=1.0`.
    - *T. gondii* `TUB1` pairs: R1 `CIGAR=38M112S`, `NM:i:0`, `aligned_fraction=0.253 (<0.65)`; R2 unmapped (`flag=0x4`).
    - HPRC Kraken2 simulation: `TUB1` R1 has `K:9606:2` (1 hit group on 32 bp) + `K:0:88`.
- **Expected v2.0 Decision Engine / Host-Filter Output**:
  - Pure *H. sapiens* pairs (`50/50`): depleted (`retained == False`).
  - *T. gondii* `TUB1` pairs (`10/10`): **retained** (`retained == True`) because `aligned_fraction = 0.253 < 0.65` and Kraken2 hit groups `< 3`.
  - *T. gondii* `GRA1` pairs (`10/10`): **retained**.
- **Exact `assert` Invariants**:
  ```python
  assert retained_read_ids.issuperset(toxoplasma_tub1_ids)
  assert retained_read_ids.issuperset(toxoplasma_gra1_ids)
  assert len(retained_read_ids.intersection(human_actb_ids)) == 0
  ```
```

---

### Category C — Database Pollution & Synthetic Artifacts

#### FM-C1: Misannotated GenBank / `nt` / `nr` Records (Host-Contaminated Microbial & Parasite Assemblies)

##### (a) Biological / Technical Mechanism
Large-scale forensic scans of public repositories revealed that **2,250+ RefSeq bacterial/archaeal genomes** contain human DNA contamination—generating **>3,400 spurious "microbial" proteins** in `nr`/TrEMBL [8]—and **>2,000,000 entries in GenBank** suffer from cross-species, human, mouse, or vector contamination [7]. When residual host reads (especially from centromeric/pericentromeric satellites, Alu/LINE repeats, or unsequenced wildlife hosts) escape host depletion and align to a contaminated bacterial, fungal, or protozoan GenBank contig (e.g., *Plasmodium*, *Toxoplasma*, *Neisseria*, *Cutibacterium*, or *Mycobacterium* draft assemblies containing human DNA), `core_nt` and `clustered_nr` return 98–100% identity hits to a high-consequence pathogen!

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Unscreened `core_nt` and `clustered_nr` queries:** `pathogen-disco.v1.3.1-C-blast.pbs` line 45 queries `core_nt` directly with no negative-taxid exclusion list or post-hit host-repeat screen, and `pathogen-disco.v1.3.1-D-diamond.pbs` line 44 queries `clustered_nr.dmnd`. Notably, `clustered_nr` clusters 90%-identical proteins under a single representative title/taxid: if a spurious human-derived protein in a bacterial draft genome sits alone or becomes cluster representative, its entire cluster carries the bacterial TaxID [8]!
2. **Winner-take-all & missing host-contradiction check:** `pathogen-disco.v1.3.1-E-summary.pbs` lines 84 and 114 take the single highest-bitscore hit. Even in `pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 621–683, if a human/mouse repeat aligns to a contaminated *Toxoplasma gondii* GenBank contig at `bitscore=550` while *Homo sapiens* T2T-CHM13v2.0 was either depleted upstream or scores `bitscore=490` (`< 0.90 * 550 = 495`), `weighted_consensus_for_hits` assigns `100%` support to *Toxoplasma gondii* with **`final_confidence = "high"`**!
3. **No single-contig / low-breadth suspicion flag:** Neither `E-summary.pbs`, `merge_outputs.py`, nor `v2.1_lineage.py` checks whether a pathogen call is supported by only a single short contig matching a known eukaryotic repeat / spurious-protein accession or lacking corroborating pathogen-specific housekeeping/core loci.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Relying purely on NCBI FCS-cleaned RefSeq without `nt`/`nr` fallback):** Restricting v2.0 exclusively to RefSeq reference genomes fixes GenBank contamination but blinds the pipeline to novel wildlife viruses and uncultured bacteria present only in `nt`/`nr`.
- **Pitfall 2 (Assuming upstream Bowtie2 + HPRC removes 100% of host DNA):** Wildlife hosts or somatic/repetitive/microsatellite host sequences not in `T2T-CHM13` or proxy assemblies still slip through to `core_nt` and match contaminated microbial GenBank scaffolds.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Post-assembly Host/Repeat/FCS Blacklist Screen:** Screen all assembled non-host contigs against: (i) a **Host & Mammalian Repeat/Satellite Database** (Dfam/RepeatMasker + T2T-CHM13 + RefSeq representative mammals/birds) at relaxed BLASTn/Minimap2 sensitivity (`>=80%` id over `>=100 bp`), and (ii) a versioned **Known Contaminated Accession / Spurious-Protein Blocklist** (derived from NCBI FCS-GX / Breitwieser et al. / Steinegger & Salzberg datasets).
2. **Contaminated-record rejection & single-locus quorum:**
   - Any BLASTn/DIAMOND hit whose `sseqid` is on the Contaminated Accession Blocklist **OR** whose aligned query region has `>=85%` identity to a vertebrate repeat/host sequence (`host_repeat_overlap == True`) MUST be **excluded** from taxonomic voting (logged under `filtered_contaminant_hits`, not counted as pathogen evidence).
   - Additionally, any bacterial/fungal/parasite species supported by **only 1 short contig (`<1000 bp`)** whose `core_nt` hit is to an unplaced draft WGS contig (`GCA_*` / unverified `scaffold`) while the pathogen's RefSeq complete/representative genome has **zero hits** → MUST be flagged `unverified_draft_contig_only`, capped at `final_confidence = "low"`, and blocked from `CONFIRMED_PATHOGEN`.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_c1_genbank_contaminated_microbial_entry`)
```markdown
### Fixture: `fm_c1_genbank_host_contaminated_entry`
- **Target behavior**: A 380 bp human pericentromeric/Alu-junction read-assembled contig (`k141_alu_leak`) escapes Bowtie2 and matches a known human-contaminated *Neisseria gonorrhoeae* draft GenBank scaffold (`NZ_JABC01000099.1`, TaxID `485`) at `99.5%` identity (`bitscore=695`), while also matching *Homo sapiens* satellite/Alu at `91%` identity (`bitscore=590`, `< 0.90 * 695`) OR matching a blocklisted spurious protein in `nr`, with zero hits to *N. gonorrhoeae* RefSeq complete genome `NC_002946.2`.
- **Mode / CLI Flags**: `--mode clinical --input_type dna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `blastn_nt.tsv`:
    - Row 1: `k141_alu_leak`, `qlen=380`, `sseqid=NZ_JABC01000099.1`, `stitle="Neisseria gonorrhoeae strain X contig99, whole genome shotgun sequence"`, `pident=99.5`, `length=380`, `evalue=0.0`, `bitscore=695`, `staxids=485`
    - Row 2: `k141_alu_leak`, `qlen=380`, `sseqid=CP068277.2`, `stitle="Homo sapiens isolate CHM13 chromosome 1"`, `pident=91.0`, `length=375`, `evalue=1e-160`, `bitscore=590`, `staxids=9606`
  - `contaminant_blocklist.tsv`: contains `NZ_JABC01000099.1\thuman_alu_contamination` (and/or `repeat_screen.tsv` tags `k141_alu_leak` with `AluSx` Dfam match `>= 85%` coverage).
  - `taxonomy.tsv`: `485` (Bacteria/*Neisseria gonorrhoeae*), `9606` (Eukaryota/*Homo sapiens*).
- **Expected v2.0 Decision Engine Output**:
  - `NZ_JABC01000099.1` is filtered/discounted; `k141_alu_leak` resolves to `Homo sapiens` (or `QUARANTINED_HOST_CONTAMINANT` / `unclassified_contaminant`), NEVER `Neisseria gonorrhoeae`.
  - Organism summary for TaxID `485`: absent or `call_tier == "REJECTED_DB_CONTAMINATION"`.
- **Exact `assert` Invariants**:
  ```python
  assert row["final_assignment"] != "Neisseria gonorrhoeae"
  assert "485" not in confirmed_or_probable_taxids
  assert "db_contaminant_or_host_repeat" in row["flags"]
  ```
```

---

#### FM-C2: Vector / Plasmid Constructs (CMV/SV40 Promoters, AMR Markers, Cloning Tags)

##### (a) Biological / Technical Mechanism
Laboratory plasmids, cloning vectors (e.g., pUC19, pET28a, pcDNA3.1), and viral expression vectors contain chimeric synthetic cassettes combining: (i) **mammalian viral promoters/enhancers** (Cytomegalovirus `CMV` immediate-early promoter, `SV40` promoter/ori, `WPRE` woodchuck hepatitis virus post-transcriptional regulatory element, HIV `LTR`s in lentiviral backbones), (ii) **bacterial antibiotic resistance genes** (`bla`/TEM-1 *ampR*, *kanR*, *tetR*), and (iii) **fusion tags** (GFP, His6, FLAG) [9]. Trace plasmid DNA in recombinant enzyme preparations (Taq/RTase/DNase produced in *E. coli* or HEK293), laboratory surfaces, or viral vector reagents frequently enters mNGS libraries [9]. In downstream classification, a single cloning vector contig triggers **false-positive CMV, SV40, HIV, or *E. coli* / AMR pathogen alerts**!

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Zero vector/UniVec filtering in `A-filter.pbs`:** `pathogen-disco.v1.3.1-A-filter.pbs` performs adapter trimming (`fastp`, line 65), DUST filtering (`prinseq++`, line 79), rRNA filtering (`sortmerna`, line 97), and host filtering (`bowtie2` + `HPRC_db`, lines 256–292)—there is **no UniVec or synthetic vector depletion step**.
2. **`amrfinder` flags vector AMR genes without vector context:** `pathogen-disco.v1.3.1-C-blast.pbs` lines 34–38 run `amrfinder --nucleotide ... --plus` on all nonhost contigs, which calls `blaTEM-1` or `aph(3')-Ia` on cloning vector contigs as real AMR detections without checking if the contig is a synthetic cloning vector.
3. **`BAD_TITLE_TERMS` in `v2.1_lineage.py` ONLY emits a passive warning—it never blocks vector calls!** Look at `pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 62–69 (`BAD_TITLE_TERMS = ["synthetic construct", "cloning vector", "expression vector", "patent", "vector", "plasmid"]`) and lines 577–579 (`make_hit_warning`). `weighted_consensus_for_hits` (lines 624–696) does **not** filter or down-weight `BAD_TITLE_TERMS`! Worse, a CMV-promoter hit inside an expression vector often aligns to *Human betaherpesvirus 5* (CMV, TaxID `10359`) at `bitscore=900` alongside `Cloning vector pcDNA3.1` (TaxID `28448` / `32630` *synthetic construct*) at `bitscore=1200`. When the vector sequence (`taxid=32630`) is missing from a narrow pathogen taxonomy TSV or has slightly lower `bitscore` on a partial viral-promoter contig, CMV (`10359`) wins with `final_confidence = "high"`! Conversely, `"plasmid"` in `BAD_TITLE_TERMS` mislabels true clinical bacterial plasmids (e.g., *Klebsiella pneumoniae* `pKPC-2`) with `bad_or_vector_like_top_title`!

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Blanket exclusion of all hits containing the word `"plasmid"`):** Natural bacterial virulence and AMR plasmids (*K. pneumoniae* `pKPC`, *Bacillus anthracis* `pXO1`/`pXO2`, *Yersinia pestis* `pMT1`) contain `"plasmid"` in their GenBank `stitle`. Dropping `"plasmid"` blindly creates catastrophic false negatives for clinical bacteriology!
- **Pitfall 2 (Filtering by `stitle` regex alone instead of UniVec/TaxID alignment):** Many vector backbones deposited as patent or synthetic entries lack the exact substring `"cloning vector"` in `stitle`, or viral promoters match authentic *Cytomegalovirus*/*Lentivirus* RefSeq entries cleanly in `blastn` if UniVec is not checked first.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Dedicated UniVec / Vector Screening Pass (Post-Assembly & Pre-Consensus):**
   - Align all assembled contigs (and reads matching viral promoters) against **NCBI UniVec** (`UniVec_Core`) + synthetic vector backbone panel (`pUC`/`pET`/`pcDNA`/`pLKO`/adenoviral/lentiviral packaging cassettes) AND check NCBI TaxID `32630` (*synthetic construct*) / `28384` (*other sequences*) / `12908` (*unclassified sequences*) / `81077` (*artificial sequences*).
2. **Vector-Promoter Quarantine Rule:**
   - Distinguish **cloning/expression vectors** (`UniVec` match `>= 90%` id over `>= 60 bp`, OR top-5% bitscore hits include TaxID `32630`/`81077` or `stitle` matches `cloning vector|expression vector|synthetic construct|shuttle vector|artificial sequence`) from **natural bacterial plasmids** (non-UniVec replicons belonging to a true bacterial TaxID with no synthetic/eukaryotic-promoter cassette).
   - Any contig overlapping a cloning/expression vector or containing a viral promoter (`CMV`, `SV40`, `WPRE`, `RSV`) adjacent to a UniVec/vector backbone (`ori`/`ampR`/`kanR`/MCS) MUST be assigned `call_tier = "QUARANTINED_VECTOR_ARTIFACT"`, `final_confidence = "none"`, and **blocked** from `amrfinder` clinical AMR reporting and viral pathogen reporting.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_c2_expression_vector_cmv_promoter`)
```markdown
### Fixture: `fm_c2_expression_vector_cmv_promoter`
- **Target behavior**:
  - Case 1 (Vector artifact): A 1,100 bp contig (`k141_pcdna_cmv`) contains bases 1–550 matching *Human betaherpesvirus 5* (CMV immediate-early promoter, TaxID `10359`) and bases 551–1100 matching UniVec `pUC ori` + `bla` ampicillin resistance (`Cloning vector pcDNA3.1`, TaxID `32630`, *synthetic construct*).
  - Case 2 (Natural bacterial AMR plasmid control): A 2,200 bp contig (`k141_kp_plasmid`) matches *Klebsiella pneumoniae* plasmid `pKPC` (TaxID `573`, `bitscore=3900, pident=99.8%`) with zero UniVec hits and zero TaxID `32630`/`81077` hits.
- **Mode / CLI Flags**: `--mode clinical --input_type dna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `univec_blastn.tsv`: `k141_pcdna_cmv` matches `gnl|uv|U13850.1` (`pident=99.2, length=540, qstart=551, qend=1090`); `k141_kp_plasmid` has 0 UniVec hits.
  - `blastn_nt.tsv`:
    - `k141_pcdna_cmv`: HSP1 `qstart=1, qend=1100, bitscore=2000, pident=99.5, staxids=32630, stitle="Expression vector pcDNA3.1-GFP, complete sequence"`; HSP2 `qstart=1, qend=550, bitscore=1010, pident=99.8, staxids=10359, stitle="Human betaherpesvirus 5 strain Merlin, complete genome"`.
    - `k141_kp_plasmid`: `qstart=1, qend=2200, bitscore=3900, pident=99.8, staxids=573, stitle="Klebsiella pneumoniae strain X plasmid pKPC-2, complete sequence"`.
  - `taxonomy.tsv`: `32630` (other sequences/*synthetic construct*), `10359` (Viruses/*Human betaherpesvirus 5*), `573` (Bacteria/*Klebsiella pneumoniae*).
- **Expected v2.0 Decision Engine Output**:
  - `k141_pcdna_cmv`: `call_tier == "QUARANTINED_VECTOR_ARTIFACT"`, `final_assignment == "synthetic_vector_artifact"`, `10359` (CMV) is **NOT** reported as a viral pathogen, and any `amrfinder` `blaTEM` call on `k141_pcdna_cmv` is suppressed (`amr_suppressed_vector=True`).
  - `k141_kp_plasmid`: `call_tier == "CONFIRMED_PATHOGEN"` (or `"PROBABLE_PATHOGEN"`), `final_assignment == "Klebsiella pneumoniae"`, `amr_suppressed_vector is False`.
- **Exact `assert` Invariants**:
  ```python
  assert cmv_vec_row["call_tier"] == "QUARANTINED_VECTOR_ARTIFACT"
  assert "10359" not in reported_pathogen_taxids
  assert cmv_vec_row["amr_suppressed_vector"] is True
  assert kp_plasmid_row["final_assignment"] == "Klebsiella pneumoniae"
  assert kp_plasmid_row["call_tier"] != "QUARANTINED_VECTOR_ARTIFACT"
  assert kp_plasmid_row["amr_suppressed_vector"] is False
  ```
```

---

#### FM-C3: PhiX174, Synthetic ERCC/Spike-Ins, Adapter Read-Through & Poly-A / Homopolymer Artifacts

##### (a) Biological / Technical Mechanism
1. **PhiX174 (`NC_001422.1`):** Routinely spiked at 1–20% into Illumina flow cells for cluster diversity; residual demultiplexing bleed, barcode-free cluster proximity, or carryover introduces PhiX174 reads into clinical/wildlife FASTQs [9].
2. **ERCC / SIRV RNA spike-ins:** External RNA Controls Consortium (ERCC) synthetic spike-in RNAs (92 artificial polyadenylated transcripts) are frequently added to RNA-seq libraries; if not depleted, they assemble into high-TPM contigs annotated as `synthetic construct` (`32630`) or chimeric vector sequences.
3. **Adapter read-through & poly-A / poly-G homopolymer artifacts:** Two-color Illumina chemistry (NextSeq/NovaSeq) emits bright `GGGGGG...` poly-G tails when sequencing terminates early or reads past short inserts; eukaryotic mRNA carries long `AAAAAA...` poly-A tails. Low-complexity tails that attach to short 40–60 bp unique sequence pass `prinseq++ -lc_dust 0.5` whole-read DUST scoring and create spurious BLAST extensions or artificial MEGAHIT contig bridges!

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **No PhiX174 or ERCC depletion in `A-filter.pbs`:** `pathogen-disco.v1.3.1-A-filter.pbs` never maps reads against PhiX174 (`NC_001422.1`) or ERCC92. Consequently, PhiX174 assembles cleanly in `B-assemble.pbs` into high-TPM contigs that dominate `=== 5. Top 10 Viral Contigs (by TPM) ===` in `parse_mNGS.top10.awk` lines 180–189 (`Escherichia phage phiX174`), pushing real lower-TPM viruses out of the Top 10!
2. **Missing `fastp` poly-G / poly-X tail trimming:** `pathogen-disco.v1.3.1-A-filter.pbs` line 65 runs `fastp --thread "${t}" --detect_adapter_for_pe --qualified_quality_phred 15 --unqualified_percent_limit 25 --length_required 50 --dedup`, **omitting** `--trim_poly_g` and `--trim_poly_x`! Only whole-read `prinseq++ -lc_dust 0.5` (line 79) runs afterward, which lets reads with a 60 bp biological prefix + 90 bp poly-A/poly-G tail pass (global DUST score < 0.5) and injects homopolymer tails into MEGAHIT.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Filtering all `Microviridae` / phage hits instead of exact PhiX174):** Broadly removing `Microviridae` suppresses legitimate enteric/environmental ssDNA microviruses in wildlife fecal viromics; filtering must target exact **PhiX174 (`NC_001422.1`, >=98% identity)** and exact **ERCC92** sequences, while logging removed read counts in QC metrics.
- **Pitfall 2 (Forgetting to re-check `--length_required` AFTER poly-A/poly-G trimming):** If `fastp` trims a 110 bp poly-G tail from a 150 bp read leaving a 40 bp stub without enforcing post-trim `--length_required 50`, short fragments cause non-specific k-mer matches in Kraken2/BLAST.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Mandatory `fastp` poly-G/poly-X & adapter pass:** Enable `--trim_poly_g --trim_poly_x --poly_g_min_len 10 --poly_x_min_len 10 --length_required 50` in QC trimming, followed by per-read complexity filtering (`DUST` / entropy).
2. **Pre-assembly & post-assembly PhiX174 / ERCC92 / Illumina-adapter screen:**
   - Map QC-passed reads against `PhiX174 (NC_001422.1)` + `ERCC92` (requiring `>=95%` identity over `>=80%` read length) and log exact counts (`phix_reads_removed`, `ercc_reads_removed`, `ercc_correlation` QC metric if spike-in expected).
   - Post-assembly defense-in-depth: Any contig matching `PhiX174` (`NC_001422.1` or TaxID `10847`/`2844188` at `>=95%` id) or `ERCC-*` (`>=95%` id) MUST be flagged `QUARANTINED_SPIKEIN_ARTIFACT` and **excluded** from viral Top-N rankings and pathogen tables.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_c3_phix_ercc_polyg_artifacts`)
```markdown
### Fixture: `fm_c3_phix_ercc_polyg_artifacts`
- **Target behavior**:
  - Read set 1: 150 bp paired-end reads matching `PhiX174` (`NC_001422.1`, TaxID `10847`) and `ERCC-00002` (`32630`).
  - Read set 2: 150 bp paired-end read with 35 bp valid sequence + 115 bp NovaSeq `G` homopolymer tail (`poly_g_artifact`) — must be trimmed to 35 bp and discarded by `length >= 50`.
  - Contig fallback check: A residual PhiX174 contig (`k141_phix`, `tpm=45000.0`) enters summary alongside a real *Japanese encephalitis virus* contig (`k141_jev`, `tpm=120.0`, TaxID `11072`).
- **Mode / CLI Flags**: `--mode clinical --input_type rna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `reads`: 20 PhiX174 read pairs, 10 ERCC-00002 read pairs, 10 poly-G tail read pairs (`35 bp + 115*'G'`), 10 JEV read pairs.
  - `blastn_nt.tsv` (post-assembly fallback check):
    - `k141_phix`: `sseqid=NC_001422.1`, `pident=100.0`, `length=538`, `qlen=538`, `bitscore=995`, `staxids=10847`, `stitle="Enterobacteria phage phiX174, complete genome"`
    - `k141_jev`: `sseqid=NC_001437.1`, `pident=99.0`, `length=1200`, `qlen=1200`, `bitscore=2180`, `staxids=11072`, `stitle="Japanese encephalitis virus, complete genome"`
- **Expected v2.0 Decision Engine Output**:
  - Pre-assembly filter removes 100% of PhiX, ERCC, and short poly-G tail reads and logs exact `phix_reads_removed == 20`, `ercc_reads_removed == 10`, `polyx_length_dropped == 10`.
  - In post-assembly Decision Engine fallback test: `k141_phix` is tagged `QUARANTINED_SPIKEIN_ARTIFACT` and excluded from Top-N viral pathogens; `k141_jev` is ranked #1 (`CONFIRMED_PATHOGEN`).
- **Exact `assert` Invariants**:
  ```python
  assert qc_metrics["phix_reads_removed"] == 20
  assert qc_metrics["ercc_reads_removed"] == 10
  assert len(post_qc_reads_for_assembly) == 10  # only JEV retained
  assert phix_contig_row["call_tier"] == "QUARANTINED_SPIKEIN_ARTIFACT"
  assert viral_report_top_list[0]["taxid"] == "11072"
  assert "10847" not in [x["taxid"] for x in viral_report_top_list]
  ```
```

---

### Category D — Assembly, Library & Sample Artifacts

#### FM-D1: Chimeric Contigs (Assembler-Induced Cross-Kingdom or Host-Pathogen Fusions)

##### (a) Biological / Technical Mechanism
De novo short-read metagenomic assemblers like MEGAHIT build succinct de Bruijn graphs (SdBG) across shared $k$-mers [10, 11]. Whenever two distinct organisms share an identical $k$-mer ($\ge 21\text{–}141\text{ bp}$)—via conserved domains (rRNA, EF-Tu, HSP70), mobile genetic elements (transposons, IS elements, prophages), poly-A tails, or adapter remnants—MEGAHIT can erroneously join a host or bacterial genomic segment to a viral or fungal segment into a single chimeric contig [10, 11]. Such chimeras routinely escape contig-level N50 or CheckM checks and exhibit abrupt shifts in taxonomic identity and read-mapping depth across the fusion breakpoint [11, 12].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **BLAST `-max_hsps 1` blinds the pipeline to secondary contig intervals:** `pathogen-disco.v1.3.1-C-blast.pbs` line 48 passes `-max_hsps 1` to `blastn`. If a 2,000 bp contig has bases 1–1,200 matching *Escherichia coli* (bitscore 2,100) and bases 1,201–2,000 matching *SARS-CoV-2* or *Aspergillus* (bitscore 1,400), BLASTn only reports ONE HSP per subject—or if *E. coli* wins in `E-summary.pbs` line 84, the viral/fungal half is **100% invisible** (and vice versa if the viral half has higher bitscore!).
2. **DIAMOND `E-summary.pbs` collapses all ORFs to ONE winning ORF:** `pathogen-disco.v1.3.1-E-summary.pbs` line 106 (`sub(/_[0-9]+$/, "", $1)`) strips the Prodigal ORF suffix and line 114 overwrites `row[key]` with whichever single ORF has the highest bitscore. A 3-ORF chimera (`_1` = *Homo sapiens*, `_2` = *Pseudomonas*, `_3` = *Herpesvirus*) is labeled purely by the single largest ORF!
3. **`v2.1_lineage.py` ignores `qstart`/`qend` coordinates AND suppresses cross-kingdom chimeras:**
   - Although `read_blast` and `read_diamond` (`pathogen_disco_taxonomy_consensus_v2.1_lineage.py` lines 288–289, 312–313, 328) ingest `qstart`, `qend`, `sstart`, and `send`, those four columns are **never referenced anywhere else in the 1,607-line file**!
   - In `collapse_orfs_to_contigs` (lines 844–850), if ORF1 (`weight=750`) is viral and ORF2 (`weight=250`) is mammalian (`dominance = 0.75 >= 0.70`), `single_orf_dominant` assigns the **entire contig** to the virus!
   - Worse, in `reconcile_one` (lines 1275–1287), when `nt_viral != nr_viral` (e.g., `nt` hit the viral half with `nt_conf="high"` while `diamond` hit the bacterial/host half), line 1277 unconditionally returns the **viral assignment** (`nt_viral_or_phage_preferred_over_bacterial_protein_context`), and line 1300 (`if nt_conf == "high"`) overrides any cross-domain conflict with **`final_confidence = "high"`**!

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Discarding any contig where ORFs disagree):** True **bacteriophages carrying auxiliary metabolic genes** or **prophages** legitimately sit inside bacterial contigs, and genuine multi-gene contigs may have one divergent viral ORF plus one hypothetical ORF. Blindly discarding all multi-taxon contigs breaks phage/prophage detection. Instead, **spatial coordinate partitioning (`qstart..qend`) + read-depth step-change + paired-end spanning support** must distinguish an assembly chimera (two unrelated kingdoms joined at a junction with a read-depth discontinuity or zero bridging paired reads) from a true integrated prophage or taxonomic ambiguity.
- **Pitfall 2 (Using only `-max_hsps 1` in BLASTn):** Even with perfect Python chimera-detection logic, `-max_hsps 1` hides non-overlapping HSPs on the same contig if a subject hits twice, and `qstart..qend` windowing fails unless `blastn` outputs `-max_hsps 5` and retains non-overlapping HSPs across distinct query coordinates.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Multi-interval spatial coordinate analysis:**
   - Run `blastn` with `-max_hsps 5` (retaining `qstart qend sstart send`).
   - Partition every contig $\ge 500\text{ bp}$ into non-overlapping alignment intervals (from BLASTn HSPs and per-ORF DIAMOND calls, requiring interval length $\ge 150\text{ bp}$ / $\ge 50\text{ aa}$ and `bitscore >= 80`).
2. **Chimera trigger & confidence cap:**
   - If two non-overlapping intervals ($\text{overlap} < 50\text{ bp}$) on the same contig map unambiguously (`pident >= 85%` nt or `>= 60%` aa) to **different domains/kingdoms** (e.g., `Eukaryota` vs `Viruses`, `Bacteria` vs `Eukaryota`) **OR** different bacterial phyla without a known prophage/mobile-element signature:
     - Flag the contig `CHIMERIC_CONTIG_SPLIT_REQUIRED` (`is_chimeric = True`).
     - **Prohibit** `single_orf_dominant` (`>=0.70`) or `nt_conf == "high"` override (`v2.1_lineage.py` lines 846, 1300) from assigning `final_confidence = "high"` or `"medium"` to the unsplit contig!
     - Either split the contig at the inter-interval breakpoint (and require independent read-pair bridging $\ge 3$ proper pairs across the breakpoint before trusting either sub-contig) or quarantine the chimeric contig (`call_tier = "QUARANTINED_CHIMERA"`, `final_confidence = "low"`).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_d1_chimeric_contig_host_virus`)
```markdown
### Fixture: `fm_d1_chimeric_host_virus_contig`
- **Target behavior**: A 1,600 bp MEGAHIT contig (`k141_chimera`) joins bases 1–750 of *Homo sapiens* `LINE-1` / exon sequence (TaxID `9606`, `bitscore=1350`) to bases 751–1,600 of *Influenza A virus* PB2 (TaxID `11320`, `bitscore=1550`) across an `AAAA...` / shared 25-mer bridge, with read depth dropping from 120× (`1..750`) to 4× (`751..1600`) and 0 spanning pairs across base 750.
- **Mode / CLI Flags**: `--mode clinical --input_type rna --host Homo_sapiens`
- **Synthetic Inputs**:
  - `blastn_nt.tsv` (`qlen=1600`):
    - Row 1: `k141_chimera`, `qstart=751, qend=1600, pident=99.1, length=850, evalue=0.0, bitscore=1550, staxids=11320, stitle="Influenza A virus segment 1 PB2"`
    - Row 2: `k141_chimera`, `qstart=1, qend=750, pident=98.8, length=750, evalue=0.0, bitscore=1350, staxids=9606, stitle="Homo sapiens chromosome 4 sequence"`
  - `diamond_nr.tsv` (`orf_map`: `_1` at `1..750` `250aa`; `_2` at `751..1590` `280aa`):
    - `k141_chimera_1`: `qlen=250, pident=96.0, length=245, bitscore=480, staxids=9606`
    - `k141_chimera_2`: `qlen=280, pident=99.0, length=278, bitscore=560, staxids=11320`
  - `per_base_coverage.tsv`: median depth `1..750 = 120.0`, median depth `751..1600 = 4.0`, `spanning_pairs_at_750 = 0`.
  - `taxonomy.tsv`: `9606` (Eukaryota/*Homo sapiens*), `11320` (Viruses/*Influenza A virus*).
- **Expected v2.0 Decision Engine Output**:
  - Whole-contig row is flagged `is_chimeric == True`, `flags` contains `"cross_domain_chimeric_contig"` and `"coverage_breakpoint_detected"`.
  - Unsplit contig `final_confidence` MUST NOT be `"high"` (`<= "low"`).
  - If split-rescue is enabled: sub-contig `[1..750]` resolves to `Homo sapiens` (depleted/ignored), and sub-contig `[751..1600]` is evaluated strictly on its own 4× coverage & 0-chimera support (flagged `"derived_from_chimeric_split"` rather than blindly promoted to `"high"`).
- **Exact `assert` Invariants**:
  ```python
  assert row["is_chimeric"] is True
  assert "cross_domain_chimeric_contig" in row["flags"]
  assert row["final_confidence"] != "high"
  assert row["call_tier"] in ("QUARANTINED_CHIMERA", "SPLIT_LOW_CONFIDENCE")
  ```
```

---

#### FM-D2: Low-Abundance Unassembled Clinical Organisms (1–50 Reads in Sterile CSF / Blood)

##### (a) Biological / Technical Mechanism
In sterile clinical specimens—cerebrospinal fluid (CSF) in meningitis/encephalitis or plasma cell-free DNA in sepsis—true neuroinvasive or bloodstream pathogens (e.g., *Mycobacterium tuberculosis*, *Toxoplasma gondii*, *Cryptococcus*, enteroviruses, *Japanese encephalitis virus*, *Leptospira*) are frequently present at ultra-low titers yielding only **1–50 reads** out of 10–50 million host reads [3, 13]. At 1–50 non-overlapping or sparse reads (depth <1–2×), de novo assemblers like MEGAHIT fail to construct any contig $\ge 300\text{ bp}$ [3]. As Wilson et al. (2019, *NEJM*) and Chiu & Miller (2019, *Nature Reviews Genetics*) demonstrated, clinical mNGS pipelines that ignore sparse read-level detections produce false negatives on treatable, fatal CNS infections; conversely, reporting raw 1-read hits without negative-control (NTC) and k-mer/coverage dispersion checks floods clinicians with kitome/bleed noise [3, 13].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Hard 300 bp assembly cutoff drops sparse pathogens from ALL downstream annotation:** `pathogen-disco.v1.3.1-B-assemble.pbs` line 59 runs `megahit ... --min-contig-len 300`. Any organism with 1–50 scattered 150 bp reads that cannot bridge into a $\ge 300\text{ bp}$ contig is **absent** from `${i}_nonhost.contigs.fa`.
2. **Unassembled reads are NEVER BLASTed, DIAMOND-searched, or merged into final reports:**
   - `pathogen-disco.v1.3.1-B-assemble.pbs` lines 118–125 extract unmapped pairs (`_unassembled_1/2.fastq.gz`) and lines 138–150 run ONLY `kraken2 --db pluspf_20240319` + `ktImportTaxonomy`.
   - `C-blast.pbs`, `D-diamond.pbs`, `F-orf-cdd.pbs`, `E-summary.pbs`, `merge_outputs.py`, and `parse_mNGS.top10.awk` operate **exclusively** on assembled contigs (`_nonhost.contigs.fa`)!
   - Thus, 25 genuine *Mycobacterium tuberculosis* or *Naegleria fowleri* reads in a clinical CSF sample that fail to assemble into a 300 bp contig are **completely absent** from `pipeline-summary.tsv`, `pipeline-consolidated.tsv`, and `pipeline-top10.tsv`!
3. **Kraken2 `pluspf` misses divergent viruses & lacks read-level BLASTn/DIAMOND validation:** Even in the isolated `unassembled.kraken2.report`, Kraken2 exact 31-mer matching fails on divergent RNA viruses (`<85%` nt identity) and cannot distinguish true dispersed genomic reads from 1–20 reads piling up on a single 150 bp adapter/rRNA/kitome locus (`KrakenUniq` distinct minimizers are not computed).

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Promoting any pathogen with $\ge 1$ Kraken2 read directly into `CONFIRMED_PATHOGEN`):** Unfiltered read-level Kraken2 calls produce dozens of false positives per sample due to shared k-mers, index hopping (FM-D3), and reagent kitomes [3, 14].
- **Pitfall 2 (Running full `core_nt` BLASTn on millions of unassembled reads):** Sending all unassembled reads to `blastn` is computationally intractable and causes HPC walltime failure. Unassembled read rescue must be **pre-screened** (via `KrakenUniq`/Kraken2 distinct-minimizer count + targeted viral/clinical pathogen panel or dereplicated unique reads) and **verified** against NTC/batch background + sequence-complexity/read-dispersion checks.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Mandatory Unassembled Read-Rescue Track (especially in `--mode clinical`):**
   - Route unassembled non-host pairs to a **k-mer / unique-minimizer profiler** (e.g., Kraken2/KrakenUniq) AND targeted **DIAMOND `blastx` / Bowtie2** against a curated **Clinical/Wildlife Priority Pathogen Panel** (or deduplicated candidate reads).
2. **Strict Dispersion + NTC Ratio Gate for Unassembled Calls (`1–50 reads`):**
   - For an unassembled taxon with `read_pairs >= 3` (or `>= 1` for tier-1 sterile-site high-consequence agents e.g., *Rabies lyssavirus*, *Naegleria fowleri*, *Bacillus anthracis*, *M. tuberculosis* flagged as `HIGH_CONSEQUENCE_TRACE_ALERT`):
     - Require **spatial/genomic dispersion**: `distinct_kmer_positions / total_read_pairs >= 2.0` (or `>= 2` distinct non-overlapping genomic loci / distinct minimizer bins) so 20 PCR duplicates of a single 150 bp artifact cannot pass!
     - Require **NTC & batch-bleed clearance**: `sample_rpm >= 10 * ntc_rpm` (or `ntc_reads == 0`) AND pass the index-hopping threshold (FM-D3).
     - Validate candidate read pairs with read-level `blastn` (confirming `best_hit` is the target taxon, NOT host/vector/rRNA).
     - Integrate rescued taxa into the unified Decision Engine output JSON/TSV under `assembly_status = "unassembled_read_rescue"`, `call_tier = "PROBABLE_UNASSEMBLED"` (if `>= 5` dispersed validated pairs & clean NTC) or `"TRACE_ALERT_REVIEW"` (if `1–4` pairs).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_d2_low_abundance_unassembled_csf`)
```markdown
### Fixture: `fm_d2_low_abundance_unassembled_csf`
- **Target behavior**:
  - True signal: A sterile clinical CSF sample (`--mode clinical --input_type rna`) contains **12 non-overlapping paired-end reads** (24 mates) from *Japanese encephalitis virus* (JEV, TaxID `11072`) scattered across 12 distinct positions of the 10.9 kb genome (each <250 bp apart, zero overlaps $\ge k=21$, so MEGAHIT produces **0 JEV contigs**).
  - Noise control: The same unassembled pool also contains **15 PCR-duplicate reads** stacked at a single identical coordinate of kitome *Cutibacterium acnes* 16S rRNA (TaxID `1747`, also present at 12 reads in the paired NTC blank).
- **Mode / CLI Flags**: `--mode clinical --input_type rna --host Homo_sapiens --ntc-sample NTC_01`
- **Synthetic Inputs**:
  - `contigs.fa`: empty for JEV and *C. acnes* (0 assembled contigs for either).
  - `unassembled_reads`:
    - 12 read pairs mapping to 12 distinct 150 bp windows across `NC_001437.1` (JEV, distinct minimizers = 180, NTC JEV reads = 0, read-level BLASTn top hit = `11072`, `pident=98.7%`).
    - 15 identical read pairs mapping to bases `500..650` of `C. acnes` 16S rRNA (distinct minimizers = 15, NTC `C. acnes` RPM = 12.0 vs sample RPM = 15.0, ratio `1.25 < 10.0`).
- **Expected v2.0 Decision Engine Output**:
  - Unified summary includes JEV (`11072`): `assembly_status == "unassembled_read_rescue"`, `read_pairs == 12`, `call_tier == "PROBABLE_UNASSEMBLED"`, `flags` contains `"dispersed_genomic_reads"`.
  - *C. acnes* (`1747`) is suppressed/quarantined (`call_tier == "REJECTED_NTC_OR_CLONAL_STACK"`), `reported_as_pathogen is False`.
- **Exact `assert` Invariants**:
  ```python
  assert "11072" in unified_report_by_taxid
  jev = unified_report_by_taxid["11072"]
  assert jev["assembly_status"] == "unassembled_read_rescue"
  assert jev["call_tier"] == "PROBABLE_UNASSEMBLED"
  assert jev["read_pairs"] == 12
  assert "1747" not in confirmed_or_probable_taxids
  ```
```

---

#### FM-D3: Cross-Sample Index Hopping & Kitome Bleed in Multiplexed Batches

##### (a) Biological / Technical Mechanism
On patterned Illumina flow cells using Exclusion Amplification (ExAmp) chemistry (HiSeq 4000/X, NovaSeq 6000/X), free residual indexing adapters cause **index hopping (barcode swapping) at rates of 0.2%–6%** [15, 16]. When a high-titer positive sample or positive control (e.g., 1,000,000 reads of SARS-CoV-2, *Klebsiella*, or a wildlife henipavirus) is multiplexed on the same lane as negative controls or low-biomass clinical CSF/swabs, 0.2–2% of its reads (2,000–20,000 reads!) bleed into neighboring libraries—enough to assemble into real contigs (`len >= 300`, 100% identity!) in the victim sample [15, 16]. Independently, extraction reagents contribute background "kitome" DNA (*Ralstonia*, *Sphingomonas*, *Bradyrhizobium*, *Pseudomonas*, *Cutibacterium*) across every sample in a batch [14].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Strictly isolated per-sample loop with ZERO cross-sample batch awareness:** Every PBS script (`A-filter.pbs`, `B-assemble.pbs`, `C-blast.pbs`, `D-diamond.pbs`, `E-summary.pbs`) iterates `while IFS= read -r i; do ... done < "${prj}/IDs.list"` processing each sample `i` in total isolation.
2. **No NTC / Negative Control subtraction or batch index-hopping matrix:** There is no `--ntc` / `--batch-manifest` input anywhere in `config_pathogen-disco.v1.3.1.sh` or `helper_scripts/`. If sample `PosCtrl` has 500,000 reads of *Staphylococcus aureus* (or *Hendra virus*) and `Patient_CSF` receives 500 hopped reads (0.1%) assembling into a 1,200 bp contig with 100% identity and high `tpm`, v1.3.1 (`E-summary.pbs`, `merge_outputs.py`, `parse_mNGS.top10.awk`, and `v2.1_lineage.py`) reports `Patient_CSF` as **`final_confidence = "high"`**!

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Blindly subtracting any organism present in another sample on the same run):** In an outbreak cluster (e.g., 10 bats from the same roost infected with the same coronavirus, or 3 clinical patients in an ICU outbreak with the same *K. pneumoniae*), genuine biological co-positivity occurs across multiple samples! If Sample A has 50,000 reads and Sample B has 10,000 reads (20% of Sample A), that is **NOT** index hopping (which is typically <2–5% of the donor's read count per barcode pair) and **MUST NOT** be suppressed.
- **Pitfall 2 (Ignoring barcode sharing / i5-i7 combinatorial pairs):** Index hopping transfers reads primarily between samples sharing a flow cell/lane (and strongly along shared i5 or i7 index arms under combinatorial dual-indexing, vs. Unique Dual Indexing UDI [15, 16]).

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Batch-level Index-Hopping Matrix (`batch_crosstalk_check`):**
   - Accept an optional batch manifest (`sample_id`, `flowcell_lane`, `i7_index`, `i5_index`, `is_ntc`, `total_reads`).
   - For every `(flowcell_lane, taxon_id)` across the batch, identify the maximum-abundance donor sample $S_{\max}$ (`donor_reads`, `donor_rpm`) and check all other samples $S_k$ on the same lane:
     - **Index-hopping criterion:** If $S_k$ shares the same `flowcell_lane` (especially if sharing `i7` or `i5` or non-UDI), AND `reads(S_k) <= 0.02 * reads(S_max)` (2% bleed ceiling, configurable to `0.05` if single/combinatorial indexing) AND `reads(S_k)` has identical sequence/SNP haplotype (`>=99.8%` ANI to $S_{\max}$ contig) → flag `suspected_index_hopping_bleed` (`donor_sample = S_max`, `bleed_ratio = reads(S_k)/reads(S_max)`), downgrade `call_tier = "QUARANTINED_INDEX_HOP"` (never `CONFIRMED_PATHOGEN`), while preserving genuine multi-sample outbreaks where `reads(S_k) > 0.05 * reads(S_max)` or SNP haplotypes diverge!
2. **NTC / Kitome Prevalence Filter:**
   - If `is_ntc` samples are present, require `sample_rpm >= 10.0 * max(ntc_rpm)` (and `z_score` / Fisher/decontam prevalence check across batch); otherwise flag `kitome_or_ntc_background` and quarantine.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_d3_index_hopping_and_outbreak_control`)
```markdown
### Fixture: `fm_d3_index_hopping_vs_real_outbreak`
- **Target behavior**: A 3-sample multiplexed NovaSeq lane (`L001`, combinatorial dual indexes) includes:
  - `Batch_PosCtrl`: 200,000 reads of *Hendra henipavirus* (`HEN`), `i7=ATTACTCG, i5=TATAGCCT`.
  - `Sample_Victim`: 400 reads of *Hendra henipavirus* (`0.2%` of `Batch_PosCtrl`, 100% sequence identity to `Batch_PosCtrl` contig), `i7=ATTACTCG, i5=ATAGAGGC` (shares `i7` with `Batch_PosCtrl`!).
  - `Sample_Outbreak_TruePos`: 30,000 reads of *Hendra henipavirus* (`15%` of `Batch_PosCtrl`), `i7=TCCGGAGA, i5=CCTATCCT` (UDI-distinct, 2 SNPs divergent from `Batch_PosCtrl`).
  - `NTC_Blank`: 50 reads of *Ralstonia pickettii* (`RAL`, RPM=50.0); `Sample_Victim` has 45 reads of `RAL` (RPM=45.0).
- **Mode / CLI Flags**: `--mode wildlife --input_type rna --batch-manifest batch.tsv`
- **Synthetic Inputs**:
  - `batch.tsv`: sample IDs, `flowcell_lane=L001`, `i7_index`, `i5_index`, `is_ntc` (`NTC_Blank=True`), `total_raw_reads=1_000_000`.
  - Per-sample taxon read counts & contig ANI matrix as specified above.
- **Expected v2.0 Decision Engine Output**:
  - `Sample_Victim` (`HEN`): `call_tier == "QUARANTINED_INDEX_HOP"`, `flags` contains `"suspected_index_hopping_bleed"` and `"shared_index_arm_with_donor:Batch_PosCtrl"`.
  - `Sample_Victim` (`RAL`): `call_tier == "QUARANTINED_KITOME_NTC"`, `flags` contains `"ntc_background_exceeded"`.
  - `Sample_Outbreak_TruePos` (`HEN`): `call_tier == "CONFIRMED_PATHOGEN"` (NOT suppressed by `Batch_PosCtrl`!).
- **Exact `assert` Invariants**:
  ```python
  assert victim_hen["call_tier"] == "QUARANTINED_INDEX_HOP"
  assert "Batch_PosCtrl" in victim_hen["donor_sample"]
  assert victim_ral["call_tier"] == "QUARANTINED_KITOME_NTC"
  assert outbreak_hen["call_tier"] == "CONFIRMED_PATHOGEN"
  ```
```

---

#### FM-D4: Ribo-Depletion Failure in `--input_type rna` vs. False rRNA QC Failure in `--input_type dna`

##### (a) Biological / Technical Mechanism
In total-RNA metatranscriptomics (`--input_type rna`), wet-lab ribo-depletion (e.g., Ribo-Zero, NEBNext rRNA Depletion, probe capture) frequently fails—especially in wildlife non-model hosts whose rRNA probes mismatch, or in degraded clinical FFPE/swab RNA—leaving **70%–98% of all reads as host/bacterial rRNA** [17]. Downstream consequences: (1) effective non-rRNA sequencing depth collapses below pathogen limit-of-detection (false-negative risk requiring a `QC_LOW_EFFECTIVE_DEPTH` / `RIBO_DEPLETION_FAILURE` alert), and (2) leaked rRNA floods assembly/BLAST. Conversely, in shotgun DNA metagenomics (`--input_type dna`), rRNA genes occupy only ~0.1–2% of cellular genomes (higher in low-copy/mtDNA-rich or high-plasmid/rDNA-tandem-repeat eukaryotes); flagging a DNA library as a "ribo-depletion failure" or stripping its rRNA reads via SortMeRNA is a **mode error**!

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Identical SortMeRNA execution on RNA and DNA:** `pathogen-disco.v1.3.1-A-filter.pbs` lines 94–124 unconditionally run SortMeRNA on every sample, writing `nonrRNA-reads=...` to `${i}.filtering-summary.txt` (line 113) and `${i}.rRNA-report.log` (line 115).
2. **Zero QC threshold evaluation or downstream alert:** Neither `A-filter.pbs` nor `E-summary.pbs` reads `${i}.filtering-summary.txt` or `${i}.rRNA-report.log`! If a clinical RNA sample loses **96%** of its reads to SortMeRNA (leaving only 400,000 non-rRNA reads out of 10M, far below clinical LoD), v1.3.1 produces an ordinary summary report with **zero QC warning** (`PASS` by omission), masking a false-negative result!
3. **No DNA suppression of rRNA QC:** Because v1.3.1 has no `--input_type dna` flag, SortMeRNA destroys rDNA reads in DNA libraries (FM-A1) and provides no input-type-aware QC status.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Applying an RNA rRNA% QC threshold globally):** Failing any sample with `rRNA_pct > 50%` (or running SortMeRNA QC failure checks) when `--input_type dna` breaks DNA samples or emits false QC failures on rDNA-rich fungal/host-mitochondrial DNA runs; conversely, failing to emit a `LOW_EFFECTIVE_NONRRNA_DEPTH` warning in `--input_type rna` allows failed ribo-depletion libraries to be signed out as "pathogen negative."
- **Pitfall 2 (Hard-aborting the pipeline on ribo-depletion failure):** Halting execution on `rRNA_pct > 80%` discards the remaining 2–20% non-rRNA reads, which may still carry a high-titer virus! The pipeline should **continue processing** while attaching a prominent **`QC_WARN` / `QC_FAIL_LOD_RISK`** status to negative calls.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **`--input_type rna` QC & Ribo-Depletion Evaluator:**
   - Compute `rrna_fraction = rrna_reads / post_complexity_reads` and `effective_nonhost_nonrrna_reads`.
   - If `rrna_fraction >= 0.70` → emit `qc_flags += ["RIBO_DEPLETION_FAILURE"]`.
   - If `rrna_fraction >= 0.50` AND `< 0.70` → emit `qc_flags += ["PARTIAL_RIBO_DEPLETION_WARN"]`.
   - If `effective_nonrrna_reads < min_effective_reads` (e.g., `< 1_000_000` pairs for `clinical rna`, `< 500_000` for `wildlife rna`) → emit `LOD_WARNING = "INSUFFICIENT_NONRRNA_DEPTH_NEGATIVE_RESULTS_UNRELIABLE"` (pipeline continues, never crashes, and never labels sample `"CONFIRMED_NEGATIVE"`).
2. **`--input_type dna` QC Suppression:**
   - Skip destructive SortMeRNA removal (use non-destructive rRNA marker tagging per FM-A1), set `ribo_depletion_qc_status = "NOT_APPLICABLE_DNA"`, and **MUST NOT** emit `RIBO_DEPLETION_FAILURE` regardless of rDNA fraction.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_d4_ribodepletion_rna_vs_dna`)
```markdown
### Fixture: `fm_d4_ribodepletion_rna_vs_dna`
- **Target behavior**: Evaluate the exact same QC read-count breakdown (`total_complex_reads=1_000_000`, `rrna_reads=880_000` [88%], `nonrrna_reads=120_000`) under two modes:
  - Run A: `--input_type rna --mode clinical` (must flag `RIBO_DEPLETION_FAILURE` and `INSUFFICIENT_NONRRNA_DEPTH_NEGATIVE_RESULTS_UNRELIABLE`, while still analyzing the 120,000 non-rRNA reads).
  - Run B: `--input_type dna --mode clinical` (must suppress `RIBO_DEPLETION_FAILURE`, set `ribo_depletion_qc_status == "NOT_APPLICABLE_DNA"`, and retain all 1,000,000 reads for assembly/marker-tagging).
- **Mode / CLI Flags**: Run A: `--mode clinical --input_type rna`; Run B: `--mode clinical --input_type dna`
- **Synthetic Inputs**:
  - `qc_stats.json`: `{"post_complexity_pairs": 1000000, "sortmerna_rrna_pairs": 880000, "nonrrna_pairs": 120000, "nonhost_pairs": 25000}`
- **Expected v2.0 Decision Engine Output**:
  - Run A: `qc_summary["ribo_depletion_qc_status"] == "FAIL_RIBO_DEPLETION"`, `"RIBO_DEPLETION_FAILURE" in qc_summary["qc_flags"]`, `"INSUFFICIENT_NONRRNA_DEPTH" in qc_summary["qc_flags"]`, `qc_summary["can_certify_negative"] is False`.
  - Run B: `qc_summary["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"`, `"RIBO_DEPLETION_FAILURE" not in qc_summary["qc_flags"]`, `qc_summary["reads_passed_to_assembly"] == 1000000` (minus host).
- **Exact `assert` Invariants**:
  ```python
  assert run_a["ribo_depletion_qc_status"] == "FAIL_RIBO_DEPLETION"
  assert "RIBO_DEPLETION_FAILURE" in run_a["qc_flags"]
  assert run_a["can_certify_negative"] is False
  assert run_b["ribo_depletion_qc_status"] == "NOT_APPLICABLE_DNA"
  assert "RIBO_DEPLETION_FAILURE" not in run_b["qc_flags"]
  assert run_b["rrna_reads_discarded"] == 0
  ```
```

---

#### FM-D5: Sample Swaps, Cross-Species Contamination & Metadata Mismatches (`metacoxi` COI & `X-check-sex`)

##### (a) Biological / Technical Mechanism
In multi-species wildlife surveillance and clinical cohorts, sample tube swaps, cross-species tissue contamination, insect/arthropod blood-meal or ectoparasite COI carryover, and misrecorded host sex occur frequently. `pathogen-disco` includes two QC modules—mitochondrial `COI` profiling (`metacoxi` in `A-filter.pbs`) and sex-chromosome read ratio (`X-check-sex.pbs`)—to catch these errors. However, naive implementations misclassify empty/low-depth samples, invert sex calls in **ZW avian/reptilian hosts** (e.g., *Anser anser*, *Eolophus roseicapilla*, *Nymphicus hollandicus*, *Psittacula echo*, and *Trichoglossus moluccanus* listed in `config_pathogen-disco.v1.3.1.sh` lines 38, 39, 43, 44, and 48!), fail to compare COI species against expected sample metadata, and lose strandedness/coverage validation.

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **`X-check-sex.pbs` silently calls empty/zero-read/wrong-host samples `"Male"`!** Look at `pathogen-disco.v1.3.1-X-check-sex.pbs` lines 59–78:
   - Lines 61–62: `x_reads = $7 + $8`, `y_reads = $7 + $8` (from `pileup.sh` `Plus_reads + Minus_reads`).
   - Line 65: `if (y_reads == 0) y_reads = 1;`
   - Line 67: `ratio = x_reads / y_reads;`
   - Lines 70–74: `if (ratio > 3.5) { sex = "Female" } else { sex = "Male" }`.
   - **Bug 1 (Zero-read -> `"Male"`):** If `x_reads == 0` AND `y_reads == 0` (wrong host genome selected, unmapped RNA library, or failed sequencing), `y_reads` becomes `1`, `ratio = 0 / 1 = 0.00 <= 3.5`, and **`Called_Sex = "Male"`**! Even if `x_reads = 3` and `y_reads = 0`, `ratio = 3.00 <= 3.5` → **`"Male"`**!
   - **Bug 2 (Avian ZW sex-determination inversion):** `config_pathogen-disco.v1.3.1.sh` lines 38, 39, 43, 44, 48 configure 5 bird hosts (*Anser anser* explicitly notes `[Chr+ZW+Mito]` at line 38; *Psittacula echo* notes `[Chr+Z+Mito]` at line 44). In birds, **Females are heterogametic (ZW)** and **Males are homogametic (ZZ)**! Mapping `chrX = chrZ` and `chrY = chrW` causes a ZW female (`Z/W ≈ 1`) to yield `ratio ≈ 1.0 <= 3.5` → falsely called **`"Male"`**, and a ZZ male (`W ≈ 0`) to yield `ratio >> 3.5` → falsely called **`"Female"`**!
   - **Bug 3 (Pseudoautosomal / repeat Y-bleed & unnormalized chromosome length):** `X-check-sex.pbs` uses raw read counts without normalizing by `chrX`/`chrY` mappable length or minimum total sex-chromosome read threshold (`x_reads + y_reads`), so 2 PAR/repeat reads on Y when X has 5 reads calls `"Male"`.
2. **`metacoxi` loose filters, discarded `Minus_reads`, and zero metadata validation:**
   - `pathogen-disco.v1.3.1-A-filter.pbs` lines 206–210 filter `pileup.sh` output for `$7>0` (`Plus_reads > 0`, ignoring `Minus_reads` `$8`!), `$5>5` (`Covered_percent > 5%`—only ~33 bp of a 650 bp COI barcode!), and `$6>50` (`Covered_bases > 50 bp`!). A 51 bp conserved COI fragment matching a random insect or off-target vertebrate passes!
   - `metacoxi` runs **before** host depletion (`lines 187–243` vs `256–292`), never compares the dominant COI species against expected sample metadata (`expected_host_species`), and `helper_scripts/metacoxi.plot.py` lines 11–32 write an empty pie chart PDF without raising `ValueError` on Matplotlib 3.9+ (`config` line 25 pins `matplotlib-base=3.9.4`; see `01_legacy_code_forensics.md` §6.1) if `metacoxi-summary.tsv` is empty (0 species passed filter), silently masking total absence of COI signal.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Hardcoding XY logic for all vertebrates):** Applying `X/Y > 3.5 -> Female` to avian/reptilian/monotreme hosts silently inverts 100% of wildlife bird sex calls.
- **Pitfall 2 (Treating any secondary COI signal in `metacoxi` as a sample swap):** In wildlife blood/gut/swab samples, a minor secondary COI signal (e.g., 5% mosquito or *Ixodes* tick or helminth COI alongside 95% *Pteropus* host COI) may reflect a genuine vector/parasite/dietary source rather than a tube swap; only when the **expected host COI is absent/minority (<20%)** and a **foreign vertebrate/human COI dominates (>50%)** should `SAMPLE_SWAP_SUSPECTED` fire.

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Sex-Determination System & Minimum-Coverage Gate (`X-check-sex` v2.0):**
   - Require `sex_system` in host metadata (`"XY"` for mammals vs. `"ZW"` for birds/snakes vs. `"none"` for unsexed/RNA-no-sex-coverage).
   - **Minimum read gate:** Require `homogametic_reads + heterogametic_reads >= 100` (and `autosomal_host_reads >= 1000`); if below threshold → **`Called_Sex = "Undetermined_Low_Depth"`** (NEVER `"Male"`!).
   - Normalize by chromosome length (`RPK_A`, `RPK_B`) or calibrated ratio:
     - For `XY`: `XX` (`Female`) if `Y_RPK / (X_RPK + eps) < 0.05` (or `X/Y > 3.5` with `X >= 100`), `XY` (`Male`) if `0.2 <= Y_RPK/X_RPK <= 2.5` (and `Y >= 20`).
     - For `ZW`: `ZZ` (`Male`) if `W_RPK / (Z_RPK + eps) < 0.05`, `ZW` (`Female`) if `W >= 20` and `W_RPK/Z_RPK >= 0.2`.
   - Compare `Called_Sex` against `expected_sex` (if provided) → emit `SEX_MISMATCH_ALERT` on conflict.
2. **Hardened `metacoxi` COI Validator:**
   - Require `Plus_reads + Minus_reads >= 10`, `Covered_percent >= 25.0`, `Covered_bases >= 150` (eliminating 51 bp conserved noise).
   - Handle empty `metacoxi-summary.tsv` gracefully (`COI_NO_SIGNAL`, no `matplotlib` crash).
   - Cross-check dominant COI species against `expected_host_species`:
     - If dominant vertebrate COI $\ne$ `expected_host_species` (e.g., `Homo sapiens` or `Sus scrofa` >50% COI abundance in a `Pteropus_alecto` sample) → emit `SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION`.
     - If secondary invertebrate/parasite COI (`Arthropoda`/`Nematoda`/`Platyhelminthes`) >=5% → emit `COI_PARASITE_OR_VECTOR_SIGNAL` (informational, not sample swap).

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_d5_sex_check_and_metacoxi_swap`)
```markdown
### Fixture: `fm_d5_sex_check_and_metacoxi_swap`
- **Target behavior**:
  - Case 1 (`X-check-sex` zero-read trap): `host="Homo_sapiens"`, `x_reads=0, y_reads=0` (failed/wrong-host mapping) — MUST return `"Undetermined_Low_Depth"`, NOT `"Male"`.
  - Case 2 (`X-check-sex` avian ZW): `host="Anser_anser"` (`sex_system="ZW"`), `z_reads=5000, w_reads=0` (ZZ Male) — MUST return `"Male"`, NOT `"Female"`; and `z_reads=2500, w_reads=2200` (ZW Female) — MUST return `"Female"`, NOT `"Male"`.
  - Case 3 (`metacoxi` sample swap + empty crash guard): Expected host `Pteropus_alecto`, observed COI = 92% `Sus_scrofa` (`Covered_percent=88%, Covered_bases=580, Plus=450, Minus=440`), 8% `Pteropus_alecto`, plus 1 noise hit with `Covered_bases=52, Covered_percent=6%` (must be filtered by `>=150 bp` & `>=25%`!). Also test empty `metacoxi` input returning cleanly without exception.
- **Mode / CLI Flags**: `--mode wildlife --input_type rna --expected-host Pteropus_alecto` (Case 3) / `--host Anser_anser --sex-system ZW` (Case 2)
- **Synthetic Inputs**:
  - `pileup_zero.log`: `NC_060947.1 ... 0 0` / `NC_060948.1 ... 0 0`
  - `pileup_anser_male.log`: `NC_chrZ ... 2500 2500` / `NC_chrW ... 0 0`
  - `pileup_anser_female.log`: `NC_chrZ ... 1250 1250` / `NC_chrW ... 1100 1100`
  - `metacoxi_coverage.tsv`: rows for `Sus scrofa` (`Avg_fold=150.0, Covered_percent=88.0, Covered_bases=580, Plus=450, Minus=440`), `Pteropus alecto` (`Avg_fold=13.0, Covered_percent=70.0, Covered_bases=450, Plus=40, Minus=38`), and noise `Mus musculus` (`Avg_fold=2.0, Covered_percent=6.0, Covered_bases=52, Plus=1, Minus=0`).
- **Expected v2.0 Decision Engine Output**:
  - Case 1: `called_sex == "Undetermined_Low_Depth"`.
  - Case 2: `anser_male["called_sex"] == "Male"`, `anser_female["called_sex"] == "Female"`.
  - Case 3: `Mus musculus` filtered out (`Covered_bases < 150`); `dominant_coi == "Sus scrofa"`; `"SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" in qc_flags`. Empty `metacoxi` test exits `0` with `coi_status == "COI_NO_SIGNAL"`.
- **Exact `assert` Invariants**:
  ```python
  assert zero_sex_res["called_sex"] == "Undetermined_Low_Depth"
  assert zero_sex_res["called_sex"] != "Male"
  assert anser_male_res["called_sex"] == "Male"
  assert anser_female_res["called_sex"] == "Female"
  assert "Mus musculus" not in metacoxi_res["species_table"]
  assert "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" in metacoxi_res["qc_flags"]
  assert empty_metacoxi_res["exit_code"] == 0 and empty_metacoxi_res["coi_status"] == "COI_NO_SIGNAL"
  ```
```

---

### Category E — Pipeline / Parser / TaxID Edge Cases

#### FM-E1: Merged, Deleted & Stale NCBI TaxIDs (`merged.dmp`, `delnodes.dmp`, New-Rank `realm`/`acellular root`)

##### (a) Biological / Technical Mechanism
NCBI Taxonomy updates daily: species/strains are merged (`merged.dmp`, e.g., SARS-CoV-2/bat coronavirus/bacterial subspecies reclassifications), deleted (`delnodes.dmp`), or assigned updated higher ranks (in 2024–2025 NCBI replaced `superkingdom` with `domain` and `acellular root` / `realm` for viruses) [18]. Whenever `core_nt`, `clustered_nr`, or `pluspf` are built on a different date than `TAXONKIT_DB/taxdump`, BLAST/DIAMOND outputs `staxids` that are missing, merged, or deleted in the local `taxdump` [18]. In `taxonkit reformat2`, deleted or unknown TaxIDs produce empty columns or unexpanded format templates [18, 19].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **`taxonkit reformat2` without `merged.dmp` provenance or missing-taxid audit:** `pathogen-disco.v1.3.1-E-summary.pbs` lines 125–156 run `taxonkit reformat2 -I 1 -f "{domain|acellular root|superkingdom}\t{phylum}\t{class}\t{order}\t{family}\t{genus}\t{species}"`. If a `taxid` is in `delnodes.dmp` or newer than `${db}/taxdump`, `reformat2` outputs empty rank fields (or blank/unreplaced strings depending on flags [18, 19]), and `merge_outputs.py` lines 258–260 left-join `nt_staxid` against `nt_tax_pref`, leaving `nt_k..nt_s` as `NaN` so `parse_mNGS.top10.awk` line 53 classifies the contig as **`"Unclassified"`**!
2. **Silent hit-dropping in `pathogen_disco_taxonomy_consensus_v2.1_lineage.py`:** Look at lines 635–636 (`weighted_consensus_for_hits`):
   ```python
   if taxid not in tax.index:
       continue
   ```
   If the **#1 highest-bitscore pathogen hit** (`bitscore=2500`) has a merged/newly minted/deleted `staxid` absent from the `taxonomy.tsv` lookup table, `v2.1_lineage.py` **silently skips the top hit**! If there are weaker secondary hits (`bitscore=2260 >= 0.90 * 2500`) with valid TaxIDs, a secondary lower-scoring taxon **hijacks the consensus**; if no secondary hits exist in `tax.index`, it returns `method="taxonomy_missing"` (`line 645`) even though `top_hit_title` clearly named the organism!
3. **Hardcoded `taxdump` date mismatch risk:** `A-filter.pbs` uses `pluspf_20240319` (line 158) alongside `taxonomy_20251010` (line 145) while `C-blast.pbs`/`D-diamond.pbs`/`E-summary.pbs` use unversioned `core_nt`, `clustered_nr.dmnd`, and `taxdump` paths.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Dropping `if taxid not in tax.index` silently without remapping `merged.dmp`):** Any consensus script that builds `taxonomy.tsv` from `taxdump` without explicitly resolving `merged.dmp` (and logging `delnodes.dmp` / unknown TaxIDs) can silently lose top hits.
- **Pitfall 2 (Crashing `merge` or duplicating rows when mapping `merged.dmp`):** If `taxonomy.tsv` ends up with duplicate `taxid` keys after `merged.dmp` expansion, `pd.merge(..., how="left")` (`merge_outputs.py` lines 258–259) silently duplicates contig rows and inflates `total_tpm`!

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Explicit `merged.dmp` & `delnodes.dmp` resolver:**
   - All TaxIDs extracted from BLASTn/DIAMOND/Kraken2 MUST pass through a deterministic TaxID normalizer before consensus:
     - `old_taxid in merged_map` → rewrite to `canonical_taxid = merged_map[old_taxid]` and record `taxid_resolution = "merged_remapped"`.
     - `taxid in delnodes_set` → map to `taxid_resolution = "deleted_taxid"` and attempt title/accession fallback or explicit `unresolved_deleted_taxid` flag (NEVER silently skip and let hit #2 hijack `near_hits`!).
     - `taxid not in nodes` (stale `taxdump` relative to `core_nt`/`nr`) → fail-loudly in `QC` (`STALE_TAXDUMP_WARNING`, `unresolved_novel_taxid`) AND preserve the raw top-hit `bitscore`/`stitle` in the denominator `total_support` so lower-scoring secondary hits cannot artificially inflate to 100% support!
2. **Viral `acellular root` / `realm` normalization:** Map `Viruses` / `Riboviria` / `Duplodnaviria` / `Monodnaviria` / `Varidnaviria` / `Adnaviria` consistently into `domain = "Viruses"` (with `realm` preserved as a dedicated column) so viral kingdom bucketing never breaks across NCBI 2024–2026 taxonomy schema changes.
3. **TaxID uniqueness invariant:** Assert `taxonomy_df["taxid"].is_unique` prior to any pandas `merge`.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_e1_merged_and_deleted_taxids`)
```markdown
### Fixture: `fm_e1_merged_and_deleted_taxids`
- **Target behavior**:
  - Case 1 (Merged TaxID): `blastn` reports obsolete `staxid=2697049` (or legacy merged `taxid=999001` mapped in `merged.dmp` -> `3406825` *Severe acute respiratory syndrome coronavirus 2* / *Betacoronavirus pandemicum*), absent from raw `nodes.dmp` index.
  - Case 2 (Deleted/Unknown TaxID hijacking defense): Contig `k141_del` has Hit 1 (`bitscore=1000`, `staxids=888888`, listed in `delnodes.dmp`) and Hit 2 (`bitscore=910`, `staxids=562`, *Escherichia coli* — within `0.90 * 1000`, unrelated secondary hit). Hit 2 MUST NOT reach `support_fraction = 1.0` by dropping Hit 1 from the denominator!
- **Mode / CLI Flags**: `--mode clinical --input_type rna`
- **Synthetic Inputs**:
  - `merged.dmp` snippet: `999001\t|\t3406825\t|`
  - `delnodes.dmp` snippet: `888888\t|`
  - `taxonomy.tsv`: `3406825\tViruses\tPisuviricota\tPisoniviricetes\tNidovirales\tCoronaviridae\tBetacoronavirus\tBetacoronavirus pandemicum` and `562\tBacteria\tPseudomonadota\tGammaproteobacteria\tEnterobacterales\tEnterobacteriaceae\tEscherichia\tEscherichia coli`
  - `blastn_nt.tsv`:
    - `k141_merged`: `bitscore=1500, pident=99.5, length=800, qlen=800, evalue=0.0, staxids=999001`
    - `k141_del`: Hit 1 `bitscore=1000, pident=98.0, length=500, qlen=500, evalue=0.0, staxids=888888`; Hit 2 `bitscore=910, pident=91.0, length=480, qlen=500, evalue=1e-180, staxids=562`
- **Expected v2.0 Decision Engine Output**:
  - `k141_merged`: resolves `999001 -> 3406825`, `final_assignment == "Betacoronavirus pandemicum"`, `final_taxid == "3406825"`, `flags` contains `"merged_taxid_resolved"`.
  - `k141_del`: Hit 1's support remains in `total_support` denominator as `UNRESOLVED_DELETED_TAXID`; Hit 2 (*E. coli*) receives `< 0.50` support fraction (`< 0.85`), so `k141_del` does NOT falsely call `Escherichia coli` (`final_assignment == "ambiguous"` or `"unresolved_taxid"`), `flags` contains `"deleted_or_missing_taxid_in_top_hit"`.
- **Exact `assert` Invariants**:
  ```python
  assert merged_row["final_taxid"] == "3406825"
  assert merged_row["final_assignment"] == "Betacoronavirus pandemicum"
  assert "merged_taxid_resolved" in merged_row["flags"]
  assert del_row["final_assignment"] != "Escherichia coli"
  assert "deleted_or_missing_taxid_in_top_hit" in del_row["flags"]
  ```
```

---

#### FM-E2: Tied BLAST/DIAMOND Bitscores & Multi-TaxID `;`-Delimited `staxids`

##### (a) Biological / Technical Mechanism
In NCBI `core_nt` and `clustered_nr`, a single identical subject sequence (100% conserved gene, identical viral segment across isolates, or identical cluster representative) often maps to multiple TaxIDs, which BLAST+ and DIAMOND encode as semicolon-delimited strings in `staxids` (e.g., `562;623;28901`) [18]. Furthermore, multiple distinct database accessions frequently tie on exact `bitscore`, `evalue`, and `pident`. Any parser that keeps only `split(";")[0]` or breaks ties by row order produces **non-deterministic, order-dependent species hallucinations**. Additionally, BLAST+ `-max_target_seqs 50` returns the first 50 qualifying database sequences encountered—not guaranteed to be the globally most diverse taxa when one species has >50 GenBank entries [20].

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Unconditional truncation to first TaxID (`tx[1]` / `.str[0]`):**
   - `pathogen-disco.v1.3.1-E-summary.pbs` lines 77–78 (`split($9, tx, /;/); tid=tx[1]`) and lines 108–109 (`split($9, tx, /;/); tid=tx[1]`) throw away every TaxID after the first `;`!
   - `helper_scripts/merge_outputs.py` line 128 (`df[f"{src}_staxid"].astype("string").str.split(";").str[0]`) repeats the same truncation.
2. **Order-dependent first-seen tie-breaking:** `pathogen-disco.v1.3.1-E-summary.pbs` lines 84 and 114 (`if(!(key in seen) || $8>bs[key] || ($8==bs[key] && $7<ev[key]) || ($8==bs[key] && $7==ev[key] && $5>pid[key]))`) pick whichever tied row appears first in the BLAST/DIAMOND output stream! Similarly, `merge_outputs.py` lines 142–193 (`pick_best`) tie-breaks `nt` vs `nr` purely by `--consolidated-hit nt` preference (without checking lineage agreement), and `parse_mNGS.top10.awk` line 52 uses `nt_val >= nr_val`.
3. **`v2.1_lineage.py` splits support across `;` taxids, BUT still breaks ties deterministically poorly when `taxids` duplicate a species:** In `weighted_consensus_for_hits` (`v2.1_lineage.py` lines 632–640), `per_taxid_support = support / len(taxids)` splits one row evenly across `taxids`, which is good for a single row—EXCEPT if 10 rows belong to *Species A* (10 GenBank strains) and 1 row has `Species A;Species B` at identical bitscore, *Species A* gets `10.5 / 11 = 95.5%` support and wins species rank! Also `top = filtered.iloc[0]` (line 619) still picks an arbitrary tied row for `top_hit_title` and `top_hit_pident`, and `representative_lineage` (`line 499`) picks `.iloc[0]` without deterministic `(bitscore desc, evalue asc, pident desc, taxid asc, sseqid asc)` tie-breaking!
4. **Capped at `-max_target_seqs 50`:** `C-blast.pbs` line 47 and `D-diamond.pbs` line 49 use `-max_target_seqs 50`, which saturates on common bacteria/viruses before competing genera are even returned [20].

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Splitting support per hit row instead of deduplicating per unique `taxid`):** Counting 49 identical GenBank hits of *Salmonella enterica* + 1 hit of *Citrobacter freundii* at the exact same bitscore as 49:1 (`98%` support) makes consensus sensitive to GenBank sequencing bias rather than biological divergence.
- **Pitfall 2 (Non-deterministic sorting on tied `bitscore`):** `pandas.DataFrame.sort_values(["bitscore", "pident", "qcov"], ascending=False)` without `sseqid` / `staxids` tie-breakers depends on raw input row order, violating reproducibility tests!

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Multi-TaxID LCA expansion & per-taxon deduplication:**
   - Parse ALL `;`/`,`-separated TaxIDs in `staxids`; never truncate to `tx[0]`.
   - When multiple database accessions tie or fall in the near-best window (`bitscore >= rel_bitscore * best_bitscore`), deduplicate support **by unique `species_taxid`** (taking `max(support)` per unique `species_taxid`, rather than summing duplicate strain submissions of the same species), AND compute **true TaxDump LCA** across all tied top hits (`bitscore >= 0.99 * best_bitscore`).
   - Any exact score tie across $>1$ distinct species (`max_bitscore_species_count > 1`) **MUST** collapse `final_rank` to their LCA (`genus` or higher) and **MUST NOT** call `species`!
2. **Deterministic sort key:** Always sort hits by `(-bitscore, evalue, -pident, -aln_len, sseqid, staxids)` (`kind="mergesort"`).
3. **Increased target depth:** Increase `blastn` `-max_target_seqs` to `>= 250` (and/or DIAMOND `--top 10` percentage-of-top-score mode) so near-ties are not truncated at 50 hits.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_e2_tied_scores_and_multi_taxids`)
```markdown
### Fixture: `fm_e2_tied_scores_and_multi_taxids`
- **Target behavior**:
  - Case 1 (Multi-taxid single row): Contig `k141_semicolon` has 1 BLASTn hit with `staxids="562;623"` (*E. coli* and *Shigella flexneri*) at `bitscore=950, pident=100.0`.
  - Case 2 (Tied scores + GenBank submission skew): Contig `k141_skew` has 10 rows for *Salmonella enterica* (`28901`) and 1 row for *Citrobacter freundii* (`546`), ALL tied at exact `bitscore=900, evalue=0.0, pident=99.5` — tested in both input row orders (Row order A: `546` first; Row order B: `28901` first).
- **Mode / CLI Flags**: `--mode clinical --input_type dna`
- **Synthetic Inputs**:
  - `blastn_nt.tsv`: rows as described above.
  - `taxonomy.tsv`: `562` (*Escherichia coli*, family *Enterobacteriaceae*), `623` (*Shigella flexneri*, family *Enterobacteriaceae*), `28901` (*Salmonella enterica*, family *Enterobacteriaceae*), `546` (*Citrobacter freundii*, family *Enterobacteriaceae*).
- **Expected v2.0 Decision Engine Output**:
  - Case 1: Resolves to `Enterobacteriaceae` (`family`), NOT `Escherichia coli` (`species`).
  - Case 2: Both Row order A and Row order B produce **byte-identical** outputs resolving to `Enterobacteriaceae` (`family`), NOT `Salmonella enterica` or `Citrobacter freundii`.
- **Exact `assert` Invariants**:
  ```python
  assert semicolon_row["final_assignment"] == "Enterobacteriaceae"
  assert semicolon_row["final_rank"] == "family"
  assert order_a_row == order_b_row  # permutation invariance
  assert order_a_row["final_rank"] == "family"
  assert order_a_row["final_assignment"] == "Enterobacteriaceae"
  ```
```

---

#### FM-E3: Missing Headers, Empty Inputs, Schema Mismatches & Zero-Contig Batch Crashes

##### (a) Biological / Technical Mechanism
In real clinical/wildlife cohorts, sterile controls (NTCs), failed libraries, or heavily host-depleted swabs regularly yield **0 non-host reads**, **0 assembled contigs**, **0 Prodigal ORFs**, or **0 BLAST/DIAMOND hits**. Additionally, pipeline upgrades between PBS scripts (`9`-column BLAST/DIAMOND in v1.3.1 vs. `13`/`14`-column tables expected by `v2.1_lineage.py`) and column-semantics bugs (AA length vs. NT length in `E-summary.pbs` and `v2.1_lineage.py`) cause silent miscalculations or fatal batch crashes under `set -euo pipefail`.

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
We identified **six concrete schema & empty-input defects** in `Base_scripts/`:
1. **9-column vs. 13/14-column schema incompatibility (`C-blast.pbs` & `D-diamond.pbs` vs. `v2.1_lineage.py`):**
   - `pathogen-disco.v1.3.1-C-blast.pbs` line 51 outputs **9 columns**: `qseqid qlen sseqid stitle pident length evalue bitscore staxids`.
   - `pathogen-disco.v1.3.1-D-diamond.pbs` line 52 outputs **9 columns**: `qseqid qlen sseqid stitle pident length evalue bitscore staxids`.
   - Yet `pathogen_disco_taxonomy_consensus.py` (lines 87–102, 113–127), `v2_lineage.py` (lines 281–296, 305–319), and `v2.1_lineage.py` (lines 281–296, 305–319) ALL read BLAST with **14 columns** (inserting `qstart, qend, sstart, send` and trailing `sskingdoms`) and DIAMOND with **13 columns** (inserting `qstart, qend, sstart, send`)! Feeding v1.3.1 outputs into `v2.1_lineage.py` shifts `evalue` into `qstart`, `bitscore` into `qend`, `staxids` into `sstart`, and leaves `bitscore`/`staxids` as `NaN` → **100% of hits silently drop** (`no_hits_after_quality_filter`)!
2. **AA `qlen` mislabeled `qlen_nt` and 3× `bits_per_kbp` inflation:** `pathogen-disco.v1.3.1-D-diamond.pbs` line 45 queries `orfs_aa.fa` (amino acid sequences), so DIAMOND reports `qlen` in **amino acids**. Yet `pathogen-disco.v1.3.1-E-summary.pbs` line 101 writes header `qlen_nt` and line 110 computes `bpk = ($2>0 && $2>0) ? ($8/($2/1000.0)) : 0`, inflating `bits_per_kbp` by **3×** (and containing a duplicate condition `$2>0 && $2>0` instead of `$8>0 && $2>0`)!
3. **`E-summary.pbs` hardcoded `cut -f1,3-5,11,48-56,65` & dropped `Minus_reads`:**
   - Line 61 (`cut -f1,2,3,7`) discards `Minus_reads` (column 8 of `pileup.sh` coverage).
   - Line 171 (`cut -f1,3-5,11,48-56,65`) slices `pipeline-summary.tsv` by **positional column indices**; any schema change silently scrambles the consolidated table!
4. **Zero-contig / zero-read crashes under `set -euo pipefail`:**
   - `A-filter.pbs` line 13 and `B-assemble.pbs` line 13 enable `set -euo pipefail`. If sample `i` yields 0 non-host reads or 0 MEGAHIT contigs $\ge 300\text{ bp}$, `kallisto index` (`B-assemble.pbs` line 88) and `bowtie2-build` (`B-assemble.pbs` line 103) fail on empty FASTA, **aborting the entire batch loop** and skipping all remaining samples in `IDs.list`!
   - `merge_outputs.py` line 10 (`pd.read_csv`) and lines 58–60 (`build_paths_from_prefix`) exit (`sys.exit(1)`) if any summary table is missing, and if `blastn`/`diamond` output is empty (only header row in `final.tsv`), `merge_outputs.py` passes an empty hit table gracefully only if the header exists; if `stats` is header-only (`0` rows), `df` is empty and `df.apply(best_hit_row, axis=1)` (`line 319`) returns a `Series`/empty object that can alter columns or fail downstream `parse_mNGS.top10.awk`.
5. **Silent malformed-row skip in `E-summary.pbs`:** Line 103 (`NF!=9 { next }`) silently drops any DIAMOND row whose `stitle` accidentally contains an embedded tab or unexpected field count without incrementing an error counter.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Positional TSV parsing without header or schema validation):** Reading headerless `outfmt 6` tables via positional `names=cols` without checking `len(cols)` against actual column count (or validating `qstart <= qend` and numeric `evalue`/`bitscore`) reproduces the exact 9-vs-14 column silent wipeout!
- **Pitfall 2 (Raising uncaught exceptions on empty samples/NTCs):** An NTC blank or sterile CSF with 0 assembled contigs is a **valid expected biological state** and MUST complete with exit code `0` and emit a structured empty summary (`n_contigs = 0`, `status = "EMPTY_NO_CONTIGS"`).

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Strict self-describing tabular contracts & schema validator:**
   - All alignment outputs MUST use explicit headered TSVs (or validate exact column count + type constraints on load, failing loudly with `SchemaValidationError` if column count $\notin \{13, 14\}$ or `bitscore`/`evalue` parse as `>50% NaN` on non-empty input!).
   - Never slice summary tables by positional `cut -f...`; always select columns by explicit header name.
   - Explicitly separate `qlen_aa` (from `diamond blastp` on ORFs) from `qlen_nt` (from `orf_map` / contig FASTA) when computing `bits_per_kbp` and `qcov`.
2. **Graceful empty-input & zero-contig contract:**
   - Every pipeline step (read QC, host depletion, assembly, ORF prediction, BLASTn, DIAMOND, Decision Engine) MUST handle `0 reads`, `0 contigs`, `0 ORFs`, and `0 hits` cleanly with `exit_code == 0`, emitting valid headered empty TSVs and a structured JSON record (`pipeline_status = "COMPLETED_EMPTY_INPUT"`), without aborting sibling samples in a batch.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_e3_schema_mismatch_and_empty_inputs`)
```markdown
### Fixture: `fm_e3_schema_mismatch_and_empty_inputs`
- **Target behavior**:
  - Subcase A (9-col legacy BLAST passed to 14-col parser): Must raise an explicit `SchemaValidationError` (NOT silently drop 100% of hits as `"no_hits_after_quality_filter"`!).
  - Subcase B (Empty sample / NTC with 0 contigs, 0 ORFs, 0 BLASTn, 0 DIAMOND, empty abundance): Must complete cleanly (`exit_code == 0`), write valid headered output tables with 0 data rows (or sample status row), and report `n_contigs == 0`, `status == "COMPLETED_NO_CONTIGS"`.
  - Subcase C (AA `qlen` vs NT `qlen` consistency): ORF of `300 nt` (`100 aa`) with `diamond` `qlen=100, length=90, bitscore=200` MUST compute `qcov == 0.90` (NOT `90/300 = 0.30`) and `bits_per_kbp_nt == 200 / 0.300 = 666.67` (NOT `200 / 0.100 = 2000.0`).
- **Mode / CLI Flags**: `--mode clinical --input_type dna`
- **Synthetic Inputs**:
  - `legacy_9col_blast.tsv`: `k141_1\t500\tNC_001\tvirus\t99.0\t500\t0.0\t900\t10240` (9 columns).
  - `empty_dir/`: 0-byte `contigs.fa`, header-only `stats.tsv`, `reads.tsv`, `tpm.tsv`, 0-byte `blast.tsv`, 0-byte `diamond.tsv`, header-only `orf_map.tsv`, header-only `taxonomy.tsv`.
  - `orf_diamond_13col.tsv`: `k141_1_1\t100\tYP_001\tRdRp\t95.0\t90\t1\t90\t1\t90\t1e-50\t200\t10240` + `orf_map` (`nt_length=300, aa_length_est=100`).
- **Expected v2.0 Decision Engine Output**:
  - Subcase A: raises `SchemaValidationError` mentioning `"expected 14 columns, got 9"`.
  - Subcase B: returns `exit_code == 0`, writes headered `final.contig_taxassign.tsv` (`0` rows) + `sample_summary.json` (`n_contigs == 0, status == "COMPLETED_NO_CONTIGS"`).
  - Subcase C: `qcov == pytest.approx(0.90)` and `bits_per_kbp_nt == pytest.approx(666.67, rel=1e-2)`.
- **Exact `assert` Invariants**:
  ```python
  with pytest.raises(SchemaValidationError, match="column"):
      read_blast_hits(legacy_9col_blast_path)
  assert empty_run["exit_code"] == 0
  assert empty_run["summary"]["n_contigs"] == 0
  assert empty_run["summary"]["status"] == "COMPLETED_NO_CONTIGS"
  assert orf_eval["qcov"] == pytest.approx(0.90)
  assert orf_eval["bits_per_kbp_nt"] == pytest.approx(666.67, rel=1e-2)
  ```
```

---

#### FM-E4: `parse_mNGS.top10.awk` TPM Truncation & Lumped `Eukaryota` Bucketing Hiding True Pathogens

##### (a) Biological / Technical Mechanism
In metagenomic samples containing residual host, dietary, environmental, or short-contig rRNA/vector artifacts, **`TPM` (Transcripts Per Million, computed by `kallisto`) normalizes read counts by effective contig length**. Consequently, a short 300 bp artifact/rRNA/host-repeat contig with 500 reads has a `TPM` ~33× higher than a 10,000 bp genuine viral genome or bacterial pathogen contig with the same 500 reads! Furthermore, grouping all non-viral/non-bacterial eukaryotes (`Homo sapiens`, wildlife host, plants, insects, *Candida*, *Aspergillus*, *Toxoplasma*, *Plasmodium*) into a single `"Eukaryota"` bucket and truncating each bucket at Top 10 by TPM systematically hides true fungal and parasitic pathogens—and rank-11 bacterial/viral pathogens—from clinical/wildlife review.

##### (b) Exact v1.3.1 Behavior (`Base_scripts/`)
1. **Lumped `Eukaryota` bucket:** `helper_scripts/parse_mNGS.top10.awk` lines 102–110 split contigs into only 4 regex buckets (`Viruses`, `Eukaryota`, `Bacteria`, `Archaea`). Host contigs (unremoved wildlife/human exons), dietary plants/insects, and fungal/parasitic pathogens all compete inside `=== 2. Top 10 Eukaryota Contigs (by TPM) ===` (`lines 147–156`).
2. **Strict `TPM`-only ranking + `head -n 10` truncation:** Lines 140, 148, 159, 170, 181 all pipe `fmt_str` (prefixed by `tpm`, line 95) through `sort -rn | head -n 10 | cut -f2-`. If 10 short 300–400 bp host/plant/kitome/phage/vector contigs have higher TPM than a 3.5 kb *Aspergillus fumigatus* contig, 2.0 kb *Cryptosporidium* contig, or 8 kb *Nipah virus* contig, **all three true pathogens are silently truncated out of `pipeline-top10.tsv`**!
3. **Raw `nt_val >= nr_val` bitscore battle:** Lines 47–80 compare raw nucleotide `nt_bitscore` vs. protein `nr_bitscore`, ignoring query coverage, alignment length, and lineage agreement, and line 84 truncates names to 45 characters.

##### (c) Anticipated Pitfalls in Naive v2.0 Redesigns
- **Pitfall 1 (Increasing Top-10 to Top-50 by TPM without organism aggregation or artifact exclusion):** Raising `head -n 10` to `head -n 50` at the *contig* level still fails when a single host or kitome organism splits into 80 fragmented high-TPM contigs!
- **Pitfall 2 (Replacing TPM with raw read count only):** While raw read counts avoid short-contig length inflation, organism-level reporting must aggregate across **all contigs belonging to each distinct TaxID** (`sum(reads)`, `sum(covered_bases)`, `breadth_of_coverage`, `max_contig_len`, `best_confidence`) and stratify into **explicit pathogen domains (`Viruses`, `Bacteria`, `Fungi`, `Eukaryotic_Parasites`)** after removing quarantined artifacts (`host`, `vector`, `PhiX`, `chimera`, `kitome`).

##### (d) Deterministic v2.0 Guardrail / Acceptance Criterion
1. **Artifact-cleared, organism-aggregated reporting (zero Top-10 contig truncation of pathogen candidates):**
   - Separate `Eukaryota` cleanly into `Fungi` (kingdom `Fungi`), `Eukaryotic_Parasites` (Apicomplexa, Euglenozoa, Metamonada, Amoebozoa, Nematoda, Platyhelminthes, etc., excluding `expected_host_species`/`Chordata` unless validated helminth/ectoparasite), `Host_Vertebrata`, and `Other_Eukaryota` (Viridiplantae/diet/environment).
   - **NEVER** drop a `CONFIRMED_PATHOGEN` or `PROBABLE_PATHOGEN` organism via an arbitrary `head -n 10` contig cutoff! The primary machine-readable (`decision_report.json` / `organism_summary.tsv`) and human-readable reports MUST aggregate by **TaxID** (not raw contig rows), exclude quarantined artifacts (`FM-C1/C2/C3/D1/D3`) from pathogen ranks, and rank organisms by composite clinical/biological evidence (`call_tier`, `confidence`, `total_aligned_bases`, `total_reads`, `RPM`, `n_contigs`) rather than single-contig `TPM`.

##### (e) Reproducible `pytest` Fixture Specification (`test_fm_e4_top10_tpm_and_eukaryota_occlusion`)
```markdown
### Fixture: `fm_e4_top10_tpm_and_eukaryota_occlusion`
- **Target behavior**: A `pipeline-summary` dataset contains:
  - 11 short (310 bp) unremoved host/plant/kitome `Eukaryota` contigs (`Homo sapiens` / `Oryza sativa` dietary RNA) each with `tpm = 5000.0` (`reads = 100`).
  - 1 genuine 4,500 bp *Cryptococcus neoformans* (`Fungi`, TaxID `5207`) contig with `tpm = 180.0` (`reads = 260`, `pident = 99.6%`, `qcov = 0.99`).
  - 1 genuine 3,200 bp *Plasmodium falciparum* (`Apicomplexa` parasite, TaxID `5833`) contig with `tpm = 150.0` (`reads = 160`, `pident = 99.4%`, `qcov = 0.98`).
  - 10 short (300 bp) *E. coli* / *Ralstonia* kitome/vector contigs (`tpm = 4000.0`) + 1 genuine 5,000 bp *Streptococcus pneumoniae* (`1313`) contig (`tpm = 120.0`, `reads = 200`).
- **Mode / CLI Flags**: `--mode clinical --input_type rna --host Homo_sapiens`
- **Synthetic Inputs**:
  - Contig-level assignment + abundance table containing all 24 contigs above with exact `tpm`, `reads`, `length`, `lineage`, and `final_confidence="high"` for the 3 pathogens.
- **Expected v2.0 Decision Engine Output**:
  - `Cryptococcus neoformans` (`5207`) appears in the `Fungi` section (`call_tier == "CONFIRMED_PATHOGEN"`).
  - `Plasmodium falciparum` (`5833`) appears in the `Eukaryotic_Parasites` section (`call_tier == "CONFIRMED_PATHOGEN"`).
  - `Streptococcus pneumoniae` (`1313`) appears in the `Bacteria` section (`call_tier == "CONFIRMED_PATHOGEN"`) — NOT truncated by the 10 short high-TPM kitome contigs!
- **Exact `assert` Invariants**:
  ```python
  assert "5207" in fungi_reported_taxids
  assert "5833" in parasite_reported_taxids
  assert "1313" in bacteria_reported_taxids
  assert all(x["call_tier"] == "CONFIRMED_PATHOGEN" for x in [crypto_out, plasmo_out, strep_out])
  ```
```

---

## 3. Summary Index of `pytest` Fixture Specifications & Coverage Matrix

### Unified Schema & Fixture Mapping Note (`FM-A1..E4` ↔ `FM-T2-*` / `FM-T4-1`)

Wave 1 fixtures (`FM-A1`..`FM-E4`) express assertions using flat report keys (`call_tier`, `final_confidence` in `{"high", "medium", "low", "none"}`, `flags`, `read_pairs`), whereas Wave 2 fixtures (`FM-T2-1`..`FM-T4-1`) target Track 2's canonical orthogonal `Pydantic v2` models (`02_scientific_review_and_decision_engine_spec.md` §2.1: `ContigDecisionRecord` and `TaxonSummaryCall`, storing `confidence_tier: ConfidenceTier`, `contamination_status` / `QuarantineStatus`, `evidence_basis: EvidenceBasis`, `assembly_status`, and boolean artifact flags).

To eliminate this Phase 0 schema split in Phase 1 `pathogen-disco-core`, the canonical stored representation uses Track 2's orthogonal enums (`ConfidenceTier` + `QuarantineStatus` [generalizing `TaxonSummaryCall.contamination_status` at `02_` line 356] + `EvidenceBasis`), paired with a deterministic Pydantic v2 `@computed_field` `call_tier` property (and legacy alias mapping) so all 23 fixtures run against one unified contract:

| Wave 1 `call_tier` (`FM-A1..E4`) | Canonical `ConfidenceTier` (`02_` L235–239) | Canonical `QuarantineStatus` (`contamination_status`, `02_` L356) | Discriminating Canonical Fields (`02_` §2.1 & `FM-T2-*`) |
|---|---|---|---|
| `CONFIRMED_PATHOGEN` | `HIGH_CONFIDENCE` | `CLEAN` | `assembly_status in {"assembled", "mixed"}`; `is_chimeric_suspect=False` |
| `PROBABLE_PATHOGEN` | `MODERATE_CONFIDENCE` | `CLEAN` | `assembly_status in {"assembled", "mixed"}` |
| `PROBABLE_UNASSEMBLED` | `MODERATE_CONFIDENCE` | `CLEAN` | `assembly_status="unassembled_read_rescue"`, `evidence_basis=READ_ONLY_VERIFIED`, `total_reads_attributed >= 5` |
| `TRACE_ALERT_REVIEW` | `LOW_CONFIDENCE_CANDIDATE` | `CLEAN` | `assembly_status="unassembled_read_rescue"`, `evidence_basis=READ_ONLY_VERIFIED`, `1 <= total_reads_attributed <= 4` (Tier-1 alert) |
| `SPLIT_LOW_CONFIDENCE` | `LOW_CONFIDENCE_CANDIDATE` | `CLEAN` | Chimera split daughter sub-contig (`split_parent_contig_id is not None`, `"derived_from_chimeric_split"` in `warnings`) |
| `SUSPECTED_EVE` | `FLAGGED_ARTIFACT_OR_BACKGROUND` *(contig `final_confidence="low"`)* | `EVE_ARTIFACT` | `eve_risk_flags` non-empty (e.g., `"rna_virus_in_dna_library_eve"`, `"host_viral_junction_eve_or_chimera"`) |
| `QUARANTINED_HOST_BLEED` | `FLAGGED_ARTIFACT_OR_BACKGROUND` *(contig `final_confidence="low"`)* | `HOST_BLEED_SUSPECT` | `"suspected_unsequenced_host_exon"` in `warnings` |
| `REJECTED_DB_CONTAMINATION` | `FLAGGED_ARTIFACT_OR_BACKGROUND` | `DB_CONTAMINANT_OR_REPEAT` | `is_db_contaminant_or_host_repeat=True` |
| `QUARANTINED_VECTOR_ARTIFACT` | `FLAGGED_ARTIFACT_OR_BACKGROUND` *(contig `final_confidence="none"`)* | `VECTOR_OR_SPIKEIN_ARTIFACT` | `is_univec_vector_artifact=True`, `amr_suppressed_vector=True` |
| `QUARANTINED_SPIKEIN_ARTIFACT` | `FLAGGED_ARTIFACT_OR_BACKGROUND` | `VECTOR_OR_SPIKEIN_ARTIFACT` | `PhiX174`/`ERCC92` spike-in flag in `warnings` / `decision_trace` |
| `QUARANTINED_CHIMERA` | `FLAGGED_ARTIFACT_OR_BACKGROUND` *(unsplit contig `final_confidence != "high"`)* | `CHIMERIC_CONTIG` | `is_chimeric_suspect=True` |
| `REJECTED_NTC_OR_CLONAL_STACK` | `FLAGGED_ARTIFACT_OR_BACKGROUND` | `LIKELY_KITOME` or `CLONAL_STACK_ARTIFACT` | `"ntc_background_exceeded"` or `"CLONAL_UNASSEMBLED_STACK"` in `warnings` |
| `QUARANTINED_KITOME_NTC` | `FLAGGED_ARTIFACT_OR_BACKGROUND` | `LIKELY_KITOME` | `"ntc_background_exceeded"` in `warnings` |
| `QUARANTINED_INDEX_HOP` | `FLAGGED_ARTIFACT_OR_BACKGROUND` | `INDEX_HOP_SUSPECT` | `donor_sample_id is not None` |

**Scalar Field Equivalences:** `final_confidence` maps deterministically from `confidence_tier` (`"high"` ↔ `HIGH_CONFIDENCE`, `"medium"` ↔ `MODERATE_CONFIDENCE`, `"low"`/`"none"` ↔ `LOW_CONFIDENCE_CANDIDATE` when `CLEAN` or `FLAGGED_ARTIFACT_OR_BACKGROUND` when quarantined); `flags` aggregates `warnings`, `QCStatus.qc_flags`, `eve_risk_flags`, and boolean artifact flags; and `read_pairs` corresponds to `TaxonSummaryCall.total_reads_attributed` (mate-exclusive pairs).

| Fixture ID | Failure Mode | Primary Quadrant(s) Tested | Key Guardrail Verified |
|---|---|---|---|
| `fm_a1_conserved_18s_rrna_fixture` | FM-A1 | `clinical` × `dna` | rRNA preservation in DNA + marker-only species cap + taxid deduplication |
| `fm_a2_conserved_housekeeping_hsp70` | FM-A2 | `wildlife` × `rna` | CDD housekeeping domain (`pfam00012`) gate prevents cross-kingdom fungal false positive |
| `fm_b1_wildlife_unsequenced_host_exon` | FM-B1 | `wildlife` × `rna` | Expanded host-bleed window (`0.85×`) + `diamond_only` eukaryote quarantine |
| `fm_b2_eve_in_dna_library` | FM-B2 | `wildlife` × `dna` | `Riboviria` in DNA + host-junction flagged `SUSPECTED_EVE`; true DNA virus preserved |
| `fm_b3_over_aggressive_host_depletion` | FM-B3 | `clinical` × `rna` | Aligned-fraction host filter (`>=0.65`) preserves *Toxoplasma* conserved `TUB1` reads |
| `fm_c1_genbank_host_contaminated_entry` | FM-C1 | `clinical` × `dna` | Repeat/FCS blocklist filters human-contaminated *N. gonorrhoeae* GenBank scaffold |
| `fm_c2_expression_vector_cmv_promoter` | FM-C2 | `clinical` × `dna` | UniVec + `32630` blocks CMV vector & `blaTEM`, while preserving natural *K. pneumoniae* plasmid |
| `fm_c3_phix_ercc_polyg_artifacts` | FM-C3 | `clinical` × `rna` | PhiX174/ERCC/poly-G trimming & post-assembly spike-in exclusion |
| `fm_d1_chimeric_host_virus_contig` | FM-D1 | `clinical` × `rna` | Multi-HSP spatial interval + coverage breakpoint catches host-virus MEGAHIT chimera |
| `fm_d2_low_abundance_unassembled_csf` | FM-D2 | `clinical` × `rna` | Dispersed 12-pair JEV rescued; 15-read clonal NTC-matched kitome rejected |
| `fm_d3_index_hopping_vs_real_outbreak` | FM-D3 | `wildlife` × `rna` | `0.2%` shared-index bleed quarantined; `15%` UDI-distinct divergent outbreak preserved |
| `fm_d4_ribodepletion_rna_vs_dna` | FM-D4 | `clinical` × `rna`/`dna` | `88%` rRNA triggers `FAIL_RIBO_DEPLETION` in RNA, suppressed cleanly in DNA |
| `fm_d5_sex_check_and_metacoxi_swap` | FM-D5 | `wildlife` × `dna`/`rna` | `0/0` returns `Undetermined_Low_Depth`; ZW birds un-inverted; `metacoxi` catches swap |
| `fm_e1_merged_and_deleted_taxids` | FM-E1 | `clinical` × `rna` | `merged.dmp` remapped; `delnodes.dmp` denominator preserves ambiguity |
| `fm_e2_tied_scores_and_multi_taxids` | FM-E2 | `clinical` × `dna` | `;`-split + permutation-invariant LCA resolves ties to family, never arbitrary species |
| `fm_e3_schema_mismatch_and_empty_inputs` | FM-E3 | `clinical` × `dna` | 9-col vs 14-col raises `SchemaValidationError`; 0-contig sample exits `0`; AA/nt `qcov` exact |
| `fm_e4_top10_tpm_and_eukaryota_occlusion` | FM-E4 | `clinical` × `rna` | Kingdom separation + TaxID aggregation prevents TPM Top-10 pathogen occlusion |
| `fm_t2_hygiene_zero_weight_hijack` | Track 2 §2.4 | `clinical` × `dna` | Blocks weak non-vector hit (`100%` support hijack) when dominant hits have `w_hygiene=0.0`; preserves natural bacterial plasmids & suppresses vector AMR |
| `fm_t2_dag_skew_and_long_contig_delta_b` | Track 2 §2.4–2.5 | `clinical` × `dna` | Per-species accession deduplication stops 180:10 skew; dynamic long-contig $\Delta B$ retains sister species; removes vacuous `delta_support` |
| `fm_t2_orf_double_count_and_frameshift_eve` | Track 2 §1.4.4–1.5 | `wildlife` × `rna` | Interval deduplication across `Pyrodigal`+`TransDecoder`; `DIAMOND -F 15` coronavirus PRF not misclassified as `EVE_ARTIFACT` |
| `fm_t2_unassembled_double_count_and_clonal_stack` | Track 2 §1.4.5, §2.1 | `clinical` × `rna` | Mate-level exclusive partition avoids `total_reads_attributed` double-counting; clonal 1-locus RNA stack blocked from `MODERATE_CONFIDENCE` |
| `fm_t2_batch_rpm_index_hop_and_pooled_coi` | Track 2 §2.6, §2.1 | `wildlife` × `rna`/`dna` | Raw-read index-hop ratio catches low-depth victim bleed; pooled host COI stays concordant; `TaxonSummaryCall` tolerates `final_taxid=None` |
| `fm_t4_scatter_gather_determinism_and_partial_batch` | Track 4 §5.2, §5.4 | `clinical` × `rna` | Chunk invariance (`1` vs `4` chunks) on multi-HSP ties; `manifest_sha256` cache invalidation; `BATCH_CONTROLS_INCOMPLETE` on failed NTC |

---

## Cross-Track Critique, Track 2/4 Stress-Test Findings & Retained Disagreements

This Wave 2 cross-audit stress-tests the concrete v2.0 design proposals in **Track 2 (`docs/audit/02_scientific_review_and_decision_engine_spec.md`)** and **Track 4 (`docs/audit/04_gadi_hpc_architecture_rfc.md`)**, verifies legacy citation consistency against **Track 1 (`docs/audit/01_legacy_code_forensics.md`)** and `Base_scripts/`, adds `Pydantic v2` schema-targeted `pytest` fixtures, and preserves genuine cross-track disagreements for human Phase 1 sign-off.

### 1. Red-Team Audit of Track 2 Proposed Redesign (`02_scientific_review_and_decision_engine_spec.md`)

#### 1.1 Upstream 2×2 Tool Stack Edge Cases (`02_` §1.3–1.5)

1. **`RiboDetector` + `SILVA 138.2` Marker-Channel Blind Spot (`02_` §1.4.1, lines 125–131):**
   - Track 2 routes `--input_type rna` reads through `RiboDetector` (BiLSTM) and then classifies the separated rRNA pool with `Kraken2` (`--confidence 0.15`) against `SILVA 138.2 SSU+LSU` to populate the Marker-Evidence Channel.
   - **Adversarial Failure:** `RiboDetector` removes reads *before* `SILVA` inspection. Any non-rRNA microbial read falsely classified as rRNA by `RiboDetector` (e.g., extreme AT-rich *Plasmodium falciparum* mRNA or GC-rich *Mycobacterium*/*Actinomyces* CDS) lands in `other_rRNA_%` (no `SILVA` match) and is **silently dropped from both assembly AND the Marker-Evidence Channel**. Furthermore, `SILVA 138.2` omits fungal **ITS1/ITS2** spacers and under-represents divergent helminth/protozoan mitochondrial 12S/16S rRNAs, while paired-end `RiboDetector` strips an entire 18S–ITS1 read pair when R1 touches 18S.
   - **Required Guardrail:** Log `ribo_other_unclassified_pct`; if `> 10%` of `RiboDetector`-positive reads fail `SILVA SSU+LSU` alignment, run a lightweight post-hoc `DIAMOND blastx` audit on `other_rRNA` reads before discarding, or use `RiboDetector --ensure` conservative mode in `--mode wildlife`.

2. **`Hostile` Reference Masking & Pooled Wildlife COI Threshold (`02_` §1.3.2, §2.6, lines 111–115, 467):**
   - In `--mode clinical`, `Hostile` uses a microbe/rRNA-masked `T2T-CHM13v2.0 + HLA` index; however, unmasked **human endogenous retroviruses (HERVs)** or host proto-oncogene exons inside `T2T-CHM13v2.0` can still trap homologous exogenous retroviruses or acute transforming viruses unless viral-family decoys are audited in the mask.
   - In `--mode wildlife`, Track 4 §6.3 (line 548) permits adding custom hosts via `--db_override`. If a user supplies an **unmasked** draft wildlife assembly (`GCA_*`) via `--db_override`, `Hostile`/`Bowtie2` silently strips microbial contaminants embedded in that draft assembly (FM-B3).
   - Additionally, Track 2 §2.6 (line 467) triggers `HOST_COI_MISMATCH` whenever `host_coi_fraction < 0.50` against `declared_host_taxid`. In **pooled wildlife field swabs or arthropod blood-meal pools** (Requirement R2), three host/vector species at `0.35 / 0.35 / 0.30` will trigger a false `HOST_COI_MISMATCH` even though the declared host is the co-dominant COI taxon! Require `declared_host_fraction < 0.20 AND foreign_vertebrate_fraction >= 0.50` before emitting `SAMPLE_SWAP` on pooled samples.

3. **`rnaviralSPAdes` Dynamic Fallback Non-Determinism & Multi-Caller ORF Double-Counting (`02_` §1.4.3, §1.5, lines 153–156, 186):**
   - Track 2 §1.4.3 proposes primary `rnaviralSPAdes` with *"automatic fallback to MEGAHIT if non-viral complexity/RAM exceeds budget"*, without defining a deterministic pre-assembly read/k-mer cutoff. Triggering fallback dynamically on runtime OOM (`exitStatus 137`) causes **the same sample to produce different assemblies across HPC queues with different RAM ceilings** (`192 GB` vs `384 GB`), breaking reproducibility!
   - Track 2 §1.5 runs **`Pyrodigal` (`pyrodigal-gv`) + `TransDecoder` (RNA) / `MetaEuk` (DNA)** in parallel on contigs (`line 186`). Feeding un-deduplicated ORFs from **two** gene callers on the same contig into `collapse_orfs_to_contigs` (`02_` §2.4 Step 5) **counts the same coding locus twice** (and creates frame-offset/antisense shadow ORFs with independent $W_{\text{orf}}$ votes), artificially inflating `n_distinct_orfs` (`TaxonSummaryCall` line 335) and skewing ORF support fractions.
   - **Required Guardrail:** (i) Gate assembler selection deterministically *before* execution using input `nonhost_read_pairs` + `k-mer` cardinality (e.g., `ntcard`) rather than runtime OOM fallback; (ii) enforce **per-contig genomic-interval deduplication** (overlapping ORFs sharing `>= 50%` CDS span on the same strand merge or select the highest-scoring caller/frame) before computing `W_orf` and `n_distinct_orfs`.

4. **`DIAMOND -F 15` Frame-Break False Positives in the EVE Classifier (`02_` §1.4.4, lines 166–169):**
   - Track 2 §1.4.4 flags an EVE candidate if `>= 2` of 4 criteria fire, including *"DIAMOND -F 15 frame-break count > 0"* (`line 166`) and *"EVE-prone lineage (Retroviridae, Parvoviridae, Circoviridae, Bornaviridae)"* (`line 168`).
   - **Adversarial Failure:** Exogenous *Retroviridae* (`gag-pro-pol` programmed ribosomal frameshifting [PRF]), *Coronaviridae* (`ORF1a/1b` PRF), *Astroviridae*, and low-coverage (`2–5×`) DNA/RNA viruses with a single homopolymer indel assembly error all produce `DIAMOND -F 15` frameshift events (`/` or `\`)! Pairing a legitimate retrovirus (`Retroviridae`, criterion 4) with its natural `gag-pol` PRF (`criterion 2`) triggers **2/4 criteria** and falsely demotes an active exogenous viral infection as `EVE_ARTIFACT`!
   - **Required Guardrail:** Exclude known PRF loci (e.g., `-1`/`+1` slip sites without in-frame stop codons in intact polyproteins) from the EVE pseudogene criterion; require **multiple in-frame premature stop codons** (`>= 2` internal stops across a conserved viral domain) or **host-flank junction** rather than single frameshift markers alone.

#### 1.2 Formula Loopholes & `[HYPOTHESIS]` Fragility in Track 2's Decision Engine (`02_` §2.3–2.6)

| Formula / Interface | Exact Location in `02_` | Adversarial Loophole / Mathematical Defect | Concrete Failure Scenario & Fix |
|---|---|---|---|
| **1. `w_hygiene(h) = 0.0` vector hijack & `"plasmid"` erasure** | §2.4 Step 1 (`lines 407–408`) + §4 (`line 545`) | Setting $w_{\text{hygiene}}=0.0$ for `BAD_TITLE_TERMS` leaves `W_total` equal to only non-vector hits when *not all* hits match `BAD_TITLE_TERMS`; meanwhile `BAD_TITLE_TERMS` (`v2.1_lineage.py:68`) still contains `"plasmid"`. | A cloning vector contig (`pcDNA3.1`) has 9 hits to `Cloning vector` (`bitscore=1200`, $w=0$) and 1 hit to *K. pneumoniae* (`bitscore=1060`, within $\Delta B=150$, $w=1$). Because not *all* hits match `BAD_TITLE_TERMS`, $W_{\text{total}} = W(\text{Klebsiella})$ and **$f(\text{Klebsiella}) = 1.00$ (100% support!)**. Conversely, true clinical *K. pneumoniae* `pKPC-2` gets $w=0.0$. **Fix:** Quarantine cloning vectors (`UniVec` + TaxIDs `32630`/`81077`, excluding natural bacterial plasmids) **before** $\mathcal{H}_{\text{near}}$; never set $w=0.0$ inside $W_{\text{total}}$. |
| **2. Un-deduplicated multi-accession summation in $f(u)$** | §2.4 Step 2–3 (`lines 417, 420–421`) | Splits $W_{\text{hit}}(h)/K$ *within* a single multi-taxid row, but sums across distinct `sseqid` rows sharing the same species TaxID. | 180 redundant GenBank *E. coli* 16S/housekeeping accessions + 10 *Shigella* + 10 *Salmonella* at equal bitscore give $f(\text{E. coli}) = 180/200 = 0.90$, passing even Track 2's clinical `0.90` species gate! **Fix:** Collapse $\mathcal{H}_{\text{near}}$ to **max $W_{\text{hit}}$ per unique resolved `(species_taxid)`** (or cap accessions per species at 1 for single-contig consensus) before computing $f(u)$. |
| **3. `DELETED` co-TaxID weight re-allocation & tree non-conservation** | §2.2 (`line 374`) & §2.4 Step 2 (`line 417`) | If `staxids="888888;562"` (`888888` deleted, `562` active), dividing by $K=1$ active TaxID transfers 100% of the deleted TaxID's ambiguity to `562`. When $K=0$, $f(\text{root}) < 1.0$. | **Fix:** Divide by $K_{\text{raw}} = \text{len}(\text{parsed\_taxids})$ and route `DELETED`/`MISSING` fractions to an explicit `UNRESOLVED_TAXID` leaf under `root` so $\sum_{\text{leaves}} w(t) \equiv W_{\text{total}}$ always holds. |
| **4. Bounded $\Delta B \in [15, 150]$ bitscore band** | §2.4 Step 2 (`lines 415–416`) | For short 30 aa ORFs ($B_{\max}=55$ bits), $\Delta B=15$ reaches `40` bits (`73%` of $B_{\max}$). For long 20 kb contigs ($B_{\max}=35{,}000$ bits), $\Delta B_{\max}=150$ is **`0.43%`** of $B_{\max}$, excluding a `99.4%`-identical sister species (`34,750` bits)! | **Fix:** Make $\Delta B$ scale monotonically with alignment length or use `max(15, 0.02 * B_max)` on long contigs (and `min` capped proportionally, e.g., `[15, 0.10 * B_max]` for `<= 2 kb` and `0.03 * B_max` above `2 kb`), gated by `min_bitscore` floor. |
| **5. Vacuous `delta_support_over_runner_up >= 0.15`** | §2.5 (`line 446`) | In `--mode clinical`, species calls require `support_fraction >= 0.90` AND `delta_support_over_runner_up >= 0.15`. Since $\sum_{\text{all } c \neq u^*} f(c) \le 1 - 0.90 = 0.10$, `delta >= 0.90 - 0.10 = 0.80 >= 0.15` is **mathematically guaranteed whenever `support_fraction >= 0.90`**! | Gives zero additional protection against close runners-up and references a field not defined in `ContigDecisionRecord`. **Fix:** Gate on **`min_delta_bitscore_to_runner_up`** (e.g., runner-up distinct species outside `0.98 * B_max`) and **`delta_pident`**, in addition to deduplicated $f(u^*)$. |
| **6. RPM-based Index-Hopping Ratio & `0.005` Ceiling** | §2.6 (`line 465`) | Uses $\text{RPM}(T,S) / \text{RPM}_{\text{lane,max}}(T) < 0.005$ (`0.5%`). (a) ExAmp hopping reaches `0.2%–2%` (`> 0.5%`, [15, 16]). (b) **RPM distortion:** if Donor has 20M raw reads (`100k` viral = `5,000 RPM`) and low-depth Victim has 0.5M raw reads receiving `200` hopped reads (`0.2%` of Donor reads), Victim has `400 RPM` → `RPM ratio = 400 / 5000 = 0.08` (**16× over `0.005`**, completely bypassing detection!). | Index hopping is a **raw read-count bleed fraction** of the donor's clusters, independent of victim sequencing depth! **Fix:** Compute `raw_reads(T, S) / raw_reads(T, S_max) <= 0.02` (or `0.05` for non-UDI shared `i5`/`i7` arms) AND require haplotype identity (`ANI >= 99.8%`). |
| **7. `decontam` `>= 3 NTC` & Concentration Bias** | §2.6 (`line 461`) | Clinical batches often have `0–1` NTCs (never reaching `>= 3` for `p_decontam`); conversely, in wildlife pools or mixed CSF/tissue batches, acellular CSF has lower `ng/ul` than solid tissue, causing `decontam` frequency mode to misclassify true CSF pathogens as contaminants. | **Fix:** Restrict `decontam` frequency test strictly to **homogeneously extracted specimen matrices**; rely on `R_NTC` (with binomial/Poisson bleed allowance for `1–2` NTCs) + batch prevalence across negative/unrelated samples. |

#### 1.3 `Pydantic v2` Schema Contradictions & Contig/Unassembled Fusion Gaps (`02_` §2.1, §1.4.4–1.4.5, §2.7)

1. **`TaxonSummaryCall.taxid: int` crashes on `DELETED`/`UNCLASSIFIED` calls (`02_` line 320 vs. line 302):** `ContigDecisionRecord.final_taxid` is `Optional[int] = None`, whereas `TaxonSummaryCall.taxid` is non-optional `int`. Any contig whose TaxID is in `delnodes.dmp` (`TaxIDResolutionStatus.DELETED`) or novel dark-matter viral protein (`unclassified`) cannot instantiate `TaxonSummaryCall` without raising `pydantic.ValidationError`!
2. **Tier & Status Enum Drift across Sections:** `ConfidenceTier` (`lines 232–236`) defines `HIGH_CONFIDENCE`, `MODERATE_CONFIDENCE`, `LOW_CONFIDENCE_CANDIDATE`, `FLAGGED_ARTIFACT_OR_BACKGROUND`, but §1.4.4 (`line 169`) emits `"EVE_CANDIDATE_NOT_EXOGENOUS"`, §1.4.5 (`line 177`) emits `"CLINICAL_REVIEW_CANDIDATE"`, and `ContigDecisionRecord` (`lines 287–316`) lacks `host_autosomal_median_depth` (needed for EVE diploid parity), `split_parent_contig_id`, and `read_dispersion_kmer_bins` (needed for FM-D2 unassembled validation).
3. **Contig-vs-Unassembled Read Mate Double-Counting (`02_` §1.4.3, §1.4.5, §2.1 line 331):** `rnaviralSPAdes` outputs contigs down to `200 bp` (`line 153`). When `Bowtie2` remaps pairs against contigs and `samtools fastq -f 4` (`line 174`) extracts unmapped mates, a pair with R1 mapped to a `210 bp` contig and R2 unmapped contributes R1 to `ContigDecisionRecord.mapped_reads` AND R2 to `TaxonSummaryCall.unassembled_verified_reads`, **double-counting the read pair** in `total_reads_attributed` (`line 331`)! Furthermore, in `--input_type rna` (where `fastp --dedup` is disabled), 3 PCR-duplicate reads stacked at one coordinate pass `>= 2 reads` unless `READ_ONLY_VERIFIED` enforces `distinct_minimizers` / `>= 2` non-overlapping genomic coordinates.
4. **Vector `AMRFinderPlus` Leak (`02_` §1.5, §2.1 line 337):** `TaxonSummaryCall.amr_genes` aggregates `ContigDecisionRecord.amr_genes` without checking `contamination_status` or `VECTOR_OR_SYNTHETIC_ARTIFACT`, allowing `blaTEM` / `kanR` from cloning vectors (FM-C2) to appear in AMR summaries.

---

### 2. Red-Team Audit of Track 4 NCI Gadi HPC Architecture (`04_gadi_hpc_architecture_rfc.md`)

1. **Scatter-Gather Determinism Gap (`04_` §5.2, lines 405–411):**
   - Track 4 claims byte-for-byte identical consensus outputs regardless of chunk count (`1` vs `N` chunks) using sort key `(query_id, bitscore DESC, evalue ASC, pident DESC, sseqid ASC)` (`line 409`).
   - **Defect 1 (Missing tie-breaker fields):** Two HSPs from the **same `(query_id, sseqid)`** (enabled by Track 2's `-max_hsps 5`) tying on `(bitscore, evalue, pident)` have an undefined order unless `(qstart ASC, qend DESC, sstart ASC, send DESC, staxids ASC)` are appended to the sort key.
   - **Defect 2 (Upstream assembler thread non-determinism):** `MEGAHIT`, `rnaviralSPAdes`, and `metaSPAdes` executed with multi-threading (`16–24` CPUs) are not guaranteed bit-deterministic across thread scheduling/retry changes; `seqkit split2` chunk boundaries shift if contig IDs/order vary. True end-to-end determinism requires canonicalizing contig FASTA order (sort by `(-len, sha256(seq))`) *before* `seqkit split2`.
2. **`$PBS_JOBFS` Database Overflow & `/g/data` Simultaneous `rsync` Storm (`04_` §3.3 & §6.2, lines 236–237, 485–492):**
   - Track 4 §3.3 allocates `ext.jobfs = 150.GB` for `process_blast_chunk`, while §6.2 estimates `blast_core_nt` at `approx_size_gb: 210` (`stage_to_jobfs_policy: "if_batch_ge_30m"`). Staging a `210 GB` DB into `150 GB` `$PBS_JOBFS` triggers immediate `ENOSPC` task failure! Even if `jobfs` is bumped to `250–300 GB`, `queueSize = 60` parallel `normal` jobs *each* `rsync`ing `210 GB` from `/g/data` creates up to `12.6 TB` of concurrent `/g/data` Lustre reads, degrading shared filesystem I/O. **Fix:** Read `core_nt` directly from `/g/data` (or stage **only** `clustered_nr.dmnd` / `cdd` onto `$PBS_JOBFS`, and enforce `preflight` assertion `process.ext.jobfs >= db.approx_size_gb * 1.25` whenever `stage_to_jobfs_policy != "never"`).
3. **Container & Manifest Gap vs. Track 2's 2×2 Stack (`04_` §4.1 & §6.2 vs. `02_` §1.3–1.5):**
   - Track 4's three containers (`04_` lines 280–282) and `manifest.yaml` (`04_` lines 480–525) omit **13 tools/databases required by Track 2**: `Hostile`, `RiboDetector` (PyTorch/BiLSTM, which changes container size and CPU/GPU queue routing), `rnaviralSPAdes`, `metaSPAdes`, `Pyrodigal`/`pyrodigal-gv`, `TransDecoder`, `MetaEuk`, `Salmon`, `BWA-MEM2`, `Bracken`, `PyHMMER`, `SILVA 138.2 SSU+LSU`, `UniVec`, `Dfam/RepeatMasker`, and `Pfam/viral RdRp HMMs`. Phase 1 cannot build containers from `04_` §4.1 until Track 2 and Track 4 reconcile this bill of materials.
4. **Batch-Level `decontam` / Index-Hopping Breaks Per-Sample DAG Isolation (`04_` §5.2 vs. `02_` §2.6):**
   - Track 4 §5.2 (`line 404`) isolates samples so one failed sample never blocks sibling samples. However, Track 2 §2.6's `Batch Aggregator` requires **all samples, NTC blanks, and lane donors** in `batch_id` to complete before computing `R_NTC` and `INDEX_HOP_SUSPECT`.
   - If an NTC blank or high-titer donor crashes in assembly (OOM) and Nextflow drops it (`errorStrategy = 'ignore'`), `Batch Aggregator` silently computes `CLEAN` contamination status across the remaining samples—missing kitome and index-hop false positives! **Fix:** Emit per-sample preliminary `PROVISIONAL_UNBATCHED` reports independently, and make the `batch_qc_merge` task explicitly inspect the `samplesheet` completeness vector: if any `is_negative_control` or same-lane sample failed, stamp **`BATCH_CONTROLS_INCOMPLETE`** onto `QCStatus.qc_flags` and block `HIGH_CONFIDENCE` clinical auto-signout.
5. **`cache = 'lenient'` + `stageInMode = 'symlink'` Stale DB / Container Namespace Traps (`04_` §3.2, §5.4, §6.3):**
   - Nextflow `cache = 'lenient'` hashes file path + size (ignoring mtime/inode). If an administrator patches a database directory in-place (e.g., `taxdump` or `HPRC_db` where Nextflow receives a directory `path` or `--db_override` keeps the same filename/size), `-resume` silently serves **stale cached `BLAST`/`DIAMOND`/`consensus` outputs** from an older taxonomy snapshot! **Fix:** Pass `manifest_sha256` (computed dynamically in `preflight` over all manifest DB files/headers) as an explicit `val(manifest_sha256)` input channel to every DB-reading Nextflow process. Also test Singularity `-B` resolution when `stageInMode = 'symlink'` points from `$PBS_JOBFS` back to `/scratch` and `/g/data` on Gadi.

---

### 3. Track 1 Citation & Behavioral Diff Audit (`01_legacy_code_forensics.md`)

Direct verification of `01_legacy_code_forensics.md` against all 17 files in `Base_scripts/` confirmed exact concordance on file lengths, function names, PBS directives, schema mismatches (9-col vs. 13/14-col), `E-summary.pbs` line 110 AA-vs-NT `bits_per_kbp` bug, `merge_outputs.py` lines 38–46 chimeric `consolidate_lineage`, `X-check-sex.pbs` line 65 `0/0 -> Male` bug, and the `v1` → `v2` → `v2.1` consensus diff (`v2` L1065–1086 regression; `v2.1` L1179 Case 2 forced collapse). One minor citation imprecision in Wave 1 of this document (`03_` line 259 citing `config_pathogen-disco.v1.3.1.sh` line 45 as `GCA_*`) was corrected above (`line 45` is RefSeq `GCF_000325575.1`, whereas lines 38–41, 43–44, and 48 are `GCA_*`).

---

### 4. Track 2 Schema-Targeted & Track 4 Operational `pytest` Fixture Specifications (Markdown)

All six fixtures below target the exact `Pydantic v2` data contracts defined in Track 2 (`02_` §2.1: `SampleContext`, `QCStatus`, `CompetingTaxon`, `ContigDecisionRecord`, `TaxonSummaryCall`, `ConfidenceTier`, `EvidenceBasis`, `TaxIDResolutionStatus`) and the scatter-gather/manifest invariants of Track 4 (`04_` §5.2, §6.3).

#### Fixture T2-1: `fm_t2_hygiene_zero_weight_hijack`
```markdown
### Fixture: `fm_t2_hygiene_zero_weight_hijack`
- **Target behavior**:
  - Case 1 (Vector hijack via `w_hygiene=0.0`): Contig `k141_pcdna` (1,100 bp) has 9 hits to `Cloning vector pcDNA3.1` (`bitscore=1200, staxids=32630`, `w_hygiene=0.0`) and 1 hit to *Klebsiella pneumoniae* (`bitscore=1060`, within $\Delta B=150$, `pident=99.0%, qcov=0.45`, `staxids=573`, `w_hygiene=1.0`), plus `AMRFinderPlus` calling `blaTEM-1`. Must NOT let `573` win at `support_fraction=1.0` or emit `blaTEM-1` as clinical AMR!
  - Case 2 (Natural plasmid control): Contig `k141_kpc` (2,200 bp) hits `Klebsiella pneumoniae plasmid pKPC-2` (`bitscore=3900, pident=99.8%, qcov=1.0, staxids=573`) with `0` UniVec hits and `AMRFinderPlus` calling `blaKPC-2`. Must NOT be zeroed by `"plasmid"` in `BAD_TITLE_TERMS`.
- **Mode / CLI Flags**: `SampleContext(sample_id="S1", batch_id="B1", mode=RunMode.CLINICAL, input_type=InputType.DNA, raw_read_pairs=1_000_000, nonhost_read_pairs=10_000)`
- **Expected Track 2 Schema Output (`ContigDecisionRecord` & `TaxonSummaryCall`)**:
  - `k141_pcdna`: `confidence_tier == ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND`, `final_taxid == 32630`, `"VECTOR_OR_SYNTHETIC_ARTIFACT" in warnings`, and `TaxonSummaryCall` for `573` excludes `k141_pcdna` and `blaTEM-1`.
  - `k141_kpc`: `final_taxid == 573`, `confidence_tier in (ConfidenceTier.HIGH_CONFIDENCE, ConfidenceTier.MODERATE_CONFIDENCE)`, `"blaKPC-2" in taxon_573.amr_genes`.
- **Exact `assert` Invariants**:
  ```python
  assert pcdna_rec.confidence_tier == ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
  assert pcdna_rec.final_taxid != 573
  assert "VECTOR_OR_SYNTHETIC_ARTIFACT" in pcdna_rec.warnings
  assert "blaTEM-1" not in kpc_summary.amr_genes
  assert kpc_rec.final_taxid == 573
  assert kpc_rec.confidence_tier != ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
  assert "blaKPC-2" in kpc_summary.amr_genes
  ```
```

#### Fixture T2-2: `fm_t2_dag_skew_and_long_contig_delta_b`
```markdown
### Fixture: `fm_t2_dag_skew_and_long_contig_delta_b`
- **Target behavior**:
  - Case 1 (GenBank accession skew): Contig `k141_skew` (450 bp conserved locus) has 180 distinct `sseqid` rows of *Escherichia coli* (`562`), 10 rows of *Shigella flexneri* (`623`), and 10 rows of *Salmonella enterica* (`28901`), all at `bitscore=820, pident=99.5%, qcov=1.0`. Must deduplicate per unique species TaxID before computing `f(u)`.
  - Case 2 (Long-contig $\Delta B_{\max}=150$ trap): Contig `k141_long` (20,000 bp) hits *Enterobacter cloacae* (`550`) at `bitscore=35000, pident=99.5%` and sister species *Enterobacter hormaechei* (`158836`) at `bitscore=34780, pident=99.1%` ($\Delta = 220$ bits $= 0.63\%$ of `B_max`, > fixed `150`!). Must retain `158836` in `competing_taxa` and check margin rather than blindly locking `550` at `100%` support.
- **Mode / CLI Flags**: `SampleContext(..., mode=RunMode.CLINICAL, input_type=InputType.DNA)`
- **Exact `assert` Invariants**:
  ```python
  assert skew_rec.final_rank == "family"
  assert skew_rec.final_name == "Enterobacteriaceae"
  assert skew_rec.confidence_tier != ConfidenceTier.HIGH_CONFIDENCE
  assert len(long_rec.competing_taxa) >= 1
  assert any(ct.taxid == 158836 for ct in long_rec.competing_taxa)
  assert long_rec.competing_taxa[0].delta_bitscore_from_winner == pytest.approx(220.0)
  ```
```

#### Fixture T2-3: `fm_t2_orf_double_count_and_frameshift_eve`
```markdown
### Fixture: `fm_t2_orf_double_count_and_frameshift_eve`
- **Target behavior**:
  - Case 1 (Multi-caller overlapping ORFs): Contig `k141_overlap` (1,200 bp) has overlapping CDS predictions `[100..1000]` from `Pyrodigal` (`orf_p1`, hitting virus `V1`) and `[103..1000]` from `TransDecoder` (`orf_t1`, hitting virus `V1`), plus 1 non-overlapping ORF `[1020..1180]` (`orf_p2`, hitting host/bacteria). Overlapping predictions on `[100..1000]` must NOT double `W_orf` or increment `n_distinct_orfs` twice.
  - Case 2 (Coronavirus programmed ribosomal frameshift in RNA): Contig `k141_cov` (8,500 bp) in `--mode wildlife --input_type rna` has `DIAMOND -F 15` frame-shift alignment across `ORF1a/1b` of *Alphacoronavirus* (`Riboviria`), 0 internal stop codons in functional domains, and 0 host flanks. Must NOT be demoted as `EVE_ARTIFACT`.
- **Mode / CLI Flags**: `SampleContext(..., mode=RunMode.WILDLIFE, input_type=InputType.RNA)`
- **Exact `assert` Invariants**:
  ```python
  assert overlap_summary.n_distinct_orfs == 2  # NOT 3
  assert cov_rec.confidence_tier in (ConfidenceTier.HIGH_CONFIDENCE, ConfidenceTier.MODERATE_CONFIDENCE)
  assert "EVE_ARTIFACT" not in cov_summary.contamination_status
  ```
```

#### Fixture T2-4: `fm_t2_unassembled_double_count_and_clonal_stack`
```markdown
### Fixture: `fm_t2_unassembled_double_count_and_clonal_stack`
- **Target behavior**:
  - Case 1 (Mate double-count across 210 bp `rnaviralSPAdes` contig): Read pair `pair_1` has R1 mapped to 210 bp contig `k_210` (TaxID `11072` JEV) and R2 unmapped; `k_210` has `mapped_reads=4` (2 pairs + R1 of `pair_1`). Unassembled rescue verifies R2 of `pair_1` + 2 fully unmapped JEV pairs (`pair_2`, `pair_3`). Total attributed read pairs for `11072` must equal `5` (not `6`).
  - Case 2 (Non-deduped RNA clonal stack): 4 identical PCR-duplicate pairs (`distinct_minimizers == 12`, identical 1-locus start/end) map to *Staphylococcus aureus* in `--mode clinical --input_type rna --specimen_class sterile` (where `--dedup` is disabled). Must NOT be elevated to `MODERATE_CONFIDENCE` via `READ_ONLY_VERIFIED`.
- **Mode / CLI Flags**: `SampleContext(..., mode=RunMode.CLINICAL, input_type=InputType.RNA, specimen_class=SpecimenClass.STERILE)`
- **Exact `assert` Invariants**:
  ```python
  assert jev_summary.total_reads_attributed == 5  # unique read pairs, no R1/R2 double-count
  assert staph_summary.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
  assert staph_summary.confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
  assert "CLONAL_UNASSEMBLED_STACK" in staph_summary.warnings
  ```
```

#### Fixture T2-5: `fm_t2_batch_rpm_index_hop_and_pooled_coi`
```markdown
### Fixture: `fm_t2_batch_rpm_index_hop_and_pooled_coi`
- **Target behavior**:
  - Case 1 (RPM-ratio index-hop bypass): Same NovaSeq lane `L001`: `Donor` has `20_000_000` raw reads and `100_000` *Nipah henipavirus* reads (`5,000 RPM`); low-depth `Victim` has `500_000` raw reads and `200` hopped *Nipah* reads (`0.2%` of Donor's raw reads, `100%` ANI to Donor contig), giving `Victim = 400 RPM` → `RPM ratio = 0.08 >> 0.005`! Raw-read bleed detector (`200 / 100_000 = 0.002 <= 0.02`) must still catch `Victim` as `INDEX_HOP_SUSPECT`.
  - Case 2 (Pooled wildlife COI): Sample declared `Pteropus_alecto` (`9407`) is a roost pool with `metacoxi` COI fractions `9407: 0.36`, `Pteropus poliocephalus: 0.34`, `Rousettus: 0.30`. Must remain `QCStatus.host_coi_concordant is True` (pooled co-dominant) rather than raising `HOST_COI_MISMATCH`.
  - Case 3 (`DELETED` TaxID in `TaxonSummaryCall`): A contig with `TaxIDResolutionStatus.DELETED` (`final_taxid=None`) must serialize cleanly without `ValidationError`.
- **Mode / CLI Flags**: `SampleContext(..., mode=RunMode.WILDLIFE, input_type=InputType.RNA, declared_host_taxid=9407)`
- **Exact `assert` Invariants**:
  ```python
  assert victim_nipah_summary.contamination_status == "INDEX_HOP_SUSPECT"
  assert victim_nipah_summary.confidence_tier == ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
  assert pooled_qc.host_coi_concordant is True
  assert "HOST_COI_MISMATCH" not in pooled_qc.qc_flags
  assert deleted_summary.taxid is None or deleted_summary.taxid == 0  # schema must allow unresolved deleted calls
  ```
```

#### Fixture T4-1: `fm_t4_scatter_gather_determinism_and_partial_batch`
```markdown
### Fixture: `fm_t4_scatter_gather_determinism_and_partial_batch`
- **Target behavior**:
  - Case 1 (Scatter-gather multi-HSP tie invariance): Run `pathogen-disco consensus` on identical hits split across `1` chunk vs `4` shuffled chunks where contig `k141_tie` has two HSPs to `sseqid=NC_001` tying on `(bitscore=500, evalue=1e-120, pident=98.0)` at `qstart=1..300` vs `qstart=400..700` with `staxids="562;623"` vs `"623;562"`. Output `contig_calls.tsv` and `taxon_summary.json` must be **byte-for-byte identical**.
  - Case 2 (Manifest hash invalidation): Changing `taxdump/merged.dmp` while keeping file byte length identical changes `manifest_sha256`, which must alter the Nextflow task cache hash input tuple.
  - Case 3 (Partial batch NTC failure): Batch `B_fail` declares `NTC_01` (`is_negative_control=True`) and `Sample_A`, but `NTC_01` fails upstream (`status="FAILED"`). `Batch Aggregator` must NOT emit `contamination_status="CLEAN"` silently; it must flag `"BATCH_CONTROLS_INCOMPLETE"` and cap `Sample_A` below `HIGH_CONFIDENCE` for clinical auto-signout.
- **Exact `assert` Invariants**:
  ```python
  assert bytes_1_chunk == bytes_4_chunks_shuffled
  assert cache_key(manifest_v1) != cache_key(manifest_v2_same_size)
  assert "BATCH_CONTROLS_INCOMPLETE" in sample_a_qc.qc_flags
  assert sample_a_summary.confidence_tier != ConfidenceTier.HIGH_CONFIDENCE
  ```
```

---

### 5. Retained Cross-Track Disagreements & Uncertainties for Human Review

Per Phase 0 rigor, the following **seven genuine cross-track disagreements and open empirical uncertainties** are preserved explicitly for human decision-making prior to Phase 1 implementation:

1. **Vector `w_hygiene = 0.0` vs. Pre-Consensus `UniVec` Hard Quarantine (Track 2 vs. Track 3):**
   - *Track 2 (`02_` §2.4 Step 1)* uses $w_{\text{hygiene}} = 0.0$ inside `W_hit` for `BAD_TITLE_TERMS` (noting `"plasmid"` risk in §4), which causes weaker non-vector hits to achieve `100%` support and drops natural bacterial plasmids.
   - *Track 3 (FM-C2, Fixture T2-1)* requires `UniVec` + synthetic TaxID (`32630`/`81077`) hard quarantine *before* $\mathcal{H}_{\text{near}}$ while removing `"plasmid"` from automatic `BAD_TITLE_TERMS` demotion.
   - *Human Decision Needed:* Confirm pre-consensus `UniVec` quarantine and exact exception rules for viral-backbone vs. natural bacterial plasmids.

2. **Per-Accession Summation vs. Per-Species-TaxID Deduplication in $f(u)$ (Track 2 vs. Track 3):**
   - *Track 2 (`02_` §2.4 Step 3)* sums weights across all hits in $\mathcal{H}_{\text{near}}$ (splitting only multi-TaxID rows by $1/K$).
   - *Track 3 (FM-A1, FM-E2, Fixture T2-2)* requires collapsing duplicate GenBank accessions to `max(W_hit)` per unique species TaxID so database submission skew (e.g., 180 *E. coli* vs. 10 *Shigella*) cannot force false species calls.
   - *Human Decision Needed:* Choose strict `max` per species TaxID vs. capped top-$M$ accessions per species.

3. **Full 2×2 Tool Stack vs. Lean Phase 1 HPC Container Footprint (Track 2 vs. Track 4):**
   - *Track 2 (`02_` §1.3–1.5)* introduces `RiboDetector` (PyTorch BiLSTM), `Hostile`, `rnaviralSPAdes`, `metaSPAdes`, `TransDecoder`, `MetaEuk`, `Salmon`, `BWA-MEM2`, `Bracken`, `PyHMMER`, `SILVA 138.2 SSU+LSU`, and `UniVec`.
   - *Track 4 (`04_` §4.1, §6.2)* scopes containers and `manifest.yaml` around `SortMeRNA`, `MEGAHIT`, `Prodigal`, `Kallisto`, `Kraken2`, `BLASTn`, `DIAMOND`, `AMRFinderPlus`, and `TaxonKit`.
   - *Human Decision Needed:* Approve the expanded container/manifest bill of materials (including PyTorch/GPU vs. CPU trade-off for `RiboDetector`) or phase it across Phase 1a (core Decision Engine + `Hostile` + `rnaviralSPAdes`/`MEGAHIT`) and Phase 1b (`RiboDetector` + `MetaEuk`/`TransDecoder`).

4. **Index-Hopping Threshold (`0.5%` RPM vs. `2%–5%` Raw-Read Ratio) & `decontam` Applicability (Track 2 vs. Track 3):**
   - *Track 2 (`02_` §2.6)* proposes `RPM_ratio < 0.005` (`0.5%`) and `p_decontam < 0.05` (`>= 3` NTCs).
   - *Track 3 (FM-D3, Fixture T2-5)* demonstrates RPM ratios fail when donor/victim sequencing depths differ and `0.5%` misses documented `0.2%–2%+` ExAmp bleed.
   - *Human Decision Needed:* Lock raw-read bleed ratio as the formula and calibrate `0.5%` vs. `2%` (UDI) vs. `5%` (combinatorial) on Tier 4 Gadi NovaSeq runs.

5. **`DIAMOND -F 15` Frame-Breaks as EVE Evidence (Track 2 vs. Track 3):**
   - *Track 2 (`02_` §1.4.4)* counts `DIAMOND -F 15` frame-breaks `> 0` as 1 of 4 EVE criteria.
   - *Track 3 (Fixture T2-3)* warns that programmed ribosomal frameshifting (*Coronaviridae*, *Retroviridae*) and low-depth assembly indels also trigger `-F 15` frame breaks.
   - *Human Decision Needed:* Require multiple internal stop codons / host-junction evidence rather than single frameshift markers for EVE demotion.

6. **Per-Sample Nextflow DAG Isolation vs. Batch-Level `decontam` / Index-Hopping Barrier (Track 4 vs. Track 2):**
   - *Track 4 (`04_` §5.2)* isolates sample DAGs so failed samples never stall healthy samples.
   - *Track 2 (`02_` §2.6)* requires batch-wide aggregation across all samples and NTCs.
   - *Human Decision Needed:* Choose between blocking batch sign-out until NTCs succeed vs. emitting provisional per-sample outputs stamped `BATCH_CONTROLS_INCOMPLETE`.

7. **`$PBS_JOBFS` `core_nt` Staging Policy vs. `/g/data` Direct Read (Track 4 Internal Tension):**
   - *Track 4* allocates `150.GB` `jobfs` for `process_blast_chunk` (`§3.3`) while listing `core_nt` at `210 GB` (`§6.2`) with `stage_to_jobfs_policy: "if_batch_ge_30m"`.
   - *Human Decision Needed:* Benchmark on Gadi Phase 1 whether `core_nt` should stay read-only on `/g/data` (staging only `clustered_nr.dmnd` and `cdd` to `$PBS_JOBFS`) to avoid `ENOSPC` and multi-TB Lustre `rsync` storms.

---

## 4. Literature & Technical References

1. **Conserved gene / rRNA & housekeeping misclassification in mNGS:**
   - Gu W, Miller S, Chiu CY. *Clinical Metagenomic Next-Generation Sequencing for Pathogen Detection.* Annual Review of Pathology: Mechanisms of Disease. 2019;14:319–338.
   - Simner PJ, Miller S, Carroll KC. *Understanding the Promises and Hurdles of Metagenomic Next-Generation Sequencing as a Diagnostic Tool for Infectious Diseases.* Clinical Infectious Diseases. 2018;66(5):778–788.
2. **rRNA sequence conservation & taxonomic ambiguity:**
   - Quast C, Pruesse E, Yilmaz P, et al. *The SILVA ribosomal RNA gene database project: improved data processing and web-based tools.* Nucleic Acids Research. 2013;41(D1):D590–D596.
3. **Clinical mNGS low-abundance reads, CSF LoD, and Microbial Sequencing Boards:**
   - Wilson MR, Sample HA, Zorn KC, et al. (Chiu CY, Miller S). *Clinical Metagenomic Sequencing for Diagnosis of Meningitis and Encephalitis.* New England Journal of Medicine. 2019;380(24):2327–2340.
   - Chiu CY, Miller SA. *Clinical metagenomics.* Nature Reviews Genetics. 2019;20(6):341–355.
4. **Cross-kingdom homology & metagenomic classifier benchmarking:**
   - Breitwieser FP, Baker DN, Salzberg SL. *KrakenUniq: confident and fast metagenomics classification using unique k-mer counts.* Genome Biology. 2018;19:198.
   - Kalantar KL, Carvalho T, de Bourcy CFA, et al. *IDseq—An open source cloud-based pipeline and analysis service for metagenomic pathogen detection and monitoring.* GigaScience. 2020;9(10):giaa111.
5. **Endogenous Viral Elements (EVEs) causing false viral detections in DNA & RNA metagenomics:**
   - Katzourakis A, Gifford RJ. *Endogenous viral elements in animal genomes.* PLoS Genetics. 2010;6(11):e1001191.
   - Parrish NF, Fujino K, Shiromoto Y, et al. *Endogenous viral elements: genomic fossils and functional co-option / metagenomic confounding.* (See also `detectEVE` & viral metagenomics host-filtering reviews, PMC/NIH).
6. **Chimeras & host integration vs. exogenous viruses:**
   - Blanco-Melo D, et al. / Holmes EC. *Viral metagenomics and endogenous viral elements in non-model wildlife hosts.*
7. **GenBank large-scale sequence contamination (>2M entries):**
   - Steinegger M, Salzberg SL. *Terminating contamination: large-scale search identifies more than 2,000,000 contaminated entries in GenBank.* Genome Biology. 2020;21:115.
   - Astashyn A, et al. *NCBI Foreign Contamination Screen (FCS).* Genome Biology. 2024;25:60.
8. **Human contamination in bacterial RefSeq genomes creating spurious proteins:**
   - Breitwieser FP, Pertea M, Zimin AV, Salzberg SL. *Human contamination in bacterial genomes has created thousands of spurious proteins.* Genome Research. 2019;29(6):954–960.
9. **Vector/UniVec contamination, PhiX174 carryover, & CMV/SV40 reagent artifacts:**
   - NCBI UniVec Database Documentation (`https://www.ncbi.nlm.nih.gov/tools/vecscreen/univec/`).
   - Mukherjee S, Huntemann M, Ivanova N, Kyrpides NC, Pati A. *Large-scale contamination of microbial isolate genomes by Illumina PhiX control.* Standards in Genomic Sciences. 2015;10:18.
10. **MEGAHIT assembly graphs & short-read metagenomic chimeras:**
    - Li D, Liu CM, Luo R, Sadakane K, Lam TW. *MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph.* Bioinformatics. 2015;31(10):1674–1676.
11. **Chimeric contig detection & splitting in MEGAHIT assemblies:**
    - Mineeva O, et al. / DeepMM & DeepMAsED (*Evaluating and splitting interspecies chimeric contigs in metagenome-assembled genomes*).
12. **Read dispersion / unique k-mer coverage criteria for sparse pathogen calls:**
    - Breitwieser FP, Baker DN, Salzberg SL. *KrakenUniq.* Genome Biology. 2018;19:198.
13. **Low-biomass clinical mNGS & negative-control thresholding:**
    - Wilson MR, et al. *NEJM.* 2019;380:2327–2340; Schlaberg R, et al. *Validation of Metagenomic Next-Generation Sequencing Tests for Universal Pathogen Detection.* Archives of Pathology & Laboratory Medicine. 2017;141(6):776–786.
14. **Kitome & reagent contamination in low-biomass specimens:**
    - Salter SJ, Cox MJ, Turek EM, et al. *Reagent and laboratory contamination can critically impact sequence-based microbiome analyses.* BMC Biology. 2014;12:87.
    - Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ. *Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data (`decontam`).* Microbiome. 2018;6:226.
15. **Index hopping on Illumina patterned flow cells & UDI mitigation:**
    - Costello M, Fleharty M, Abreu J, et al. *Characterization and remediation of sample index swaps by non-redundant dual indexing on massively parallel sequencing platforms.* BMC Genomics. 2018;19:332.
16. **Clinical mNGS impact of barcode bleed:**
    - Larsson AJM, Stanley G, Sinha R, Weissman IL, Sandberg R. *Computational correction of index switching in multiplexed sequencing libraries.* Nature Methods. 2018;15:305–307.
17. **Ribo-depletion failure & non-model host rRNA leakage:**
    - Herbert ZT, Kershner JP, Butty VL, et al. *Cross-site evaluation of ribosomal RNA depletion kits for RNA-seq.* BMC Genomics. 2018;19:199.
18. **NCBI TaxDump (`merged.dmp`, `delnodes.dmp`), TaxonKit `reformat2`, and BLAST `staxids`:**
    - Shen W, Ren H. *TaxonKit: A practical and efficient NCBI taxonomy toolkit.* Journal of Genetics and Genomics. 2021;48(9):844–850 (and TaxonKit v0.20.0 documentation on `reformat2` & `merged.dmp`/`delnodes.dmp`).
19. **TaxonKit missing/deleted TaxID handling:**
    - TaxonKit GitHub issues & documentation (`https://bioinf.shenwei.me/taxonkit/`).
20. **BLAST+ `-max_target_seqs` pitfall:**
    - Shah N, Nute MG, Warnow T, Pop M. *Misunderstood parameter of NCBI BLAST impacts the correctness of bioinformatics workflows.* Bioinformatics. 2019;35(9):1613–1614.
