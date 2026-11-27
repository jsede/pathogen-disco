# `pathogen-disco` v2.0 — Scientific Review, Mode-Adaptive Decision Engine & Benchmarking Framework Specification

**Document ID:** `docs/audit/02_scientific_review_and_decision_engine_spec.md`  
**Track:** Track 2 — Scientific Review, Mode-Adaptive Decision Engine & Benchmarking Framework (Phase 0 Audit & Design)  
**Baseline Codebase Audited:** `pathogen-disco` v1.3.1 (`Base_scripts/`)  
**Status:** Phase 0 Read-Only Architectural & Scientific Specification (No production workflows executed; no biological ground-truth dataset provided at Phase 0)

---

## Epistemic Hygiene & Evidence Tagging Convention

Per Phase 0 verification standards, every claim in this document is explicitly categorized:

| Tag | Meaning |
|---|---|
| **`[VERIFIED-CODE]`** | Directly observed in `Base_scripts/` with exact filename, function name (if applicable), and 1-based line number(s). |
| **`[VERIFIED-LIT]`** | Independently verified against peer-reviewed literature or official tool/database documentation cited in Section 5. |
| **`[PROPOSAL]`** | Architectural, algorithmic, or schema design proposed for `pathogen-disco` v2.0. |
| **`[HYPOTHESIS]`** | Quantitative threshold, weight, heuristic cutoff, or expected biological behavior requiring empirical calibration/validation on benchmark data (logged in Section 4). |

---

## Executive Summary

`pathogen-disco` v1.3.1 is a PBS Pro shotgun metagenomic/metatranscriptomic pipeline (`Base_scripts/submit_pathogen-disco.v1.3.1.sh`, `config_pathogen-disco.v1.3.1.sh`, Stages `A`–`F` + `X`, and `helper_scripts/`) targeting pathogen discovery across hosts ranging from *Homo sapiens* to bats, birds, horses, cats, and pigs (`config_pathogen-disco.v1.3.1.sh:38-48`). While v1.3.1 incorporates several scientifically valuable ideas—including dual nucleotide (`BLASTn`) and protein (`DIAMOND`) searches, contig remapping for unassembled read recovery, `MetaCOXI` cytochrome oxidase I (COI) host profiling, host sex checking (`X-check-sex`), and three progressively refined Python taxonomy consensus prototypes (`pathogen_disco_taxonomy_consensus*.py`)—forensic scientific auditing reveals critical structural, algorithmic, and biological failure modes:

1. **No RNA/DNA or Clinical/Wildlife Branching (`[VERIFIED-CODE]`):** `config_pathogen-disco.v1.3.1.sh:1-61` and `A-filter.pbs` through `F-orf-cdd.pbs` execute an identical workflow regardless of nucleic acid type or study domain. In RNA libraries, `fastp --dedup` (`A-filter.pbs:65`) distorts transcript/viral abundance (`[VERIFIED-LIT]`), while in DNA libraries, `SortMeRNA` (`A-filter.pbs:97-110`) strips diagnostic microbial 16S/18S/28S rDNA loci and `kallisto` (`B-assemble.pbs:87-98`) applies RNA transcript isoform EM quantification to DNA contigs.
2. **Unsafe Host Depletion (`[VERIFIED-CODE]`):** Stage A combines aggressive local alignment (`bowtie2 --very-sensitive-local`, `A-filter.pbs:256-257`) with an **unconditional** `kraken2` pass against `HPRC_db` using default `--confidence 0.0` (`A-filter.pbs:278-285`), even when `host` is a bat, bird, or livestock species. At `--confidence 0.0`, a single minimizer match strips non-host reads, risking loss of conserved eukaryotic/fungal/parasite exons and contaminated HPRC sequences (`[VERIFIED-LIT]`).
3. **Disconnected & Broken Downstream Integration (`[VERIFIED-CODE]`):**
   - `submit_pathogen-disco.v1.3.1.sh:33` makes Stage E (`E-summary.pbs`) depend only on Stages C and D (`afterok:$JOB_C:$JOB_D`), **orphaning Stage F (`F-orf-cdd.pbs`)** and `amrfinder` (`C-blast.pbs:34-38`).
   - `C-blast.pbs:51` and `D-diamond.pbs:52` emit **9-column** tabular outputs (`qseqid qlen sseqid stitle pident length evalue bitscore staxids`), whereas all three `pathogen_disco_taxonomy_consensus*.py` scripts require **14 columns** for BLAST (`read_blast`, `v2.1_lineage.py:280-296`) and **13 columns** for DIAMOND (`read_diamond`, `v2.1_lineage.py:304-319`), and none of the consensus scripts are invoked in `E-summary.pbs`.
   - `E-summary.pbs:66-167` takes a single highest-bitscore hit per contig/ORF and passes `--consolidated-hit nt` to `merge_outputs.py` (`E-summary.pbs:165`), where `pick_best` (`merge_outputs.py:142-193`) compares raw BLASTn nucleotide bitscores directly against DIAMOND amino-acid bitscores—an apples-to-oranges comparison that systematically biases toward long nucleotide alignments.
   - `E-summary.pbs:107-110` treats `$2` (`qlen` from `diamond blastp`, which is in **amino acids**) as `qlen_nt`, miscomputing `bits_per_kbp` by a factor of ~3.
4. **Silent Taxonomy Truncation & Rank-Gap LCA Failure (`[VERIFIED-CODE]`):**
   - `E-summary.pbs:77-78,108-109` and `merge_outputs.py:128` discard all TaxIDs after the first semicolon in `staxids`.
   - In `pathogen_disco_taxonomy_consensus_v2_lineage.py` and `v2.1_lineage.py`, `strict_lca_from_evidence` (`v2.1_lineage.py:459-478`) and `common_lineage` (`v2.1_lineage.py:215-229`) iterate linearly over `["domain", "phylum", "class", "order", "family", "genus", "species"]` and execute `break` on the first empty rank. Because many viruses and eukaryotes lack `phylum`, `class`, or `order` in NCBI Taxonomy, LCA traversal halts prematurely at `domain` (or `none`) even when hits agree at `family`, `genus`, or `species`.
5. **Absent Eukaryotic/Viral Safeguards & Batch QC (`[VERIFIED-CODE]`):** `Prodigal -p meta` (`B-assemble.pbs:70-73`) cannot splice eukaryotic introns in fungal/parasite contigs (`[VERIFIED-LIT]`), `unassembled` reads (`B-assemble.pbs:118-145`) never reach alignment verification or the final report, and there is no negative-control (kitome) comparison, cross-sample index-hopping check, EVE (endogenous viral element) screening, or sample-QC gating from `metacoxi` / `X-check-sex`.

This specification defines: (1) a comprehensive scientific audit and 2×2 branching redesign of Stages A–F + X; (2) a deterministic, mode-adaptive **Smart Taxonomy Tracking & Decision Engine** (`Pydantic v2` / `Polars`-ready) built on version-pinned NCBI TaxDump + ICTV alignment; (3) a four-tier **Modular Benchmarking Framework** separating technical verification from biological validation; and (4) an explicit **Register of Assumptions & Empirical Validation Requirements**.

---

## 1. Upstream Scientific Audit (Stages A–F + X + Metacoxi) Across the 2×2 Matrix

### 1.1 Forensic Scientific Audit of v1.3.1 Pipeline Stages

| Stage / File | Exact Code Reference `[VERIFIED-CODE]` | Scientific Intent in v1.3.1 | Verified Defects, Biases & Scientific Risks |
|---|---|---|---|
| **Config & Orchestration** | `config_pathogen-disco.v1.3.1.sh:31-61`; `submit_pathogen-disco.v1.3.1.sh:13-38` | Centralize paths, host index, chrX/chrY, threads/RAM; submit DAG `A -> B -> {C,D,F,X}` and `{C,D} -> E`. | No `--mode` (`clinical`/`wildlife`) or `--input_type` (`rna`/`dna`). Stage F orphaned from Stage E (`submit:33`). Stage X depends on B (`submit:37`) despite consuming Stage A output (`A-filter.pbs:264`). |
| **A: QC & Complexity** | `A-filter.pbs:65-89` (`fastp`, `prinseq++`) | Trim adapters/low-Q (`Q<15`, `len<50`), deduplicate, drop DUST `>0.5` low-complexity reads. | `--dedup` (`A-filter.pbs:65`) runs unconditionally on RNA libraries, truncating high-abundance transcripts/viruses (`[VERIFIED-LIT]`). `prinseq++ -threads 4` (`A-filter.pbs:79`) discards singletons (`A-filter.pbs:84-85`) and relies on DUST rather than entropy. |
| **A: rRNA Removal & rRNA Kraken2** | `A-filter.pbs:97-146` (`sortmerna`, `kraken2 16S_SILVA138_db`) | Separate rRNA from mRNA/non-rRNA; classify rRNA reads. | Runs on DNA libraries (`--input_type dna`), discarding 16S/18S/28S/ITS pathogen DNA. `--paired_in` (`A-filter.pbs:97`) drops whole pairs if one mate hits rRNA. `16S_SILVA138_db` (`A-filter.pbs:136`) cannot separate host 18S/28S rRNA from fungal/parasite rRNA, and Kraken2 uses `--confidence 0.0`. No ribo-depletion failure flag. |
| **A: Non-rRNA Kraken2** | `A-filter.pbs:158-167` (`pluspf_20240319`) | Rapid read-level k-mer overview prior to host depletion. | Default `--confidence 0.0` produces high false-positive tails (`[VERIFIED-LIT]`). `--use-mpa-style` (`A-filter.pbs:159`) strips TaxIDs from the report. Outputs are never integrated into Stage E. |
| **A: MetaCOXI Host Profiling** | `A-filter.pbs:185-243`; `metacoxi.sum.sh:22-30`; `metacoxi.plot.py:11-32` | Identify host/metazoan species via COI mapping (`MetaCOXI`). | Filters `$7>0` (`Plus_reads>0`, `A-filter.pbs:207`), ignoring `Minus_reads` (`$8`). `Covered_percent>5` and `Covered_bases>50` (`A-filter.pbs:208-209`) are permissive, while `--end-to-end` (`A-filter.pbs:188`) fails on divergent unsequenced wildlife hosts. Results are plotted as pie charts (`metacoxi.plot.py:19`) and never compared against declared `host` metadata. |
| **A: Host Depletion** | `A-filter.pbs:256-292` (`bowtie2`, `samtools fastq`, `kraken2 HPRC_db`) | Remove host reads, then residual human reads. | `bowtie2 --very-sensitive-local` (`A-filter.pbs:257`) can strip microbial/eukaryotic reads sharing short (≥20 bp) conserved motifs; coordinate-sorted BAM (`A-filter.pbs:260`) is piped to `samtools fastq -n -f 13` (`A-filter.pbs:266`) without `samtools collate` / name-sorting (mate-pairing risk under multi-threaded sort) and drops pairs/singletons (`-s /dev/null`) if either mate maps. Unconditional `HPRC_db` Kraken2 (`A-filter.pbs:280`) with `--confidence 0.0` runs on non-human wildlife samples, risking false depletion of conserved metazoan/fungal/parasite reads. |
| **X: Host Sex Check** | `X-check-sex.pbs:44-80` | Infer genetic sex from `host-mapping-report.log` X/Y read counts. | Sums `$7+$8` without chromosome length or autosomal normalization (`X-check-sex.pbs:61-62`). Sets `if (y_reads == 0) y_reads = 1` (`X-check-sex.pbs:65`), so zero host reads (`0 / 1 = 0.0 <= 3.5`) silently calls `"Male"` (`X-check-sex.pbs:70-74`). Inverted for ZW birds (`Anser_anser`, `Psittacula_echo` in `config:38,44`). Invalid for RNA-seq without expression caveats. |
| **B: Assembly & ORF Calling** | `B-assemble.pbs:54-77` (`megahit`, `prodigal`, `seqtk`) | Assemble non-host reads (`≥300 bp`) and predict ORFs (`≥150 nt / ≥50 aa`). | `megahit` only (no `rnaviralSPAdes` or `metaSPAdes`). `prodigal -p meta` (`B-assemble.pbs:73`) breaks on eukaryotic spliceosomal introns (fungi/parasites) and misses frameshifted/short (<50 aa) viral ORFs (`[VERIFIED-LIT]`); `seqtk -L 150` vs `-L 50` (`B-assemble.pbs:75-76`) diverges at 150 nt (49 aa excluding stop codon), and no 10-col `orf_map` TSV is generated. |
| **B: Abundance & Unassembled Reads** | `B-assemble.pbs:87-145` (`kallisto`, `bowtie2`, `pileup.sh`, `kraken2`) | Quantify contigs (TPM + read fold); classify unassembled reads. | `kallisto` (`B-assemble.pbs:88-92`) uses RNA transcript EM on DNA contigs and crashes the entire `IDs.list` batch on 0-contig samples under `set -euo pipefail` (`B-assemble.pbs:13,88,103`); TPM normalizes only to assembled non-host contigs, hiding host/unassembled denominator effects. Coordinate-sorted BAM (`B-assemble.pbs:112`) feeds `samtools fastq -n -f 13` (`B-assemble.pbs:118`) without `collate`; `unassembled` reads go only to `kraken2 pluspf` (`--confidence 0.0`, `B-assemble.pbs:138`) and are excluded from Stage E. |
| **C: AMR & BLASTn** | `C-blast.pbs:34-51` (`amrfinder`, `blastn core_nt`) | Detect AMR genes; align contigs to NCBI `core_nt`. | `amrfinder` (`C-blast.pbs:34`) is not merged into Stage E and lacks vector context. `blastn` emits 9 columns (`C-blast.pbs:51`) without `qstart qend sstart send sskingdoms`, breaking `consensus*.py` schema expectations. `-max_hsps 1` (`C-blast.pbs:48`) hides multi-HSP coverage and chimeric contigs; `-max_target_seqs 50` (`C-blast.pbs:47`) risks early heuristic truncation (`[VERIFIED-LIT]`). |
| **D: DIAMOND Protein** | `D-diamond.pbs:43-52` (`diamond blastp clustered_nr`) | Align predicted ORFs (`≥50 aa`) against `clustered_nr`. | Only queries Prodigal ORFs (fails on eukaryotic introns, frameshifts, short ORFs). Emits 9 columns (`D-diamond.pbs:52`), incompatible with 13-column `read_diamond` in `consensus*.py`. |
| **F: ORF Functional Domains** | `F-orf-cdd.pbs:35-42` (`rpsblast cdd`) | Annotate conserved protein domains on ORFs. | Disconnected from Stage E (`submit:33`). Uses `-comp_based_stats 0` (`F-orf-cdd.pbs:38`), increasing compositional false positives on low-complexity/repetitive regions. |
| **E: Summary & Legacy Consensus** | `E-summary.pbs:61-182`; `merge_outputs.py:38-46,142-319`; `parse_mNGS.top10.awk:43-110`; `consensus*.py` | Pick best hits, lookup taxonomy via `taxonkit reformat2`, merge tables, summarize top 10. | `E-summary.pbs` drops `Minus_reads` (`cut -f1,2,3,7` at `E-summary:61`), takes 1 top hit/contig (`nt`) and 1 top hit across all ORFs (`nr`), keeps only first TaxID (`split($9, tx, /;/)`, `E-summary:77,108`), divides AA bitscore by `qlen_aa` labeled as `qlen_nt` (`E-summary:107-110`), compares raw `nt` vs `nr` bitscores (`merge_outputs.py:142-193`; `parse_mNGS.top10.awk:52`), splices `nt_`/`nr_` ranks independently in `consolidate_lineage` (`merge_outputs.py:38-46`, risking cross-kingdom chimeric lineages), hardcodes `cut` column numbers (`E-summary:171`), and sorts TPM with `sort -nr` (`E-summary:175`, mis-sorting scientific notation). `consensus*.py` prototypes are unwired, shift `boost_confidence` (`high`+`low` -> `"low"` in `v1:935-943` vs `"medium"` in `v2.1:243-253`), crash on missing `retained_for_diamond` when `orf_assign` is empty (`v2.1:783`), collapse `nt` species to `diamond` genus in Case 2 (`v2.1:1179-1189`), break LCA on missing intermediate ranks (`v2.1:220-228,464-477`), and lack mode/batch/EVE/marker logic. |

---

### 1.2 The 2×2 Operational Matrix (`--mode` × `--input_type`)

`pathogen-disco` v2.0 MUST parameterize every sample by two orthogonal axes:
- `--mode`: `clinical` | `wildlife`
- `--input_type`: `rna` | `dna`
- Optional clinical context: `--specimen_class` (`sterile` | `non_sterile` | `unspecified`, default `unspecified`).

| Pipeline Dimension | Cell 1: `clinical` × `rna` | Cell 2: `clinical` × `dna` | Cell 3: `wildlife` × `rna` | Cell 4: `wildlife` × `dna` |
|---|---|---|---|---|
| **Primary Biological Target** | Active RNA/DNA virus replication, actively transcribed bacteria, fungi, and eukaryotic parasites in human clinical specimens. | DNA viruses, bacteria, fungi, eukaryotic parasites, AMR loci in human clinical specimens. | Divergent/novel RNA & DNA viruses, active bacteria/fungi/parasites across non-model/unsequenced hosts or pools. | DNA viruses, bacteria, fungi, parasites in non-model/unsequenced hosts, environmental/host tissues, or pools. |
| **QC & Deduplication** | `fastp` adapter/Q-trim + entropy filter; **NO `--dedup`** (preserve transcript/viral expression); optional optical dedup only. | `fastp` adapter/Q-trim + entropy filter + **sequence/PCR `--dedup` enabled** (unless UMI-handled). | `fastp` adapter/Q-trim + entropy filter; **NO `--dedup`**. | `fastp` adapter/Q-trim + entropy filter + **`--dedup` enabled**. |
| **rRNA Handling & QC** | **RiboDetector** (CPU/GPU) or SortMeRNA -> split rRNA into Host vs Bacterial vs Fungal/Parasite via SILVA SSU+LSU. **Flag ribo-depletion failure** if host rRNA > threshold. Route non-host microbial rRNA to capped genus/family marker summary. | **Bypass rRNA depletion** (never discard rDNA!). **Suppress ribo-depletion failure flags.** Tag 16S/18S/28S/ITS contigs/reads for conserved-marker rank caps. | **RiboDetector** -> split rRNA into Metazoan vs Bacterial vs Fungal/Parasite via SILVA SSU+LSU. **Flag ribo-depletion failure**. Non-model host rRNA binned cleanly without stripping fungi/parasites. | **Bypass rRNA depletion** & suppress failure flags. Tag 16S/18S/28S/ITS loci for conserved-marker rank caps (prevent false species calls). |
| **Host Identification & Depletion** | **Strict**: `X-check-sex` (normalized X/Y vs autosomal) + `metacoxi` COI verify `Homo sapiens` (flag swap). Deplete via **Hostile** (masked T2T-CHM13v2.0 + HLA) + optional HPRC Kraken2 (`--confidence >= 0.25` + conserved-domain mask). | Same as `clinical × rna`, plus retain/mask human ERV/repetitive loci carefully to avoid EVE false positives. | **Host-Aware & Adaptive**: `metacoxi` COI (with divergence tolerance) + `X-check-sex` (XY/ZW-aware if host genome provided). If sequenced host genome exists -> masked Hostile/Bowtie2 depletion. **If unsequenced host -> skip aggressive short-read host subtraction**; resolve host post-assembly via cross-kingdom BLASTn/DIAMOND LCA. **Do NOT blindly run `HPRC_db` depletion** (flag human handler reads instead). | Same as `wildlife × rna`, plus **EVE safeguard**: compare viral coverage depth & flanking sequences against host genomic contigs. |
| **De Novo Assembly** | **rnaviralSPAdes** primary (`--min-contig-len 200`), deterministic pre-assembly gating (`ntcard`/read count) to **MEGAHIT** if non-viral complexity/RAM exceeds budget. | **metaSPAdes** primary (`--min-contig-len 300`), deterministic pre-assembly gating to **MEGAHIT** for high-depth/complex samples. | **rnaviralSPAdes** primary (`--min-contig-len 200`) for RNA viral quasispecies/recovery; deterministic pre-gated **MEGAHIT** for high-complexity pools. | **MEGAHIT** primary (scalable for deep/diverse wildlife DNA) or **metaSPAdes** when pre-gated depth/RAM permit (`--min-contig-len 250–300`). |
| **Unassembled Read Recovery** | **High priority** (especially `sterile`): Kraken2 (`--confidence >= 0.15`) + Bracken + targeted BLASTn/DIAMOND `blastx` verification on candidate pathogen singletons. | **High priority** (especially `sterile` low-biomass): Kraken2 (`--confidence >= 0.15`) + Bracken + targeted BLASTn/DIAMOND `blastx` verification. | Kraken2 (`--confidence >= 0.10`) + DIAMOND `blastx --sensitive` on clustered/non-host unassembled reads to catch low-titer divergent viruses/parasites. | Kraken2 (`--confidence >= 0.10`) + targeted BLASTn/DIAMOND verification on unassembled non-host reads. |
| **Abundance & Expression** | Dual normalization: **Total-Read RPM** (clinical burden) AND **Non-Host TPM/CPM** (`Salmon`/`Bowtie2`) + genome breadth. Active transcription context. | **Total-Read RPM**, **Mean/Median Depth**, **Coverage Breadth (%)**, and **Evenness** (`BWA-MEM2`/`Bowtie2`). No RNA TPM. | Dual **Total-Read RPM** + **Non-Host TPM/CPM** + breadth. Multi-species/co-infection abundance preserved. | **Total-Read RPM**, **Depth**, **Coverage Breadth (%)**, and **Host-Ratio Depth** (for EVE detection). |
| **ORF & Functional Annotation** | `Pyrodigal` (`pyrodigal-gv`) + `TransDecoder` (spliced transcripts) + `DIAMOND blastx -F 15` rescue + `CDD`/`PyHMMER` (`-comp_based_stats 1/2`) + `AMRFinderPlus`. | `Pyrodigal` (`pyrodigal-gv`) + `DIAMOND blastx -F 15` (intron/frameshift rescue for fungi/parasites/viruses) + `CDD`/`PyHMMER` + `AMRFinderPlus`. | `Pyrodigal` (`pyrodigal-gv`) + `TransDecoder` + `DIAMOND blastx -F 15 --ultra-sensitive` + `CDD`/viral-RdRp HMMs. | `Pyrodigal` (`pyrodigal-gv`) + `MetaEuk` / `DIAMOND blastx -F 15 --more-sensitive` + `CDD`/`PyHMMER` + `AMRFinderPlus`. |
| **Decision Engine & QC** | Strict species gates, `sterile` vs `non_sterile` commensal flagging, strict kitome/NTC & index-hop demotion, human-actionable tiering. | Same + **DNA EVE suppression** + **conserved 16S/18S/ITS species cap**. | Rank-adaptive genus/family/order calls (`novel_lineage_candidate` without false species forcing); multi-kingdom & pooled-host support; kitome/index-hop flagging. | Same + **DNA EVE suppression** + **conserved-locus cap** + host-exon bleed guard. |

---

### 1.3 Host Identification & Clever Host Depletion

#### 1.3.1 Scientific Critique of v1.3.1 Host & Sample-QC Modules
1. **Conserved-Region Stripping via Local Alignment (`[VERIFIED-CODE]`):** `A-filter.pbs:256-257` runs `bowtie2 --very-sensitive-local` (`-D 20 -R 3 -N 0 -L 20 -i S,1,0.50`, seed length 20 bp in local mode). Combined with `samtools fastq -n -f 13` (`A-filter.pbs:266`), which retains a read pair *only* if both mates are unmapped (`flags 1+4+8 = 13`), any bacterial, fungal, or parasitic read containing a ≥20 bp local match to conserved eukaryotic/mitochondrial/rRNA-like regions in the host assembly causes **the entire read pair to be discarded**.
2. **Unconditional `HPRC_db` Depletion (`[VERIFIED-CODE]`):** `A-filter.pbs:278-285` runs `kraken2 --db HPRC_db` on *every* sample regardless of whether `host` is human (`config:42`) or a wildlife species (`config:38-48`). Worse, `kraken2` is invoked without `--confidence`, defaulting to `--confidence 0.0` (`[VERIFIED-LIT]`: a single matching 31-mer minimizer triggers classification). Because HPRC assemblies contain unmasked low-complexity/conserved domains—and reference assemblies occasionally harbor trace microbial sequence—unconditional HPRC subtraction at `--confidence 0.0` risks stripping genuine fungal/parasitic/viral reads in both human and non-human samples.
3. **`X-check-sex.pbs` Methodological Flaws (`[VERIFIED-CODE]`):**
   - Sums raw `Plus_reads + Minus_reads` (`$7 + $8`, `X-check-sex.pbs:61-62`) without normalizing for chromosome length (`T2T-CHM13v2.0` chrX ≈ 154.3 Mb vs chrY ≈ 62.4 Mb, a ~2.47× baseline length difference even in an XY male) or pseudoautosomal regions (PAR1/PAR2, where X and Y share near-100% identity).
   - `if (y_reads == 0) y_reads = 1` (`X-check-sex.pbs:65`) causes a failed/swapped sample with `x_reads = 0, y_reads = 0` to compute `ratio = 0.00 <= 3.5` and report `"Male"`.
   - Hardcodes mammalian XY logic (`ratio > 3.5 -> Female`, `X-check-sex.pbs:70-74`), which is inverted for **ZW avian hosts** present in `config_pathogen-disco.v1.3.1.sh:38,39,43,44,48` (*Anser anser*, *Eolophus roseicapilla*, *Nymphicus hollandicus*, *Psittacula echo*, *Trichoglossus moluccanus*), where females are heterogametic (ZW) and males are homogametic (ZZ).
   - Applies DNA ploidy logic to RNA-seq, where X/Y read counts reflect tissue-specific gene expression (e.g., *XIST*, testis/somatic Y expression) rather than 2:1 vs 1:1 DNA dosage.
4. **`metacoxi` Underutilization & Strandedness Bug (`[VERIFIED-CODE]`):**
   - `A-filter.pbs:207` filters `if($7>0)` (`Plus_reads > 0`), ignoring `Minus_reads` (`$8` in `title.metacoxi.txt:1`).
   - `A-filter.pbs:188` uses `--end-to-end --no-mixed --no-discordant`, which fails to align reads from wildlife species whose exact COI haplotype is >3–5% divergent from `MetaCOXI` entries.
   - Outputs remain isolated in `reports/${i}.metacoxi-summary.tsv` (`A-filter.pbs:240`) and are never checked against `host` config or used to detect sample swaps/cross-species contamination.

#### 1.3.2 Proposed v2.0 Host-Awareness & Depletion Architecture `[PROPOSAL]`

1. **First-Class Sample-QC & Host-Awareness Stage (`QC-Host`):**
   - **`metacoxi` v2:** Align paired non-rRNA reads (or raw trimmed reads) to `MetaCOXI` (`[VERIFIED-LIT]`: Balech et al. 2022, >5.6M harmonized BOLD/ENA COI sequences with NCBI TaxIDs) using `--local` or `--sensitive` with noise-rejection filters (`Plus_reads + Minus_reads >= 10`, `Covered_percent >= 25.0%`, `Covered_bases >= 150 bp` `[HYPOTHESIS]`, fixing the v1.3.1 `$7>0` minus-strand omission and 50 bp noise leak). Handle empty tables gracefully (`COI_NO_SIGNAL`, zero `matplotlib` crash). Resolve TaxIDs through the pinned Taxonomy Engine (`merged.dmp`/`delnodes.dmp` aware) and compute the dominant host/metazoan species fraction (`top_coi_species`, `top_coi_fraction`, `n_metazoan_species_detected`), distinguishing `HOST_COI_MISMATCH` (`>50%` foreign vertebrate COI) from informational `COI_PARASITE_OR_VECTOR_SIGNAL` (`>=5%` arthropod/nematode/platyhelminth COI).
   - **`X-check-sex` v2:**
     - Compute length-normalized coverage depth on **unique, non-PAR regions** of sex chromosomes ($D_X = \text{reads}_{\text{nonPAR-X}} / L_{\text{nonPAR-X}}$, $D_Y = \text{reads}_{\text{nonPAR-Y}} / L_{\text{nonPAR-Y}}$) and autosomal baseline depth $D_{\text{auto}}$.
     - Require minimum autosomal + sex-chromosome read support (`autosomal_host_reads >= 1000` and $N_X + N_Y \ge 100$ reads `[HYPOTHESIS]`); below floor, emit `INDETERMINATE_LOW_DEPTH` (never `"Male"`!).
     - Support `sex_system` per host manifest (`XY` mammals vs `ZW` birds) using normalized depth ratios ($D_X / D_{\text{auto}}$ and $D_Y / D_X$).
     - For `--input_type rna`: compute sex call **only as an advisory `RNA_EXPRESSION_SEX_MARKER`**, or supplement with sex-specific transcript markers (e.g., *XIST* vs *RPS4Y1*/*DDX3Y*/*UTY* in mammals) rather than DNA ploidy thresholds (`[HYPOTHESIS]`).
2. **Clever Host Depletion Without Stripping Fungi, Parasites, or Conserved Regions:**
   - **Reference Masking & FCS Pre-Audit (Mandatory):** Host reference indexes (T2T-CHM13v2.0 + HLA + Mito, and wildlife `GCF_*`/`GCA_*` genomes) MUST be **NCBI FCS-GX / UniVec contaminant-screened** and **microbe/rRNA/conserved-domain-masked** following the **Hostile** paradigm (`[VERIFIED-LIT]`: Constantinides et al. 2023, *Bioinformatics* — masking conserved microbial/rRNA sequences in human references improves bacterial read retention from ≥99.989% to ≥99.997% while maintaining ≥99.6% human depletion). Never extract unmapped reads from a coordinate-sorted BAM via `samtools fastq -n` without `samtools collate` or name-sorting (`sort -n`), and avoid discarding conserved-motif pairs when only one mate shares a short (<50 bp) local hit.
   - **Mode-Specific Strategy:**
     - **`--mode clinical`:** Use **Hostile** (Bowtie2 backend for Illumina short reads with masked T2T-CHM13v2.0 + HLA + optional pangenome; or CIGAR alignment-fraction gating `aligned_len >= 0.70 * read_len` DNA / `>= 0.65 * read_len` RNA or splice-aware `HISAT2`/`STAR` per Track 3 `FM-B3`), followed optionally by a masked HPRC `Kraken2` pass ONLY with `--confidence >= 0.25` (or `--minimum-hit-groups >= 3`, `[HYPOTHESIS]`) and **never** subtracting reads classified below Eukaryota/Metazoa or hitting fungal/parasitic k-mers (competitive check). Note: `Hostile` (`Bowtie2`, ~3–4 GB RAM) is preferred over `BWA-MEM2` (~100 GB RAM, `[VERIFIED-LIT]`) and `minimap2 -x sr` (slightly higher false-positive microbial depletion risk, `[VERIFIED-LIT]`) when precision on low-biomass clinical microbes/fungi is paramount.
     - **`--mode wildlife` (Sequenced Host):** Deplete against the verified host genome (matched to `metacoxi` COI!) using masked `Bowtie2 --end-to-end --sensitive` (`Hostile`). If `metacoxi` detects a **different** metazoan species from declared `host` (e.g., pooled diet/vector/host swap), emit `HOST_COI_MISMATCH` and avoid aggressive depletion against the wrong genome. **Never run `HPRC_db` deletion automatically in wildlife mode**; instead, report human reads as a `HUMAN_HANDLER_CONTAMINATION` QC metric.
     - **`--mode wildlife` (Unsequenced / Divergent Host):** **Do NOT force short-read subtraction against a distant surrogate genome** (e.g., mapping an unsequenced *Miniopterus* bat against *Pteropus alecto* with `--very-sensitive-local`). Distant local subtraction cannot reliably remove divergent host UTRs/introns while disproportionately stripping conserved eukaryotic housekeeping genes shared with fungi and apicomplexan/kinetoplastid parasites. Instead, assemble directly (or subtract only verified rRNA/mitochondrial COI/host-mRNA if `rna`) and **resolve host vs pathogen contigs post-assembly via cross-kingdom LCA** (BLASTn `core_nt` + DIAMOND `nr`), segregating Metazoa/Chordata contigs into a `host_background` audit partition (`[PROPOSAL]`).

---

### 1.4 RNA vs DNA Branching (`--input_type rna` vs `--input_type dna`)

#### 1.4.1 rRNA Depletion & QC
- **Scientific Problem (`[VERIFIED-LIT]`):** In total-RNA metatranscriptomics (`--input_type rna`), ribosomal RNA typically comprises 70–95% of raw reads unless physically ribo-depleted; removing rRNA *in silico* accelerates assembly and prevents conserved 16S/18S/28S rRNA from flooding non-coding contig assemblies. Conversely, in shotgun DNA (`--input_type dna`), rRNA operons (16S/18S/28S/ITS) are high-copy genomic markers essential for detecting low-abundance bacteria, fungi, and eukaryotic parasites.
- **Tool Comparison (`SortMeRNA v4.3` vs `RiboDetector`):**
  - `SortMeRNA` (`A-filter.pbs:97`): alignment-based against 8 static SILVA/Rfam FASTA files (`A-filter.pbs:99-106`).
  - `RiboDetector` (`[VERIFIED-LIT]`: Deng et al. 2022, *Nucleic Acids Research*): BiLSTM neural network trained on diverse rRNAs; produces **≥6× fewer misclassifications** than SortMeRNA, runs **~15× faster on CPU** (and ~50× on GPU), and generalizes to divergent/novel rRNAs sharing **<90% identity** with training sequences (crucial for unsequenced wildlife hosts and divergent parasites).
- **v2.0 Design (`[PROPOSAL]`):**
  - **When `--input_type rna`:**
    1. Use **RiboDetector** (primary, CPU/GPU) with `SortMeRNA v4.3` as an optional reproducible legacy toggle.
    2. Classify the separated rRNA read fraction against a **comprehensive SSU+LSU database** (e.g., SILVA 138.2 SSU+LSU Ref NR99 via `Kraken2` with `--confidence 0.15` `[HYPOTHESIS]` or `SILVA` + host rRNA), decomposing rRNA into: `host_metazoan_rRNA_%`, `bacterial_rRNA_%`, `fungal_parasite_euk_rRNA_%`, and `other_rRNA_%`. (Fixes the v1.3.1 `16S_SILVA138_db` blind spot where 18S/28S host vs fungal rRNA cannot be distinguished!)
    3. Emit **`RIBO_DEPLETION_QC`** metrics and flag `RIBO_DEPLETION_FAILURE` if `host_rRNA_pct > 50%` (warning) or `> 75%` (severe failure, `[HYPOTHESIS]`).
    4. Route **non-host microbial rRNA** (bacterial 16S/23S, fungal/parasite 18S/28S/ITS) into a **Marker-Evidence Channel** (never discarded silently, and **strictly capped at Genus/Family** in the Decision Engine unless corroborated by non-rRNA genomic evidence).
  - **When `--input_type dna`:**
    1. **Disable rRNA read removal** (`RiboDetector`/`SortMeRNA` bypassed so 16S/18S/28S/ITS DNA reads remain in the assembly/read pool).
    2. **Suppress all ribo-depletion failure QC flags** (`RIBO_DEPLETION_QC = NOT_APPLICABLE_DNA`).
    3. Computationally **tag** assembled contigs and reads aligning to rDNA/ITS loci (via lightweight `SortMeRNA`/`Infernal`/rRNA reference screen or BLASTn feature check) so the Decision Engine enforces **conserved-marker rank caps** (Section 2.6).

#### 1.4.2 Quality, Complexity Trimming, Spike-In Depletion & PCR Deduplication
- **Trimming (`fastp`):** Retain `fastp` (`config:8`) for adapter auto-detection (`--detect_adapter_for_pe`), quality trimming (`--qualified_quality_phred 15`, `--unqualified_percent_limit 25`), poly-G/poly-X tail trimming (`--trim_poly_g --trim_poly_x --poly_g_min_len 10 --poly_x_min_len 10`, essential for two-color Illumina NovaSeq/NextSeq chemistry absent in `A-filter.pbs:65`), and **post-trim** minimum length (`--length_required 50`).
- **Complexity Filtering:** Evaluate `PRINSEQ++ -lc_dust 0.5` (`A-filter.pbs:79`, currently single-sample 4 threads, dropping singletons) vs `fastp --low_complexity_filter` / `BBDuk entropy=0.7`. Recommend `BBDuk` Shannon entropy (`entropy=0.7 entropywindow=50`) or `fastp --low_complexity_filter` integrated into the same I/O pass as QC trimming to eliminate extra FASTQ disk serialization (`[PROPOSAL]`).
- **Pre-Assembly PhiX174 & ERCC92 Spike-In Screen (`FM-C3` Guardrail, `[PROPOSAL]`):** Map QC-trimmed reads specifically against **PhiX174 (`NC_001422.1`)** and **ERCC92** (`>=95%` identity over `>=80%` read length) rather than stripping all `Microviridae`, logging exact `phix_reads_removed` and `ercc_reads_removed` counters into `QCStatus` (paired with post-assembly contig quarantine in §2.4).
- **PCR Deduplication Branch (`[VERIFIED-LIT]`):**
  - Parekh et al. (2016, *Scientific Reports*) demonstrated that in non-UMI bulk RNA-seq, identical read pairs largely represent **natural biological duplicates** from high-expression transcripts and short viral genomes; computational sequence/coordinate deduplication truncates expression dynamic range, degrades FDR, and destroys viral abundance signal.
  - Therefore:
    - **`--input_type dna`:** Enable sequence deduplication (`fastp --dedup` or `BBTools clumpify.sh dedupe`) to curb PCR amplification artifacts prior to assembly and coverage calculation.
    - **`--input_type rna`:** **Disable `--dedup` by default.** Optionally permit **optical-duplicate-only** removal (`clumpify.sh dedupe optical` with platform-specific distance) for patterned flow cells (`[PROPOSAL]`).

#### 1.4.3 De Novo Assembly Selection & Settings
- **Literature Evaluation (`[VERIFIED-LIT]`):**
  - **rnaviralSPAdes** (Meleshko et al., 2022, *Bioinformatics*): outperforms general metagenomic assemblers (`metaSPAdes`, `MEGAHIT`) on RNA virus genome fraction, NGA50, and viral quasi-species/uneven coverage handling.
  - **metaSPAdes** (Nurk et al., 2017): yields higher contiguity and longer/more complete microbial genomes than MEGAHIT when RAM allows, but can exceed memory/walltime on massive complex metagenomes.
  - **MEGAHIT** (Li et al., 2015): succinct de Bruijn graph assembler with low RAM footprint; robust first-line/fallback assembler for massive wildlife/environmental datasets.
  - **Trinity**: optimized for eukaryotic isoform splice graphs; excessive runtime/memory and chimeric isoform inflation make it inferior to `rnaviralSPAdes`/`MEGAHIT` for multi-kingdom pathogen discovery (`[PROPOSAL]`).
- **v2.0 Matrix Recommendation (`[PROPOSAL]`):**
  - **Deterministic Pre-Assembly Gating (No Runtime OOM Fallback):** Assembler selection MUST be decided deterministically *prior* to launching the assembler using input `nonhost_read_pairs` and fast k-mer cardinality (`ntcard`, `[HYPOTHESIS]` budgets calibrated to node RAM), **never** via runtime OOM (`exitStatus 137`) fallback—ensuring identical inputs never yield queue-dependent assembly differences across HPC RAM tiers.
  - **`rna` (`clinical` & `wildlife`):** Primary **rnaviralSPAdes** with `--min-contig-len 200` (captures short segmented viral segments and divergent fragments while downstream Decision Engine gates short contigs `<300 bp` via multi-read support and identity floors) when below the pre-assembly `ntcard`/read-count ceiling; otherwise deterministically select **MEGAHIT**.
  - **`dna` (`clinical`):** Primary **metaSPAdes** (`--min-contig-len 300`) for maximum bacterial/fungal/DNA-viral contiguity when within pre-assembly `ntcard`/read-count complexity bounds; otherwise deterministically select **MEGAHIT**.
  - **`dna` (`wildlife`):** Primary **MEGAHIT** (`--min-contig-len 250–300`) for scalable multi-kingdom/pooled-field memory efficiency, with optional `--assembler metaspades` override for low-complexity tissues.
  - **Mandatory Contig Canonicalization & Header Normalization:** Sort assembled contigs deterministically by `(-len, sha256(seq))` prior to `seqkit split2` scatter chunking (eliminating multi-threaded assembler output-order variance) and standardize FASTA headers (`{sample}__contig_{idx}`) independent of assembler-specific prefixes (`B-assemble.pbs:61` `sed "s/>k/>${i}_k/g"` silently fails for SPAdes `>NODE_...` headers!).

#### 1.4.4 Abundance Quantification, Expression Caveats & DNA EVE Safeguards
1. **Replace `kallisto` in DNA (`[VERIFIED-CODE]`, `[PROPOSAL]`):** `B-assemble.pbs:87-98` runs `kallisto` on DNA contigs. v2.0 MUST:
   - **`--input_type dna`:** Align non-host reads to assembled contigs with `Bowtie2 --end-to-end` (or `BWA-MEM2`) -> compute **Mean Depth**, **Median Depth**, **Covered Bases**, **Coverage Breadth (%)**, **Total-Read RPM** ($\text{reads}_{\text{taxon}} / N_{\text{raw\_reads}} \times 10^6$), and **Non-Host RPKM/CPM**.
   - **`--input_type rna`:** Use `Salmon`/`kallisto` (or `Bowtie2` + `featureCounts`/contig read counting) to compute **Non-Host TPM** (useful for comparing relative transcription *within* the non-host transcriptome) alongside **Total-Read RPM** (essential to avoid denominator inflation when 99.5% of reads are host-depleted, where 5 contaminant reads can appear as 100,000 TPM!). Active transcription (`rna`) must still be checked against rRNA/housekeeping bias.
2. **Endogenous Viral Element (EVE) Safeguards in `--input_type dna` (`[VERIFIED-LIT]`, `[PROPOSAL]`):**
   - Germline EVEs (retroviruses, endogenous bornavirus/filovirus/parvovirus/circovirus elements) in host chromosomes closely resemble exogenous viruses in BLAST/DIAMOND (`[VERIFIED-LIT]`).
   - v2.0 MUST implement a deterministic **EVE Risk Classifier** for viral calls in `dna` mode (and flagged advisory in `rna` mode, as EVEs can be transcribed as mRNA/piRNA):
     1. **Non-Retroviral RNA-Virus-in-DNA Plausibility Rule (`FM-B2` Guardrail):** In `--input_type dna`, any viral contig assigned to a **non-retroviral RNA virus** (`Riboviria` excluding `Pararnavirae`/`Retroviridae`) MUST automatically trigger `rna_virus_in_dna_library_eve` and be quarantined as `confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND` + `quarantine_status = QuarantineStatus.EVE_ARTIFACT` (derived `call_tier = "SUSPECTED_EVE"`, never `HIGH_CONFIDENCE` active infection).
     2. **Chimeric Host-Flank Test:** Does the viral contig contain flanking host/metazoan sequence, LTRs, or transposon/LINE/SINE repeats (`RepeatMasker`/host BLASTn overlap within `<500 bp` on the same contig)? Note: `single_orf_dominant` (`>=0.70`) MUST NOT mask a contig containing both a viral ORF and a flanking host/ERV interval.
     3. **ORF Integrity & Pseudogene Test (PRF-Exempt):** Are viral ORFs disrupted by **$\ge 2$ premature internal stop codons** across a conserved viral coding domain (or pseudogenized fragments paired with host flanking sequence)? **Explicitly exclude natural programmed ribosomal frameshifting (`PRF`)**—such as `-1`/`+1` ribosomal slip sites in intact polyproteins (*Coronaviridae* `ORF1a/1b`, *Retroviridae* `gag-pro-pol`, *Astroviridae*) lacking premature internal stop codons—as well as isolated single-indel low-coverage (`<5×`) `DIAMOND -F 15` frame-breaks without internal stops from counting as an EVE pseudogene criterion.
     4. **Diploid Coverage Parity Test:** Does viral contig depth fall within $0.5\times\text{--}2.0\times$ of `host_autosomal_median_depth` (where measurable), with uniform host-like GC/coverage?
     5. **Taxonomic Prior:** Does the hit belong to EVE-prone lineages (e.g., *Retroviridae*, *Metaviridae*, *Pseudoviridae*, endogenous *Parvoviridae*/*Circoviridae*/*Bornaviridae*) without exogenous structural/non-structural genome completeness?
   - Any viral hit triggering the RNA-virus-in-DNA gate OR $\ge 2$ structural/depth EVE criteria (requiring `>= 2` premature internal stops and/or host flanking when frameshift-driven) in `--input_type dna` MUST be assigned `confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND` and `quarantine_status = QuarantineStatus.EVE_ARTIFACT` (derived `call_tier = "SUSPECTED_EVE"`) and demoted from active-infection reporting.

#### 1.4.5 Unmapped & Unassembled Read Recovery
- **v1.3.1 Gap (`[VERIFIED-CODE]`):** `B-assemble.pbs:118-145` extracts paired unassembled reads (`samtools fastq -n -f 13 -F 256` from coordinate-sorted BAM `B-assemble.pbs:112`, discarding singletons via `-s /dev/null`) and passes them *only* to `kraken2 pluspf_20240319` (`--confidence 0.0`). Low-abundance pathogens (e.g., 3–20 reads of *Cryptococcus*, *Plasmodium*, *N. meningitidis*, or a viral pathogen in clinical CSF) that fail de novo assembly are invisible to Stage C/D/E.
- **v2.0 Recovery Channel (`[PROPOSAL]`):**
  1. **Exclusive R1/R2 Mate-Pair Partitioning (Zero Double-Counting):** Run `samtools collate` (or name-sort) before `samtools fastq`. Partition read pairs (`read_id`) **exclusively** between assembled contigs and unassembled rescue: any paired-end read where **at least one mate** (`R1` or `R2`) maps to an assembled contig is attributed **solely** to `ContigDecisionRecord.mapped_reads` (as a mapped pair) and **MUST NOT** send its unmapped mate via `-f 4` into `unassembled_verified_reads` (preventing double-counting in `TaxonSummaryCall.total_reads_attributed`). Route into the unassembled channel **only pairs where both mates are unmapped (`-f 13 -F 256`)** plus true single-end reads/orphaned QC singletons (`-f 4` where no mate exists in the pair).
  2. Run `Kraken2` (`--confidence >= 0.15` clinical / `>= 0.10` wildlife `[HYPOTHESIS]`) + **Bracken** (or `KrakenUniq`-style distinct minimizer tracking) against a cross-kingdom database (PlusPFP / custom 4-kingdom DB including fungi & eukaryotic parasites).
  3. **Spatial / K-mer Dispersion & NTC Gate (`FM-D2` Guardrail):** Require `distinct_kmer_positions / total_read_pairs >= 2.0` AND `read_dispersion_kmer_bins >= 2` (or $\ge 2$ non-overlapping genomic loci `[HYPOTHESIS]`) so stacked PCR-duplicate reads on a single 150 bp locus (e.g., non-deduped RNA clonal stacks or kitome 16S) are flagged `CLONAL_UNASSEMBLED_STACK` and blocked from `MODERATE_CONFIDENCE`, alongside clean NTC clearance (`§2.6`).
  4. **Targeted Alignment Verification (`--mode clinical` & high-priority `wildlife`):** Extract unassembled reads assigned to any pathogen-candidate taxon (or top-N non-host clusters after exact/98% dereplication via `vsearch`/`mmseqs`) and verify via **BLASTn (`core_nt`) + DIAMOND `blastx`** (`--sensitive`).
  5. Feed verified read-only hits into the Decision Engine tagged `evidence_basis = EvidenceBasis.READ_ONLY_VERIFIED` (`assembly_status = "unassembled_read_rescue"`), assigned `confidence_tier = ConfidenceTier.MODERATE_CONFIDENCE` with `quarantine_status = QuarantineStatus.CLEAN` and `clinical_context_flag = "PATHOGEN_PRIORITY"` (derived `call_tier = "PROBABLE_UNASSEMBLED"` / `"TRACE_ALERT_REVIEW"`) in `--specimen_class sterile` ONLY when validated by orthogonal alignment and genomic dispersion, or capped at `ConfidenceTier.LOW_CONFIDENCE_CANDIDATE` in non-sterile samples or clonal stacks (`[PROPOSAL]`).

---

### 1.5 Optimal Nucleotide / Protein / ORF-CDD Annotation Stack Across All 4 Kingdoms

| Layer | v1.3.1 Tool & Defect `[VERIFIED-CODE]` | Evaluated Alternatives `[VERIFIED-LIT]` | v2.0 Recommended Stack & Rationale `[PROPOSAL]` |
|---|---|---|---|
| **Nucleotide Search** | `blastn -db core_nt` with 9-col outfmt, `-max_hsps 1`, `-max_target_seqs 50` (`C-blast.pbs:44-51`). | `BLASTn` (`core_nt` / `nt`), `minimap2`, `KMA` (CCMetagen). | **NCBI `BLASTn` against `core_nt`** (`[VERIFIED-LIT]`: <50% size of `nt`, retains tree-of-life/metagenomic diversity while pruning redundant chromosome builds; optional full `nt` or fungal/parasite RefSeq supplement if specialized eukaryotic loci are missing). Emit **headered 14-column outfmt** (`qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids sskingdoms`), set `-max_hsps 5` (to enable non-overlapping HSP merging & chimera checks), and `-max_target_seqs 250` (`[VERIFIED-LIT]`: mitigates Shah et al. 2019 heuristic top-hit truncation). Validate column count/types on ingest (`SchemaValidationError` on 9-col drift). |
| **ORF Prediction** | `prodigal -p meta` (`B-assemble.pbs:70-73`), `seqtk -L 150 / 50`. | `Pyrodigal` / `pyrodigal-gv`, `TransDecoder`, `GeneMarkS-T`, `MetaEuk`, `ORFfinder`. | **Hybrid Kingdom-Aware Strategy with Deterministic Interval Deduplication:** (1) **`Pyrodigal` + `pyrodigal-gv`** (`[VERIFIED-LIT]`: exact Prodigal parity in native Python + giant-virus/alternative-code models; lower AA floor to 30 aa for short viral ORFs; emit standardized 10-col `orf_map.parquet`). (2) **`TransDecoder`** on RNA contigs or **`MetaEuk`** on DNA contigs lacking clean prokaryotic coding density (`[VERIFIED-LIT]`: solves Prodigal's inability to splice eukaryotic introns in fungi/parasites; see §6.3 for Gadi container/SU trade-off). (3) **Multi-Caller ORF Deduplication:** Whenever multiple callers predict ORFs on the same contig, deterministically deduplicate per contig prior to `orf_map.parquet` emission and `DIAMOND` weighting—merging/resolving any pair of same-strand CDS intervals sharing **$\ge 50\%$ overlap** of the shorter interval (`[HYPOTHESIS]`) by retaining the highest-scoring caller/frame (preferring spliced `TransDecoder`/`MetaEuk` models over fragmented calls on intron-bearing contigs), preventing `W_orf` and `n_distinct_orfs` double-counting. |
| **Protein Search** | `diamond blastp` on Prodigal ORFs vs `clustered_nr` with 9-col outfmt (`D-diamond.pbs:43-52`). | `DIAMOND blastp` / `blastx -F 15`, `MMseqs2`, `BLASTp/x`. | **Two-Tier DIAMOND (`--more-sensitive` clinical / `--ultra-sensitive` wildlife; `[VERIFIED-LIT]` Buchfink et al. 2021):** (1) `diamond blastp` on predicted ORFs against `nr` (or `clustered_nr` with full cluster-member TaxID expansion/LCA); (2) **Mandatory `diamond blastx --frameshift 15`** (`-F 15`) rescue on contigs with zero ORFs, low coding density (<40%), or suspected viral/eukaryotic frameshifts/introns. Emit headered 13-col outfmt (`... qstart qend sstart send ...`) and enforce distinct `qlen_aa` vs `qlen_nt` fields (`FM-E3`). |
| **Functional Domains, AMR & Artifact Screening** | `rpsblast -db cdd -comp_based_stats 0` (`F-orf-cdd.pbs:35-42`), `amrfinder` (`C-blast.pbs:34-38`) — both orphaned. No vector/contaminant screen. | `rpsblast` (`-comp_based_stats 1/2`), `PyHMMER` (Pfam + curated viral RdRp/capsid HMMs), `InterProScan`, `UniVec`, `Dfam`/`FCS-GX`. | **Integrated Functional & Hygiene Layer:** (1) Run **`rpsblast` (`-comp_based_stats 1`) against CDD** AND/OR **`PyHMMER` against Pfam + curated viral hallmark HMMs (RdRp, capsid, helicase, integrase)** — strictly sequence/HMM-based (no speculative AI structural/PLM dark-matter models). (2) Screen contigs against **NCBI `UniVec_Core`** (`FM-C2`), **Dfam/Host Repeat panel**, and a **Contaminated Accession Blocklist** (`FM-C1`) before taxonomic voting. (3) Integrate `AMRFinderPlus` + `CDD` directly into the Decision Engine, gating AMR calls by `amr_suppressed_vector` so cloning-vector `blaTEM`/`kanR` cassettes are suppressed while natural bacterial plasmids are preserved. |

---

## 2. Formal Algorithmic & Schema Specification: Smart Taxonomy Tracking & Decision Engine

The Decision Engine is designed as a standalone, deterministic, pure-Python module (`Polars` for vectorized hit/contig aggregation + `Pydantic v2` for strict typed data contracts and JSON/TSV serialization), decoupled from workflow scheduling.

### 2.1 Core Data Contracts (`Pydantic v2` Schema Specification) `[PROPOSAL]`

```python
from enum import Enum
from typing import Dict, List, Optional
from pydantic import BaseModel, Field, computed_field

class RunMode(str, Enum):
    CLINICAL = "clinical"
    WILDLIFE = "wildlife"

class InputType(str, Enum):
    RNA = "rna"
    DNA = "dna"

class SpecimenClass(str, Enum):
    STERILE = "sterile"          # e.g., CSF, blood, sterile tissue, synovial fluid
    NON_STERILE = "non_sterile"  # e.g., BAL, sputum, stool, skin/mucosal swab
    UNSPECIFIED = "unspecified"

class KingdomGroup(str, Enum):
    VIRUSES = "viruses"
    BACTERIA = "bacteria"
    FUNGI = "fungi"
    EUK_PARASITE = "eukaryotic_parasite"
    HOST_METAZOA = "host_metazoa"
    ARCHAEA = "archaea"
    OTHER_EUK = "other_eukaryota"
    UNCLASSIFIED = "unclassified"

class TaxIDResolutionStatus(str, Enum):
    ACTIVE = "active"
    MERGED = "merged"
    DELETED = "deleted"
    MISSING_OR_ZERO = "missing_or_zero"

class ConfidenceTier(str, Enum):
    HIGH_CONFIDENCE = "high_confidence"
    MODERATE_CONFIDENCE = "moderate_confidence"
    LOW_CONFIDENCE_CANDIDATE = "low_confidence_candidate"
    FLAGGED_ARTIFACT_OR_BACKGROUND = "flagged_artifact_or_background"

class QuarantineStatus(str, Enum):
    CLEAN = "CLEAN"
    POSSIBLE_KITOME = "POSSIBLE_KITOME"
    LIKELY_KITOME = "LIKELY_KITOME"
    INDEX_HOP_SUSPECT = "INDEX_HOP_SUSPECT"
    EVE_ARTIFACT = "EVE_ARTIFACT"
    VECTOR_OR_SPIKEIN_ARTIFACT = "VECTOR_OR_SPIKEIN_ARTIFACT"
    HOST_EXON_BLEED = "HOST_EXON_BLEED"
    CHIMERIC_SPLIT_QUARANTINE = "CHIMERIC_SPLIT_QUARANTINE"

class EvidenceBasis(str, Enum):
    CONTIG_MULTI_MODALITY = "contig_multi_modality"
    CONTIG_NT_ONLY = "contig_nt_only"
    CONTIG_NR_ONLY = "contig_nr_only"
    READ_ONLY_VERIFIED = "read_only_verified"
    READ_ONLY_KMER = "read_only_kmer"
    RRNA_MARKER_ONLY = "rrna_marker_only"

class SampleContext(BaseModel):
    sample_id: str
    batch_id: str
    flowcell_lane: Optional[str] = None         # Required for FM-D3 lane crosstalk checks
    i7_index: Optional[str] = None              # Dual-index arm check (UDI vs combinatorial)
    i5_index: Optional[str] = None
    mode: RunMode
    input_type: InputType
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED
    declared_host_taxid: Optional[int] = None
    declared_sex: Optional[str] = None          # "M" | "F" | "Unknown"
    sex_system: Optional[str] = None            # "XY" | "ZW" | None
    is_negative_control: bool = False
    is_positive_control: bool = False
    input_dna_rna_ng_ul: Optional[float] = None # Optional for decontam frequency test
    raw_read_pairs: int = Field(ge=0)
    nonhost_read_pairs: int = Field(ge=0)

class QCStatus(BaseModel):
    host_coi_top_taxid: Optional[int] = None
    host_coi_top_name: Optional[str] = None
    host_coi_fraction: float = 0.0
    host_coi_concordant: Optional[bool] = None
    coi_status: str = "NOT_RUN"                 # "COI_SIGNAL"|"COI_NO_SIGNAL"|"COI_PARASITE_OR_VECTOR_SIGNAL"
    genetic_sex_call: str = "INDETERMINATE"     # "Male"|"Female"|"INDETERMINATE_LOW_DEPTH"|"RNA_ADVISORY_..."
    sex_concordant: Optional[bool] = None
    phix_reads_removed: int = 0
    ercc_reads_removed: int = 0
    rrna_total_pct: Optional[float] = None
    rrna_host_pct: Optional[float] = None
    rrna_bacterial_pct: Optional[float] = None
    rrna_euk_microbial_pct: Optional[float] = None
    effective_nonrrna_read_pairs: Optional[int] = None
    ribo_depletion_status: str = "NOT_APPLICABLE" # "PASS"|"WARN"|"FAIL"|"NOT_APPLICABLE"
    can_certify_negative: bool = True           # False if RNA ribo-depletion failure or BATCH_CONTROLS_INCOMPLETE
    human_handler_reads_rpm: float = 0.0
    qc_flags: List[str] = Field(default_factory=list) # e.g. "BATCH_CONTROLS_INCOMPLETE", "HOST_COI_MISMATCH", "SEX_DISCORDANCE", "RIBO_DEPLETION_FAILURE"

class CompetingTaxon(BaseModel):
    taxid: int
    scientific_name: str
    rank: str
    support_fraction: float
    best_bitscore: float
    delta_bitscore_from_winner: float
    best_pident: float
    delta_pident_from_winner: float
    representative_sseqid: str

class ContigDecisionRecord(BaseModel):
    sample_id: str
    contig_id: str
    split_parent_contig_id: Optional[str] = None # Populated if split from chimeric parent contig
    contig_len_bp: int
    mapped_reads: int                           # Exclusive pair attribution (no R1/R2 double-count with unassembled)
    rpm_total_reads: float
    tpm_nonhost: Optional[float] = None          # RNA only
    mean_depth: Optional[float] = None           # DNA only
    host_autosomal_median_depth: Optional[float] = None # Reference depth for DNA EVE diploid parity
    coverage_breadth_pct: float = 0.0
    read_dispersion_kmer_bins: Optional[int] = None     # Distinct positional/k-mer bins supporting contig/reads
    is_chimeric_suspect: bool = False
    is_rrna_or_its_locus: bool = False
    is_conserved_housekeeping: bool = False
    is_univec_vector_artifact: bool = False
    is_db_contaminant_or_host_repeat: bool = False
    amr_suppressed_vector: bool = False          # True blocks vector blaTEM/kanR from clinical AMR reporting
    eve_risk_flags: List[str] = Field(default_factory=list)
    cdd_domains: List[str] = Field(default_factory=list)
    amr_genes: List[str] = Field(default_factory=list)
    final_taxid: Optional[int] = None
    final_name: str
    final_rank: str
    final_kingdom_group: KingdomGroup
    ictv_binomial: Optional[str] = None
    vernacular_alias: Optional[str] = None
    taxid_resolution_status: TaxIDResolutionStatus = TaxIDResolutionStatus.ACTIVE
    confidence_tier: ConfidenceTier
    quarantine_status: QuarantineStatus = QuarantineStatus.CLEAN
    evidence_basis: EvidenceBasis
    support_fraction: float
    nt_support_summary: Optional[Dict] = None
    nr_support_summary: Optional[Dict] = None
    competing_taxa: List[CompetingTaxon] = Field(default_factory=list)
    decision_trace: List[str] = Field(default_factory=list) # Ordered rule IDs
    warnings: List[str] = Field(default_factory=list)

class TaxonSummaryCall(BaseModel):
    sample_id: str
    taxid: Optional[int] = None                  # Nullable for DELETED/MISSING_OR_ZERO/UNCLASSIFIED calls
    unresolved_taxid_key: Optional[str] = None   # Deterministic grouping key (e.g., "DELETED:999999") when taxid is None
    scientific_name: str
    rank: str
    kingdom_group: KingdomGroup
    ictv_binomial: Optional[str] = None
    confidence_tier: ConfidenceTier
    quarantine_status: QuarantineStatus = QuarantineStatus.CLEAN
    evidence_basis: EvidenceBasis
    assembly_status: str = "assembled"           # "assembled"|"unassembled_read_rescue"|"mixed"
    n_contigs: int = 0
    total_assembled_bp: int = 0
    max_contig_len_bp: int = 0
    unassembled_verified_reads: int = 0          # Mate-exclusive unassembled reads (no overlap with mapped_reads)
    distinct_kmer_positions: Optional[int] = None # Spatial dispersion check for FM-D2 read rescue
    total_reads_attributed: int = 0
    rpm_total_reads: float = 0.0
    tpm_nonhost_sum: Optional[float] = None
    estimated_genome_breadth_pct: Optional[float] = None
    n_distinct_orfs: int = 0                     # Interval-deduplicated ORFs across callers
    hallmark_domains: List[str] = Field(default_factory=list)
    amr_genes: List[str] = Field(default_factory=list)
    clinical_context_flag: Optional[str] = None  # "PATHOGEN_PRIORITY"|"COMMENSAL_FLORA"|"OPPORTUNISTIC"
    wildlife_novelty_flag: Optional[str] = None  # "NOVEL_LINEAGE_CANDIDATE"|"KNOWN_TAXON"
    donor_sample_id: Optional[str] = None        # Populated when INDEX_HOP_SUSPECT
    batch_ntc_ratio: Optional[float] = None
    batch_lane_max_ratio: Optional[float] = None # Raw-read bleed ratio b_raw(T, S)
    competing_taxa: List[CompetingTaxon] = Field(default_factory=list)
    decision_trace: List[str] = Field(default_factory=list)
    warnings: List[str] = Field(default_factory=list)

    @computed_field
    @property
    def contamination_status(self) -> str:
        return self.quarantine_status.value

    @computed_field
    @property
    def call_tier(self) -> str:
        """Deterministic derived flat view reconciling orthogonal enums with legacy/fixture triage labels."""
        q_map = {
            QuarantineStatus.INDEX_HOP_SUSPECT: "QUARANTINED_INDEX_HOP",
            QuarantineStatus.LIKELY_KITOME: "QUARANTINED_KITOME",
            QuarantineStatus.POSSIBLE_KITOME: "POSSIBLE_KITOME_REVIEW",
            QuarantineStatus.EVE_ARTIFACT: "SUSPECTED_EVE",
            QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT: "QUARANTINED_VECTOR_OR_SPIKEIN",
            QuarantineStatus.HOST_EXON_BLEED: "QUARANTINED_HOST_BLEED",
            QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE: "CHIMERIC_REVIEW",
        }
        if self.quarantine_status != QuarantineStatus.CLEAN:
            return q_map[self.quarantine_status]
        if self.kingdom_group == KingdomGroup.HOST_METAZOA:
            return "HOST_BACKGROUND"
        if self.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED:
            if self.confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE:
                return "PROBABLE_UNASSEMBLED"
            return "LOW_CONFIDENCE_READ_CANDIDATE"
        if self.confidence_tier == ConfidenceTier.HIGH_CONFIDENCE:
            return "CONFIRMED_PATHOGEN"
        if self.confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE:
            return "PROBABLE_PATHOGEN"
        return "LOW_CONFIDENCE_CANDIDATE"
```

---

### 2.2 Version-Pinned Taxonomy Resolution (NCBI TaxDump + ICTV Alignment) `[PROPOSAL]`

1. **Immutable `TaxonomySnapshot` Manifest:**
   - Every run pins an immutable local TaxDump snapshot (`nodes.dmp`, `names.dmp`, `merged.dmp`, `delnodes.dmp`) identified by `taxdump_release_date` and SHA-256 checksum, plus an optional versioned **ICTV Master Species List (MSL) / Virus Metadata Resource (VMR)** crosswalk table (`[VERIFIED-LIT]`).
   - Importantly, `BLAST core_nt` and `DIAMOND nr` may be built on slightly different snapshot dates from the TaxDump. Therefore, **no TaxID from `staxids` may ever be silently dropped**.

2. **Deterministic TaxID Normalization (`resolve_taxid(raw_tid)`):**
   ```text
   function resolve_taxid(raw_tid, nodes, merged, delnodes):
       if raw_tid is None or raw_tid <= 0:
           return (None, MISSING_OR_ZERO)
       if raw_tid in nodes:
           return (raw_tid, ACTIVE)
       if raw_tid in merged:
           cur = raw_tid
           visited = {cur}
           while cur in merged:
               nxt = merged[cur]
               if nxt in visited: break  # cycle guard
               visited.add(nxt)
               cur = nxt
           if cur in nodes:
               return (cur, MERGED)
       if raw_tid in delnodes:
           return (None, DELETED)
       return (None, MISSING_OR_ZERO)
   ```
   - **Auditability & Invariants (`FM-E1`, `FM-E3`):**
     - Assert `taxonomy_df["taxid"].is_unique` prior to any join (preventing silent `pd.merge` row duplication and TPM inflation).
     - When `MERGED`, log `TAXID_REDIRECTED:{raw}->{resolved}` in `decision_trace`.
     - When `DELETED` or `MISSING_OR_ZERO` (e.g., `core_nt` newer than local `taxdump`), emit `STALE_TAXDUMP_WARNING` / `TAXID_DELETED:{raw}` **and retain the unresolved top hit's weight inside the $W_{\text{total}}$ denominator** (§2.4 Step 3) so lower-scoring secondary hits cannot artificially inflate to $f(u) = 1.0$.
     - Enforce fail-loud `SchemaValidationError` on 9-vs-13/14 column mismatch or malformed numeric columns (`FM-E3`), and guarantee `exit_code == 0` with `status = "COMPLETED_NO_CONTIGS"` on empty NTC/0-contig samples.

3. **Gap-Safe Tree LCA (Eliminating the v2/v2.1 Rank-Gap Bug):**
   - Instead of comparing 7 fixed rank strings (`domain..species`) and breaking on blanks (`v2.1_lineage.py:220-228, 464-477`), precompute for every TaxID $t$ its **full ordered ancestor TaxID path** from root (`1`) down to $t$ using `nodes.dmp` `parent_tax_id`:
     $$\text{path}(t) = [1, \dots, t]$$
   - The **strict LCA** of any non-empty TaxID set $T$ is simply the **last TaxID common to all $\text{path}(t)$** for $t \in T$, completely immune to missing `phylum`/`class`/`order` nodes in viruses (`Riboviria` -> `realm` -> `family` -> `genus` -> `species`) or unranked clades in fungi/parasites!
   - **Canonical Rank Normalization & ICTV Alignment:** After finding the LCA TaxID $u^*$, extract its canonical rank from `nodes.dmp` (supporting both post-2024 NCBI ranks `acellular root`, `cellular root`, `domain`, `realm` and legacy `superkingdom`, `[VERIFIED-LIT]`), and map `scientific name` + ICTV VMR binomial/vernacular aliases from `names.dmp` (`name class` = `scientific name`, `synonym`, `equivalent name`, `genbank common name`).

---

### 2.3 Multi-Evidence Preprocessing: HSP Merging & Chimera Detection `[PROPOSAL]`

1. **Non-Redundant Multi-HSP Interval Merging:**
   - Because v2.0 removes `-max_hsps 1`, one `(query_id, subject_id)` pair may emit multiple HSPs (e.g., segmented alignment across a splicing junction or large contig).
   - Sort HSPs by `(query_start, query_end)`, merge overlapping query intervals $[q_{\text{start}}, q_{\text{end}}]$ to obtain **true non-redundant query coverage**:
     $$\text{qcov}_{\text{nr}}(q, s) = \frac{\left|\bigcup_k [q_{\text{start}, k}, q_{\text{end}, k}]\right|}{L_q} \in [0, 1]$$
   - Compute non-redundant bitscore $S_{\text{nr}}(q, s)$ by summing bitscores across non-overlapping query intervals (taking max bitscore within any overlapping sub-interval).

2. **Spatial Chimera Detection on Contigs:**
   - Partition each assembled contig ($\ge 600\text{ bp}$) into non-overlapping alignment windows (or ORFs).
   - If two non-overlapping windows of length $\ge 250\text{ bp}$ `[HYPOTHESIS]` have high-confidence assignments (`bitscore >= 100`) whose LCA lies above `phylum` (e.g., `Bacteria` on `[0, 750]` and `Viruses` or `Eukaryota` on `[800, 1600]`):
     - Check whether it is a **valid biological junction** (e.g., prophage-bacteria junction, or DNA EVE integrated into host chromosome) vs **assembly chimera** (e.g., jump in read coverage depth $> 5\times$ or paired-end discordant split across the breakpoint).
     - Set `is_chimeric_suspect = True`, emit `CHIMERIC_CONTIG_SPLIT_REQUIRED`, and **do not average incompatible halves into a meaningless `root` call**; instead report per-segment taxonomic evidence and cap contig confidence at `LOW_CONFIDENCE_CANDIDATE`.

---

### 2.4 Evidence-Aware Weighted Tree LCA & Cross-Modality Fusion `[PROPOSAL]`

#### Step 1: Pre-$\mathcal{H}_{\text{near}}$ Artifact/Vector Quarantine & Hygiene Weighting
1. **Hard Exclusion of Contaminated Accessions, Host Repeats & Spike-Ins (`FM-C1`, `FM-C3`):**
   - Exclude from taxonomic voting (logging under `filtered_contaminant_hits` / `is_db_contaminant_or_host_repeat = True`) any hit whose `sseqid` matches the versioned **Contaminated Accession / Spurious-Protein Blocklist** (NCBI FCS-GX / Breitwieser et al. 2019 / Steinegger & Salzberg 2020) OR whose aligned query interval has $\ge 85\%$ identity to a Dfam/host repeat.
   - Quarantine any contig matching **PhiX174 (`NC_001422.1`, TaxID `10847`/`2844188`)** or **ERCC92** (`>= 95%` identity) as `confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND`, `quarantine_status = QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT` (derived `call_tier = "QUARANTINED_VECTOR_OR_SPIKEIN"`), never entering viral Top-N rankings.
2. **Pre-$\mathcal{H}_{\text{near}}$ Hard Quarantine for `UniVec_Core` & Synthetic Vectors vs. Natural Bacterial Plasmids (`FM-C2`):**
   - **Never** set $w_{\text{hygiene}}(h) = 0.0$ inside $W_{\text{hit}}(h)$ (doing so leaves $W_{\text{total}}$ equal only to weaker non-vector hits inside $\mathcal{H}_{\text{near}}$, causing a secondary hit such as *K. pneumoniae* on a `pcDNA3.1` vector contig to jump to $100\%$ support!). And **never** treat the substring `"plasmid"` alone as a vector indicator (which would falsely suppress natural bacterial plasmids such as *K. pneumoniae* `pKPC-2` or *B. anthracis* `pXO1`).
   - Instead, **before** constructing $\mathcal{H}_{\text{near}}$, evaluate vector/synthetic status: if a contig matches **NCBI `UniVec_Core`** (`>=90%` id over `>=60 bp`), OR if its top-scoring alignment band ($S_{\text{nr}} \ge 0.90 \cdot B_{\max}$) contains a synthetic TaxID (`32630`, `81077`, `28384`) or verified vector title (`cloning vector`, `expression vector`, `shuttle vector`, `synthetic construct`, `artificial sequence`, `cloning plasmid`, `expression plasmid`, or patent vector—**explicitly exempting natural bacterial `"plasmid"` records** whose TaxID is a natural bacterial taxon rather than `32630`/`81077`/`28384` and which have `0` `UniVec_Core` hits), **hard-quarantine the entire contig pre-$\mathcal{H}_{\text{near}}$**: set `is_univec_vector_artifact = True`, `amr_suppressed_vector = True`, `confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND`, `quarantine_status = QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT`, `final_taxid` to the top vector TaxID (e.g., `32630`), and `"VECTOR_OR_SYNTHETIC_ARTIFACT"` in `warnings`, exiting taxonomic voting so neither weak secondary bacterial hits nor vector `blaTEM`/`kanR` AMR cassettes enter pathogen summaries.
3. **Strictly Positive Title-Based Hygiene & Quality Weight:** For each surviving non-quarantined `(query, subject)` alignment $h$ passing mode-calibrated minimum floors (`evalue`, `bitscore`, `aln_len`, `qcov_nr`):
$$w_{\text{hygiene}}(h) = \begin{cases} 0.25 & \text{if } \text{title}(h) \text{ matches } \texttt{AMBIGUOUS\_TITLE\_TERMS} \text{ (uncultured/metagenome/environmental sample)} \\ 1.0 & \text{otherwise} \end{cases}$$
(`w_hygiene(h) > 0` strictly, eliminating zero-weight denominator hijacking).

Compute alignment quality weight (`[HYPOTHESIS]` exponents $\alpha_{\text{nt}} = 2.0, \alpha_{\text{nr}} = 1.0$):
$$W_{\text{hit}}(h) = S_{\text{nr}}(h) \times \text{qcov}_{\text{nr}}(h) \times \left(\frac{\text{pident}(h)}{100}\right)^{\alpha_m} \times w_{\text{hygiene}}(h)$$

#### Step 2: Deterministic Sort, Length-Scaled Near-Best Window & Per-Species `max(W_hit)` Deduplication (`FM-A1`, `FM-E2`)
- **Deterministic Sort Invariant:** Sort filtered hits strictly by `(-S_nr, evalue, -pident, -aln_len, sseqid, staxids)` so outputs are 100% invariant to input row order.
- Instead of v1–v2.1's fixed `0.90 * best_bitscore` (`v2.1_lineage.py:621`) or a narrow fixed $\Delta B_{\max} = 150\text{ bits}$ cap (which drops `99.1%`-identical sister species on $\ge 20\text{ kb}$ contigs where $B_{\max} \ge 35{,}000\text{ bits}$), define the near-best candidate set $\mathcal{H}_{\text{near}}$ using a **length-scaled bitscore margin** (`[HYPOTHESIS]` with $\Delta B_{\min} = 15\text{ bits}$, $\rho_{\text{short}} = 0.90$, $\rho_{\text{long}} = 0.97$, and $L_{\text{nt}} = 3 \cdot L_{\text{aa}}$ for protein queries):
$$\Delta B(B_{\max}, L_{\text{nt}}) = \begin{cases} \min\Big(150,\ \max\big(\Delta B_{\min},\ (1 - \rho_{\text{short}}) \cdot B_{\max}\big)\Big) & \text{if } L_{\text{nt}} \le 2000\text{ bp} \\ \max\Big(150,\ (1 - \rho_{\text{long}}) \cdot B_{\max}\Big) & \text{if } L_{\text{nt}} > 2000\text{ bp} \end{cases}$$
Retain $h \in \mathcal{H}_{\text{near}}$ iff $S_{\text{nr}}(h) \ge B_{\max} - \Delta B(B_{\max}, L_{\text{nt}})$.
- **Multi-TaxID Conservation (`FM-E1`):** If a hit lists $K_{\text{raw}}$ parsed TaxIDs (`staxids`), divide $W_{\text{hit}}(h)$ by $K_{\text{raw}}$ (NOT just active TaxID count $K_{\text{active}}$) so any `DELETED` or `MISSING_OR_ZERO` co-TaxID retains its $W_{\text{hit}}(h)/K_{\text{raw}}$ share inside $W_{\text{unresolved\_top\_hits}}$ rather than transferring ambiguity onto an active co-TaxID.
- **Per-`species_taxid` `max(W_hit)` Deduplication (`FM-A1`, `FM-E2`):** Within $\mathcal{H}_{\text{near}}$, map every resolved hit-taxid pair to its canonical `species_taxid` (or exact terminal `resolved_taxid` if at/above species rank) and **deduplicate across GenBank/RefSeq accessions by taking $\max(W_{\text{hit}})$ per unique canonical TaxID $t$**:
$$w(t) = \max_{h \in \mathcal{H}_{\text{near}}(t)} \left(\frac{W_{\text{hit}}(h)}{K_{\text{raw}}(h)}\right)$$
(rather than summing 180 duplicate *E. coli* / *C. albicans* GenBank submissions against 10 sibling species). Furthermore, if $>1$ distinct canonical species tie within $0.99 \cdot B_{\max}$ (exact top-score tie), `final_rank` **MUST** collapse to their TaxDump strict LCA (`genus` or higher) and MUST NOT emit `species`.

#### Step 3: Tree-Based Weighted LCA Placement
Let $W_{\text{total}} = \sum_{t \in \mathcal{H}_{\text{near}}^{\text{dedup}}} w(t) + W_{\text{unresolved\_top\_hits}}$, where $w(t)$ uses the per-`species_taxid` deduplicated $\max$ weights from Step 2 and $W_{\text{unresolved\_top\_hits}}$ retains the weight of any `DELETED` or `MISSING_OR_ZERO` top hit (`FM-E1`) in the denominator so secondary lower-scoring hits cannot inflate to $f(u)=1.0$. For every taxon node $u$ in the union of ancestor paths of resolved $\mathcal{H}_{\text{near}}$ taxa, accumulate cumulative descendant weight:
$$f(u) = \frac{1}{W_{\text{total}}} \sum_{t \in \text{desc}(u) \cap \mathcal{H}_{\text{near}}^{\text{dedup}}} w(t)$$
Walk from deepest supported leaves upward (or highest $f(u)$ deepest in the DAG) to select the deepest node $u^*$ such that:
1. $f(u^*) \ge \tau_{\text{support}}(\text{mode}, \text{rank}(u^*), m)$ (`[HYPOTHESIS]`), AND
2. Alignment quality at $u^*$ meets rank-specific identity/coverage floors (Section 2.5–2.6).

#### Step 4: Runner-Up / Competing Taxa Extraction
At the rank of $u^*$ (and one rank deeper if $u^*$ was collapsed from a close species/genus tie), sort sibling/competing TaxIDs $c \neq u^*$ by cumulative weight $f(c)$, recording up to $k=3$ `CompetingTaxon` objects with `delta_bitscore_from_winner` and `delta_pident_from_winner`.

#### Step 5: Cross-Modality Contig Fusion (`BLASTn` + `DIAMOND` + `CDD`)
1. **ORF-to-Contig Protein Collapse (Interval-Deduplicated):** Consume **interval-deduplicated ORFs** from `orf_map.parquet` ($\ge 50\%$ same-strand CDS overlap across multiple callers merged prior to collapse so `W_orf` and `n_distinct_orfs` are never double-counted) and compute `DIAMOND` contig placement by propagating ORF-level tree weights ($W_{\text{orf}} = W_{\text{hit,orf}} \times \log_{10}(\text{aa\_len} + 10)$, `[VERIFIED-CODE]` `v2.1_lineage.py:809-814`) across the actual TaxID DAG (fixing the v2/v2.1 blank-rank collapse bug) and cross-checking `CDD`/`PyHMMER` functional domains:
   - If ORFs hit **viral hallmark CDD/HMM domains** (`RdRp`, `capsid`, `helicase`) while `BLASTn` hits a bacterial genome, flag `PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT` rather than blindly overwriting viral signal (checking §2.3 chimera/junction breakpoints if host/eukaryotic intervals co-occur).
   - If all classified ORFs match a curated **`CONSERVED_HOUSEKEEPING_DOMAINS`** table (e.g., `COG0050` EF-Tu, `COG0085` *rpoB*, `COG0459` *groEL*, `pfam00012` HSP70, `pfam00022` actin, `pfam00091` tubulin, `pfam02800` GAPDH, `pfam00240` ubiquitin, histones, tRNA, `FM-A2`) or **rRNA/ITS** ($\ge 40\%$ aligned length to rRNA/ITS references, `FM-A1`), set `is_conserved_housekeeping = True` / `is_rrna_or_its_locus = True` and enforce rank ceilings (§2.5).
2. **Wildlife Host-Exon Bleed & `diamond_only` Eukaryote Quarantine (`FM-B1` Guardrail):**
   - In `--mode wildlife`, for any contig assigned to `Fungi` or `Eukaryotic_Parasite` (while preserving non-host parasite phyla `Apicomplexa`, `Euglenozoa`, `Nematoda`, `Platyhelminthes` from blind Metazoa stripping), check an expanded **`0.85 * best_bitscore`** host-bleed window in `DIAMOND nr` for any `Chordata` / `expected_host_class` hit.
   - Any `Fungi`/`Eukaryotic_Parasite` contig that is `CONTIG_NR_ONLY` (`diamond_only` with zero qualifying `core_nt` support) **OR** has a host-phylum hit within `0.85 * best_bitscore` MUST be flagged `suspected_unsequenced_host_exon` / `diamond_only_eukaryote_uncorroborated`, capped at `LOW_CONFIDENCE_CANDIDATE`, and quarantined from actionable pathogen tiers unless corroborated by non-housekeeping clade-specific fungal/parasite loci or $\ge 90\%$ `nt` support (`FM-B1`).
3. **Unverified Draft-Scaffold Cap (`FM-C1`):** Any non-viral bacterial/fungal/parasite call supported solely by a single short contig (`< 1000 bp`) matching an unplaced `GCA_*` draft scaffold with zero hits to RefSeq complete/representative genomes MUST be flagged `unverified_draft_contig_only` and capped at `LOW_CONFIDENCE_CANDIDATE`.
4. **No Raw Bitscore Comparison (`[PROPOSAL]`):** Never compare `nt_bitscore` directly to `nr_bitscore` (`merge_outputs.py:142-193` defect) or splice blank ranks across modalities (`merge_outputs.py:38-46` `consolidate_lineage` defect). Reconcile `u_nt` and `u_nr` on the TaxID tree:
   - **Exact or Compatible Ancestor (`u_nt` ancestor of `u_nr` or vice versa):**
     - If `u_nt` is deeper (`species`/`genus`) and `u_nr` is a broad compatible ancestor (`family`+), **preserve `u_nt`** iff `nt_strength == STRONG` (using median `pident >= 95%`, `qcov_nr >= 0.70`, `support >= 0.90` across near-best hits rather than single top hit `v2.1_lineage.py:1057-1058` `[HYPOTHESIS]`), extending the insight of `v2.1_lineage.py:1046-1173` onto the TaxID DAG.
     - If `u_nr` is deeper (`genus`/`species`) and `u_nt` is absent or weak/broad (`pident < 85%` or `qcov < 0.30`), preserve `u_nr` (vital for divergent wildlife viruses where nucleotide homology drops off!).
     - Otherwise, resolve to the shared ancestor on the TaxID tree (fixing `v2.1` Case 2 `v2.1_lineage.py:1179-1189` forced species collapse when `nt_strength == STRONG` and clinical/wildlife gates pass).
   - **Cross-Kingdom / Incompatible Divergence:** Check chimera status (`Section 2.3`), prophage/viral-bacterial context, and `CDD` domains. If unresolved, emit `CONFLICT_CROSS_KINGDOM`, cap at `LOW_CONFIDENCE_CANDIDATE`, and retain both `nt_support_summary` and `nr_support_summary`.

---

### 2.5 Mode-Adaptive Rank Resolution (`--mode clinical` vs `--mode wildlife`) `[PROPOSAL]`

| Rule / Gate `[HYPOTHESIS]` | `--mode clinical` | `--mode wildlife` |
|---|---|---|
| **Species-Level Identity & Breadth Floor** | Requires `nt pident >= 97%` (or `nr pident >= 95%` if viral/protein-only) across **non-rRNA, non-housekeeping loci**, deduplicated `support_fraction >= 0.90`, **`min_delta_bitscore_to_runner_up >= max(15, 0.02 * B_max)`** (`[HYPOTHESIS]`, no competing distinct species within the runner-up bitscore floor or tied on `pident`), and **≥2 non-overlapping/dispersed reads or ≥1 contig ≥300 bp**. | Requires `nt pident >= 95%`, deduplicated `support_fraction >= 0.85`, and `min_delta_bitscore_to_runner_up >= max(15, 0.02 * B_max)` (`[HYPOTHESIS]`). If below species threshold (`nt < 95%` or `nr 40–85%`), **automatically step up to Genus/Family/Order** on the TaxID tree and flag `NOVEL_LINEAGE_CANDIDATE`. |
| **Conserved Marker Cap (16S/18S/28S/ITS/Housekeeping)** | **Strict Cap:** Calls supported *solely* by rRNA/ITS or conserved housekeeping domains (`HSP70`, `EF1α`, `tubulin`, `actin`) are **capped at `Genus` or `Family`** (`CONSERVED_LOCUS_SPECIES_CAP`), preventing false clinical species calls (e.g., *Shigella* vs *Escherichia*, *Aspergillus* sibling species; see §6.4 for `99.5%` full-length exception debate). | Same conserved-locus species cap (`Genus`/`Family`) unless paired with diagnostic non-conserved genomic contigs. |
| **Specimen Context (`sterile` vs `non_sterile`)** | `sterile` (CSF/blood/joint): low-abundance **verified & spatially dispersed** reads (`EvidenceBasis.READ_ONLY_VERIFIED`, `distinct_kmer_positions / total_read_pairs >= 2.0`, `read_dispersion_kmer_bins >= 2`) assigned `ConfidenceTier.MODERATE_CONFIDENCE`, `QuarantineStatus.CLEAN`, `clinical_context_flag = "PATHOGEN_PRIORITY"` (derived `call_tier = "PROBABLE_UNASSEMBLED"`). `non_sterile` (BAL/stool/swab): cross-check curated commensal dictionary -> tag `COMMENSAL_FLORA` vs `PATHOGEN_PRIORITY` (never silently delete commensals/opportunists). | Not gated on human sterility; multi-kingdom co-infections and pooled host/vector organisms all retained at equal reporting priority. |
| **Divergent Wildlife Virus / Parasite Handling** | Divergent low-identity hits (`nr pident < 50%`) without contig support/hallmark domain are demoted to `LOW_CONFIDENCE_CANDIDATE`. | Divergent contigs with **viral hallmark CDD/HMM domain** (`RdRp`/`capsid`) or multi-ORF family consensus (`nr pident >= 30%`, `support >= 0.70`) are **promoted** to `MODERATE_CONFIDENCE` at Family/Genus with `NOVEL_LINEAGE_CANDIDATE` + closest sister TaxID distance. |

---

### 2.6 Batch-Level Contamination, Kitome, Index-Hopping & Sample-QC `[PROPOSAL]`

The **Batch Aggregator** (`pathogen-disco batch-qc`, executed after the Nextflow `.collect()` batch barrier across all samples in `batch_id`) operates on all per-sample `TaxonSummaryCall` records alongside `SampleContext` (including `flowcell_lane`, `i7_index`, `i5_index`) and `QCStatus`:

1. **Kitome / Negative-Control (NTC) Ratio & Prevalence Gate (`[VERIFIED-LIT]` Salter et al. 2014; Davis et al. 2018 `decontam`):**
   - For each taxon $T$ observed in any batch blank/NTC (`is_negative_control == True`):
     - Compute $\text{RPM}_{\text{NTC,max}}(T) = \max_{b \in \text{NTCs}} \text{RPM}(T, b)$ and blank prevalence $P_{\text{NTC}}(T)$.
     - Compute sample-to-blank ratio $R_{\text{NTC}}(T, S) = \frac{\text{RPM}(T, S)}{\max(\text{RPM}_{\text{NTC,max}}(T),\ \epsilon)}$.
     - If $R_{\text{NTC}}(T, S) < 5.0$ `[HYPOTHESIS]` (note Track 3 `FM-D2`/`D3` proposes `10.0`; retained in §6.4) OR (when $\ge 3$ NTCs exist within a **homogeneously extracted specimen matrix**) prevalence/frequency test $p_{\text{decontam}} < 0.05$ `[HYPOTHESIS]`, set `quarantine_status = QuarantineStatus.LIKELY_KITOME` (if $R_{\text{NTC}} < 2.0$) or `QuarantineStatus.POSSIBLE_KITOME` ($2.0 \le R_{\text{NTC}} < 5.0$) and demote `confidence_tier` to `ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND` (clinical) or add prominent `KITOME_WARNING` (wildlife). **Never silently delete rows.**
2. **Cross-Sample Index-Hopping Gate via Raw-Read Bleed Ratio (`[VERIFIED-LIT]` Chiu & Miller 2019; Costello et al. 2018):**
   - Index hopping on patterned flow cells is a **raw read-count bleed fraction** of the donor library's clusters, independent of the victim library's sequencing depth (RPM ratios break when a low-depth victim receives e.g. `200` hopped reads from a high-depth donor, inflating victim RPM above `0.005`!).
   - For each taxon $T$ in sample $S$ within the same `flowcell_lane`:
     - Let $R_{\text{lane,max}}(T) = \max_{j \neq S} \text{raw\_reads}(T, S_j)$ (recording `donor_sample_id = S_max`), gated on substantial donor signal ($R_{\text{lane,max}}(T) \ge 1{,}000$ raw reads or donor $\text{RPM}_{\text{lane,max}}(T) \ge 100\text{ RPM}$ `[HYPOTHESIS]`).
     - Compute the **raw-read bleed ratio** (stored in `TaxonSummaryCall.batch_lane_max_ratio`):
       $$b_{\text{raw}}(T, S) = \frac{\text{raw\_reads}(T, S)}{R_{\text{lane,max}}(T)}$$
     - Set bleed threshold $\theta_{\text{hop}} = 0.02$ (`<= 2.0%` `[HYPOTHESIS]`) for unique dual indexing (UDI, distinct `i7_index` and `i5_index`) or $\theta_{\text{hop}} = 0.05$ (`<= 5.0%` `[HYPOTHESIS]`) under combinatorial dual indexing (when $S$ shares `i7_index` or `i5_index` with $S_{\max}$).
     - If $b_{\text{raw}}(T, S) \le \theta_{\text{hop}}$ AND taxon $T$ has $\text{ANI} \ge 99.8\%$ (or no distinguishing SNPs from $S_{\max}$, `[HYPOTHESIS]`), set `quarantine_status = QuarantineStatus.INDEX_HOP_SUSPECT`, `donor_sample_id = S_max`, and `confidence_tier = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND`.
3. **Sample-QC, Batch-Control Completeness & Host-Concordance Gates:**
   - **`BATCH_CONTROLS_INCOMPLETE`:** Inspect the batch `samplesheet` completeness vector across `batch_id`: if any declared `is_negative_control` sample or same-lane sample failed upstream (or if `0` NTCs exist in a clinical batch), stamp `"BATCH_CONTROLS_INCOMPLETE"` onto `QCStatus.qc_flags`, set `can_certify_negative = False`, and **block `ConfidenceTier.HIGH_CONFIDENCE` clinical auto-signout** (while still emitting provisional non-`HIGH_CONFIDENCE` research/wildlife results so sibling samples are not stalled).
   - **`HOST_COI_MISMATCH`:** In single-host samples, `declared_host_taxid` disagrees at species/genus level with `host_coi_top_taxid` when `host_coi_fraction >= 0.50` (`[HYPOTHESIS]`); for pooled wildlife swabs/roost pools (`--mode wildlife`), require `declared_host_fraction < 0.20 AND foreign_vertebrate_fraction >= 0.50` (`[HYPOTHESIS]`) so co-dominant multi-species pools remain concordant.
   - **`SEX_DISCORDANCE`:** `genetic_sex_call` disagrees with `declared_sex` (in `dna` mode with sufficient X/Y + autosomal depth).
   - **`RIBO_DEPLETION_FAILURE`:** In `rna` mode, `rrna_host_pct > 75%` (or total `rrna_total_pct >= 70%` / `effective_nonrrna_read_pairs < LoD_floor`, `[HYPOTHESIS]`), setting `can_certify_negative = False` while still completing downstream assembly/annotation.

---

### 2.7 Explainable Provenance, Reporting & Confidence Tiers `[PROPOSAL]`

Every final `TaxonSummaryCall` is assigned orthogonal `confidence_tier` (`ConfidenceTier`) + `quarantine_status` (`QuarantineStatus`) — plus a deterministic `@computed_field` `call_tier` flat triage view — recording every fired rule ID in `decision_trace`:

1. **`HIGH_CONFIDENCE`:** Passes QC (`quarantine_status == QuarantineStatus.CLEAN` and `"BATCH_CONTROLS_INCOMPLETE"` absent in clinical mode); corroborated by **≥2 modalities** (e.g., `CONTIG_MULTI_MODALITY`) OR strong assembled contig support ($\ge 500\text{ bp}$ non-conserved locus, breadth/multi-read support, clear `min_delta_bitscore_to_runner_up` margin, non-chimeric).
2. **`MODERATE_CONFIDENCE`:** Single-modality assembled contig (`CONTIG_NT_ONLY` or `CONTIG_NR_ONLY`) passing identity/coverage gates; OR `READ_ONLY_VERIFIED` in `--mode clinical --specimen_class sterile` passing genomic dispersion (`distinct_kmer_positions / total_read_pairs >= 2.0`, `read_dispersion_kmer_bins >= 2`); OR divergent wildlife lineage with viral hallmark CDD/HMM domain at Family/Genus.
3. **`LOW_CONFIDENCE_CANDIDATE`:** `READ_ONLY_KMER` without alignment verification; OR short contig (`200–299 bp`); OR `CONFLICT_CROSS_KINGDOM` / `CHIMERIC_CONTIG_SUSPECTED`; OR `POSSIBLE_KITOME` / `HOST_EXON_BLEED` (`suspected_unsequenced_host_exon`) / `unverified_draft_contig_only` / `CLONAL_UNASSEMBLED_STACK`.
4. **`FLAGGED_ARTIFACT_OR_BACKGROUND`:** `LIKELY_KITOME`, `INDEX_HOP_SUSPECT`, `EVE_ARTIFACT`, `VECTOR_OR_SPIKEIN_ARTIFACT`, or `HOST_METAZOA` background.

**Reporting Invariant (`FM-E4` Guardrail):** Artifact-cleared reports MUST aggregate by canonical `taxid` across explicit `KingdomGroup` partitions (`Viruses`, `Bacteria`, `Fungi`, `Eukaryotic_Parasite`, separated from `Host_Metazoa` and `Other_Eukaryota`) and **MUST NEVER apply `head -n 10` contig-level TPM truncation** (eliminating `parse_mNGS.top10.awk` pathogen occlusion).

---

## 3. Modular Benchmarking Framework Design

Because Phase 0 has no full-scale reference databases or validated biological ground-truth cohorts, v2.0 benchmarking MUST enforce a strict separation between **Technical Verification** and **Biological Validation** (`[PROPOSAL]`).

```
+-----------------------------------------------------------------------+
|                PART A: TECHNICAL VERIFICATION (CI / Fast)             |
|  - Tiny pinned TaxDump fixture + synthetic BLAST/DIAMOND/CDD tables   |
|  - Deterministic pytest checks: merged/deleted TaxIDs, gap-safe LCA,  |
|    HSP interval merge, chimera split, 2x2 routing, Pydantic schemas   |
+-----------------------------------------------------------------------+
                                   |
                                   v
+-----------------------------------------------------------------------+
|          PART B: BIOLOGICAL & STATISTICAL VALIDATION (HPC)            |
|  Tier 1: Synthetic / Simulated Ground-Truth + Adversarial Traps       |
|  Tier 2: Negative / Extraction Blank / Kitome Dilution Series         |
|  Tier 3: Physical Reference Standards (ZymoBIOMICS, ATCC, EQA)        |
|  Tier 4: Retrospective Clinical & One Health Wildlife Cohorts         |
+-----------------------------------------------------------------------+
```

### 3.1 Part A: Technical Verification (Database-Free / Tiny-Fixture Unit & Contract Tests)
- **Objective:** Prove software correctness, schema invariance, and deterministic behavior without making biological accuracy claims.
- **Core Assertions:**
  1. `merged.dmp` TaxIDs resolve deterministically to active TaxIDs; `delnodes.dmp` TaxIDs never crash or drop silently.
  2. Viral and fungal queries missing `phylum`/`class`/`order` resolve to exact `family`/`genus`/`species` LCA (regression test against the v2/v2.1 rank-gap bug).
  3. Multi-HSP alignments merge intervals without exceeding `qcov = 1.0`; `nt` vs `nr` bitscores are never compared raw.
  4. `X-check-sex` outputs `INDETERMINATE_LOW_DEPTH` on zero/low reads, applies length-normalized PAR-masked depth, and handles both `XY` and `ZW` hosts.
  5. `--input_type dna` suppresses `RIBO_DEPLETION_FAILURE` and disables `--dedup` removal of rDNA; `--input_type rna` disables `fastp --dedup`.
  6. Bit-for-bit identical JSON/TSV outputs across repeated runs on fixed inputs (`determinism`).

### 3.2 Part B: Four-Tier Biological & Statistical Validation Architecture
1. **Tier 1 — Synthetic Ground-Truth & Adversarial Simulation (`InSilicoSeq` / `ART` / `Mason`, CAMI-II style `[VERIFIED-LIT]`):**
   - Generate paired-end `rna` and `dna` read sets spanning all 4 kingdoms: segmented/divergent RNA viruses (with simulated 3–15% divergence from reference to test wildlife rank-adaptation), DNA viruses, closely related bacteria (*E. coli* / *Shigella* / *Serratia*), intron-bearing fungi (*Aspergillus fumigatus*, *Cryptococcus neoformans*), and eukaryotic parasites (*Plasmodium falciparum*, *Toxoplasma gondii*).
   - Inject **adversarial traps**: host germline EVEs in DNA, conserved 16S/18S/28S rRNA spikes, chimeric contigs, vector-contaminated GenBank entries, 0.5% lane index-hopping spikes, and unsequenced bat/avian host transcripts (`>95%` background).
2. **Tier 2 — Negative, Blank & Kitome Controls (`[VERIFIED-LIT]` Salter et al. 2014; Eisenhofer et al. 2019 RIDE):**
   - Serial dilutions of defined microbes in reagent-blank backgrounds to measure kitome false-positive suppression vs true low-biomass recall (`decontam` prevalence/frequency + `R_NTC` calibration).
3. **Tier 3 — Physical Reference Standards:**
   - **ZymoBIOMICS Microbial Community Standard** (DNA & RNA/gut, bacteria + yeasts *S. cerevisiae* / *C. neoformans*) and **ATCC MSA / WHO viral standards** to measure cross-kingdom extraction/assembly recovery, abundance correlation (L1 / Bray-Curtis), and Limit of Detection ($\text{LOD}_{95}$ in RPM / copies/mL).
4. **Tier 4 — Real-World Clinical & Wildlife Validation Cohorts:**
   - Retrospective clinical mNGS samples (CSF, BAL, plasma) with orthogonal PCR/culture/serology truth, plus One Health wildlife samples (bat urine/swabs, avian tissues) with known co-infections and unsequenced hosts.
- **Metrics Evaluated Across Tiers 1–4:** Per-rank Precision, Recall, $F_1$ (Species / Genus / Family), Species Over-Calling Rate (for divergent wildlife taxa), Kitome/Index-Hop False Discovery Rate, EVE False-Positive Rate, and Sensitivity/Specificity/PPV/NPV stratified across all 4 cells of the `2×2` matrix.

---

## 4. Explicit Log of Assumptions & Outstanding Empirical Validation Requirements

Every numeric constant, weight, and heuristic cutoff proposed in this specification is an uncalibrated **`[HYPOTHESIS]`** until empirically benchmarked via Section 3:

| Parameter / Assumption | Proposed Initial Prior | Location in Spec | Scientific Risk if Miscalibrated | Required Validation Experiment |
|---|---|---|---|---|
| **Hostile / Kraken2 HPRC `--confidence`** | `>= 0.25` (clinical) | §1.3.2 | Too low strips conserved fungal/parasite reads; too high leaks human reads. | Tier 1 & Tier 3: titrate `[0.05..0.50]` measuring human depletion % vs fungal/parasite retention %. |
| **Ribo-Depletion Failure Thresholds** | Warn `>50%`, Fail `>75%` host rRNA | §1.4.1 | False QC alarms on high-host tissues vs missed failed-depletion runs. | Tier 4 RNA cohorts: correlate `host_rRNA_pct` with viral/microbial sensitivity drop-off. |
| **RiboDetector vs SortMeRNA on Wildlife Hosts** | RiboDetector primary | §1.4.1 | Neural model edge-case misclassification on unusual non-model host/parasite rRNA. | Tier 1 (divergent rRNA) + Tier 4 wildlife RNA: audit false-positive removal of mRNA/viral reads. |
| **Minimum Sex-Check Depth (`N_X + N_Y`, `autosomal`)** | `>= 100` sex reads, `>= 1000` autosomal reads | §1.3.2 | Noisy Male/Female flips on low-host-depth DNA swabs or tissue-biased RNA. | Tier 4 clinical/wildlife cohorts with known metadata sex: ROC calibration of `D_X/D_auto`, `D_Y/D_X`. |
| **MetaCOXI Match Threshold (`Reads`, `Cov%`, `Bases`, `Frac`)** | `>= 10` reads, `>= 25%`, `>= 150 bp`, `>= 0.50` swap frac | §1.3.2, §2.6 | Over-sensitive mismatch flags on trace dietary/ectoparasite COI; missed swaps. | Tier 4 pooled wildlife & clinical samples: calibrate fraction & identity floors. |
| **Assembler Minimum Contig Length** | `200 bp` (RNA), `250–300 bp` (DNA) | §1.4.3 | Short contigs (<300 bp) inflate chimeric/false-positive hits if not read-gated. | Tier 1 & Tier 3: evaluate $F_1$ and false-positive rate for 200–299 bp contigs. |
| **Unassembled Read Kraken2 `--confidence` & Dispersion** | `0.15` (clinical), `0.10` (wildlife), `distinct_kmer/pairs >= 2.0` | §1.4.5 | `0.0` floods reports with noise; `>0.3` misses divergent/low-read clinical pathogens. | Tier 1 & Tier 3 (`LOD95` spike-ins): precision-recall sweep across `[0.05..0.40]`. |
| **Identity Exponent ($\alpha_{\text{nt}}, \alpha_{\text{nr}}$)** | $\alpha_{\text{nt}} = 2.0$, $\alpha_{\text{nr}} = 1.0$ | §2.4 | Excessive exponent collapses divergent taxa; too flat allows poor-identity ties. | Tier 1 multi-strain & divergent-virus benchmarks: sensitivity analysis on LCA rank accuracy. |
| **Length-Scaled Near-Best Bitscore Band ($\Delta B_{\min}, \rho_{\text{short}}, \rho_{\text{long}}$)** | `15` bits, `0.90` ($\le 2\text{ kb}$), `0.97` ($> 2\text{ kb}$) | §2.4 | Too wide dilutes long contigs; fixed `150` cap drops `99.1%` sister species on `>= 20 kb` contigs. | Tier 1 CAMI-style contigs spanning `200 bp` to `50 kb`. |
| **Hygiene Downweights & Pre-Quarantine ($w_{\text{ambig}}$)** | `0.25` (uncultured); pre-$\mathcal{H}_{\text{near}}$ hard quarantine for `UniVec`/synthetic (`32630`/`81077`); `"plasmid"` exempt | §2.4 | Blanket `"plasmid"` exclusion masks *pKPC*/*pXO1*; `w=0.0` inside $W_{\text{total}}$ enables 100% secondary-hit hijacks. | Tier 1 plasmid/AMR fixtures + Tier 4 clinical bacteremia samples. |
| **Wildlife Host-Exon Bleed Window** | `0.85 * best_bitscore` (`Chordata`/host class) | §2.4 Step 5 | Too narrow (`0.90`) promotes unsequenced wildlife exons to Fungi/Parasites; too wide quarantines true pathogens. | Tier 1 unsequenced bat/bird exon traps + Tier 4 wildlife fungal/parasite cohorts. |
| **Mode-Specific Rank Support Thresholds ($\tau_{\text{support}}$)** | Clinical species `0.90`, Wildlife `0.85` | §2.5 | False clinical species calls vs overly conservative genus collapses. | Tier 1 (*E. coli*/*Shigella*, *Aspergillus*) + Tier 3 + Tier 4 clinical cohorts. |
| **Clinical Species Identity & Runner-Up Margin** | `nt >= 97%`, `min_delta_bitscore_to_runner_up >= max(15, 0.02 * B_max)`, `>= 2` dispersed reads | §2.5 | Strain variation (<97% in some viruses/parasites) could miss species call; too loose risks sister-species collision. | Tier 3 & Tier 4 clinical validation across RNA viruses, bacteria, fungi, parasites. |
| **Kitome Ratio ($R_{\text{NTC}}$) & Raw-Read Index-Hop ($\theta_{\text{hop}}$)** | $R_{\text{NTC}} < 5.0$ (vs `10.0` in `03_`), $b_{\text{raw}} \le 0.02$ UDI / `0.05` comb. + `ANI >= 99.8%` | §2.6, §6.4 | True low-titer pathogen in CSF suppressed if cross-contaminated into blank, or hop missed on low-depth victims. | Tier 2 dilution series + Tier 4 multiplexed NovaSeq runs with known high-titer positives. |
| **EVE Risk Classifier Criteria** | RNA-virus-in-DNA gate OR $\ge 2$ of: host-flank, `>=2` internal stops (PRF excluded), diploid depth, EVE-lineage | §1.4.4 | Could misflag true retroviral/parvoviral DNA infection or PRF coronaviruses if frameshift rules are too coarse. | Tier 1 simulated host-integrated EVEs + PRF coronavirus/retrovirus spikes + Tier 4 DNA cohorts. |
| **Chimeric Contig Split Threshold** | `>= 250 bp` incompatible windows, `>= 100` bits (vs `150 bp`/`80` bits in `03_`) | §2.3, §6.2 | True horizontal gene transfer (HGT) or prophage flagged as chimera. | Tier 1 simulated chimeras vs real prophage/plasmid contigs. |

---

## 5. Verified External References & Literature Citations

1. **Constantinides, B., Hunt, M., & Crook, D. W. (2023).** Hostile: accurate decontamination of microbial host sequences. *Bioinformatics*, 39(12), btad728. [https://github.com/bede/hostile](https://github.com/bede/hostile)
2. **Deng, Z.-L., Münch, P. C., Mreches, R., & McHardy, A. C. (2022).** Rapid and accurate identification of ribosomal RNA sequences via deep learning (RiboDetector). *Nucleic Acids Research*, 50(10), e60.
3. **Parekh, S., Ziegenhain, C., Vieth, B., Enard, W., & Hellmann, I. (2016).** The impact of amplification on differential expression analyses by RNA-seq. *Scientific Reports*, 6, 25533.
4. **Meleshko, D., Hajirasouliha, I., & Korobeynikov, A. (2022).** coronaSPAdes: from biosynthetic gene clusters to RNA viral assemblies (rnaviralSPAdes). *Bioinformatics*, 38(1), 1–8. [https://doi.org/10.1093/bioinformatics/btab597](https://doi.org/10.1093/bioinformatics/btab597)
5. **Nurk, S., Meleshko, D., Korobeynikov, A., & Pevzner, P. A. (2017).** metaSPAdes: a new versatile metagenomic assembler. *Genome Research*, 27(5), 824–834.
6. **Li, D., Liu, C.-M., Luo, R., Sadakane, K., & Lam, T.-W. (2015).** MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics*, 31(10), 1674–1676.
7. **Buchfink, B., Reuter, K., & Drost, H.-G. (2021).** Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*, 18, 366–368.
8. **NCBI `core_nt` Database Documentation (2024).** Core nucleotide BLAST database (`core_nt`) refactoring and composition. National Center for Biotechnology Information (NCBI).
9. **NCBI Taxonomy & TaxonKit `reformat2` Documentation (2024–2025).** Transition from `superkingdom` to `domain` / `acellular root` / `cellular root` / `realm` and ICTV binomial virus nomenclature integration (`nodes.dmp`, `names.dmp`, `merged.dmp`, `delnodes.dmp`). [https://bioinf.shenwei.me/taxonkit/](https://bioinf.shenwei.me/taxonkit/)
10. **Hyatt, D., et al. (2010) & Larralde, M. (2022).** Prodigal / Pyrodigal: prokaryotic gene recognition and translation initiation site identification (limitations on eukaryotic spliceosomal introns). *BMC Bioinformatics* / *JOSS*.
11. **Balech, B., et al. (2022).** MetaCOXI: an integrated collection of metazoan mitochondrial cytochrome oxidase subunit-I DNA sequences. *Database*, baab084. [https://github.com/bachob5/MetaCOXI](https://github.com/bachob5/MetaCOXI)
12. **Huson, D. H., et al. (2016).** MEGAN Community Edition—Interactive Exploration and Analysis of Large-Scale Microbiome Sequencing Data (Weighted LCA). *PLOS Computational Biology*, 12(6), e1004957.
13. **von Meijenfeldt, F. A. B., Arkhipova, K., Cambuy, D. D., Coutinho, F. H., & Dutilh, B. E. (2019).** Robust taxonomic classification of uncharted microbial sequences and bins with CAT and BAT. *Genome Biology*, 20, 217.
14. **Marcelino, V. R., Clausen, P. T. L. C., Buchmann, J. P., Wille, M., Iredell, J. R., Meyer, W., Lund, O., Sorrell, T. C., & Holmes, E. C. (2020).** CCMetagen: comprehensive and accurate identification of eukaryotes and prokaryotes in metagenomic data. *Genome Biology*, 21, 103; & **Marcelino, V. R., Holmes, E. C., & Sorrell, T. C. (2020)**, *BMC Genomics*, 21, 30.
15. **Chiu, C. Y., & Miller, S. A. (2019).** Clinical metagenomics. *Nature Reviews Genetics*, 20(6), 341–355.
16. **Salter, S. J., et al. (2014).** Reagent and laboratory contamination can critically impact sequence-based microbiome analyses. *BMC Biology*, 12, 87.
17. **Eisenhofer, R., et al. (2019).** Contamination in Low Microbial Biomass Microbiome Studies: Issues and Recommendations (RIDE checklist). *Trends in Microbiology*, 27(2), 105–117.
18. **Davis, N. M., Proctor, D. M., Holmes, S. P., Relman, D. A., & Callahan, B. J. (2018).** Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data (`decontam`). *Microbiome*, 6, 226.
19. **Meyer, F., Fritz, A., McHardy, A. C., et al. (2022).** Critical Assessment of Metagenome Interpretation: the second round of challenges (CAMI II). *Nature Methods*, 19, 429–440.
20. **Shah, N., Nute, M. G., Warnow, T., & Pop, M. (2019).** Misunderstood parameter of NCBI BLAST impacts the correctness of bioinformatics workflows (`-max_target_seqs`). *Bioinformatics*, 35(9), 1613–1614.
21. **Breitwieser, F. P., Pertea, M., Zimin, A. V., & Salzberg, S. L. (2019).** Human contamination in bacterial genomes has created thousands of spurious proteins. *Genome Research*, 29(6), 954–960.
22. **Steinegger, M., & Salzberg, S. L. (2020).** Terminating contamination: large-scale search identifies more than 2,000,000 contaminated entries in GenBank. *Genome Biology*, 21, 115.
23. **Astashyn, A., et al. (2024).** NCBI Foreign Contamination Screen (FCS). *Genome Biology*, 25, 60.
24. **Costello, M., Fleharty, M., Abreu, J., et al. (2018).** Characterization and remediation of sample index swaps by non-redundant dual indexing on massively parallel sequencing platforms. *BMC Genomics*, 19, 332.

---

## Cross-Track Critique, Interface Alignment & Retained Disagreements

This section reconciles `02_scientific_review_and_decision_engine_spec.md` against Track 1 (`01_legacy_code_forensics.md`), Track 3 (`03_red_team_failure_modes.md`), and Track 4 (`04_gadi_hpc_architecture_rfc.md`), documenting closed gaps, architectural interface contracts, resource/container tensions, and genuine scientific/operational disagreements retained for human Phase 1 sign-off.

### 1. Reconciliation Against Track 1 (`01_legacy_code_forensics.md`)

All legacy findings from Track 1 were cross-checked directly against `Base_scripts/` and incorporated into Sections 1.1, 1.3.2, 1.4.5, and 2.4:
- **Chimeric `consolidate_lineage` rank splicing (`Base_scripts/helper_scripts/merge_outputs.py:38-46`):** Track 1 identified that `merge_outputs.py` independently backfills any blank rank in `nt_` from `nr_` across `["k","p","c","o","f","g","s"]`, capable of splicing a viral or eukaryotic `nr` species onto a bacterial `nt` lineage. Track 2 §2.4 Step 5 explicitly prohibits rank-by-rank independent splicing in favor of TaxID-tree reconciliation.
- **`consensus*.py` (`v1` -> `v2` -> `v2.1`) behavioral nuances:**
  - `boost_confidence` shifts between `v1` (`pathogen_disco_taxonomy_consensus.py:935-943`, where `high`+`low` yields `"low"`) and `v2`/`v2.1` (`pathogen_disco_taxonomy_consensus_v2.1_lineage.py:243-253`, where `high`+`low` yields `"medium"` because `max(av, bv) >= 3` and `min(av, bv) >= 1` falls into `max >= 2`).
  - `collapse_orfs_to_contigs` crashes with `KeyError` when `orf_assign` is empty and `orf_map` omits `retained_for_diamond` (`v2.1_lineage.py:783`, inconsistent with the `if "retained_for_diamond" in sub.columns` guard at `v2.1_lineage.py:798`).
  - `nt_specific_evidence_strength` (`v2.1_lineage.py:1046-1072`) evaluates `nt_top_hit_pident` and `nt_top_hit_qcov` (single top hit) rather than median values across near-best hits, and `v2.1` Case 2 (`v2.1_lineage.py:1179-1189`) unconditionally collapses `nt` species to `diamond` genus (even when `nt_strength == "strong"`) while mixing `truncate_lineage(nt_lineage, "genus")` with `diamond_taxid`.
  - `strict_lca_from_evidence` (`v2.1_lineage.py:474`) and `choose_representative_taxid` (`v2.1_lineage.py:487`) explicitly emit descendant species TaxIDs for non-species ranks.
- **Upstream BAM pairing, ORF boundary, and Stage E/B edge cases:**
  - `A-filter.pbs:260,266` and `B-assemble.pbs:112,118` feed coordinate-sorted BAMs directly into `samtools fastq -n -f 13 -F 256` without `samtools collate` or name-sorting (`sort -n`), risking R1/R2 mispairing under multi-threaded sort, while `-s /dev/null` discards singleton unmapped mates.
  - `B-assemble.pbs:88,103` crashes the entire `IDs.list` batch on 0-contig samples (`kallisto index` / `bowtie2-build` under `set -euo pipefail`, `B-assemble.pbs:13`).
  - `B-assemble.pbs:75-76` (`seqtk seq -L 150` vs `-L 50`) diverges by 1 aa at 150 nt (49 aa excluding stop codon); `E-summary.pbs:61` drops `Minus_reads` (`cut -f1,2,3,7`); `E-summary.pbs:175` sorts TPM with `sort -nr` (which mis-sorts scientific notation).

### 2. Response Matrix to Track 3 Red-Team Failure Modes (`FM-A1`..`FM-E4`)

| FM ID | Track 3 Failure Mode | Wave 2 Track 2 Disposition | Spec Location & Concrete Adjustment |
|---|---|---|---|
| **FM-A1** | Conserved 16S/18S/28S/ITS false species & DNA rDNA stripping | **Tightened in Wave 2 + Retained Trade-Off** | Added canonical `species_taxid` max-support deduplication in §2.4 Step 2 (stopping 45-strain *E. coli*/*C. albicans* submission skew) and exact-tie LCA collapse; retained stricter clinical rRNA species cap in §6.4 (`02_` vs `03_`'s `99.5%` full-length exception). |
| **FM-A2** | tRNA & conserved housekeeping (*EF-Tu*, *rpoB*, actin, tubulin, HSP70) | **Tightened in Wave 2** | Added explicit `CONSERVED_HOUSEKEEPING_DOMAINS` table (`COG0050`, `COG0085`, `COG0459`, `pfam00012`, `pfam00022`, `pfam00091`, `pfam02800`, `pfam00240`) and non-housekeeping locus requirement in §2.4 Step 5 & §2.5. |
| **FM-B1** | Unsequenced wildlife host exons mimicking fungi/parasites | **Tightened in Wave 2** | Closed concrete gap: added `0.85 * best_bitscore` host-exon bleed window and mandatory `CONTIG_NR_ONLY` (`diamond_only`) quarantine for `Fungi`/`Eukaryotic_Parasite` in `--mode wildlife` (§2.4 Step 5), while protecting non-host parasite phyla. |
| **FM-B2** | EVEs & integrated proviruses in DNA (and transcribed EVEs in RNA) | **Tightened in Wave 2** | Added deterministic `--input_type dna` non-retroviral `Riboviria` plausibility rule (`rna_virus_in_dna_library_eve`) and host-viral `<500 bp` junction guard overriding `single_orf_dominant` (§1.4.4). |
| **FM-B3** | Over-aggressive host depletion (`--very-sensitive-local`, `HPRC_db`, draft `GCA_*`) | **Tightened + Retained Trade-Off** | Added mandatory NCBI FCS-GX / UniVec pre-audit of host indices (§1.3.2) and documented `Hostile` + `--confidence >= 0.25` vs CIGAR alignment-fraction gating (`>=0.70`/`0.65`) + `--minimum-hit-groups >= 3` in §6.4. |
| **FM-C1** | Misannotated GenBank `nt`/`nr` records (human DNA in microbial entries) | **Tightened in Wave 2** | Closed concrete gap: added versioned Contaminated Accession / Spurious-Protein Blocklist + `>=85%` Dfam/host-repeat exclusion (§2.4 Step 1), `unverified_draft_contig_only` (`<1000 bp` `GCA_*`) cap (§2.4 Step 5), and `is_db_contaminant_or_host_repeat` schema flag (§2.1). |
| **FM-C2** | Vector/plasmid constructs (CMV/SV40 promoters, `blaTEM`) vs real plasmids | **Tightened in Wave 2** | Closed major bug in `02_` prior draft (`BAD_TITLE_TERMS` `w=0.0` previously penalized `"plasmid"`): exempted natural bacterial plasmids (`pKPC`, `pXO1`), added `UniVec_Core` + TaxID `32630`/`81077` quarantine, and added `is_univec_vector_artifact` + `amr_suppressed_vector` (§1.5, §2.1, §2.4 Step 1). |
| **FM-C3** | PhiX174, ERCC92, adapter read-through, poly-G/poly-X tails | **Tightened in Wave 2** | Closed concrete gap: added pre-assembly PhiX174 (`NC_001422.1`) + ERCC92 targeted depletion (§1.4.2), `phix_reads_removed`/`ercc_reads_removed` in `QCStatus` (§2.1), and post-assembly `QUARANTINED_SPIKEIN_ARTIFACT` (§2.4 Step 1). |
| **FM-D1** | Chimeric MEGAHIT contigs (host-virus / cross-kingdom fusions) | **Closed (Calibration Retained)** | Spatial multi-HSP + coverage-breakpoint chimera logic already in §2.3; minor window/bitscore prior differences (`600/250/100` in `02_` vs `500/150/80` in `03_`) logged in §4 for Phase 1 calibration. |
| **FM-D2** | Low-abundance unassembled clinical organisms (1–50 reads in CSF/blood) | **Tightened + Retained Trade-Off** | Closed concrete gap: added spatial/k-mer dispersion gate (`distinct_kmer_positions / total_read_pairs >= 2.0`, §1.4.5, §2.1, §2.5) to block stacked PCR clones; retained `1–4` vs `>=2–3` read floor & `R_NTC` (`5×` vs `10×`) trade-off in §6.4. |
| **FM-D3** | Cross-sample index hopping & kitome bleed in multiplexed batches | **Tightened + Retained Trade-Off** | Closed concrete schema gap: added `flowcell_lane`, `i7_index`, `i5_index` to `SampleContext` and `donor_sample_id` to `TaxonSummaryCall` (§2.1); retained `0.5%` vs `2%–5%` hop ceiling & `5×` vs `10×` NTC ratio in §6.4. |
| **FM-D4** | Ribo-depletion failure in `rna` vs false rRNA QC failure in `dna` | **Tightened in Wave 2** | Added `effective_nonrrna_read_pairs` and `can_certify_negative: bool` to `QCStatus` (§2.1, §2.6) while preserving `dna` bypass. |
| **FM-D5** | Sample swaps & sex mismatches (`metacoxi` COI & `X-check-sex`) | **Tightened in Wave 2** | Adopted `Plus+Minus >= 10`, `Covered_percent >= 25%`, `Covered_bases >= 150 bp`, `autosomal_host_reads >= 1000`, `coi_status` (`COI_NO_SIGNAL`, `COI_PARASITE_OR_VECTOR_SIGNAL`) in §1.3.2 & §2.1. |
| **FM-E1** | Merged/deleted TaxIDs & post-2024 NCBI ranks (`acellular root`, `realm`) | **Tightened in Wave 2** | Closed subtle denominator gap: explicitly kept unresolved `DELETED`/`MISSING` top-hit weight inside $W_{\text{total}}$ (§2.4 Step 3) and added `taxonomy_df["taxid"].is_unique` assertion (§2.2). |
| **FM-E2** | Tied bitscores & semicolon-delimited `staxids` | **Tightened in Wave 2** | Added deterministic sort key `(-S_nr, evalue, -pident, -aln_len, sseqid, staxids)` and exact top-tie LCA enforcement (§2.4 Step 2). |
| **FM-E3** | Schema mismatches (9 vs 13/14 col), AA `qlen`, zero-contig crashes | **Tightened in Wave 2** | Mandated headered TSVs, fail-loud `SchemaValidationError`, strict `qlen_aa` vs `qlen_nt` separation, and `COMPLETED_NO_CONTIGS` (`exit_code == 0`) (§1.5, §2.2). |
| **FM-E4** | `parse_mNGS.top10.awk` TPM truncation & lumped `Eukaryota` | **Closed in Spec** | Enforced canonical `taxid` aggregation across separated `KingdomGroup` buckets and prohibited `head -n 10` contig-level TPM truncation (§2.7). |

### 3. Interface, Container, Manifest & Nextflow Alignment with Track 4 (`04_gadi_hpc_architecture_rfc.md`)

#### 3.1 Schema & CLI Module Binding (`02_` Decision Engine <-> `04_` `packages/pathogen-disco-core/`)
To prevent divergent Pydantic hierarchies in Phase 1, Track 2 models map 1:1 into Track 4's `uv`-managed package layout (`04_` §4.2):

| Track 2 Model / Function (`02_`) | Track 4 Package Module (`04_` §4.2) | Track 4 CLI Command & Interface Contract |
|---|---|---|
| `RunMode`, `InputType`, `SpecimenClass`, `SampleContext` | `src/pathogen_disco/schemas/config.py` | Validated by `pathogen-disco preflight` from `--samplesheet` + `--mode`/`--input_type`. |
| `QCStatus` (`metacoxi`, `X-check-sex`, `PhiX`/`ERCC`, `rRNA`) | `schemas/reports.py` + `qc/{metacoxi.py,sex_check.py,read_retention.py}` | Emitted by `pathogen-disco qc-host` as `host_qc.json` + `metacoxi_summary.tsv` + `sex_check.tsv`. |
| 14-col BLAST / 13-col DIAMOND / CDD / `orf_map` / `UniVec` / `RepeatMasker` | `schemas/evidence.py` | Exported as shared Polars schemas; `pathogen-disco build-orf-map` emits `orf_map.parquet`. |
| `resolve_taxid`, `TaxonomySnapshot`, Tree LCA, `CompetingTaxon`, `ContigDecisionRecord` | `consensus/{taxdump.py,lca.py,decision_engine.py}` | Executed per sample by `pathogen-disco consensus` -> `contig_calls.parquet` + preliminary `taxon_summary.parquet`. |
| Batch Aggregator (`decontam`, `R_NTC`, index-hopping ANI, `TaxonSummaryCall`) | `consensus/batch_qc.py` *(new module required in `04_`)* | **Missing from `04_` §4.2 CLI table:** MUST run as `pathogen-disco batch-qc` after a Nextflow `.collect()` batch barrier! |
| Artifact-cleared `TaxonSummaryCall` reports (`HTML`/`JSON`/`TSV`) | `reporting/exporter.py` | Executed by `pathogen-disco report` consuming `batch_qc` outputs + `provenance.json`. |

#### 3.2 Critical Workflow & Manifest Gaps Identified in Track 4 (`04_`)
1. **Missing Nextflow Batch-QC Barrier (`pathogen-disco batch-qc`):** `04_` §5.2 designs scatter-gather `groupTuple` per sample into `pathogen-disco consensus`, and §4.2 jumps to `pathogen-disco report`. However, Track 2 §2.6 (`decontam`, `R_NTC`, cross-sample lane index-hopping) and Track 3 (`FM-D2`, `FM-D3`) require **all samples in `batch_id` (including NTC blanks)** to aggregate *after* per-sample `consensus` + contig ANI comparison and *before* `report`. Phase 1 Nextflow DSL2 MUST wire: `per-sample consensus` -> `.collect()` by `batch_id` -> `BATCH_QC (pathogen-disco batch-qc)` -> `REPORT`.
2. **Scatter-Gather Contig-Boundary Invariant (`04_` §5.2):** Spatial chimera detection (§2.3) and ORF-to-contig collapse (§2.4 Step 5) require **all BLASTn HSPs and all ORFs belonging to a given `contig_id` to be present together** during `consensus`. Therefore, `splitFasta` / `seqkit split2` may scatter across contigs/ORFs for alignment speed, but MUST gather **100% of chunk outputs per sample** (enforced via Nextflow `groupTuple(size: ...)` completeness check) before `pathogen-disco consensus`.
3. **Missing Fields in `04_` §6.2 `HostSpec` YAML:** Track 4's `hosts:` block (`04_` §6.2 lines 526–542) includes `chrX`, `chrY`, `mito`, `sex_check_supported`, **but lacks** `host_taxid: int`, `sex_system: "XY" | "ZW" | null`, `nonpar_x_length_bp: Optional[int]`, `nonpar_y_length_bp: Optional[int]`, `autosomal_length_bp: Optional[int]`, and `fcs_screened: bool` required by Track 2 §1.3.2 (`X-check-sex` v2) and Track 3 `FM-B3`/`FM-D5`.
4. **Missing v2.0 Databases in `04_` §6.2 `db_manifest.yaml`:** Track 4's canonical manifest only lists v1.3.1 databases and omits eight v2.0 assets required by Tracks 2 & 3: (i) `hostile_human` (masked T2T-CHM13v2.0+HLA); (ii) `kraken2_silva_ssu_lsu` (replacing `kraken2_16s` so host 18S/28S vs fungal/parasite rRNA are separated); (iii) `phix174_ercc`; (iv) `univec_core`; (v) `contaminant_blocklist` (NCBI FCS-GX / Breitwieser / Dfam repeats); (vi) `pfam_viral_hmms` (if `PyHMMER` is enabled); (vii) offline `ribodetector_model` weights (if `RiboDetector` is selected over `SortMeRNA`); and (viii) `bracken` k-mer distribution files.

#### 3.3 Explicit Resource & Container Tensions Between Track 2 and Track 4
1. **`RiboDetector` PyTorch/ONNX Container Weight vs `SortMeRNA` (`02_` §1.4.1 vs `04_` §4.1):** `02_` recommends `RiboDetector` (BiLSTM neural net) as primary RNA rRNA detector for speed and `<90%` divergent wildlife generalization, whereas `04_` §4.1 plans a lean C++ `pathogen-disco-qc-asm` Singularity container built around `sortmerna` on `normal` CPU nodes. Bundling full PyTorch/CUDA bloats the `.sif` image by several GBs and complicates CPU vs GPU (`gpuvolta`) scheduling on Gadi; an **ONNX Runtime CPU-only** `RiboDetector` build (or retaining `SortMeRNA v4.3` as default in `qc-asm` with `RiboDetector` in a separate optional `.sif`) must be evaluated in Phase 1.
2. **Eukaryotic ORF/Assembler Portfolio vs Gadi RAM/Runtime (`02_` §1.4.3, §1.5 vs `04_` §3.3, §4.1):** `02_` specifies `rnaviralSPAdes`, `metaSPAdes`, `MEGAHIT`, `TransDecoder`, `MetaEuk`, `Pyrodigal`, `PyHMMER`, `Salmon`, `Bracken`, and `Hostile`, whereas `04_` §3.3/§4.1 provisions only `MEGAHIT`, `prodigal`, `kallisto`, `bowtie2`, `kraken2`, `blastn`, `diamond`, and `rpsblast`. Notably, **`MetaEuk` requires staging an additional large reference protein DB** and substantial RAM/walltime, while `DIAMOND blastx -F 15` on low-coding-density contigs already provides 6-frame spliced/frameshifted eukaryotic rescue (§1.5). Similarly, `metaSPAdes`/`rnaviralSPAdes` have higher OOM risk than `MEGAHIT` on deep wildlife samples, requiring explicit Nextflow OOM fallback (`MEGAHIT`) and container additions.
3. **`core_nt` `$PBS_JOBFS` Footprint vs `process_blast_chunk` Cap (`02_` §1.5 vs `04_` §3.3, §5.1, §6.2):** `04_` §6.2 estimates `core_nt` at `~210 GB` (illustrative placeholder) with `stage_to_jobfs_policy: "if_batch_ge_30m"`, yet `04_` §3.3 sets `process_blast_chunk` `ext.jobfs = 150.GB`! Staging `210 GB+` `core_nt` (and any full `nt` / eukaryotic RefSeq supplement mentioned in `02_` §1.5) onto a `150 GB` `$PBS_JOBFS` allocation will fail immediately with `ENOSPC`. Either `ext.jobfs` must be derived dynamically from `manifest.databases.blast_core_nt.approx_size_gb + 50 GB`, or `core_nt` must be read directly from `/g/data` Lustre (or split into taxonomic subsets).
4. **`TaxDump` Memory Footprint in `process_tiny` (`04_` §3.3 vs `02_` §2.2):** `04_` §3.3 assigns `process_tiny` (`4 GB` RAM) to `metacoxi_summarize` (`qc-host`). If `qc-host` loads full `nodes.dmp` + `names.dmp` (~2.6M+ taxa) to resolve `MetaCOXI` TaxIDs via Python dictionaries, peak RSS can approach `2–4 GB`; `qc-host` should either query a pre-indexed compact `MetaCOXI`-only + `merged.dmp` SQLite/Parquet slice or request `8–16 GB` (`process_low`).

### 4. Retained Disagreements & Open Uncertainties for Human Sign-Off

Per Phase 0 rules, genuine cross-track disagreements are **not** forced into artificial consensus and remain open for human decision prior to Phase 1 implementation:

1. **Clinical Low-Biomass Sensitivity vs Contamination Specificity (`02_` vs `03_`):**
   - *NTC Kitome Ratio ($R_{\text{NTC}}$):* `02_` §2.6 proposes `R_NTC < 5.0` (`LIKELY_KITOME < 2.0`, `POSSIBLE_KITOME 2.0–5.0`), whereas `03_` FM-D2/D3 proposes `sample_rpm >= 10.0 * ntc_rpm`.
   - *Index-Hop Bleed Ceiling ($\theta_{\text{hop}}$):* `02_` §2.6 flags `< 0.5%` (`0.005`) of donor RPM (`donor >= 100 RPM`); `03_` FM-D3 flags `<= 2.0%` (`0.02`, configurable to `5.0%` for combinatorial indexing) combined with shared `i7`/`i5` arm and `>= 99.8%` ANI.
   - *Sterile Unassembled Read Threshold:* `02_` §2.5 promotes `>= 2–3` dispersed verified reads to `MODERATE_CONFIDENCE`; `03_` FM-D2 separates `1–4` pairs (`TRACE_ALERT_REVIEW` for Tier-1 agents) from `>= 5` pairs (`PROBABLE_UNASSEMBLED`).
2. **Conserved rRNA/ITS Species Cap Exception (`02_` vs `03_`):**
   - `03_` FM-A1 permits a species call on rRNA/ITS if `pident >= 99.5%` across full-length V1–V9 / ITS1–ITS2 with strict species LCA agreement; `02_` §2.5 favors an unconditional `Genus`/`Family` cap unless corroborated by >=1 non-rRNA genomic locus (citing >99.5% 16S/ITS conservation in *Escherichia*/*Shigella* and *Aspergillus*/*Bacillus* complexes).
3. **Host Depletion Mechanism (`02_` vs `03_` vs `04_`):**
   - `02_` specifies **Hostile** (microbe-masked T2T-CHM13v2.0+HLA) + HPRC Kraken2 (`--confidence >= 0.25`); `03_` FM-B3 emphasizes explicit BAM CIGAR alignment-fraction gating (`>= 0.70` DNA, `>= 0.65` RNA or splice-aware `HISAT2`/`STAR`) + `--minimum-hit-groups >= 3`; `04_` currently provisions standard `bowtie2_host` (`process_medium`). Requires Tier 1/3 sensitivity-vs-retention benchmarking.
4. **RNA rRNA Depletion Engine (`RiboDetector` vs `SortMeRNA v4.3`):**
   - `02_` favors `RiboDetector` (divergent wildlife rRNA accuracy + speed); `04_` container constraints favor lean C++ `SortMeRNA` unless an ONNX-CPU `RiboDetector` container passes Gadi smoke tests cleanly.
5. **Eukaryotic Gene Calling (`MetaEuk` + `TransDecoder` vs `Pyrodigal` + `DIAMOND blastx -F 15`):**
   - Whether adding `MetaEuk` (and its protein DB staging/SU cost on Gadi) provides sufficient fungal/parasite recall gain beyond `Pyrodigal` + `TransDecoder` (RNA) + `DIAMOND blastx -F 15` frameshift/intron rescue remains an empirical Phase 1 question.
6. **Chimeric Window Calibration (`02_` vs `03_`) & `v2.1` Case 2 Species Collapse:**
   - Contig chimera window/bitscore thresholds (`600 bp / 250 bp / 100 bits` in `02_` vs `500 bp / 150 bp / 80 bits` in `03_`) and whether clinical mode should retain `v2.1` Case 2's conservative genus collapse when `nt=species` and `nr=genus` (`01_` §3.3 vs `02_` §2.4 Step 5) require human policy sign-off and Tier 1/4 benchmark calibration.
