# Pathogen-Disco v2.0

**Cross-kingdom metagenomic (`dna`) and metatranscriptomic (`rna`) pathogen discovery pipeline in Nextflow DSL2 + Python, built for clinical diagnostics and wildlife surveillance on NCI Gadi (PBS Pro + Singularity).**

> **Status:** `v2.0.1` (Round 4 live NCI Gadi validated). Core Python decision engine (`core:2.0.1`), Nextflow DSL2 pipeline, modular bio-containers (`:2.0.0`), and compact offline HTML reporting have passed Round 4 live clinical paired DNA/RNA + wildlife RNA validation on NCI Gadi.

---

## Key Features & 2×2 Analytical Matrix

Pathogen-Disco explicitly separates analytical context (**mode × input type × sterility**) across four operating quadrants instead of applying one-size-fits-all thresholds:

| Mode | Input | Typical Specimens | Host / rRNA Depletion | Call Tiering & Interpretation |
|---|---|---|---|---|
| `clinical` | `rna` | CSF, plasma, tissue (`sterile`) or stool, swab (`non_sterile`) | T2T-CHM13v2.0 Bowtie2 + `HPRC_db` Kraken2 + `RiboDetector` (`SortMeRNA` fallback) | High-specificity clinical pathogen detection, negative-certification depth & NTC gating; `non_sterile` demotes commensal flora without hiding viruses or curated pathogens |
| `clinical` | `dna` | CSF, blood, biopsy (`sterile`) or swab, stool (`non_sterile`) | T2T-CHM13v2.0 Bowtie2 + `HPRC_db` Kraken2 + `fastp` complexity | Skips RNA rRNA depletion and selects `MEGAHIT`; includes XY/ZW genetic sex concordance and AMRFinderPlus integration |
| `wildlife` | `rna` | Bats, birds, livestock, environmental/pooled swabs (`non_sterile`) | Declared host Bowtie2 + `RiboDetector` + `MetaCOXI` COI check + human handler screen | Surfaces divergent & novel viral lineages (elevating `RdRp`/hallmark hits), preserves `STRONG` `nt` hits, and demotes commensals/dietary taxa (`DETECTED_ORGANISM` / `BACKGROUND_EUKARYOTE`) |
| `wildlife` | `dna` | Tissue, blood, cloacal/oral swabs, pooled samples | Declared host Bowtie2 + `MetaCOXI` COI check + human handler screen | `MEGAHIT` assembly + divergent viral/parasite discovery with `HOST_COI_MISMATCH` cross-species/pooled-sample flagging |

### Core Capabilities
- **Weighted TaxID-DAG LCA Consensus:** Deterministic weighted lowest-common-ancestor reconciliation over nucleotide (`BLASTn core_nt`), amino acid (`DIAMOND blastp` + 6-frame `blastx` on `clustered_nr`), and conserved protein domains (`rpsblast CDD`).
- **Automated Artifact & Contamination Guards:** Screens and segregates synthetic vectors/spike-ins (`UniVec_Core`, PhiX/ERCC92), PRF-exempt endogenous viral elements (EVEs), wildlife host-exon bleed, repeat-masked contigs, uncorroborated rRNA/ITS markers (Genus/Family cap), chimeric contigs (with split rescue), and cross-sample NTC/kitome or index-hopping bleed (raw-read ratio + pairwise ANI).
- **Fail-Closed Tier-1 Watchlist (`2026.11.2`, 57 TaxIDs):** Version-pinned high-consequence viral, bacterial, parasitic, and fungal watchlist gating unassembled trace alerts and curated pathogen priority.
- **Interactive Offline HTML Reporting & Fast Evidence Queries:** Minimalist light-mode Arial sample reports (`< 250 KB`, Read-Fate Funnel, Hero Spotlight, tabbed taxon explorer, contig/CDD drill-down) and batch cohort dashboards (`< 350 KB`, NTC-pinned heatmap, QC matrix, index-hop/kitome panels), backed by `pathogen-disco query-hits` over zstd-6 `.parquet` evidence.

---

## Pipeline Overview

```mermaid
flowchart TD
    IN["Samplesheet CSV + Manifest YAML"] --> PRE["Preflight Validation (pathogen-disco preflight)"]
    PRE --> QC["Trim/Complexity (fastp) & Spike-in / rRNA Depletion"]
    QC --> HOST["Host Depletion (Bowtie2) + Clinical HPRC Kraken2"]
    QC --> COI["MetaCOXI Host Profiling & Handler Check"]
    HOST --> SEX["QC Summary & XY/ZW Sex Check (qc-host)"]
    HOST --> GATE["Pre-Assembly Gate (ntCard) & rnaviralSPAdes / MEGAHIT"]
    HOST --> UNASM["Unassembled K-mer Selection & megablast Verification"]
    GATE --> CONTIGS["Canonical Sort + Contig Quantification"]
    CONTIGS --> ORFS["Pyrodigal ORFs -> build-orf-map + Low-Coding Extract"]
    CONTIGS --> ALIGN["Adaptive Scatter-Gather: BLASTn / DIAMOND / rpsblast CDD / Screens"]
    ORFS --> ALIGN
    ALIGN --> CONS["Weighted TaxID-DAG LCA Consensus (pathogen-disco consensus)"]
    UNASM --> CONS
    CONS --> BQC["Batch Synchronization Barrier (pathogen-disco batch-qc)"]
    SEX --> BQC
    BQC --> REP["Sample & Cohort HTML / JSON / TSV Reports (pathogen-disco report)"]
```

---

## Quick Start

### 1. NCI Gadi Setup (`gadi-login-01`)

#### Provision Singularity `.sif` Containers Offline
Pull the 6 modular `linux/amd64` containers into `/scratch/on47/$USER/nxf_singularity_cache` cleanly off `$HOME`:

```bash
./scripts/gadi_pull_containers.sh --tag 2.0.0 --core-tag 2.0.1 --clean-tmp
```

When refreshing updated images with an existing tag, add `--force` (or remove the updated `.sif` first, such as `ghcr.io-jsede-pathogen-disco-core-2.0.1.sif`).

#### Prepare a Samplesheet CSV
Include metadata columns matching `tests/fixtures/stub/samplesheets/wildlife_rna.csv`:

```csv
sample_id,fastq_1,fastq_2,batch_id,mode,input_type,specimen_class,host,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,is_positive_control,input_dna_rna_ng_ul,read_layout
CLIN_S1,/path/to/S1_R1.fastq.gz,/path/to/S1_R2.fastq.gz,batch_001,clinical,rna,non_sterile,Homo_sapiens,Homo_sapiens,9606,Unknown,L001,AGGCAGAA,CTCCTTAC,false,false,10.0,paired_end
CLIN_NTC,/path/to/NTC_R1.fastq.gz,/path/to/NTC_R2.fastq.gz,batch_001,clinical,rna,non_sterile,Homo_sapiens,Homo_sapiens,9606,Unknown,L001,TCCTGAGC,TATGCAGT,true,false,0.01,paired_end
```

#### Run on NCI Gadi
`conf/profiles/gadi.config` configures PBS Pro (`project on47`, default queue `normalbw`, `hugemem` above `250 GB`, `$PBS_JOBFS` scratch, and `/g/data` + `/scratch` Singularity binds).

**Clinical Metatranscriptomics (`clinical` × `rna`):**
```bash
module load nextflow/25.10.4 singularity
nextflow run main.nf -profile gadi \
  --mode clinical \
  --input_type rna \
  --specimen_class non_sterile \
  --host Homo_sapiens \
  --samplesheet clinical_samplesheet.csv \
  --batch_id batch_001 \
  --outdir results_clinical \
  --publish_mode standard
```

**Wildlife Metatranscriptomics (`wildlife` × `rna`):**
```bash
module load nextflow/25.10.4 singularity
nextflow run main.nf -profile gadi \
  --mode wildlife \
  --input_type rna \
  --specimen_class non_sterile \
  --host Pteropus_alecto \
  --samplesheet wildlife_samplesheet.csv \
  --batch_id batch_001 \
  --outdir results_wildlife \
  --publish_mode standard
```

> Add `--strict_clinical_ntc false` (Nextflow boolean toggle) only when testing a clinical sample without an NTC (`BATCH_CONTROLS_INCOMPLETE` will still prevent high-confidence auto-calls). For time-sensitive RNA runs, pass `--gadi_queue_rrna normalsr` to route `RRNA_DEPLETE_RIBODETECTOR` to Sapphire Rapids nodes (faster walltime at higher SU cost vs. default `normalbw`).

### 2. Local Development & Verification

The standalone Python core package (`packages/pathogen-disco-core`) is managed with `uv` (Python `>=3.12`):

```bash
# Run unit & core workflow tests, lint, formatting, and strict type checks
cd packages/pathogen-disco-core
uv run pytest
uv run ruff check .
uv run ruff format --check .
uv run mypy src tests

# Back at repo root: run Nextflow stub-mode smoke self-check (11 tests)
cd ../..
./tests/e2e_phase1b/run_e2e.sh --self-check
```

---

## Outputs & Evidence Inspection

With `--publish_mode standard` (default; also supports `minimal` and `full`):

```text
<outdir>/
├── preflight_report.json
├── provenance.json
├── qc/
│   ├── <sample>.host_qc.json
│   ├── <sample>.metacoxi_summary.tsv
│   ├── <sample>.sample_context.json
│   └── <sample>.sex_check.tsv
├── batch_qc/
│   └── batch_qc_summary.json
├── consensus/
│   ├── <sample>.taxon_summary.json
│   ├── <sample>.taxon_summary.parquet
│   ├── <sample>.contig_calls.parquet
│   └── <sample>.contig_calls.tsv.gz
├── sequences/
│   ├── <sample>.contigs.fa                  # Uncompressed assembly (Geneious-ready)
│   └── <sample>.viral_and_pathogen_contigs.fa
├── evidence/
│   ├── <sample>.blastn_core_nt.parquet      # zstd-6 compressed hit tables
│   ├── <sample>.diamond_blastp.parquet
│   ├── <sample>.diamond_blastx.parquet
│   └── <sample>.rpsblast_cdd.parquet
├── report/
│   ├── <sample>.sample_report.html          # < 250 KB standalone interactive UI
│   ├── <sample>.sample_report.json          # Compact report JSON (~featured contigs)
│   ├── cohort_report.html                   # < 350 KB multi-sample batch dashboard
│   ├── cohort_summary.tsv
│   └── organism_summary.tsv
└── pipeline_info/
    ├── execution_report.html
    ├── execution_timeline.html
    └── trace.txt
```

Query raw BLASTn, DIAMOND, and CDD hits directly from published Parquet outputs without opening multi-GB TSVs:

```bash
# All alignment hits for a specific contig across modalities
uv --project packages/pathogen-disco-core run pathogen-disco query-hits \
  --evidence-dir <outdir> --contig <contig_id>

# Top TSV hits matching a taxon name or NCBI TaxID
uv --project packages/pathogen-disco-core run pathogen-disco query-hits \
  --evidence-dir <outdir> --taxon Betacoronavirus --format tsv --limit 50
```

---

## Core CLI, Containers & Reference Hosts

### `pathogen-disco` CLI Subcommands

| Subcommand | Purpose |
|---|---|
| `preflight` | Validate 2×2 config, manifest, samplesheet, FASTQ headers, `$PBS_JOBFS` budget, and host indices |
| `qc-host` | Summarize MetaCOXI host profiling, XY/ZW sex check, and `RiboDetector`/`SortMeRNA` rRNA depletion |
| `build-orf-map` | Generate 10-column `orf_map.parquet` from Pyrodigal GFF with same-strand overlap deduplication |
| `consensus` | Execute weighted TaxID-DAG LCA reconciliation, CDD domain resolution, and artifact/EVE guards |
| `batch-qc` | Evaluate NTC ratios, raw-read index-hopping bleed + ANI, and cohort batch completeness |
| `report` | Render standalone HTML/JSON sample reports, cohort HTML dashboard, and summary TSVs |
| `query-hits` | Fast Polars filter over published Parquet alignment evidence by contig, taxon, or TaxID |
| `accounting` | Summarize Nextflow `trace.txt`, PBS `qstat -xf` JSON, and NCI Gadi Service Unit (SU) usage |
| `shadow-audit` | Compare v1.3.1 legacy results against v2.0 `sample_report.json` calls |

### Modular `linux/amd64` Containers
Built via `.github/workflows/containers.yml` under `ghcr.io/jsede/pathogen-disco-<role>`:
- Bio-containers (`:2.0.0`, `params.container_tag`): `qc`, `assemble`, `kmer`, `rrna`, `align`
- Core Python/CLI container (`:2.0.1`, `params.core_container_tag`): `core`

### Pre-Configured NCI Gadi Host Libraries (`db_manifest.yaml`)
All 11 host Bowtie2 prefixes under `/g/data/on47/backup-db/bowtie2/<Host>/<Host>` are registered in `db_manifest.yaml`:
- **Mammals:** `Homo_sapiens` (T2T-CHM13v2.0 + IMGT-HLA + MT, `sex_check_supported: true`), `Pteropus_alecto`, `Rousettus_aegyptiacus`, `Equus_caballus`, `Felis_catus`, `Sus_scrofa`
- **Birds:** `Anser_anser`, `Eolophus_roseicapilla`, `Nymphicus_hollandicus`, `Psittacula_echo`, `Trichoglossus_moluccanus`

---

## Repository Structure

```text
.
├── main.nf                         # DSL2 entrypoint (--workflow main|accounting|shadow_audit)
├── nextflow.config                 # Scientific & workflow defaults
├── db_manifest.yaml                # Immutable Gadi database, host, container & watchlist manifest
├── mini_manifest.yaml              # Lightweight manifest for local stub/CI verification
├── workflows/                      # Top-level Nextflow workflows (pathogen_disco, audit_accounting)
├── subworkflows/local/             # QC/host, assembly, gene calling, scatter-align, unassembled rescue
├── modules/local/                  # Container-pinned DSL2 process definitions
├── conf/                           # Base resource labels + local / Gadi profiles
├── bin/                            # Pipeline helper scripts (LPT splitter, unassembled selector/verifier, etc.)
├── containers/                     # 6 role-isolated Dockerfiles (linux/amd64)
├── packages/pathogen-disco-core/   # Core Python 3.12 package, Typer CLI, Pydantic schemas, HTML builder
├── scripts/                        # Gadi Singularity .sif provisioner (gadi_pull_containers.sh)
├── tests/                          # Phase 1b Nextflow stub E2E suite & fixtures
├── docs/audit/                     # Phase 0 architecture RFCs, forensics & scientific specs
└── Base_scripts/                   # Legacy v1.3.1 PBS pipeline (read-only historical reference)
```

---

## Roadmap

- [x] Core Python package (`pathogen-disco-core`), Pydantic v2 schemas, weighted TaxID-DAG LCA & contamination guards
- [x] Nextflow DSL2 pipeline (clinical|wildlife × RNA|DNA), adaptive LPT scatter-gather, modular GHCR Dockerfiles, NCI Gadi `normalbw`/`$PBS_JOBFS` profile
- [x] Interactive offline HTML sample & batch cohort dashboards + Parquet `query-hits` CLI
- [x] Round 4 live end-to-end validation on NCI Gadi (clinical paired DNA/RNA cohort, controls & wildlife RNA runs)
- [ ] Fungal/parasite RefSeq curation & vertebrate vs. bacteriophage/dietary viral host-range tagging
- [ ] Published benchmark suite and `v2.0.1`+ release notes
