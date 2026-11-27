# Track 4 Architecture RFC: NCI Gadi HPC & Software Architecture for `pathogen-disco` v2.0

**Document ID**: `04_gadi_hpc_architecture_rfc.md`  
**Phase**: Phase 0 (Read-Only Audit & Design)  
**Scope**: Requirement R6 — NCI Gadi HPC Execution, Workflow Orchestration, Configuration Separation, Containerisation, Standalone `uv` Python Package, Staging/Resumption/Accounting, and Immutable Database Manifest System  
**Primary Codebase Audited**: `Base_scripts/` (`config_pathogen-disco.v1.3.1.sh`, `submit_pathogen-disco.v1.3.1.sh`, PBS stages `A`–`F` + `X-check-sex`, and `Base_scripts/helper_scripts/`)  
**Operational Matrix**: `--mode {clinical,wildlife}` × `--input_type {rna,dna}`

---

## Epistemic & Site-Configuration Conventions

To preserve strict Phase 0 rigour:
1. **Verified Legacy Facts**: Every claim about `pathogen-disco` v1.3.1 cites exact file paths, function names (where applicable), and verified 1-based line numbers from `Base_scripts/`.
2. **External Documentation**: Claims about NCI Gadi, PBS Pro, Nextflow `pbspro`, Snakemake, Apptainer/Singularity, `uv`, Polars, and Pydantic v2 cite consulted official or institutional documentation URLs.
3. **Configurable Placeholders (No Invented Site Constants)**: Where site-specific NCI Gadi values vary by project allocation, hardware generation, or current NCI policy (e.g., exact current Service Unit [SU] charge rates, exact queue walltime/memory limits across every queue tier, project codes, `/g/data` paths, or exact module version tags), this RFC uses explicit placeholders (such as `<GADI_PROJECT>`, `<GADI_SHARED_DB_ROOT>`, `<QUEUE_STANDARD>`) and marks them as site-configurable. Historical parameters observed in `Base_scripts/` are treated strictly as historical artifacts, not fixed requirements.
4. **Proposals Requiring Phase 1 Validation**: Performance, scaling, and chunk-size recommendations are engineering designs that require empirical benchmarking on NCI Gadi during Phase 1 before locking defaults.

---

## Executive Summary

`pathogen-disco` v1.3.1 orchestrates a seven-stage cross-kingdom pathogen discovery pipeline via manually chained PBS Pro scripts (`submit_pathogen-disco.v1.3.1.sh`) reading a monolithic bash config (`config_pathogen-disco.v1.3.1.sh`). While v1.3.1 demonstrates sound HPC instincts in isolated places—notably staging `sortmerna`, `megahit`, and `clustered_nr.dmnd` onto node-local NVMe (`$PBS_JOBFS`)—its overall architecture suffers from severe structural bottlenecks: uniform `hugemem` (`24` CPUs, `384 GB` RAM, `48 h`) over-allocation across nearly every stage, serial per-sample `while` loops inside single PBS jobs, Lustre `/scratch` metadata thrashing on uncompressed FASTQs and temporary indices, fragile `$HOME/micromamba` environments, hardcoded project/storage/database paths, non-idempotent `>>` log appends, disconnected taxonomy consensus scripts, and zero preflight or SU accounting instrumentation.

For `pathogen-disco` v2.0, this RFC recommends:
1. **Workflow Orchestrator**: **Nextflow DSL2** (`executor = 'pbspro'`) with a layered institutional `nci_gadi` profile and local `docker`/`micromamba` profiles, paired with **Snakemake v8+** (`snakemake-executor-plugin-cluster-generic`) documented as the primary credible alternative.
2. **Configuration Separation**: Strict separation between scientific logic/parameters (`--mode`, `--input_type`, algorithmic thresholds) and infrastructure configuration (queues, project codes, storage mounts, container paths, DB paths).
3. **Containers + Standalone Python Package**: Multi-stage Docker images pre-converted to offline immutable Singularity/Apptainer `.sif` caches on `/scratch` or `/g/data` (never `$HOME`), paired with a Micromamba profile for local macOS/Linux development; and extraction of preflight, host-QC (`metacoxi` + sex check), consensus decision engine, reporting, and SU accounting into a standalone **`uv`-managed Python package** (`Polars` + `Pydantic v2` + `pytest`).
4. **Gadi Execution Mechanics**: Explicit `$PBS_JOBFS` local NVMe staging policies, deterministic scatter-gather chunking for `blastn`/`diamond`/`rpsblast`, Lustre-safe resumption (`cache = 'lenient'`, `stageInMode = 'symlink'`), pre-submission `preflight` checks, and post-run `qstat`/`nci_account`/trace SU auditing.
5. **Immutable Database Manifest**: A single Pydantic-validated YAML/JSON manifest with site-local overlay support for externally managed shared `/g/data` databases, embedding cryptographic provenance into every run report.

---

## 1. Forensic Audit of Legacy v1.3.1 Gadi PBS Architecture

### 1.1 Configuration & Submission Mechanics

| Component | Exact Citation | Verified Behavior | Architectural Defect / Operational Risk |
| :--- | :--- | :--- | :--- |
| **Hardcoded project dir** | `Base_scripts/config_pathogen-disco.v1.3.1.sh:31` | `prj=/scratch/on47/je1362/tmp/bats/bat_urine_air01/batch04` | User- and batch-specific path baked into repo config; not parameterised per run. |
| **Hardcoded DB roots** | `Base_scripts/config_pathogen-disco.v1.3.1.sh:34-35` | `db=/g/data/xb25/SiftDx`, `db2=/g/data/on47/backup-db` | Dual split DB roots (`db` vs `db2`) tied to specific NCI projects; breaks portability across institutions or projects. |
| **Manual host commenting** | `Base_scripts/config_pathogen-disco.v1.3.1.sh:38-54` | Host genome (`host="Homo_sapiens"`, line 42) and sex accessions (`chrX`, `chrY`, lines 53–54) selected by commenting/uncommenting lines. | Error-prone manual edits; easy to mismatch `host` with `chrX`/`chrY` (sample-swap/sex-check failure risk). |
| **Commented tool manifest** | `Base_scripts/config_pathogen-disco.v1.3.1.sh:6-28` | Lists 22 tool versions as `#` comments (e.g., `python=3.11.9`, `blast=2.17.0`, `diamond=2.1.13`). | Non-executable documentation; provides zero lockfile or runtime version enforcement. |
| **Duplicated compute vars & dead config** | `Base_scripts/config_pathogen-disco.v1.3.1.sh:57-61` | Defines `m=384`, `t=24`, and `r=150`. | `m` and `t` must be manually kept in sync with `#PBS -l mem=384GB` and `#PBS -l ncpus=24` in 6 separate `.pbs` files; `r=150` (line 61) is completely unused across all `Base_scripts/`. |
| **CWD config assumption** | `Base_scripts/submit_pathogen-disco.v1.3.1.sh:7` | `DISCO_CONFIG_PATH="$(pwd)/config_pathogen-disco.v1.3.1.sh"` | Fails if submitted from any directory other than `Base_scripts/`, with no existence check before `qsub`. |
| **Login env leakage (`-V`)** | `Base_scripts/submit_pathogen-disco.v1.3.1.sh:13,17,21,25,29,33,37` | All 7 `qsub` calls use `qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" ...`. | `-V` exports the entire login shell environment (`PATH`, `PYTHONPATH`, `LD_LIBRARY_PATH`, locale) into PBS jobs, causing non-deterministic collisions even before `module purge`. |
| **Brittle dependency DAG** | `Base_scripts/submit_pathogen-disco.v1.3.1.sh:17-38` | `B` depends on `A`; `C`, `D`, `F`, `X` depend on `B`; `E` depends only on `C:D` (line 33). | (1) `X-check-sex` only reads Stage A's `host-mapping-report.log` (`pathogen-disco.v1.3.1-X-check-sex.pbs:51`), yet waits unnecessarily for Stage B assembly; (2) `E-summary` ignores `JOB_F` (ORF-CDD) and `JOB_X` (sex check); (3) all samples share one coarse `afterok` chain—one failed sample stalls or aborts downstream stages for all healthy samples. |

### 1.2 PBS Resource Directives & Environment Activation

Auditing the `#PBS` headers across all seven stage scripts reveals systematic resource misallocation and Gadi-specific fragility:

| Script | Line(s) | Queue (`-q`) | CPUs / Mem / Walltime | `jobfs` | Storage & Project Directives | Critical Issues |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `A-filter.pbs` | 2–11 | `hugemem` | `24` / `384GB` / `48:00:00` | `500GB` | `-P on47`; 6-project `storage=` list | Serializes all samples; mixes heavy `sortmerna`/`bowtie2` with `prinseq++ -threads 4` (line 79, idling 20/24 CPUs). |
| `B-assemble.pbs` | 2–11 | `hugemem` | `24` / `384GB` / `48:00:00` | `500GB` | `-P on47`; 6-project `storage=` list | Serializes `megahit`, `prodigal`, `kallisto`, `bowtie2`, and `kraken2` across all samples in one job. |
| `C-blast.pbs` | 2–10 | `hugemem` | `24` / `384GB` / `48:00:00` | **Omitted** | `-P on47`; 6-project `storage=` list | Single-job serial `blastn` over `IDs.list` reading `core_nt` directly from `/g/data` without `jobfs` or chunking. |
| `D-diamond.pbs` | 2–11 | `hugemem` | `24` / `384GB` / `48:00:00` | `500GB` | `-P on47`; 6-project `storage=` list | Stages `clustered_nr.dmnd` to `$PBS_JOBFS` once, then runs all samples sequentially on one node. |
| `E-summary.pbs` | 2–10 | `hugemem` | `24` / `384GB` / `48:00:00` | **Omitted** | `-P on47`; 6-project `storage=` list | **Massive over-allocation**: runs single-threaded `awk`/`sort`/`taxonkit`/`pandas` without `#PBS -l jobfs`, burning `hugemem` 24-core/384GB SUs! |
| `F-orf-cdd.pbs` | 2–10 | `hugemem` | `24` / `384GB` / `48:00:00` | **Omitted** | `-P on47`; 6-project `storage=` list | Reads `cdd` directly from `/g/data` sequentially across all samples on `hugemem`. |
| `X-check-sex.pbs` | 2–10 | `normal` | `1` / `8GB` / `02:00:00` | **Omitted** | `-P on47`; 6-project `storage=` list | Appropriately uses `normal` 1 CPU / 8 GB, but still hardcodes `-P on47` and 6-project `storage=`. |

Additional cross-cutting PBS/environment issues:
- **Hardcoded 6-project storage union**: Every PBS script (line 11 in `A`, `B`, `D`; line 10 in `C`, `E`, `F`, `X`) hardcodes `-l storage=scratch/cr81+gdata/cr81+scratch/hk33+gdata/hk33+scratch/xb25+gdata/xb25+scratch/on47+gdata/on47+scratch/ru33+gdata/ru33+scratch/bk56+gdata/bk56`. On NCI Gadi, if any single project in `-l storage=` becomes unavailable or the user lacks access, PBS job submission or mounting fails; conversely, users running in a new project cannot run without editing all seven `.pbs` files.
- **Mutable `$HOME/micromamba` environment**: Every PBS script (`A:16-18`, `B:16-18`, `C:15-17`, `D:16-18`, `E:15-17`, `F:15-17`, `X:15-17`) runs `source "${HOME}/micromamba/etc/profile.d/mamba.sh"` and `micromamba activate "${HOME}/environments/pathogen-disco"`. On NCI Gadi, `$HOME` is strictly capped at **10 GB** per user with tight inode limits ([UNSW/NCI Gadi Filesystems](https://docs.unsw.edu.au/services/katana-and-nci-gadi/nci-gadi/)), making a full bioinformatics Conda/Micromamba tree in `$HOME` fragile, non-shareable across a lab group, and vulnerable to silent mutation (`mamba install`) breaking reproducibility.
- **External unversioned helper scripts**: `A-filter.pbs:227,239,242` and `E-summary.pbs:161,181` execute scripts from `${db}/scripts/` (`title.metacoxi.txt`, `metacoxi.sum.sh`, `metacoxi.plot.py`, `merge_outputs.py`, `parse_mNGS.top10.awk`) rather than from a versioned code repository or container image.

### 1.3 I/O Bottlenecks & `$PBS_JOBFS` Utilization Audit

NCI Gadi provides fast node-local NVMe scratch via `$PBS_JOBFS` (`$TMPDIR`), whereas `/scratch` and `/g/data` are shared Lustre parallel filesystems sensitive to metadata/small-file contention. Legacy v1.3.1 uses `$PBS_JOBFS` inconsistently:

1. **Where `$PBS_JOBFS` IS used effectively**:
   - `A-filter.pbs:96-123`: `sortmerna` writes workdirs and intermediate FASTQs to `$PBS_JOBFS`, then `pigz` compresses directly to `${prj}/reads/` and deletes per-sample `$PBS_JOBFS` files.
   - `B-assemble.pbs:54-65`: `megahit` writes its de Bruijn graph and intermediate contigs to `$PBS_JOBFS/${i}_megahit` and removes them per sample.
   - `D-diamond.pbs:31-51`: `rsync` copies `${db}/diamond/clustered_nr.dmnd` to `$PBS_JOBFS/diamond_db/` once per job and passes `--tmpdir "$PBS_JOBFS"`.
2. **Where Lustre `/scratch` and `/g/data` are thrashed unnecessarily**:
   - `A-filter.pbs:65-89`: `fastp` writes **uncompressed** FASTQs to `${prj}/cache/qc_filter` on Lustre `/scratch`; `prinseq++` reads/writes uncompressed FASTQs on Lustre `/scratch`.
   - `A-filter.pbs:136-168`: `kraken2` writes full per-read classification `.output` files and `.krona.input` to `${prj}/cache/kraken2/` on Lustre.
   - `A-filter.pbs:187-202,256-275`: `bowtie2 | samtools sort -T "${prj}/cache/.../${i}_tmp"` writes multi-threaded sort spill files and intermediate BAMs onto Lustre `/scratch` instead of `$PBS_JOBFS`.
   - `A-filter.pbs:285-291`: `kraken2 --unclassified-out` writes uncompressed FASTQs to `${prj}/reads/` before `pigz` compresses them in place.
   - `B-assemble.pbs:70-131`: `prodigal`, `kallisto index`/`quant` (notorious for small-file/metadata churn), and `bowtie2-build`/`bowtie2 | samtools sort` all write temporary indices, sort temp files, and BAMs to `${prj}/cache/` on Lustre rather than `$PBS_JOBFS`.
   - `C-blast.pbs:41-51` and `F-orf-cdd.pbs:32-42`: `blastn` (`core_nt`) and `rpsblast` (`cdd`) read large multi-volume BLAST databases directly over `/g/data` Lustre without `$PBS_JOBFS` staging or node-level chunking.
   - `E-summary.pbs:126`: sets `export TAXONKIT_CACHE="${prj}/cache"` on Lustre (and omits `#PBS -l jobfs` altogether).

### 1.4 Failure Modes, Resumption Bugs, Schema Drift & Accounting Gaps

- **Non-idempotent log appending**: `A-filter.pbs:57,74,88,113,273,288` and `B-assemble.pbs:125` append read counts with `>> "${prj}/reports/${i}.filtering-summary.txt"`. Re-running Stage A or B after a partial failure silently duplicates metrics in `filtering-summary.txt` rather than overwriting atomically.
- **All-or-nothing batch loops & 0-contig batch aborts**: Every stage loops `while IFS= read -r i; do ... done < "${prj}/IDs.list"`. A failure on sample 7 of 10 aborts samples 8–10 and forces either manual `IDs.list` surgery or re-running samples 1–6 from scratch (since intermediate `cache/` directories are deleted via `rm -r` at `A:127-128,179,249,295` and `B:80,131,162`). Specifically, under `set -euo pipefail` (`B-assemble.pbs:13`), an empty assembly (`0` contigs from a negative control or low-biomass specimen) crashes `kallisto index` (`B-assemble.pbs:88`) and `bowtie2-build` (`B-assemble.pbs:103`), aborting all remaining samples in the batch.
- **Coordinate-sorted BAM passed to `samtools fastq -n` + singleton drop**: `A-filter.pbs:260-270` and `B-assemble.pbs:112-122` pipe Bowtie2 alignments into coordinate-order `samtools sort` (without `-n`) before calling `samtools fastq -n -f 13 -F 256 ... -s /dev/null -0 /dev/null`. Using `samtools fastq -n` on a coordinate-sorted BAM (legacy `samtools 1.6`, `config:9`) risks R1/R2 mate-pairing order corruption without an intervening `samtools collate` / `sort -n`, while `-f 13` drops pairs if either mate maps locally and `-s /dev/null` discards orphan singletons needed for low-abundance recovery.
- **Schema drift between PBS stages and consensus scripts**: `E-summary.pbs:161-166` invokes `merge_outputs.py` (which performs naive single-best-hit selection in `pick_best()`, `Base_scripts/helper_scripts/merge_outputs.py:142-193`), while the newer `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus_v2.1_lineage.py` is never invoked by any `.pbs` file (`grep` verified) and expects BLAST/DIAMOND columns (`qstart qend sstart send`, `sskingdoms`) and `--orf-map` (`v2.1_lineage.py:9-16`) that `C-blast.pbs:51`, `D-diamond.pbs:52`, and `B-assemble.pbs:70-76` do not produce.
- **Fragile positional slicing**: `E-summary.pbs:171` extracts final report columns by hardcoded field numbers (`cut -f1,3-5,11,48-56,65`), which silently breaks if any upstream column is added or reordered.
- **Zero preflight or SU accounting**: No check verifies database availability, storage mounts, FASTQ readability, or SU balance prior to submission, and no mechanism records `qstat -xf` / `nci_account` actual CPU, memory, walltime, or SU utilization per stage/sample.

---

## 2. Workflow Orchestrator Evaluation & Recommendation

### 2.1 NCI Gadi Operational Constraints Driving Orchestrator Choice

From NCI Gadi and `nf-core/configs` documentation:
1. **No external internet on compute nodes**: Containers, workflow code, and Python packages cannot be pulled inside standard compute jobs ([nf-core NCI Gadi docs](https://nf-co.re/configs/nci_gadi)).
2. **Mandatory `-l storage=` mounts**: Compute nodes hide `/scratch` and `/g/data` unless explicitly declared in `#PBS -l storage=...` ([UNSW NCI Gadi docs](https://docs.unsw.edu.au/services/katana-and-nci-gadi/nci-gadi/)).
3. **Node-local NVMe (`$PBS_JOBFS` / `$TMPDIR`) & `$HOME` 10 GB quota**: Caches and high-IOPS temp files must stay off `$HOME` and off Lustre where feasible.
4. **Head-node / coordinator lifecycle**: Long-running orchestrator controllers cannot safely run unattended on standard login nodes (subject to idle timeouts/resource caps) without **NCI Persistent Sessions** (`persistent-sessions start -p <project> <name>` + `tmux`/`screen`) or submitting the controller to **`copyq`** (1 CPU, max 10 h walltime; [NCI Gadi Queue Limits](https://opus.nci.org.au/display/Help/Queue+Limits), [ACCESS-Hive Persistent Sessions](https://access-hive.org.au/getting_started/nci_gadi/persistent_sessions/)).

### 2.2 Rigorous Comparison of Candidate Architectures

| Evaluation Criterion | Nextflow DSL2 (`executor = 'pbspro'`) | Snakemake v8+ (`cluster-generic` PBS Pro) | Enhanced PBS Pro (Bash + PBS Arrays `-J`) | WDL (`miniwdl`/`Cromwell`) or CWL (`Toil`) |
| :--- | :--- | :--- | :--- | :--- |
| **Native PBS Pro & Gadi Integration** | Built-in `pbspro` executor ([Nextflow PBS Pro docs](https://www.nextflow.io/docs/latest/executor.html#pbs-pro)) + established `nf-core/configs` `nci_gadi` pattern ([`nci_gadi.config`](https://github.com/nf-core/configs/blob/master/conf/nci_gadi.config)) and NCI `nextflow` module. | Requires `snakemake-executor-plugin-cluster-generic` ([PyPI/Snakemake docs](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/cluster-generic.html)) with custom `qsub` submit/status wrapper for `-l storage=`, `-l jobfs=`, `-P`. | Native `#PBS` directives directly; zero executor translation layer; supports `-l ncpus=...`, `-l jobfs=...`, `-J 1-N` arrays. | Weak/uncommon on NCI Gadi; Cromwell JVM server is heavy; PBS Pro backends less battle-tested on Gadi than Nextflow. |
| **Singularity / Apptainer Support** | First-class (`singularity.enabled = true`, `autoMounts = true`, `cacheDir` / `NXF_SINGULARITY_CACHEDIR`). | First-class (`--use-singularity` / `--use-apptainer`, `--singularity-args` for `/g/data` + `/scratch` binds). | Manual `module load singularity` + `singularity exec -B ...` boilerplate in every `.pbs` script. | Supported, but lacks Gadi institutional config profiles and pre-tested `autoMounts` conventions. |
| **`$PBS_JOBFS` Local NVMe Staging** | Native `process.scratch = '$PBS_JOBFS'` (stages inputs in, runs in `$PBS_JOBFS`, stages declared outputs out). Requires verifying Gadi `-l jobfs=` + `pbspro` directive emission. | Supported via `--shadow-prefix` (`shadow: "shallow"/"full"`) or explicit `TMPDIR="$PBS_JOBFS"` in rule shell blocks; shadow symlinks require care with Singularity binds. | Manual `mkdir`/`rsync`/`rm` inside each script (error-prone on failure if trap cleanup missing). | Limited native awareness of PBS-specific `$PBS_JOBFS` lifecycle without custom backend config. |
| **Scatter-Gather Chunking** | **Excellent**: dataflow channels (`splitFasta`/`splitText` -> parallel `BLAST`/`DIAMOND`/`RPSBLAST` tasks -> `groupTuple()`/`collectFile()`). Dynamic chunk count per sample without upfront DAG restart. | **Moderate/Complex**: dynamic contig chunk counts require `checkpoint` rules, triggering full Snakemake DAG re-evaluation on every sample completion (expensive on Lustre). | **Rigid**: PBS job arrays (`-J`) work for fixed chunk counts, but dynamic per-sample chunking + gather barrier requires fragile dynamic `qsub` generation. | WDL `scatter` is clean, but backend PBS Pro + `$PBS_JOBFS` integration is immature on Gadi. |
| **Head-Node / Controller SU Overhead** | Runs inside **NCI Persistent Session** (`screen`/`tmux`) with **0 SU** coordinator overhead, or `copyq` (1 CPU; capped at 10h, requiring wrapper resubmission for >10h runs). Uses JVM (~1–2 GB RAM). | Runs inside Persistent Session (**0 SU**) or `copyq` (1 CPU, ≤10h). Lower RAM footprint than JVM, but periodic filesystem polling (`--latency-wait`) hits Lustre metadata. | **0 coordinator overhead** once submitted (`qsub` dependencies managed entirely by PBS Pro server). | Cromwell JVM server has high memory footprint; Toil requires leader job. |
| **Lustre Metadata Load** | Moderate: creates hashed `work/xx/yyyyyy/` dirs per task; mitigated by `scratch = '$PBS_JOBFS'`, `stageInMode = 'symlink'`, and scatter-gather batch sizing (avoiding 1-contig-per-task). | Higher on large DAGs: `.snakemake/metadata/` + timestamp stat checks across all output targets; mitigated by `--latency-wait 60` and `--shadow-prefix`. | Low metadata from orchestrator, but high metadata if bash scripts write uncompressed/temp files to Lustre (as in v1.3.1). | High if intermediate files aren't localized cleanly. |
| **Resume Reliability** | Content/input-hash task cache (`-resume`, `cache = 'lenient'` for Lustre mtime/inode tolerance). Immune to upstream timestamp drift when inputs are unchanged. | Timestamp + rule/param hash (`--rerun-incomplete`, `--rerun-triggers mtime`). Susceptible to Lustre clock/mtime skew or accidental touch triggering cascades. | **Poor**: coarse `afterok` chains lack task-level cache; re-running skips nothing unless custom sentinel `.done` files are hand-coded. | Good (call caching in Cromwell), but heavy operational setup. |
| **Local Mac/Linux Portability** | Single `nextflow run -profile local_docker` or `local_mamba` on macOS (arm64/x86_64) & Linux. | Native `snakemake --cores N --use-conda` or `--use-singularity` on Linux/macOS. | **None**: macOS/workstations lack PBS Pro `qsub` (requires separate local runner or mock scheduler). | Good locally (`miniwdl`), weak on Gadi. |
| **Maintainability & Learning Curve** | Moderate learning curve (Groovy/Nextflow DSL2); high long-term modularity (nf-core module/subworkflow conventions, strong schema/test ecosystem via `nf-test`). | Lower learning curve for Python-native bioinformaticians; however, complex dynamic scatter-gather + PBS `cluster-generic` wrappers add maintenance debt. | Low initial barrier, **very high** long-term maintenance debt (v1.3.1 demonstrates how bash/PBS scripts accumulate drift). | High barrier / poor ecosystem fit on Gadi. |

### 2.3 Architectural Recommendation & Credible Alternative

- **Primary Recommendation: Nextflow DSL2 (`executor = 'pbspro'`)**
  - **Justification**: `pathogen-disco` v2.0 requires dynamic per-sample scatter-gather (contig/ORF counts vary by orders of magnitude between sterile clinical CSF and pooled wildlife samples), clean 2×2 branching (`clinical`/`wildlife` × `rna`/`dna`), node-local `$PBS_JOBFS` execution isolation (`process.scratch = '$PBS_JOBFS'`), Lustre-tolerant `-resume` (`cache = 'lenient'`), native Singularity `.sif` execution, and established institutional precedent on NCI Gadi (`nf-core/configs` `nci_gadi`, Australian BioCommons, Sydney Informatics Hub).
  - **Key Operational Caveat to Verify in Phase 1**: Upstream Nextflow `pbspro` emits `-l select=1:ncpus=X:mem=Y` by default ([Nextflow PBS Pro docs](https://www.nextflow.io/docs/latest/executor.html#pbs-pro)), whereas NCI Gadi PBS scripts historically use `-l ncpus=X,mem=Y,jobfs=Z,storage=...` (as in `Base_scripts/*.pbs:4-11`) or NCI's module-provided Nextflow patch (`module load nextflow` on Gadi supports Gadi-specific `storage` / `project` / `jobfs` handling). Phase 1 must smoke-test `module load nextflow` on Gadi (`express` queue, 1-task test) to lock exact `clusterOptions` vs native directives in `conf/gadi.config`.
- **Credible Alternative: Snakemake v8+ (`snakemake-executor-plugin-cluster-generic`)**
  - **When to prefer**: If the maintaining team is strictly Python-only and unwilling to maintain Groovy/DSL2 wrappers, Snakemake v8+ with a custom Gadi `cluster-generic` profile, `--use-apptainer`, `--shadow-prefix "$PBS_JOBFS"`, and `--latency-wait 60` is a viable alternative.
  - **Trade-off**: Dynamic contig scatter-gather (`blastn`/`diamond`/`rpsblast`) requires Snakemake `checkpoint` re-evaluation, and timestamp-based rerun triggers are more sensitive to Lustre metadata latency than Nextflow's hash-based `-resume`.

---

## 3. Separation of Scientific Logic from Infrastructure Configuration

### 3.1 Layered Configuration Architecture

In v2.0, workflow code (`workflows/`, `modules/`, `subworkflows/`) MUST contain **zero** references to Gadi project codes, `/g/data` or `/scratch` paths, queue names, `#PBS` directives, or tool module paths. Configuration resolves in strict precedence order:

1. `nextflow.config` — Scientific defaults (`--mode`, `--input_type`, consensus/QC thresholds) and profile imports.
2. `conf/base.config` — Abstract resource tier labels (`process_tiny`, `process_low`, `process_medium`, `process_high`, `process_high_mem`, `process_blast_chunk`, `process_diamond_chunk`) expressed purely in `cpus`, `memory`, `time`, and `ext.jobfs` — **no queue names or scheduler flags**.
3. `conf/profiles/gadi.config` — NCI Gadi PBS Pro executor, queue routing rules, `-l storage=...`, `$PBS_JOBFS`, Singularity `.sif` cache.
4. `conf/profiles/local_mamba.config` & `conf/profiles/local_docker.config` — Local macOS/Linux development & CI testing profiles.
5. `db_manifest.yaml` (plus optional `--db_override`) — Immutable reference DB resolution (Section 6).
6. CLI parameters (`--mode clinical|wildlife --input_type rna|dna --samplesheet ... --outdir ...`).

### 3.2 Dedicated NCI Gadi Profile (`conf/profiles/gadi.config`)

> **Placeholder Policy**: All bracketed `<...>` tokens below are **site-configurable placeholders** and MUST NOT be treated as fixed Gadi constants without local verification via `nci_account` / NCI `Queue Limits`.

```groovy
// conf/profiles/gadi.config
// Site-configurable values are marked with <PLACEHOLDER> or params.gadi_*

params {
    // --- Mandatory Site-Configurable Infrastructure Parameters ---
    gadi_project          = System.getenv('PROJECT') ?: '<GADI_PROJECT>'           // e.g. via CLI --gadi_project <CODE>
    gadi_scratch_root     = "/scratch/${params.gadi_project}"                      // <GADI_SCRATCH_ROOT>
    gadi_shared_db_root   = '<GADI_SHARED_DB_ROOT>'                                // e.g. /g/data/<db_project>/<root>
    gadi_storage_projects = "scratch/${params.gadi_project}+gdata/<GADI_DB_PROJECT>" // Explicit '+' list; user appends extra projects

    // --- Configurable Queue Names & Routing Thresholds (verify against NCI Queue Limits) ---
    gadi_queue_standard   = '<QUEUE_STANDARD>'    // e.g. 'normal' or 'normalbw' (site-configurable)
    gadi_queue_highmem    = '<QUEUE_HIGHMEM>'     // e.g. 'hugemem' or 'hugemembw' (site-configurable)
    gadi_queue_express    = '<QUEUE_EXPRESS>'     // e.g. 'express' (testing only; higher SU multiplier)
    gadi_highmem_thresh   = 190.GB                // Configurable threshold triggering high-memory queue routing
    gadi_max_cpus         = '<MAX_CPUS_PER_NODE>' // e.g. 48 on Cascade Lake nodes; verify for target queue
    gadi_max_memory       = '<MAX_MEM_PER_NODE>'  // e.g. 192.GB (normal) / node limit (hugemem)

    // --- Reference DB Staging Policy ---
    stage_core_nt_to_jobfs = false                 // Default: blastn reads core_nt directly from /g/data Lustre; set true only for Phase 1 I/O benchmarking (requires ext.jobfs >= 300.GB)

    // --- Offline Container Cache (MUST reside off $HOME) ---
    singularity_cache_dir = "${params.gadi_scratch_root}/${System.getenv('USER')}/pathogen_disco_sif_cache"
    nextflow_module       = '<NEXTFLOW_MODULE>'     // e.g. 'nextflow/<version>' loaded prior to launch
    singularity_module    = '<SINGULARITY_MODULE>'  // e.g. 'singularity' or 'apptainer'
}

process {
    executor       = 'pbspro'
    project        = params.gadi_project          // Let Nextflow pbspro emit `-P`; do NOT duplicate in clusterOptions
    cache          = 'lenient'
    stageInMode    = 'symlink'
    scratch        = '$PBS_JOBFS'
    beforeScript   = "module load ${params.singularity_module}"

    // Dynamic queue routing based on requested memory (never hardcode hugemem globally)
    queue = { task.memory > params.gadi_highmem_thresh ? params.gadi_queue_highmem : params.gadi_queue_standard }

    // Pass storage mounts and optional jobfs request to Gadi PBS Pro
    // Note: Verify `module load nextflow` behavior in Phase 1: either let `process.project` emit `-P`
    //       OR unset `process.project` and pass `-P ${params.gadi_project}` in `clusterOptions` — NEVER emit both.
    clusterOptions = {
        def jobfs_req = task.ext.jobfs ? "-l jobfs=${task.ext.jobfs}" : ''
        "-l storage=${params.gadi_storage_projects} ${jobfs_req}".trim()
    }

    // Automatic bounded retry for transient OOM / walltime kills
    errorStrategy = { task.exitStatus in [137, 140, 143, 265, 271] ? 'retry' : 'finish' }
    maxRetries    = 2
}

executor {
    name            = 'pbspro'
    queueSize       = 60          // Prevent flooding per-project active job caps
    pollInterval    = '30 sec'
    submitRateLimit = '10/1min'
}

singularity {
    enabled     = true
    autoMounts  = true
    cacheDir    = params.singularity_cache_dir
    pullTimeout = '20 min'
    // Bind scratch, shared DB root, and node-local jobfs explicitly
    runOptions  = "-B ${params.gadi_scratch_root}:${params.gadi_scratch_root} -B ${params.gadi_shared_db_root}:${params.gadi_shared_db_root} -B \$PBS_JOBFS:\$PBS_JOBFS"
}

env {
    APPTAINER_CACHEDIR   = params.singularity_cache_dir
    SINGULARITY_CACHEDIR = params.singularity_cache_dir
    APPTAINER_TMPDIR     = '$PBS_JOBFS'
    SINGULARITY_TMPDIR   = '$PBS_JOBFS'
    TMPDIR               = '$PBS_JOBFS'
}

trace {
    enabled   = true
    overwrite = true
    fields    = 'task_id,hash,native_id,name,status,exit,submit,start,complete,duration,realtime,%cpu,peak_rss,peak_vmem,rchar,wchar'
}
```

### 3.3 Abstract Resource Tiers (`conf/base.config`)

Replacing v1.3.1's monolithic `24 CPUs / 384 GB / 48h` on every stage, processes bind to declarative labels with retry-scaled multipliers (`* task.attempt`):

| Label | Target Pipeline Tasks | Base CPUs | Base RAM | Base Walltime | `ext.jobfs` | Rationale |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `process_tiny` | `preflight`, `sex_check`, `metacoxi_summarize` (compact COI TaxID slice only), `report_build` | `1` | `4.GB` | `30.m` | `2.GB` | Eliminates v1.3.1 `hugemem` waste on Stage E/X; `qc_host` stays in `process_low` (`16.GB`) unless using a compact pre-indexed COI TaxID slice instead of full `TaxDump`. |
| `process_low` | `fastp`, `bbduk`, `phix_ercc_screen`, `ntcard`, `qc_host` (full `TaxDump`), `pyrodigal`, `seqkit_split`, `taxonkit_lca`, `univec_screen` | `4` | `16.GB` | `2.h` | `20.GB` | Replaces `prinseq++` 4-core bottleneck without idling 20 cores; gives `qc_host` `16.GB` when loading full `TaxDump` (`nodes.dmp`/`names.dmp`). |
| `process_medium` | `ribodetector` (CPU) / `sortmerna`, `bowtie2_metacoxi`, `hostile`, `salmon` / `bowtie2_remap`, `amrfinder`, `transdecoder`, `pyhmmer`, `bracken` | `8`–`12` | `32`–`64.GB` | `6.h` | `80.GB` | Standard `normal` queue fit (stays near standard core:RAM ratio). |
| `process_high_mem` | `kraken2` (`pluspf`/`HPRC`), `megahit`, `rnaviralspades` / `metaspades` (selected via pre-assembly `ntcard`/read-count gate), `metaeuk` | `16`–`24` | `128`–`256.GB` | `12.h` | `250.GB` | Routes to `<QUEUE_HIGHMEM>` *only* when graph/DB footprint requires it; assembler choice is gated deterministically before launch via `ntcard`/read count (never runtime OOM fallback, Section 5.1). |
| `process_blast_chunk` | Scattered `blastn` (`core_nt`, `-max_hsps 5 -max_target_seqs 250`), `rpsblast` (`cdd`), `blastn` unassembled rescue | `8` | `32.GB` | `4.h` | `50.GB` (default; `>= 300.GB` if `stage_core_nt_to_jobfs = true`) | Parallelizes across `normal` nodes instead of 1×48h `hugemem` job; `blastn core_nt` defaults to reading directly from `/g/data` Lustre (staging only `cdd`/`univec` onto `$PBS_JOBFS`). Enabling `params.stage_core_nt_to_jobfs = true` for Phase 1 I/O benchmarking requires `ext.jobfs >= 300.GB` (`db_size_bytes + 50 GB` headroom). |
| `process_diamond_chunk` | Scattered `diamond blastp` & `diamond blastx -F 15` (`clustered_nr`) | `16` | `64.GB` | `4`–`8.h` | `250.GB` | Stages `clustered_nr.dmnd` (`~115 GB`) to `$PBS_JOBFS` per worker node (`115 + 50 = 165 GB <= 250 GB`); `blastx -F 15 --ultra-sensitive` needs longer walltime/smaller chunks. |
| `process_consensus` | `pathogen-disco consensus` (Polars LazyFrame + TaxDump + chimera/EVE checks) | `4` | `32.GB` | `1.h` | `10.GB` | Stages compact `TaxDump` (`~0.5 GB`) onto `$PBS_JOBFS`; vectorized Polars execution replaces slow row-wise Pandas `iterrows()`. |
| `process_batch_qc` | `pathogen-disco batch-qc` + cohort `report` (`collect()` barrier) | `2` | `16.GB` | `30.m` | `5.GB` | Cross-sample NTC/`decontam`, index-hopping, and swap/sex concordance over all samples in batch. |

*(Exact CPU/memory numbers above are baseline design targets subject to Phase 1 calibration against actual DB footprint sizes.)*

### 3.4 Generic Local/macOS/Linux Development Profile (`conf/profiles/local.config`)

```groovy
// conf/profiles/local.config
profiles {
    local_docker {
        process.executor       = 'local'
        process.cpus           = { Math.min(4, Runtime.runtime.availableProcessors()) }
        process.memory         = '8.GB'
        docker.enabled         = true
        // Critical for Apple Silicon (arm64) devs running linux/amd64 Biocontainers
        docker.runOptions      = '--platform linux/amd64 -u $(id -u):$(id -g)'
        singularity.enabled    = false
    }

    local_mamba {
        process.executor       = 'local'
        process.cpus           = { Math.min(4, Runtime.runtime.availableProcessors()) }
        process.memory         = '8.GB'
        conda.enabled          = true
        conda.useMicromamba    = true
        // Points to locked repo environment file, NOT $HOME/environments/pathogen-disco
        process.conda          = "${projectDir}/env/micromamba-dev.yaml"
        docker.enabled         = false
        singularity.enabled    = false
    }
}
```

---

## 4. Containerisation, Reproducible Environments & Decoupled `uv` Python Package

### 4.1 Multi-Stage Containerisation & Offline `.sif` Cache on NCI Gadi

Because Gadi compute nodes have no outbound internet access and `$HOME` is restricted to 10 GB ([UNSW/NCI Gadi docs](https://docs.unsw.edu.au/services/katana-and-nci-gadi/nci-gadi/); [nf-core NCI Gadi docs](https://nf-co.re/configs/nci_gadi)), container images must be **built externally (or pulled on a login/`copyq` node) and cached as immutable `.sif` files on `/scratch` or `/g/data`**:

1. **Image Partitioning (4 modular containers, reconciled with Track 2's full tool stack)**:
   - `pathogen-disco-qc-asm:<tag>`: `fastp`, `bbmap` (`bbduk`, `clumpify`, `pileup.sh`), `hostile` (`bowtie2`, `minimap2`), `samtools` (`>=1.19` for safe `collate`+`fastq`), `sortmerna`, `seqtk`, `seqkit`, `pigz`, `spades` (`rnaviralspades.py`, `metaspades.py`), `megahit`, `salmon`, `kallisto`, `bwa-mem2`, `kraken2`, `bracken`, `krona`, `vsearch` (read dereplication for unassembled rescue), and `infernal`/`barrnap` (rDNA marker tagging).
   - `pathogen-disco-rrna:<tag>` *(isolated DL runtime)*: `ribodetector` + CPU PyTorch / ONNX Runtime (kept separate from `qc-asm` so multi-GB PyTorch libraries do not bloat every `fastp`/`megahit`/`kraken2` container, and allowing an optional CUDA variant if `<QUEUE_GPU>` is ever benchmarked in Phase 1).
   - `pathogen-disco-align:<tag>`: `blast` (`blastn`, `rpsblast`), `diamond` (`blastp` + `blastx -F 15`), `ncbi-amrfinderplus` + `hmmer` (explicit runtime dependency of `amrfinder`), `pyrodigal` / `pyrodigal-gv`, `transdecoder` (requires Perl runtime), `metaeuk` (includes `mmseqs`), `minimap2` (host/repeat screen), and `taxonkit`.
   - `pathogen-disco-core:<tag>`: Slim Python 3.12 + `uv`-installed `pathogen-disco` package (`Polars`, `Pydantic v2`, `pyhmmer` for Pfam/viral hallmark HMMs, headless SVG/HTML reporting).
   - *Rationale*: Decoupling `pathogen-disco-core` (~150–250 MB) allows rapid iteration on the decision engine, host-QC aggregator, batch QC, and reporting suite without rebuilding multi-gigabyte C++/Perl/PyTorch bioinformatics toolchains, while isolating `ribodetector` avoids PyTorch dependency conflicts in `qc-asm`.
   - *Local `micromamba-dev.yaml` parity caveat*: `TransDecoder` (Perl), `MetaEuk` (`linux/amd64`), and `RiboDetector` (PyTorch) have partial or emulated-only macOS `arm64` Bioconda builds; Apple Silicon contributors should default to `local_docker` (`--platform linux/amd64`) for full end-to-end tool tests and use `uv` natively for fast unit testing of `pathogen-disco-core`.
2. **Multi-Stage Dockerfile Pattern**:
   - **Builder stage**: Installs `uv` (or Micromamba/Bioconda with `--explicit` lockfile), compiles/installs pinned dependencies, strips caches (`rm -rf /var/cache/* /root/.cache`), and verifies `uv sync --frozen --no-dev`.
   - **Runtime stage**: Copies only `/app/.venv` (or `/opt/conda/envs/pd`) into a minimal `debian:bookworm-slim` / `micromamba` runtime base with non-root UID compatibility (`chmod -R a+rX`), pinning `PYTHONNOUSERSITE=1` and `LC_ALL=C.UTF-8`.
3. **Offline `.sif` Provisioning Workflow for Gadi**:
   - Build and push tagged OCI images (`ghcr.io/<org>/pathogen-disco-*:v2.0.0`, pinned by `@sha256:...` digest in `conf/containers.config`).
   - Run a pre-deployment provisioning script on a Gadi login node or `copyq` job (with `APPTAINER_CACHEDIR` and `APPTAINER_TMPDIR` redirected to `<GADI_SCRATCH_ROOT>/<USER>/apptainer_tmp`, never `$HOME`):
     ```bash
     module load <SINGULARITY_MODULE>
     export SINGULARITY_CACHEDIR="<GADI_SHARED_DB_ROOT>/containers/cache"
     export SINGULARITY_TMPDIR="<GADI_SCRATCH_ROOT>/$USER/sif_tmp"
     singularity pull --dir "<GADI_SHARED_DB_ROOT>/containers/sif" \
       pathogen-disco-core_v2.0.0.sif docker://ghcr.io/<org>/pathogen-disco-core@sha256:<digest>
     ```
   - Nextflow compute jobs reference the pre-staged `.sif` path (or cached URI) with `singularity.cacheDir` on `/scratch` or `/g/data`, guaranteeing zero compute-node network calls.
4. **Paired Local Development (`env/micromamba-dev.yaml`)**:
   - Provides a pinned Bioconda/conda-forge YAML + `conda-lock` file for local macOS/Linux contributors using `local_mamba` when Docker/Rosetta emulation is undesirable, while CI runs the exact OCI containers on Linux `amd64`.

### 4.2 Standalone `uv`-Managed Python Package (`pathogen-disco-core`)

All Python and AWK analytical logic currently scattered across `Base_scripts/helper_scripts/` (`merge_outputs.py`, `metacoxi.sum.sh`, `metacoxi.plot.py`, `parse_mNGS.top10.awk`, `pathogen_disco_taxonomy_consensus*.py`) and inline bash loops in `A-filter.pbs` / `E-summary.pbs` / `X-check-sex.pbs` should be consolidated into a standalone `uv`-managed Python package ([uv docs](https://docs.astral.sh/uv/)).

#### Package Layout

```text
packages/pathogen-disco-core/
├── pyproject.toml                 # uv_build or hatchling; pins Python >=3.11, polars, pydantic>=2, typer, pyyaml
├── uv.lock                        # Deterministic lockfile committed to repo
├── src/pathogen_disco/
│   ├── __init__.py
│   ├── cli.py                     # Typer/click CLI entrypoints
│   ├── schemas/
│   │   ├── config.py              # Pydantic v2 RunConfig (RunMode, InputType, SpecimenClass, thresholds)
│   │   ├── manifest.py            # Pydantic v2 DatabaseManifest + HostSpec (XY/ZW/PAR) + TaxonomySnapshot
│   │   ├── evidence.py            # Strict TSV/Parquet contracts (14-col BLASTn, 13-col DIAMOND, CDD/PyHMMER, UniVec, ORFMap)
│   │   └── reports.py             # Track 2 canonical models: SampleContext, QCStatus, CompetingTaxon, ContigDecisionRecord, TaxonSummaryCall, ProvenanceBundle
│   ├── preflight/
│   │   └── checks.py              # Manifest verification, storage mounts, FASTQ pairs, .sif, SU headroom
│   ├── qc/
│   │   ├── read_retention.py      # Replaces non-idempotent `seqtk fqchk >>` parsing + RiboDepletionQC
│   │   ├── metacoxi.py            # Replaces AWK + metacoxi.sum.sh + metacoxi.plot.py using Polars (Plus+Minus, >=150 bp)
│   │   └── sex_check.py           # Replaces X-check-sex.pbs AWK (XY/ZW, length/PAR-normalized, low-depth guard)
│   ├── consensus/
│   │   ├── taxdump.py             # Version-pinned TaxDump + ICTV loader (merged.dmp/delnodes.dmp, gap-safe ancestor paths)
│   │   ├── lca.py                 # Polars LazyFrame multi-HSP merge, chimera split, weighted tree-LCA & runner-ups
│   │   ├── decision_engine.py     # Mode-adaptive (clinical/wildlife x rna/dna), EVE classifier, marker caps, tiering
│   │   └── batch_qc.py            # Cohort collect() barrier: NTC/decontam ratios, lane index-hopping, COI/sex swap checks
│   ├── accounting/
│   │   └── gadi_su.py             # Parses Nextflow trace.txt + PBS qstat -xf JSON + nci_account
│   └── reporting/
│       └── exporter.py            # Writes deterministic TSV/Parquet/JSON/HTML reports + organism-aggregated replacement for top10
└── tests/
    ├── test_preflight.py
    ├── test_schemas.py
    ├── test_host_qc.py
    ├── test_consensus_engine.py
    ├── test_batch_qc.py
    └── test_accounting.py
```

#### `pyproject.toml` Specification (`uv` + `Polars` + `Pydantic v2` + `pytest`)

```toml
[project]
name = "pathogen-disco-core"
version = "2.0.0"
description = "Preflight, host-QC, mode-adaptive taxonomy consensus, and accounting for pathogen-disco"
requires-python = ">=3.11"
dependencies = [
    "polars>=1.0.0",
    "pydantic>=2.7.0",
    "pyyaml>=6.0.1",
    "typer>=0.12.0",
]

[project.scripts]
pathogen-disco = "pathogen_disco.cli:app"

[dependency-groups]
dev = [
    "pytest>=8.0.0",
    "ruff>=0.5.0",
    "mypy>=1.10.0",
]
```

#### CLI Entrypoints & Execution Contexts

| CLI Command | Where It Runs | Inputs -> Outputs | Replaces in v1.3.1 |
| :--- | :--- | :--- | :--- |
| `pathogen-disco preflight` | **Host / Login / Persistent Session** (`uv run` prior to Nextflow launch) | `samplesheet.csv`, `manifest.yaml`, `run_config.yaml` -> exit 0/1 + `preflight_report.json` | Absent in v1.3.1 |
| `pathogen-disco qc-host` | **Compute Node** (inside `pathogen-disco-core.sif`) | `pileup` logs (`metacoxi`, `host`), `fastp.json`, `ribodetector`/`sortmerna` stats, `HostSpec` -> `SampleContext` + `QCStatus` JSON, `metacoxi_summary.tsv`, `sex_check.tsv` | `A:198-243`, `metacoxi.sum.sh`, `metacoxi.plot.py`, `X-check-sex.pbs:58-78` |
| `pathogen-disco build-orf-map` | **Compute Node** (inside `pathogen-disco-core.sif`) | Pyrodigal/TransDecoder/MetaEuk GFF+FASTA -> strict `orf_map.parquet` | Unimplemented contract required by `v2.1_lineage.py:15-16` |
| `pathogen-disco consensus` | **Compute Node** (inside `pathogen-disco-core.sif`) | 14-col `blast.tsv`, 13-col `diamond.tsv` (`blastp`+`blastx`), `cdd`/`pyhmmer`, `amrfinder`, `univec`/repeat screens, `orf_map.parquet`, `abundance.tsv`, `unassembled` verified hits, pinned `taxdump`+`ictv` -> `contig_decisions.parquet` (`ContigDecisionRecord`), `taxon_summary.parquet` (`TaxonSummaryCall`) | `E-summary.pbs:66-182`, `merge_outputs.py`, `parse_mNGS.top10.awk`, `consensus_v2.1` |
| `pathogen-disco batch-qc` | **Compute Node** (inside `pathogen-disco-core.sif`, after Nextflow `.collect()` barrier) | All sample `TaxonSummaryCall` + `QCStatus` + `SampleContext` + optional `batch_manifest.tsv` (`flowcell_lane`, `i7`, `i5`, `is_ntc`) -> batch-adjusted `TaxonSummaryCall` (`R_NTC`, `INDEX_HOP_SUSPECT`, `HOST_COI_MISMATCH`, `SEX_DISCORDANCE`) | Absent in v1.3.1 |
| `pathogen-disco report` | **Compute Node** (inside `pathogen-disco-core.sif`, post-`batch-qc`) | Batch-adjusted `TaxonSummaryCall` + `ContigDecisionRecord` + `QCStatus` + `provenance.json` -> `sample_report.html/.json` + `cohort_summary.tsv` | `E-summary.pbs:169-182`, `parse_mNGS.top10.awk` |
| `pathogen-disco accounting` | **Host / Persistent Session** (`uv run` post-workflow) | Nextflow `trace.txt` + `qstat -xf -F json` / `nci_account` -> `su_accounting_report.tsv/.json` | Absent in v1.3.1 |

#### Solving Legacy Schema Drift via Strict Pydantic v2 + Polars Contracts
- Instead of `v2.1_lineage.py` failing silently or crashing when `C-blast.pbs:51` omits `qstart qend sstart send sskingdoms`, **every** upstream Nextflow process emits standardized column lists defined in `pathogen_disco.schemas.evidence` (e.g., `BLAST_OUTFMT6_COLS` constant exported by `pathogen-disco` or validated before Polars `scan_csv`).
- **Polars LazyFrames** (`pl.scan_csv` / `pl.scan_parquet` -> vectorized `group_by`/`agg`/`join` -> `.collect()`) replace row-wise Pandas `iterrows()` (`v2.1_lineage.py:1502`) and `df.apply(..., axis=1)` (`merge_outputs.py:273,319`), eliminating single-core memory bloat on large contig tables and allowing `process_consensus` to run cleanly in `32 GB` / `4 CPUs` on `normal` instead of `384 GB` `hugemem`.

---

## 5. NCI Gadi Execution Mechanics, Staging, Resumption & Accounting

### 5.1 `$PBS_JOBFS` Local NVMe Staging Strategy

Using Nextflow's `process.scratch = '$PBS_JOBFS'` executes each task inside an ephemeral NVMe directory on the compute node (`/jobfs/<jobid>`), automatically cleaning up when the task exits and shielding Lustre `/scratch` MDS (Metadata Server) from small-file/uncompressed-I/O thrashing.

| Stage / Workload | DB Access Pattern | Temp / Intermediate I/O Pattern | Recommended `$PBS_JOBFS` Policy |
| :--- | :--- | :--- | :--- |
| **QC, Spike-In & Complexity** (`fastp`, `bbduk`/`clumpify`, `PhiX`/`ERCC`) | Small Bowtie2 spike-in index (<100 MB) | High-volume uncompressed FASTQ writes | Run inside `$PBS_JOBFS` (`scratch = '$PBS_JOBFS'`); emit **only `.fastq.gz`** back to Nextflow `work/`. |
| **rRNA Depletion** (`RiboDetector` / `sortmerna`) | Model weights (~100 MB) or SILVA FASTAs (<2 GB) | PyTorch tensor buffers or SortMeRNA KVDB + FASTQs | Stage weights/FASTAs + inputs to `$PBS_JOBFS`; compress output `.fastq.gz` before stage-out; bypass when `--input_type dna`. |
| **Host + MetaCOXI Mapping** (`hostile` / `bowtie2` + `samtools`) | Masked host + MetaCOXI Bowtie2 indexes (~4–8 GB) | Huge SAM->BAM sort spill files | Stage indexes + write BAM/sort temps to `$PBS_JOBFS`; run **`samtools collate` (or `sort -n`) before `samtools fastq`** preserving singletons (`-s`), fixing v1.3.1's coordinate-sort pairing bug; stage out only `.fastq.gz` + coverage stats. |
| **Kraken2 + Bracken Profiling** (`pluspf`, `HPRC`, `SILVA SSU+LSU`) | Large hash index (10–100+ GB) | Massive per-read `.output` files | **Do NOT stage `pluspf` onto `$PBS_JOBFS` for small jobs** unless `jobfs` > DB + 50 GB; read DB from `/g/data` (checking `df -PB1 "$PBS_JOBFS"` before any DB `rsync`), write `.output`/`.krona.input` to `$PBS_JOBFS`, and retain only `.report` + `.html`. |
| **Assembly, Gene Calling & Quantification** (`rnaviralSPAdes`/`metaSPAdes`/`MEGAHIT`, `Pyrodigal`, `TransDecoder`, `MetaEuk`, `Salmon`/`BWA-MEM2`) | `MetaEuk` protein DB (large) | Tens of thousands of graph/index/MMseqs2 files | **Mandatory `$PBS_JOBFS`**: eliminates Lustre metadata storms; select `rnaviralSPAdes`/`metaSPAdes` vs. `MEGAHIT` deterministically pre-assembly via `ntcard` k-mer cardinality and read-count gating (never runtime OOM fallback); canonicalize contig FASTA order `(-len, sha256(seq))` prior to `seqkit split2`; guard `0`-contig assemblies cleanly (`exit 0` + empty sentinel tables). |
| **BLASTn (`core_nt`), `UniVec`/Repeat Screen & RPS-BLAST (`cdd`)** | Very large multi-volume DBs (100s GB) | Moderate query chunks + 14-col TSV output (`-max_hsps 5 -max_target_seqs 250`) | **Scatter-gather** (Section 5.2); stage compact `cdd` / `UniVec` onto `$PBS_JOBFS`; **default `blastn core_nt` to reading directly from `/g/data` Lustre** (`stage_core_nt_to_jobfs = false`, avoiding `60 × 210 GB` concurrent `/g/data` `rsync` storms and `ENOSPC`). When `stage_core_nt_to_jobfs = true` is explicitly enabled for Phase 1 I/O benchmarking, require `ext.jobfs >= 300.GB` and verify `free_jobfs_bytes >= db_size_bytes + 50 GB` headroom. |
| **DIAMOND (`clustered_nr.dmnd`: `blastp` + `blastx -F 15`)** | Large single `.dmnd` binary | Large `--tmpdir` sort/index spill (especially `blastx -F 15 --ultra-sensitive`) | Pre-check `$PBS_JOBFS` capacity (`df`), stage `clustered_nr.dmnd` to `$PBS_JOBFS` + set `--tmpdir "$PBS_JOBFS"`, **paired with scatter-gather** across ORF and low-coding contig chunks. |
| **TaxDump & Host-QC (`consensus`, `qc-host`)** | `TaxDump` (~0.5 GB unpacked; 2.6M+ nodes in memory) | Polars / Python dict TaxID resolution | Stage compact `TaxDump` onto `$PBS_JOBFS` for `process_consensus`; size `qc-host` at **`16.GB` (`process_low`)** if loading full `TaxDump`, or use a compact pre-indexed `MetaCOXI` TaxID slice inside `4.GB` (`process_tiny`). |

**`$PBS_JOBFS` Disk-Full (`ENOSPC`) & Deterministic Retry Guardrails**:
1. Every task staging a DB (`clustered_nr.dmnd`, `cdd`, `univec`, `TaxDump`, `MetaEuk` DB, and `core_nt` *only* when `stage_core_nt_to_jobfs = true`) MUST run a pre-copy free-space assertion (`avail_kb=$(df -Pk "$PBS_JOBFS" | awk 'NR==2{print $4}')`) and fail fast with an explicit diagnostic if `avail_kb < required_kb` (`db_size_bytes + 50 GB` headroom for large DBs), preventing silent partial `rsync` corruption.
2. `conf/base.config` scales `memory` and `ext.jobfs` monotonically with `task.attempt` (`maxRetries = 2`) on PBS exit codes `[137, 140, 143, 265, 271]`, retrying the **same** deterministically selected assembler (`ntcard`/read-count gated before assembly) rather than switching assemblers dynamically on runtime OOM.

### 5.2 Nextflow DAG, Scatter-Gather Chunking & Batch-Level QC Barrier

Legacy `C-blast.pbs`, `D-diamond.pbs`, `F-orf-cdd.pbs`, and `X-check-sex.pbs` suffer from both serial sample loops and broken DAG dependencies (`X` waiting on `B`; `E` omitting `F`, `amrfinder`, and cross-sample QC). In v2.0, the Nextflow DSL2 DAG explicitly enforces **per-sample scatter-gather -> per-sample consensus -> mandatory batch-level `.collect()` synchronization -> final reporting**:

```text
Per-Sample Channels (samplesheet.csv + manifest_sha256)
  |
  +--> [1. QC_HOST] (fastp + PhiX/ERCC + RiboDetector/SortMeRNA[RNA] + MetaCOXI + Hostile/Bowtie2)
  |       |
  |       +--> [1b. QC_SEX_AND_HOST_SUMMARY] (pathogen-disco qc-host: depends ONLY on QC_HOST, never Assembly!)
  |       |
  |       v
  +--> [2. ASSEMBLE_AND_RECOVER] (ntcard/read-count gated rnaviralSPAdes/metaSPAdes vs. MEGAHIT; canonical (-len, sha256) sort; 0-contig guard)
          |
          +--> [2a. QUANT_AND_UNASSEMBLED] (Salmon/BWA-MEM2 remap + samtools collate/fastq + Kraken2/Bracken + targeted BLASTn/DIAMOND)
          |
          +--> [2b. GENE_CALLING] (Pyrodigal/pyrodigal-gv + TransDecoder[RNA]/MetaEuk[DNA] + build-orf-map)
                  |
                  +--> [3. SCATTER_ALIGN] (splitFasta chunks -> BLASTn core_nt 14-col, DIAMOND blastp/blastx -F 15 13-col,
                  |                         CDD rpsblast / PyHMMER, AMRFinderPlus, UniVec/Dfam repeat screen, rDNA tagger)
                  v
          [4. GATHER_CONSENSUS] (groupTuple(size: n_chunks) -> pathogen-disco consensus -> TaxonSummaryCall + ContigDecisionRecord)
                  |
                  v  <--- MANDATORY BATCH SYNCHRONIZATION BARRIER: ch_sample_summaries.collect() ---
          [5. BATCH_QC] (pathogen-disco batch-qc: NTC/decontam ratios, lane index-hopping + ANI, cohort COI/sex swap gates)
                  |
                  v
          [6. FINAL_REPORT] (pathogen-disco report -> per-sample HTML/JSON + cohort summary + provenance.json)
```

1. **Two-level Parallelism**:
   - **Sample-level**: Every sample runs as independent tasks in Nextflow's DAG. Empty/NTC samples (`0` contigs / `0` ORFs) emit headered empty tables with `exit 0` (`COMPLETED_NO_CONTIGS`) so they traverse the `collect()` barrier cleanly without stalling sibling samples.
   - **Contig/ORF Chunk-level (`splitFasta` / `seqkit split2`)**: Prior to `seqkit split2`, assembled contigs MUST be canonically sorted by **`(-len, sha256(seq))`** (and assigned deterministic sequential IDs) so multi-threaded assembler output-order variance cannot shift chunk boundaries. Contigs and predicted ORFs are then deterministically partitioned into size-balanced chunks (with separate tunable chunk targets for fast `blastp` vs heavy `blastx -F 15 --ultra-sensitive` and `blastn -max_target_seqs 250 -max_hsps 5`).
   - **Guardrail against Lustre/Scheduler Flooding**: Do **not** split into 1-contig chunks; target chunk granularity yielding ~15–60 min walltime per task so PBS queue overhead and `$PBS_JOBFS` DB staging are amortized (`executor.queueSize = 60`).
2. **Deterministic Merge Guarantees**:
   - Each chunk task writes a Parquet/TSV fragment tagged with `(sample_id, chunk_index)`.
   - The gather step (`pathogen-disco consensus`) ingests all chunk outputs via Polars, sorts hits deterministically by **`(query_id ASC, bitscore DESC, evalue ASC, pident DESC, aln_len DESC, qstart ASC, qend ASC, sseqid ASC, staxids ASC)`** before applying near-best-hit LCA and ORF-to-contig collapse (matching Track 3 FM-E2's permutation-invariance requirement).
   - **Invariant**: Given identical inputs and DB manifest, consensus output is **byte-for-byte identical** regardless of chunk count (`1` vs `N` chunks).
   - **Completeness check**: Nextflow's `groupTuple(size: ...)` or manifest count check guarantees no silent partial merge if one chunk failed.
3. **Batch-Level Synchronization Barrier (`collect()`)**:
   - `BATCH_QC` joins all per-sample `TaxonSummaryCall`, `QCStatus`, and `SampleContext` outputs with `--batch_manifest` (`flowcell_lane`, `i7_index`, `i5_index`, `is_negative_control`, `input_dna_rna_ng_ul`) to evaluate `decontam`/NTC ratios, ExAmp index-hopping via raw-read bleed ratio (`b_raw`, `batch_lane_max_ratio` + `ANI >= 99.8%`), and cohort swap/sex discordance **before** `FINAL_REPORT` emits any clinical/wildlife call tiers.
   - If a non-NTC sample genuinely fails upstream (hard error after retries), the barrier policy is configurable (`--allow_partial_batch` marks `batch_incomplete = true` in `provenance.json` rather than silently omitting the sample from NTC/lane denominators).

### 5.3 Intermediate File Management & Lifecycle Policies

| Storage Tier | Purpose in v2.0 | Retention & Cleanup Policy |
| :--- | :--- | :--- |
| **`$PBS_JOBFS`** (Node NVMe) | Uncompressed FASTQs, `megahit` graphs, `kallisto` indices, `samtools sort` temp, `diamond --tmpdir`, `kraken2` per-read outputs | Automatically reclaimed by PBS Pro at job exit; zero Lustre inode consumption. |
| **`/scratch/<project>/.../work/`** (Nextflow `workDir`) | Compressed `.fastq.gz` stage boundaries, contigs, ORFs, alignment chunks needed for `-resume` | Retained during active analysis & validation; cleaned via `nextflow clean -f -before <run>` once outputs are verified. Subject to NCI `/scratch` automated purge policy (e.g., ~100 days; [NCI Data Management](https://opus.nci.org.au/)). |
| **`/scratch/.../results/`** (`publishDir`) | Final reports (`*.html`, `*.json`, `*.tsv`, `*.parquet`), `provenance.json`, `host_qc`, final non-host contigs | Copied/linked on workflow success; archived to `/g/data` for long-term clinical/wildlife retention. |

### 5.4 Workflow Resumption & Lustre Pitfalls

- **`cache = 'lenient'` (and Immutable-DB Safety Invariant)**: Required on Gadi Lustre because metadata server load and minor inode/timestamp variations across compute nodes can cause Nextflow's default (`standard`) file-modification-time + inode cache check to falsely invalidate completed tasks. **Critical Caveat**: Because `cache = 'lenient'` ignores mtime and relies only on file path and byte size, mutating a shared `/g/data` database in place (e.g., via a `latest` symlink or overwriting a fixed-size `.dmnd` / `taxdump` file) would cause `-resume` to silently reuse stale upstream outputs against the new DB! Therefore, `cache = 'lenient'` MUST ONLY be used alongside **versioned, immutable DB paths** AND by passing `manifest_sha256` as an explicit `val` input to alignment/consensus processes so any manifest update deterministically invalidates downstream task hashes.
- **`stageInMode = 'symlink'`**: Default inside Nextflow `work/` to avoid copying multi-GB FASTQs across Lustre; when `process.scratch = '$PBS_JOBFS'` is active, Nextflow copies/resolves staged inputs into `$PBS_JOBFS` cleanly at task start.
- **Persistent Session / Head-Node Crash Recovery**:
  - Launch Nextflow inside an NCI Persistent Session (`persistent-sessions start -p <GADI_PROJECT> pd_run` -> `tmux`/`screen`) so SSH drops do not kill the JVM coordinator (`0 SU` overhead on the persistent session host; note persistent sessions terminate during NCI quarterly maintenance windows).
  - Alternatively, for runs guaranteed <10 h, a `copyq` wrapper job (`1 CPU`, `walltime <= 10:00:00`) can host the controller.
  - On interruption, inspect `.nextflow.log`, remove any stale `.nextflow/cache/*/LOCK` only if no controller process is alive, and relaunch with `-resume`.

### 5.5 Lightweight Preflight Checks (`pathogen-disco preflight`)

Executed synchronously in <10 seconds *before* starting Nextflow/PBS jobs (cost: **0 SUs**):
1. **Config & Matrix Validation**: Validates `RunConfig` via Pydantic v2 (`mode` in `{clinical, wildlife}`, `input_type` in `{rna, dna}`, host species present in manifest, `chrX`/`chrY` consistency).
2. **Samplesheet & FASTQ Integrity**: Verifies all sample IDs are unique/sanitized, R1/R2 FASTQ paths exist, are non-empty, and are readable gzip streams.
3. **Database Manifest & Storage Visibility**: Parses `manifest.yaml` (Section 6), checks every required DB file/index volume exists under `<GADI_SHARED_DB_ROOT>` (verifying `gdata/<PROJECT>` is reachable and included in `gadi_storage_projects`), and compares file sizes/mtimes (or optional SHA256).
4. **Offline Container Verification**: Confirms every required `.sif` image exists in `singularity.cacheDir` (preventing compute-node pull failures).
5. **Account & Quota Sanity**: On Gadi, optionally parses `nci_account -P <GADI_PROJECT>` and `quota` to warn/abort if SU balance is below estimated run floor or `$HOME` / `/scratch` inode headroom is critically low.

### 5.6 Post-Run PBS Resource & SU Accounting (`pathogen-disco accounting`)

To prevent silent SU burn like v1.3.1's `hugemem` Stage E:
1. **Per-Task Telemetry (`trace.txt`)**: Nextflow records `native_id` (PBS Job ID), `name`, `status`, `realtime`, `%cpu`, `peak_rss`, `rchar`, `wchar` for every executed (and cached) task.
2. **PBS Job Accounting (`qstat -xf -F json` / epilogue)**: Where PBS job history is still queryable (or captured via Nextflow/PBS epilogue), `pathogen-disco accounting` queries `qstat -xf -F json <native_id>` for `Resource_List` vs `resources_used` (`cput`, `walltime`, `mem`, `vmem`, `jobfs`) and queue billing factors.
3. **Project SU Balance Delta (`nci_account`)**: Captures `nci_account -P <GADI_PROJECT>` before and after workflow execution to report total project SU delta alongside per-stage CPU efficiency (`cput / (ncpus * walltime)`) and RAM efficiency (`peak_rss / requested_mem`), flagging over-allocated processes (e.g., efficiency < 25%) for profile tuning.

---

## 6. Single Immutable Database Manifest System

### 6.1 Design Goals

1. **Zero Duplication / Zero Compute-Node Downloads**: Points directly to externally curated shared databases (e.g., `<GADI_SHARED_DB_ROOT>` on `/g/data`).
2. **Version-Pinned & Immutable**: Each manifest file is immutable and content-addressed (`manifest_sha256`); updating a database produces a new manifest version (e.g., `manifest-2026.05.yaml`) rather than mutating a `latest` symlink (eliminating `C-blast.pbs:37` `--database "${db}/amrfinder/latest"` provenance drift).
3. **Partial / Site-Local Overrides**: Teams can supply a validated overlay file (`--db_override custom_hosts.yaml`) for a newly sequenced wildlife host genome without copying `core_nt` or `clustered_nr`.
4. **End-to-End Provenance**: The resolved manifest JSON and its SHA256 digest are embedded in every run's `provenance.json` and summary reports.

### 6.2 Canonical Manifest Schema (Pydantic v2 Validated)

```yaml
# Example: <GADI_SHARED_DB_ROOT>/manifests/manifest-v2026.05.yaml
schema_version: "2.0"
manifest_id: "gadi-siftdx-2026.05"
created_utc: "2026-05-01T00:00:00Z"
immutable: true
site_root: "<GADI_SHARED_DB_ROOT>" # Placeholder resolved via profile/env
required_gadi_storage:
  - "gdata/<GADI_DB_PROJECT>"

taxonomy:
  ncbi_taxdump:
    path: "${site_root}/taxdump/2026-04-15"
    required_files: ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"]
    release_date: "2026-04-15"
    sha256_manifest: "${site_root}/taxdump/2026-04-15/SHA256SUMS"
    stage_to_jobfs_policy: "always"  # Compact (~0.5 GB unpacked); stage onto $PBS_JOBFS for consensus
  ictv_vmr:
    path: "${site_root}/ictv/VMR_MSL39_v4.tsv"
    version: "MSL39v4"
    sha256: "<SHA256_HEX>"

databases:
  blast_core_nt:
    db_prefix: "${site_root}/blast/core_nt_2026-04/core_nt"
    version: "2026-04-10"
    alias_file: "core_nt.nal"
    approx_size_gb: 210             # Illustrative site-configurable size; measure actual GB on site
    stage_to_jobfs_policy: "direct_gdata"  # Default: read directly from /g/data Lustre (stage_core_nt_to_jobfs = false); Phase 1 benchmark toggle requires ext.jobfs >= 300.GB (db_size_bytes + 50 GB)
  diamond_nr:
    path: "${site_root}/diamond/clustered_nr_2026-04/clustered_nr.dmnd"
    version: "2026-04-10"
    sha256: "<SHA256_HEX>"
    approx_size_gb: 115             # Illustrative site-configurable size; measure actual GB on site
    stage_to_jobfs_policy: "always"
  cdd_rpsblast:
    db_prefix: "${site_root}/blast/cdd_2026-03/Cdd"
    version: "3.21"
    approx_size_gb: 12              # Illustrative site-configurable size; measure actual GB on site
    stage_to_jobfs_policy: "always"
  amrfinder:
    path: "${site_root}/amrfinder/2026-03-01" # Never 'latest' symlink
    version: "2026-03-01.1"
  ribodetector_weights:
    path: "${site_root}/ribodetector/models_v0.3.1"
    version: "0.3.1"
    sha256: "<SHA256_HEX>"
  sortmerna_rrna:
    refs:
      - "${site_root}/sortmerna/rfam-5.8s-database-id98.fasta"
      - "${site_root}/sortmerna/rfam-5s-database-id98.fasta"
      - "${site_root}/sortmerna/silva-arc-16s-id95.fasta"
      - "${site_root}/sortmerna/silva-arc-23s-id98.fasta"
      - "${site_root}/sortmerna/silva-bac-16s-id90.fasta"
      - "${site_root}/sortmerna/silva-bac-23s-id98.fasta"
      - "${site_root}/sortmerna/silva-euk-18s-id95.fasta"
      - "${site_root}/sortmerna/silva-euk-28s-id98.fasta"
    version: "4.3.6-silva138"
  kraken2_silva_ssu_lsu:
    path: "${site_root}/kraken2/SILVA_138.2_SSU_LSU_NR99" # Fixes 16S-only blind spot on 18S/28S
    version: "SILVA-138.2"
  kraken2_pluspfp:
    path: "${site_root}/kraken2/pluspfp_2026-04" # Includes protozoa/fungi + Bracken kmer_distrib
    bracken_kmer_distrib: "${site_root}/kraken2/pluspfp_2026-04/database150mers.kmer_distrib"
    version: "2026-04"
  kraken2_hprc:
    path: "${site_root}/kraken2/HPRC_masked_2025" # Conserved-domain masked for clinical mode
    version: "HPRC-2025-masked"
  pfam_viral_hmms:
    pfam_hmm: "${site_root}/hmms/Pfam-A_37.0.hmm"
    viral_hallmark_hmm: "${site_root}/hmms/viral_hallmark_v1.hmm" # RdRp, capsid, helicase, integrase
    version: "2026-04"
  univec_vectors:
    fasta_prefix: "${site_root}/blast/univec/UniVec_Core_plus_vectors"
    version: "2026-04"
    stage_to_jobfs_policy: "always"
  phix_ercc_spikeins:
    bowtie2_prefix: "${site_root}/bowtie2/spikeins/phix174_ercc92" # NC_001422.1 + ERCC92
    version: "v1.0"
  contaminant_and_repeat_screens:
    fcs_blocklist_tsv: "${site_root}/qc_screens/fcs_contaminated_accessions_v1.tsv"
    dfam_host_repeats_fasta: "${site_root}/qc_screens/dfam_vertebrate_repeats.fa"
    host_class_proteins_dmnd: "${site_root}/qc_screens/vertebrate_metazoan_proteins.dmnd" # Wildlife FM-B1 guard
    clinical_commensals_tsv: "${site_root}/qc_screens/clinical_commensal_priority_panel.tsv"
    version: "2026-04"
  metacoxi:
    bowtie2_prefix: "${site_root}/bowtie2/metacoxi/MetaCOXI"
    taxonomy_tsv: "${site_root}/bowtie2/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv"
    version: "v1.0"

hosts:
  Homo_sapiens:
    host_taxid: 9606
    assembly: "T2T-CHM13v2.0+IPD-IMGT-HLA-v3.55+MT"
    accession: "GCF_009914755.1"
    fcs_screened: true
    hostile_masked_bowtie2_prefix: "${site_root}/bowtie2/hosts_masked/Homo_sapiens/Homo_sapiens_masked"
    expected_host_class: "Mammalia"
    sex_system: "XY"
    chrX: "NC_060947.1"
    chrY: "NC_060948.1"
    chrX_nonpar_len_bp: 151000000     # Placeholder; compute exact unmasked non-PAR length from BED/FASTA
    chrY_nonpar_len_bp: 59000000      # Placeholder; compute exact unmasked non-PAR length from BED/FASTA
    autosome_panel_bed: "${site_root}/bowtie2/hosts_masked/Homo_sapiens/autosomes.bed"
    mito: "NC_012920.1"
    sex_check_supported: true
  Anser_anser:
    host_taxid: 8843
    assembly: "bAnsAns1.hap1.1"
    accession: "GCA_964211835.1"
    fcs_screened: false               # Draft GCA_* assembly — must pass NCBI FCS-GX screen before Hostile read subtraction
    hostile_masked_bowtie2_prefix: "${site_root}/bowtie2/hosts_masked/Anser_anser/Anser_anser_masked"
    expected_host_class: "Aves"
    sex_system: "ZW"                  # Heterogametic female (ZW) vs homogametic male (ZZ)
    chrX: "<CHR_Z_ACCESSION>"         # Site-verified Z accession (homogametic sex chromosome)
    chrY: "<CHR_W_ACCESSION>"         # Site-verified W accession (heterogametic sex chromosome)
    chrX_nonpar_len_bp: "<NONPAR_Z_LEN_BP>"  # Site-verified unmasked non-PAR Z length (bp)
    chrY_nonpar_len_bp: "<NONPAR_W_LEN_BP>"  # Site-verified unmasked non-PAR W length (bp)
    autosome_panel_bed: "${site_root}/bowtie2/hosts_masked/Anser_anser/autosomes.bed"
    mito: "<MITO_ACCESSION>"          # Site-verified mitochondrial accession
    sex_check_supported: true
  Pteropus_alecto:
    host_taxid: 9407
    assembly: "ASM32557v1"
    accession: "GCF_000325575.1"
    fcs_screened: true                # RefSeq GCF_000325575.1; verify FCS-GX screening status on site
    hostile_masked_bowtie2_prefix: "${site_root}/bowtie2/hosts_masked/Pteropus_alecto/Pteropus_alecto_masked"
    expected_host_class: "Mammalia"
    sex_system: null
    chrX: null
    chrY: null
    chrX_nonpar_len_bp: null
    chrY_nonpar_len_bp: null
    autosome_panel_bed: "${site_root}/bowtie2/hosts_masked/Pteropus_alecto/autosomes.bed"
    mito: null
    sex_check_supported: false # Explicit flag prevents silent 0/1 Male bug in X-check-sex.pbs:65-73!
```

### 6.3 Resolution, Partial Overrides & Provenance Embedding

1. **Resolution Order**:
   - Load base immutable manifest (`--db_manifest`).
   - If `--db_override <overlay.yaml>` is provided, merge strictly at key granularity (`hosts.<new_species>` or `databases.<key>`) and require `override_reason` metadata.
   - Expand `${site_root}` from profile/environment and validate all paths & required files via Pydantic v2 in `pathogen-disco preflight`.
2. **Site-Local Testing / Subset Support**:
   - Local Mac/Linux developers pass `--db_manifest tests/fixtures/mini_manifest.yaml` pointing to tiny synthetic/subsampled DBs, testing the exact same code paths without downloading production `core_nt` or `clustered_nr`.
3. **Provenance Artifact (`provenance.json`)**:
   - Preflight writes a frozen `resolved_manifest.json` + `manifest_sha256` + `container_digests` + `git_commit` + `mode`/`input_type` into `${outdir}/provenance/provenance.json`, which `pathogen-disco report` embeds into every per-sample and batch output.

---

## 7. Summary of Architectural Assumptions & Phase 1 Validation Plan

| Item | Classification | Phase 1 Verification / Validation Action |
| :--- | :--- | :--- |
| Legacy `Base_scripts/` line citations & defects | **Verified Codebase Fact** | Complete (Section 1). |
| Gadi `$HOME` 10 GB limit, no internet on compute nodes, `-l storage=` requirement, Persistent Sessions / `copyq` | **Verified External Constraint** | Confirm local project quotas via `quota` and `nci_account` on target Gadi account. |
| Exact Gadi queue names (`normal`/`normalbw`/`hugemem`), walltime caps, SU rates, and Nextflow `pbspro` directive emission (`select=` vs `-l ncpus=`) | **Site-Configurable / Requires Live Check** | Run a 1-sample `express` smoke test using `module load <NEXTFLOW_MODULE>` on Gadi to verify `qsub` header translation. |
| Optimal contig/ORF chunk sizes (`M` bp / `K` seqs) and `core_nt` `$PBS_JOBFS` staging break-even point | **Engineering Hypothesis (Needs Empirical Benchmark)** | Benchmark 1×48h unchunked vs N-chunk scatter-gather on Gadi in Phase 1 using `trace.txt` + `qstat -xf` SU metrics. |
| Polars LazyFrame memory footprint on full-scale `blastn` + `diamond` + `TaxDump` | **Engineering Hypothesis (Needs Empirical Benchmark)** | Benchmark `pathogen-disco consensus` on synthetic + pilot real outputs during Phase 1. |

---

## Cross-Track Critique, Tool-Stack Reconciliation & Retained Disagreements

A cross-audit of `01_legacy_code_forensics.md` (Track 1), `02_scientific_review_and_decision_engine_spec.md` (Track 2), `03_red_team_failure_modes.md` (Track 3), and `04_gadi_hpc_architecture_rfc.md` (Track 4) surfaced five categories of cross-track findings and **seven genuine technical/scientific disagreements** deliberately retained for human sign-off rather than forced into artificial consensus.

### A. Track 4 Self-Corrections & Reconciliations Applied
1. **Legacy Citation Corrections (vs. Track 1 & `Base_scripts/`)**: Initial Track 4 tables erroneously stated `E-summary.pbs` requested `jobfs=500GB` on line 9 and covered lines `2–11`; direct inspection of `Base_scripts/pathogen-disco.v1.3.1-E-summary.pbs:2-10` confirmed `#PBS -l jobfs` is **omitted** (line 9 is `#PBS -l wd`), `module purge` starts at line 15 (`E:15-17`, with line 14 as `## Prepare environment`), and `merge_outputs.py` `pick_best()` spans lines `142-193`. Section 1 was also updated to capture Track 1/2/3's `samtools sort` + `samtools fastq -n -f 13` pairing/singleton hazard (`A-filter.pbs:260-270`, `B-assemble.pbs:112-122`) and `kallisto index` / `bowtie2-build` `0`-contig batch aborts (`B-assemble.pbs:88,103`).
2. **Tool-Stack, Container & Manifest Synchronization (vs. Track 2 & Track 3)**: Track 4's original 3-container split and `db_manifest.yaml` omitted `Hostile`, `RiboDetector` (PyTorch/ONNX), `rnaviralSPAdes`/`metaSPAdes`, `Salmon`/`BWA-MEM2`, `Bracken`/`vsearch`, `Pyrodigal`/`pyrodigal-gv`, `TransDecoder` (Perl), `MetaEuk`, `PyHMMER`, `hmmer` (for `AMRFinderPlus`), `Infernal`/`Barrnap`, `UniVec`, `PhiX174`/`ERCC92`, `SILVA SSU+LSU`, `Pfam`/viral HMMs, FCS/Dfam contaminant screens, and `ZW`/`nonPAR` host-sex metadata. Sections 3.3, 4.1, and 6.2 now incorporate the full reconciled stack.
3. **Batch-Level QC Synchronization Barrier & Schema Alignment (vs. Track 2 & Track 3)**: Added an explicit Nextflow DSL2 DAG (Section 5.2) enforcing `per-sample scatter-gather -> pathogen-disco consensus -> .collect() barrier -> pathogen-disco batch-qc -> pathogen-disco report`, aligned `pathogen_disco.schemas.reports` with Track 2's canonical Pydantic v2 models (`SampleContext`, `QCStatus`, `CompetingTaxon`, `ContigDecisionRecord`, `TaxonSummaryCall`), extended deterministic sort tie-breakers in Section 5.2 to match Track 3 FM-E2, and added the `cache = 'lenient'` immutable-manifest invariant in Section 5.4.

### B. Critique of Track 1 (`01_legacy_code_forensics.md`)
- **Strengths**: Track 1's line-level forensic audit of `Base_scripts/` is exhaustive and directly caught the `E-summary.pbs` `jobfs` discrepancy in Track 4's draft.
- **Architectural Resolution of Track 1 Open Question #4**: Track 1 (`01_` §5 Open Question #4) asks whether legacy `samtools 1.6` coordinate `sort` followed by `samtools fastq -n -f 13 -F 256` corrupts R1/R2 pairing on Gadi BAMs. Regardless of legacy edge behavior, Track 4 resolves this cleanly for v2.0 by upgrading to `samtools >= 1.19` and mandating `samtools collate` (or `samtools sort -n`) before `samtools fastq`, while capturing singletons (`-s`) for unassembled read rescue.

### C. Critique of Track 2 (`02_scientific_review_and_decision_engine_spec.md`)
1. **Unquantified Gadi SU & RAM Envelope of Track 2's Heavier Stack**: Track 2 proposes replacing `MEGAHIT` + `Prodigal` + `SortMeRNA` with **`rnaviralSPAdes` / `metaSPAdes` + `TransDecoder` + `MetaEuk` + `RiboDetector` + `BLASTn (-max_target_seqs 250 -max_hsps 5)` + `DIAMOND blastx -F 15 --ultra-sensitive`**. On NCI Gadi:
   - `metaSPAdes` and `rnaviralSPAdes` can spike well past `<MAX_MEM_PER_NODE>` (`<QUEUE_STANDARD>`) on deep wildlife/fecal pools, forcing `<QUEUE_HIGHMEM>` allocation and higher SU burn; Nextflow must gate `rnaviralSPAdes`/`metaSPAdes` vs. `MEGAHIT` deterministically pre-assembly via `ntcard`/read-count thresholds (never runtime OOM fallback) and scale memory across retries for the selected assembler.
   - `MetaEuk` embeds `MMseqs2` against large eukaryotic protein databases, requiring substantial RAM and `$PBS_JOBFS` scratch that Track 2 does not size.
   - Raising `BLASTn` to `-max_target_seqs 250 -max_hsps 5` and adding `DIAMOND blastx -F 15 --ultra-sensitive` increases per-chunk runtime and tabular TSV volume (~5×–25×), requiring smaller scatter chunks and careful `$PBS_JOBFS` sizing.
2. **Omission of Workflow Barrier Spec**: Track 2 §2.6 specifies batch-level `decontam`/NTC and lane index-hopping checks without modeling the workflow synchronization barrier (`collect()`), which Track 4 now specifies in Section 5.2.
3. **Hostile vs. Splice-Aware RNA Mapping**: Track 2 §1.3.2 specifies `Hostile` (`Bowtie2`), whereas Track 3 FM-B3 demonstrates that `--end-to-end` Bowtie2 leaks 5–20% spliced host RNA across exon-exon junctions unless paired with splice-aware mapping (`HISAT2`/`STAR`) or aligned-fraction CIGAR/NM filtering.

### D. Critique of Track 3 (`03_red_team_failure_modes.md`)
1. **Minor Fixture Naming/Column Inconsistency**: In Track 3 FM-E3 (`03_` line 874), the fixture filename is written `orf_diamond_14col.tsv` while its inline data row contains **13 columns** (`qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids`), matching Track 2 (`02_` §1.5) and `v2.1_lineage.py:304-319` (`13` columns for DIAMOND vs. `14` columns with `sskingdoms` for BLASTn). `pathogen-disco-core` (`schemas/evidence.py`) enforces **14 columns for BLASTn** and **13 columns for DIAMOND** (treating the FM-E3 filename as a minor label typo).
2. **Schema & Call-Tier Divergence from Track 2**: Track 3 fixtures assert `row["call_tier"]` values (`CONFIRMED_PATHOGEN`, `PROBABLE_UNASSEMBLED`, `QUARANTINED_INDEX_HOP`, `QUARANTINED_KITOME_NTC`, `SUSPECTED_EVE`, `QUARANTINED_VECTOR_ARTIFACT`) and `row["final_confidence"] == "low"` / `"high"`, whereas Track 2 §2.1 defines `ConfidenceTier` (`HIGH_CONFIDENCE`, `MODERATE_CONFIDENCE`, `LOW_CONFIDENCE_CANDIDATE`, `FLAGGED_ARTIFACT_OR_BACKGROUND`) plus `contamination_status` (`CLEAN`, `LIKELY_KITOME`, `INDEX_HOP_SUSPECT`, `EVE_ARTIFACT`). `pathogen-disco-core` must reconcile these two vocabularies before Phase 1 coding (retained below).
3. **Unaccounted HPC Overhead in Guardrails**: Track 3 FM-D2 suggests `KrakenUniq` distinct-minimizer tracking (very high RAM footprint on Gadi compared to `Kraken2`), and FM-B3 suggests `HISAT2`/`STAR` for RNA host depletion (large per-host index build and memory overhead across 11+ hosts).

### E. Retained Genuine Disagreements & Uncertainties for Human Review

| # | Contested Design Point | Track Positions & Evidence | Trade-off & Decision Required Before Phase 1 |
|---|---|---|---|
| **1** | **`RiboDetector` (PyTorch/ONNX) vs. `SortMeRNA v4.3` (Expanded SILVA)** | **Track 2** (§1.4.1): `RiboDetector` primary (~15× faster CPU, <90% identity wildlife generalization). **Track 3** (FM-A1/D4) & **Track 4** (initial): `SortMeRNA` Biocontainer + expanded SILVA SSU+LSU. | `RiboDetector` adds multi-GB PyTorch/ONNX container weight (`pathogen-disco-rrna`) and offline model weight staging; `SortMeRNA` is lighter to package but slower and weaker on divergent wildlife rRNA. |
| **2** | **`rnaviralSPAdes`/`metaSPAdes` + `MetaEuk` + `TransDecoder` vs. `MEGAHIT` + `Pyrodigal` + `DIAMOND -F 15`** | **Track 2** (§1.4.3, §1.5): SPAdes variants + `TransDecoder`/`MetaEuk` for viral quasispecies and eukaryotic introns. **Track 3 / Legacy**: `MEGAHIT` + `DIAMOND blastx -F 15` to rescue frameshifts/introns without heavy DBs. | Major NCI Gadi SU/RAM multiplier (`hugemem` vs `normal`). Decide whether `MetaEuk` and `SPAdes` are defaults or opt-in/post-MEGAHIT escalations pending Phase 1 SU benchmarks. |
| **3** | **RNA Host Depletion: `Hostile` (`Bowtie2`) vs. `HISAT2`/`STAR` vs. CIGAR/NM Local Filter** | **Track 2** (§1.3.2): `Hostile` (`Bowtie2`, ~3–4 GB RAM). **Track 3** (FM-B3): `HISAT2`/`STAR` splice-aware RNA alignment or `--very-sensitive-local` with `aligned_len >= 0.65 * read_len`. | `STAR` requires ~30–60 GB RAM and curated GTFs per wildlife host; `Hostile` + CIGAR/NM filter keeps RAM <8 GB and works on unannotated `GCA_*` assemblies. |
| **4** | **Unassembled Read Dispersion: `Kraken2 + Bracken` vs. `KrakenUniq`** | **Track 2** (§1.4.5): `Kraken2` (`--confidence 0.15/0.10`) + `Bracken` + targeted `BLASTn`/`DIAMOND`. **Track 3** (FM-D2): `KrakenUniq` distinct minimizers to reject PCR-clonal stacks. | `KrakenUniq` increases DB RAM footprint on Gadi; alternatively, dispersion can be computed directly from coordinate spread of the targeted `BLASTn`/`Bowtie2` verification alignments on dereplicated (`vsearch`) candidate reads. |
| **5** | **Nucleotide Reference Scope: `core_nt` Only vs. Full `nt` / Eukaryotic RefSeq Supplement** | **Track 2** (§1.5): `core_nt` primary with optional full `nt` or fungal/parasite RefSeq supplement. **Track 4** (§5.1, §6.2): `core_nt` (~210 GB illustrative) fits `$PBS_JOBFS`; full `nt` forces `/g/data` Lustre reads. | Confirm whether `core_nt` misses key wildlife parasites/fungi in Phase 1; if full `nt` is required, disable `$PBS_JOBFS` DB staging for `blastn`. |
| **6** | **Functional Domain Engine: `rpsblast` (CDD) vs. `PyHMMER` (Pfam + Viral Hallmark HMMs)** | **Track 2** (§1.5): `rpsblast` (`-comp_based_stats 1`) AND/OR `PyHMMER`. **Track 3** (FM-A2): fixtures assert CDD (`pfam00012`). **Track 4**: initially provisioned only `cdd_rpsblast`. | Running both duplicates compute; `PyHMMER` is faster and natively parallel in Python (`pathogen-disco-core`), whereas `rpsblast` CDD already exists on Gadi (`/g/data/on47/backup-db/blast`). |
| **7** | **Unified Decision Schema: Track 2 `ConfidenceTier` vs. Track 3 `call_tier`** | **Track 2** (§2.1): 4-value `ConfidenceTier` + `contamination_status` + `ContigDecisionRecord` / `TaxonSummaryCall`. **Track 3** (§2–3): 12+ granular `call_tier` enum strings (`CONFIRMED_PATHOGEN`, `QUARANTINED_*`, `SUSPECTED_EVE`). | Human sign-off needed on canonical Pydantic v2 enum contract: keep Track 2's orthogonal `(confidence_tier, quarantine_status, clinical_action_tier)` fields and expose a deterministic `call_tier` property/view for Track 3 `pytest` fixtures. |

---

## References (External Official & Institutional Documentation)

1. **NCI Gadi PBS & Storage / Queues / Accounting (Institutional & NCI Docs)**:
   - UNSW Research Technology Services — *NCI Gadi Quick Reference (storage flags, `$HOME` 10 GB quota, `nci_account`, `nqstat`/`uqstat`)*: https://docs.unsw.edu.au/services/katana-and-nci-gadi/nci-gadi/
   - NCI User Documentation — *Queue Limits & Queue Structure (`normal`, `normalbw`, `express`, `copyq`, `hugemem`)*: https://opus.nci.org.au/display/Help/Queue+Limits and https://opus.nci.org.au/display/Help/Queue+Structure
   - ACCESS-Hive — *NCI Gadi Persistent Sessions*: https://access-hive.org.au/getting_started/nci_gadi/persistent_sessions/
2. **Nextflow on PBS Pro & NCI Gadi**:
   - Nextflow Official Documentation — *PBS Pro Executor (`executor = 'pbspro'`), Process Directives (`scratch`, `cache`, `stageInMode`, `clusterOptions`), Singularity, Tracing*: https://www.nextflow.io/docs/latest/executor.html#pbs-pro, https://www.nextflow.io/docs/latest/process.html, https://www.nextflow.io/docs/latest/container.html#singularity, https://www.nextflow.io/docs/latest/metrics.html#trace-file
   - nf-core Institutional Profiles — *NCI Gadi Documentation & Config*: https://nf-co.re/configs/nci_gadi and https://github.com/nf-core/configs/blob/master/conf/nci_gadi.config
3. **Snakemake Cluster Execution (Alternative Evaluated)**:
   - Snakemake Executor Plugin Catalog — *`cluster-generic`*: https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/cluster-generic.html
   - Snakemake Official Documentation — *Distribution / Cluster Execution, Singularity/Apptainer, Shadow Directories (`--shadow-prefix`), `--latency-wait`*: https://snakemake.readthedocs.io/en/stable/executing/cluster.html and https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html#shadow-rules
4. **Python Packaging & Data Stack**:
   - `uv` (Astral) Official Documentation — *Projects, `pyproject.toml`, `uv sync --frozen`*: https://docs.astral.sh/uv/
   - Polars Official Documentation — *Lazy API & Streaming*: https://docs.pola.rs/user-guide/lazy/
   - Pydantic v2 Official Documentation — *Models & Validation*: https://docs.pydantic.dev/latest/
