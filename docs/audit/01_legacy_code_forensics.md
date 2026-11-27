# Track 1 Audit: Legacy Code Forensics & Behavioral Diff (`pathogen-disco` v1.3.1)

**Audit Scope:** Strictly read-only forensic inspection of `/Users/johnsebastiane/Projects/Pathogen-Disco` (`Base_scripts/` and `Example_data/`).  
**Evidence Standard:** Every claim about existing repository code cites exact relative file paths, function names (when inside a function), and 1-based line numbers directly verified by reading the files. Verified code facts are explicitly separated from inferred intent, assumptions, and open questions requiring empirical validation.

---

## 1. Repository Inventory & Metadata

Inspection of `/Users/johnsebastiane/Projects/Pathogen-Disco` found **17 non-hidden files** (5,828 total lines), 1 empty directory (`Example_data/`), and 2 macOS Finder metadata files (`.DS_Store`, `Base_scripts/.DS_Store`). There is no `.git` directory, no `README.md`, no test suite, and no dependency lockfile (`environment.yml`/`pyproject.toml`).

| # | Relative Path | Lines | Language / Runtime | Execution Status in v1.3.1 | Purpose |
|---:|---|---:|---|---|---|
| 1 | `Base_scripts/submit_pathogen-disco.v1.3.1.sh` | 42 | Bash + PBS Pro (`qsub`) | **Active entrypoint** | Submits Stages `A`, `B`, `C`, `D`, `F`, `E`, `X` with `afterok` dependencies |
| 2 | `Base_scripts/config_pathogen-disco.v1.3.1.sh` | 61 | Bash | **Active config** | Defines paths (`prj`, `db`, `db2`), `host`, `chrX`/`chrY`, resources (`m`, `t`), `r`, and commented tool versions |
| 3 | `Base_scripts/pathogen-disco.v1.3.1-A-filter.pbs` | 295 | Bash / PBS Pro | **Active Stage A** | QC (`fastp`), complexity (`prinseq++`), rRNA split (`sortmerna`), `kraken2`+Krona, `metacoxi`, host `bowtie2` + `HPRC_db` depletion |
| 4 | `Base_scripts/pathogen-disco.v1.3.1-B-assemble.pbs` | 162 | Bash / PBS Pro | **Active Stage B** | `megahit` assembly, `prodigal`+`seqtk` ORFs, `kallisto` TPM, `bowtie2` remapping + `pileup.sh`, unassembled `kraken2`+Krona |
| 5 | `Base_scripts/pathogen-disco.v1.3.1-C-blast.pbs` | 52 | Bash / PBS Pro | **Active Stage C** | `amrfinder --plus` (**orphaned**) and `blastn` vs `core_nt` |
| 6 | `Base_scripts/pathogen-disco.v1.3.1-D-diamond.pbs` | 53 | Bash / PBS Pro | **Active Stage D** | Stages `clustered_nr.dmnd` to `$PBS_JOBFS`; `diamond blastp` on ORFs |
| 7 | `Base_scripts/pathogen-disco.v1.3.1-E-summary.pbs` | 182 | Bash / PBS Pro | **Active Stage E** | Parses contig stats, `kallisto`, `pileup`, single-best BLAST/DIAMOND hits, `taxonkit reformat2`, `merge_outputs.py`, `parse_mNGS.top10.awk` |
| 8 | `Base_scripts/pathogen-disco.v1.3.1-F-orf-cdd.pbs` | 43 | Bash / PBS Pro | **Orphaned Stage F** | `rpsblast` of AA ORFs against `cdd` (output never consumed downstream) |
| 9 | `Base_scripts/pathogen-disco.v1.3.1-X-check-sex.pbs` | 83 | Bash / PBS Pro | **Active Stage X** | Computes `chrX`/`chrY` read ratio from Stage A `host-mapping-report.log` |
| 10 | `Base_scripts/helper_scripts/merge_outputs.py` | 328 | Python 3 (`pandas`) | **Active (via `${db}/scripts/`)** | Left-joins stats, coverage, TPM, single-best NT/NR hits & lineages; picks single best hit |
| 11 | `Base_scripts/helper_scripts/parse_mNGS.top10.awk` | 195 | AWK (`gawk`/POSIX + `sort`) | **Active (via `${db}/scripts/`)** | Generates text report of global metrics, kingdom TPM, Top-10 contigs/kingdom, NR-only dark matter |
| 12 | `Base_scripts/helper_scripts/metacoxi.sum.sh` | 33 | Bash + AWK | **Active (via `${db}/scripts/`)** | Sums `Avg_fold` by species from `metacoxi_species.abundance.txt` |
| 13 | `Base_scripts/helper_scripts/metacoxi.plot.py` | 33 | Python 3 (`pandas`, `matplotlib`) | **Active (via `${db}/scripts/`)** | Renders headerless `metacoxi-summary.tsv` as a pie chart PDF |
| 14 | `Base_scripts/helper_scripts/title.metacoxi.txt` | 1 | TSV header (36 cols) | **Active (via `${db}/scripts/`)** | Header row prepended to joined `MetaCOXI` coverage + metadata table |
| 15 | `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus.py` | 1,196 | Python 3 (`numpy`, `pandas`) | **Unwired prototype (`v1`)** | Weighted near-best-hit consensus + non-lineage-aware ORF collapse + string-split NT/NR reconciliation |
| 16 | `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus_v2_lineage.py` | 1,462 | Python 3 (`numpy`, `pandas`) | **Unwired prototype (`v2`)** | Adds 7-rank lineage propagation, lineage-aware ORF collapse, LCA/viral-context reconciliation (introduces broad-ancestor collapse regression) |
| 17 | `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus_v2.1_lineage.py` | 1,607 | Python 3 (`numpy`, `pandas`) | **Unwired prototype (`v2.1`)** | Patches `v2` reconciliation (`reconcile_one`) to retain strong/moderate NT calls against broad compatible DIAMOND ancestors |
| — | `Example_data/` | — | Directory | **Empty** | Placeholder directory (`0` files) |

---

## 2. End-to-End Execution Map

### 2.1 PBS Submission DAG vs True Data Dependencies

`Base_scripts/submit_pathogen-disco.v1.3.1.sh` submits 7 PBS jobs using `qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH"` and `-W depend=afterok:...` (L7–38). Every stage loops serially over `${prj}/IDs.list` inside a single job rather than using PBS job arrays.

```
Verified PBS Scheduler DAG (submit_pathogen-disco.v1.3.1.sh L13-38)
==================================================================

  [Stage A: filter] (L13)
          |
          | afterok:$JOB_A
          v
  [Stage B: assemble] (L17)
     |       |        |        \
     |       |        |         \ afterok:$JOB_B
     v       v        v          v
  [Stage C] [Stage D] [Stage F]  [Stage X]
  (blast)   (diamond) (orf-cdd)  (check-sex)
  (L21)     (L25)     (L29)      (L37)
     \       /         |          |
      v     v          |          |
   afterok:$JOB_C:$JOB_D          |
        |              |          |
        v              v          v
  [Stage E: summary]  (ORPHANED) (Reads Stage A log ONLY;
  (L33)               (no edge)   does NOT use Stage B!)

Unwired / Never Scheduled:
  - pathogen_disco_taxonomy_consensus.py
  - pathogen_disco_taxonomy_consensus_v2_lineage.py
  - pathogen_disco_taxonomy_consensus_v2.1_lineage.py
  - Stage C amrfinder output (${i}_nonhost.contigs.amrfinder.output)
```

**Verified scheduler anomalies:**
1. **Unnecessary barrier on Stage X:** `submit_pathogen-disco.v1.3.1.sh` L37 sets `JOB_X` to `depend=afterok:$JOB_B`, even though `pathogen-disco.v1.3.1-X-check-sex.pbs` L51 only reads `${prj}/reports/${i}.host-mapping-report.log` produced in Stage `A` (`pathogen-disco.v1.3.1-A-filter.pbs` L264). If Stage `B` fails, Stage `X` is blocked despite its sole input already existing.
2. **Orphaned Stage F (`orf-cdd`):** `submit_pathogen-disco.v1.3.1.sh` L29 submits `JOB_F` after `JOB_B`, and `JOB_E` (L33) only depends on `$JOB_C:$JOB_D`. Neither `E-summary.pbs` nor any helper script reads `${prj}/annotate/${i}_nonhost.contigs.orfs_aa.rpsblast.cdd.output` (`F-orf-cdd.pbs` L41).
3. **Orphaned `amrfinder` output in Stage C:** `C-blast.pbs` L34–38 writes `${prj}/annotate/${i}_nonhost.contigs.amrfinder.output`, which is never read by `E-summary.pbs` or any helper script.
4. **Unwired consensus prototypes:** None of the three `pathogen_disco_taxonomy_consensus*.py` scripts are referenced in `submit_pathogen-disco.v1.3.1.sh` or any `.pbs` file.

---

### 2.2 Stage-by-Stage Data Flow, Exact CLI Flags, and Schemas

#### Configuration & Submission (`submit_pathogen-disco.v1.3.1.sh`, `config_pathogen-disco.v1.3.1.sh`)
* **Submission contract:** `submit_pathogen-disco.v1.3.1.sh` L7 sets `DISCO_CONFIG_PATH="$(pwd)/config_pathogen-disco.v1.3.1.sh"` and passes relative `.pbs` filenames (L13, L17, L21, L25, L29, L33, L37), implicitly requiring `qsub` invocation from `Base_scripts/`.
* **Environment leakage:** `qsub -V` (L13–37) exports the caller's full shell environment into all PBS jobs.
* **Config variables (`config_pathogen-disco.v1.3.1.sh`):**
  * `prj=/scratch/on47/je1362/tmp/bats/bat_urine_air01/batch04` (L31)
  * `db=/g/data/xb25/SiftDx` (L34), `db2=/g/data/on47/backup-db` (L35)
  * `host="Homo_sapiens"` active (L42); 10 commented hosts (L38–48: `Anser_anser`, `Eolophus_roseicapilla`, `Equus_caballus`, `Felis_catus`, `Nymphicus_hollandicus`, `Psittacula_echo`, `Pteropus_alecto`, `Rousettus_aegyptiacus`, `Sus_scrofa`, `Trichoglossus_moluccanus`)
  * `chrX="NC_060947.1"`, `chrY="NC_060948.1"` active (L53–54); commented pig accessions `NC_010461.5`, `NC_010462.3` (L51–52)
  * `m=384`, `t=24` (L57–58)
  * `r=150` (L61) — **dead variable** (verified unused across all files).
* **Tool versions (`config_pathogen-disco.v1.3.1.sh` L6–28):** Documented solely as comments (`python=3.11.9`, `fastp=0.23.4`, `samtools=1.6`, `bowtie2=2.5.4`, `kraken2=2.1.3`, `krona=2.8.1`, `megahit=1.2.9`, `blast=2.17.0`, `diamond=2.1.13`, `sortmerna=4.3.6`, `prinseq-plus-plus=1.2.4`, `bbmap=39.01`, `seqtk=1.5`, `ncbi-amrfinderplus=4.0.3`, `kallisto=0.50.1`, `pigz=2.8`, `parallel=20250822`, `pandas=2.3.3`, `matplotlib-base=3.9.4`, `seaborn-base=0.13.2`, `taxonkit=0.20.0`, `prodigal=2.6.3`). Note: `parallel` and `seaborn-base` are never invoked anywhere in `Base_scripts/`.

#### Stage A: `pathogen-disco.v1.3.1-A-filter.pbs` (295 lines)
1. **Inputs:** `${prj}/IDs.list` (sample IDs `i`, one per line) and `${prj}/reads/${i}_1.fastq.gz`, `${prj}/reads/${i}_2.fastq.gz` (`config` L4; `A-filter.pbs` L56, L66–67).
2. **Dynamic resource math (L31–38):** `bt_threads=$(( t * 2 / 3 ))` (`16`), `st_threads=$(( t - bt_threads ))` (`8`), `st_mem=$(( (m / 2) / st_threads ))` (`24` GB/thread = 192 GB total for `samtools sort`), `pileup_mem=$(( m - 20 ))` (`364` GB JVM heap).
3. **Initial read count (L54–58):** `seqtk fqchk "${prj}/reads/${i}_1.fastq.gz" | awk '$1=="1" {print "initial-reads=" $2}' >> "${prj}/reports/${i}.filtering-summary.txt"`. Counts R1 only; uses `>>` (appends duplicate entries on re-run).
4. **QC & unconditional deduplication (L63–75):** `fastp --thread "${t}" --detect_adapter_for_pe --qualified_quality_phred 15 --unqualified_percent_limit 25 --length_required 50 --dedup` -> uncompressed `${prj}/cache/qc_filter/${i}_trimmed_{1,2}.fastq`, HTML/JSON reports, appends `qc-reads=<N>`. **Note:** `--dedup` runs unconditionally regardless of DNA vs RNA library type.
5. **Low-complexity filter (L77–89):** `prinseq++ -threads 4 -lc_dust 0.5` (hardcoded 4 threads; discards bad/singletons to `/dev/null`) -> uncompressed `${prj}/cache/qc_filter/${i}_trimmed_complex_{1,2}.fastq`, appends `complex-reads=<N>`.
6. **Unconditional rRNA removal on `$PBS_JOBFS` (L94–124):** `sortmerna --threads "${t}" --fastx --paired_in --out2 --num_alignments 1` against 8 FASTA DBs under `${db}/sortmerna/` (`rfam-5.8s-database-id98.fasta`, `rfam-5s-database-id98.fasta`, `silva-arc-16s-id95.fasta`, `silva-arc-23s-id98.fasta`, `silva-bac-16s-id90.fasta`, `silva-bac-23s-id98.fasta`, `silva-euk-18s-id95.fasta`, `silva-euk-28s-id98.fasta`). Appends `nonrRNA-reads=<N>`, moves log to `${prj}/reports/${i}.rRNA-report.log`, `pigz`-compresses outputs into `${prj}/reads/${i}_trimmed_complex_{rRNA,nonrRNA}_{1,2}.fastq.gz` (writing derived files into raw `reads/`), cleans `$PBS_JOBFS`. Deletes `cache/qc_filter` and `cache/sortmerna` (L127–128). **Note:** Runs even for DNA libraries, stripping 16S/18S/28S amplicon-informative loci.
7. **Kraken2 + Krona on rRNA & non-rRNA reads (L134–179):**
   * rRNA reads -> `kraken2 --db "${db}/kraken2/16S_SILVA138_db" --threads "${t}" --use-mpa-style --gzip-compressed --paired` (L136–140), then `cut -f2,3` of `--output` -> `ktImportTaxonomy -tax "${db}/krona/taxonomy_20251010"` (L142–145). Note: `16S_SILVA138_db` does not cover eukaryotic 18S/28S rRNA captured by SortMeRNA.
   * non-rRNA reads -> `kraken2 --db "${db}/kraken2/pluspf_20240319"` + Krona (L158–167), run **before** host depletion.
   * Cleans `*.krona.html.files` safely via `shopt -s nullglob` (L149–154, L171–176) and deletes `cache/kraken2` (L179).
8. **MetaCOXI COI host/eukaryote profiling (L181–249):**
   * `bowtie2 -x "${db}/bowtie2/metacoxi/MetaCOXI" --end-to-end --no-mixed --no-discordant -q -p "${bt_threads}"` piped to `samtools sort -@ "${st_threads}" -m "${st_mem}G" -T "${prj}/cache/metacoxi/${i}_tmp"` (L187–192; sorts all reads including unmapped on Lustre).
   * `pileup.sh -Xmx"${pileup_mem}g" t="${t}"` (L194–196) -> 11-col BBMap coverage table.
   * `awk` keeps header (`NR==1`) and `$2>0` (`Avg_fold > 0`) -> `metacoxi_coverage.any.txt` (L198–199).
   * Loose filter (L207–210): three chained `awk` commands (`$7>0` [`Plus_reads`], `$5>5` [`Covered_percent`], `$6>50` [`Covered_bases`]) + `sort -t$'\t' -g -k2,2` -> `metacoxi_coverage.filtered.txt`. (**Bug:** `$7>0` ignores minus-strand-only hits when `Plus_reads==0`; header row passes string-vs-number comparisons in AWK.)
   * Join with `${db}/bowtie2/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv` on col 1 (`#ID`), prepend `${db}/scripts/title.metacoxi.txt` (36 cols, `title.metacoxi.txt` L1) -> `metacoxi_coverage.filtered.processed.txt` (L217–227).
   * Extract col 26 (`Species`) and col 2 (`Avg_fold`) -> `${i}_metacoxi_species.abundance.txt` (L235–237) -> `bash "${db}/scripts/metacoxi.sum.sh"` (`metacoxi.sum.sh` L24 skips header `NR>1` and sums `$2` per `$1`) -> `${prj}/reports/${i}.metacoxi-summary.tsv` (L239–240) -> `python3 "${db}/scripts/metacoxi.plot.py"` (`metacoxi.plot.py` L11 reads headerless TSV, saves `.plot.pdf` at L32) (L242).
9. **Two-stage host depletion (L251–295):**
   * Pass 1 (L256–275): `bowtie2 -p "${bt_threads}" -x "${db2}/bowtie2/${host}/${host}" --very-sensitive-local -q` piped to coordinate `samtools sort` (L260) -> `pileup.sh` writes `${prj}/reports/${i}.host-mapping-report.log` (L262–264) -> `samtools fastq -n -f 13 -F 256 -@ "${t}" -s /dev/null -0 /dev/null` (L266–270) extracts `nonrRNA_nonhost_{1,2}.fastq.gz` (requires **both** mates unmapped: flag `13 = 1+4+8`, excludes secondary `256`). Appends `filter-host=<N>` (L272–273).
   * Pass 2 (L278–292): `kraken2 --db "${db}/kraken2/HPRC_db" --threads "${t}" --use-mpa-style --gzip-compressed --paired --unclassified-out "${prj}/reads/${i}_trimmed_complex_nonrRNA_nonhost_HPRC#.fastq"` -> `pigz -p "${t}"`, appends `filter-human=<N>`. Runs unconditionally even when `host` is non-human.

#### Stage B: `pathogen-disco.v1.3.1-B-assemble.pbs` (162 lines)
1. **De novo assembly (L52–66):** `megahit -t "${t}" -o "$PBS_JOBFS/${i}_megahit" --out-prefix "${i}" --min-contig-len 300` on `nonrRNA_nonhost_HPRC_{1,2}.fastq.gz`; renames headers `sed "s/>k/>${i}_k/g"` -> `${prj}/assemble_nonhost/${i}_nonhost.contigs.fa` (L61), moves log to `reports/${i}.assembly-report.log`, wipes `$PBS_JOBFS`.
2. **ORF prediction (L68–80):** `prodigal -i ... -d ...orfs_nt.output -a ...orfs_aa.output -p meta -q` (L70–73), filtered with `seqtk seq -l0 -L 150` (`orfs_nt.fa`, L75) and `seqtk seq -l0 -L 50` (`orfs_aa.fa`, L76). **Does NOT generate the 10-column `orf_map` TSV required by `pathogen_disco_taxonomy_consensus*.py`.** Also, a 150 nt ORF including a stop codon is 49 aa, causing minor boundary divergence between `orfs_nt.fa` and `orfs_aa.fa`.
3. **Abundance estimation (L86–99):** `kallisto index` + paired `kallisto quant` on `nonrRNA_nonhost_HPRC_{1,2}.fastq.gz` -> `${prj}/abundance/${i}_kallisto.{abundance.tsv,run_info.json}` (uses Lustre `${prj}/cache/abundance/`, not `$PBS_JOBFS`). Empty assembly (`0` contigs) will cause `kallisto index` to fail and abort the batch under `set -euo pipefail`.
4. **Contig remapping & unassembled read recovery (L101–128):** `bowtie2-build` + `bowtie2 --end-to-end --no-mixed --no-discordant -q -p "${bt_threads}"` -> coordinate `samtools sort` -> `pileup.sh` (`${prj}/abundance/${i}_nonhost.contigs.remapped.coverage.txt`) -> `samtools fastq -n -f 13 -F 256` -> `${prj}/reads/${i}_trimmed_complex_nonrRNA_nonhost_HPRC_unassembled_{1,2}.fastq.gz`, appends `unassembled-reads=<N>`.
5. **Unassembled read profiling (L136–151):** `kraken2 --db "${db}/kraken2/pluspf_20240319"` + Krona (`taxonomy_20251010`). Unassembled reads receive no BLAST/DIAMOND classification and are excluded from Stage E summary tables.

#### Stage C: `pathogen-disco.v1.3.1-C-blast.pbs` (52 lines)
1. **AMR screening (L34–38):** `amrfinder --nucleotide "${prj}/assemble_nonhost/${i}_nonhost.contigs.fa" --threads "${t}" --plus --database "${db}/amrfinder/latest" --output "${prj}/annotate/${i}_nonhost.contigs.amrfinder.output"`. Output is orphaned.
2. **Nucleotide BLAST (L41–51):** `export BLASTDB="${db}/core_nt"`; `blastn -db core_nt -max_target_seqs 50 -max_hsps 1 -num_threads "${t}" -evalue 1e-5 -outfmt '6 qseqid qlen sseqid stitle pident length evalue bitscore staxids'` -> `${prj}/annotate/${i}_nonhost.contigs.blastn.nt.output` (**9 columns, headerless**). Runs directly against `/g/data` without `$PBS_JOBFS`.

#### Stage D: `pathogen-disco.v1.3.1-D-diamond.pbs` (53 lines)
1. **DB staging (L31–36):** `rsync -av "${db}/diamond/clustered_nr.dmnd" "$PBS_JOBFS/diamond_db/"`.
2. **Protein DIAMOND (L43–52):** `diamond blastp --threads "${t}" --db "$PBS_JOBFS/diamond_db/clustered_nr.dmnd" --query "${prj}/assemble_nonhost/${i}_nonhost.contigs.orfs_aa.fa" --out "${prj}/annotate/${i}_nonhost.contigs.orfs_aa.diamond.nr_tax.output" --more-sensitive --evalue 1e-5 --max-target-seqs 50 --max-hsps 1 --tmpdir "$PBS_JOBFS" --outfmt 6 qseqid qlen sseqid stitle pident length evalue bitscore staxids` (**9 columns, headerless**; `qlen` is **AA length** of the ORF).

#### Stage F: `pathogen-disco.v1.3.1-F-orf-cdd.pbs` (43 lines)
* `export BLASTDB="${db2}/blast"` (L32); `rpsblast -query "${prj}/assemble_nonhost/${i}_nonhost.contigs.orfs_aa.fa" -db cdd -evalue 1e-5 -comp_based_stats 0 -max_target_seqs 50 -outfmt "6 qseqid qstart qend sseqid stitle evalue bitscore pident" -out "${prj}/annotate/${i}_nonhost.contigs.orfs_aa.rpsblast.cdd.output" -num_threads "${t}"` (L35–42). **Orphaned stage:** never read downstream.

#### Stage X: `pathogen-disco.v1.3.1-X-check-sex.pbs` (83 lines)
* Validates `${chrX}` and `${chrY}` are set (L31–35). Initializes `${prj}/reports/host.sex-summary.tsv` with header `Library\tX_Reads\tY_Reads\tX_Y_Ratio\tCalled_Sex` (L44–45; note L82 inaccurately logs `"Results appended"`).
* For each sample `i`, parses `${prj}/reports/${i}.host-mapping-report.log` (L51, L59–78): sets `x_reads = $7 + $8` (`Plus_reads + Minus_reads`) where `$1 == x_id`, `y_reads = $7 + $8` where `$1 == y_id`, forces `if (y_reads == 0) y_reads = 1` (L65), computes `ratio = x_reads / y_reads` (L67), and calls `"Female"` if `ratio > 3.5` else `"Male"` (L70–74).

#### Stage E: `pathogen-disco.v1.3.1-E-summary.pbs` (182 lines) + `merge_outputs.py` (328 lines) + `parse_mNGS.top10.awk` (195 lines)
1. **Contig stats (L33–45):** Parses MEGAHIT headers via `cut -d ">" -f2 | tr ' ' '\t' | sed 's/flag=//g' | sed 's/multi=//g' | sed 's/len=//g'` -> `summaries/${i}_nonhost.contigs.stats.txt` (4 cols: `contig_id, flag, coverage, length`).
2. **Kallisto TPM (L47–54):** Strips header (`tail -n +2`), writes `contig_id\tlength_kal\teff_length\test_counts\ttpm` -> `summaries/${i}_nonhost.contigs.abundance_tpm.txt`.
3. **Remapping coverage (L56–64):** `cut -f1,2,3,7` of `pileup.sh` coverage (`tail -n +2`), writes `contig_id\tavg_fold\tlength_reads\tplus_reads` -> `summaries/${i}_nonhost.contigs.abundance_reads.txt`. (**Note:** excludes col 8 `Minus_reads`.)
4. **BLAST single-best-hit collapse (L66–92):** Reduces all 50 hits per contig to **1 best hit** by `(bitscore desc, evalue asc, pident desc)`, takes only the first semicolon-delimited TaxID (`split($9, tx, /;/); tid=tx[1]`, L77–78), computes `bits_per_bp = bitscore / qlen` (L80), sorts by `contig_id` -> `summaries/${i}_nonhost.contigs.blastn.nt_tax.final.tsv` (10 cols).
5. **DIAMOND single-best-hit collapse (L94–122):** Skips `NF!=9` (L103), strips Prodigal ORF suffix `sub(/_[0-9]+$/, "", $1)` (L106) so ALL ORFs across a contig compete for **1 best hit** by `(bitscore desc, evalue asc, pident desc)`. Takes only `tx[1]` (L108–109). **Verified unit & guard bugs (L101, L107, L110):** treats `$2` (`qlen` from `diamond blastp`, which is ORF **AA** length) as `qlen_nt`, computing `bpk = ($2>0 && $2>0) ? ($8/($2/1000.0)) : 0` (`bits_per_kbp`), inflating per-bp scores by ~3× and decoupling from contig length; L110 also contains a dead duplicate guard (`$2>0 && $2>0`, checking `$2>0` twice instead of `$8>0 && $2>0` as at `E-summary.pbs` L80).
6. **TaxonKit lookup (L125–156):** Exports `TAXONKIT_DB="${db}/taxdump"` and `TAXONKIT_CACHE="${prj}/cache"`. Extracts unique `staxid`s from `.final.tsv` ONLY (NOT raw 50-hit tables) and runs `taxonkit reformat2 -I 1 -f "{domain|acellular root|superkingdom}\t{phylum}\t{class}\t{order}\t{family}\t{genus}\t{species}"` with header `taxid\tk\tp\tc\to\tf\tg\ts`.
7. **Table merge (`E-summary.pbs` L158–167 -> `merge_outputs.py`):**
   * `merge_outputs.py` (`standardize_hit_df` L63–140, `main` L195–325) left-joins `stats` + `reads` + `tpm` + `nt` + `nr` + `nt_tax` + `nr_tax` (L244–259), adds `lineage_consolidated` (L271–273, `--consolidated-lineage nt`) and 18 `hit_*`/`lineage_consolidated_hit` columns (L276–319, `--consolidated-hit nt`), producing **exactly 65 columns** in `${prj}/reports/${i}.pipeline-summary.tsv`.
   * **`consolidate_lineage` chimeric hazard (`merge_outputs.py` L38–46):** Fills any blank rank in `nt_` independently from `nr_`, which can splice an `nr` Eukaryota/viral species onto an `nt` bacterial lineage if `nt` lacks a species entry.
   * **`pick_best` cross-DB comparison (`merge_outputs.py` L142–193):** Compares raw `nt_bitscore` vs `nr_bitscore` directly (`nb > rb`), then `evalue` asc, then `pident` desc, tie-breaking on `prefer` (`nt`).
   * **Unit propagation bug (`merge_outputs.py` L120–122, L136–138):** Converts `nr_bits_per_kbp` (which already used AA ORF `qlen`) into `nr_bits_per_bp` by dividing by `1000.0`, perpetuating Stage E's AA-vs-NT unit error.
8. **Consolidated slice (`E-summary.pbs` L169–177):** `cut -f1,3-5,11,48-56,65` selects 15 positional columns (`contig_id`, `coverage`, `length`, `reads_avg_fold`, `tpm_tpm`, `hit_source`, `hit_sseqid`, `hit_stitle`, `hit_staxid`, `hit_bitscore`, `hit_evalue`, `hit_pident`, `hit_qlen`, `hit_bits_per_bp`, `lineage_consolidated_hit`) and sorts body by `sort -t$'\t' -nr -k5,5` (`tpm_tpm`; note `-n` mis-sorts scientific notation, unlike `-g`).
9. **Top-10 summary (`E-summary.pbs` L179–182 -> `parse_mNGS.top10.awk`):**
   * Re-computes NT vs NR winner at L47–80 using `if (nt_val >= nr_val)` on `bitscore` **only** (diverging from `merge_outputs.py`'s `bitscore -> evalue -> pident` tie-breaker and ignoring `hit_source`/`lineage_consolidated`), truncates `best_name` to 45 chars (L83–85), aggregates `kingdom_tpm` vs `unknown_tpm` (L88–92), buckets Top-10 by regex `best_k ~ /Viruses/`, `/Eukaryota/`, `/Bacteria/`, `/Archaea/` (L102–110), and counts protein-only `"Dark Matter"` (`nt_val == 0 && nr_val > 0`, L113–115) and zero-hit contigs (L118–120).

---

### 2.3 Hardcoded Paths, HPC Directives, and Implicit Contracts

| Category | Verified Evidence & Exact Lines |
|---|---|
| **PBS Directives** | Stages A–F: `#PBS -P on47`, `-q hugemem`, `walltime=48:00:00`, `ncpus=24`, `mem=384GB`, `-W umask=022`, `-l wd`, `-l storage=scratch/cr81+gdata/cr81+scratch/hk33+gdata/hk33+scratch/xb25+gdata/xb25+scratch/on47+gdata/on47+scratch/ru33+gdata/ru33+scratch/bk56+gdata/bk56` (`A` L2–11, `B` L2–11, `C` L2–10, `D` L2–11, `E` L2–10, `F` L2–10). Stage X: `-q normal`, `walltime=02:00:00`, `ncpus=1`, `mem=8GB` (`X` L2–10). Only `A`, `B`, `D` declare `-l jobfs=500GB` (`A` L9, `B` L9, `D` L9). |
| **Environment Activation** | All 7 `.pbs` scripts run `module purge`, `source "${HOME}/micromamba/etc/profile.d/mamba.sh"`, `micromamba activate "${HOME}/environments/pathogen-disco"` (`A` L16–18, `B` L16–18, `C` L15–17, `D` L16–18, `E` L15–17, `F` L15–17, `X` L15–17). |
| **Hardcoded Paths** | `prj=/scratch/on47/je1362/tmp/bats/bat_urine_air01/batch04` (`config` L31); `db=/g/data/xb25/SiftDx` (`config` L34); `db2=/g/data/on47/backup-db` (`config` L35). Subpaths: `${db}/sortmerna/*.fasta` (`A` L99–106), `${db}/kraken2/16S_SILVA138_db` (`A` L136), `${db}/kraken2/pluspf_20240319` (`A` L158, `B` L138), `${db}/krona/taxonomy_20251010` (`A` L145, L167; `B` L150), `${db}/bowtie2/metacoxi/{MetaCOXI,MetaCOXI_Taxonomy_Metadata.tsv}` (`A` L187, L226), `${db2}/bowtie2/${host}/${host}` (`A` L256), `${db}/kraken2/HPRC_db` (`A` L280), `${db}/amrfinder/latest` (`C` L37), `${db}/core_nt` (`C` L41), `${db}/diamond/clustered_nr.dmnd` (`D` L35), `${db}/taxdump` (`E` L125), `${db2}/blast` + `cdd` (`F` L32, L36). |
| **Helper Path Mismatch** | `A-filter.pbs` L227, L239, L242 and `E-summary.pbs` L161, L181 invoke `${db}/scripts/{title.metacoxi.txt,metacoxi.sum.sh,metacoxi.plot.py,merge_outputs.py,parse_mNGS.top10.awk}`, whereas in the repository these files reside in `Base_scripts/helper_scripts/` (requires manual deployment to `/g/data/xb25/SiftDx/scripts/`). |
| **Implicit Schema & Naming Contracts** | 1. `IDs.list` must have Unix LF endings and match `${prj}/reads/${i}_{1,2}.fastq.gz` (`A` L56–58).<br>2. MEGAHIT headers must match `>k... flag=... multi=... len=...` (`B` L61, `E` L38–43).<br>3. Prodigal ORF headers must end with `_[0-9]+` (`E` L106 `sub(/_[0-9]+$/, "", $1)`).<br>4. `E-summary.pbs` L171 hardcodes 1-based column positions `1,3-5,11,48-56,65` from `merge_outputs.py --consolidated-hit nt --consolidated-lineage nt`.<br>5. `A` L260 & `B` L112 coordinate-sort BAM before `samtools fastq -n -f 13 -F 256` (`A` L266, `B` L118) without `samtools collate` or `sort -n` (pairing-order risk for multi-threaded coordinate sort). |
| **Verified Facts vs Inferred Intent** | *Verified:* Every flag, path, column index, and missing dependency above. *Inferred intent:* `amrfinder`, `rpsblast` (`cdd`), and `pathogen_disco_taxonomy_consensus*.py` were added or prototyped to enrich functional/taxonomic annotation, while `r=150` in `config` L61 may have been intended for alignment/assembly parameterization. *Open question:* Whether `${db}/scripts/` on Gadi contains identical versions of `helper_scripts/` or additional wrapper scripts (e.g., an `orf_map` generator) not committed to `Base_scripts/`. |

---

## 3. Line-by-Line Behavioral Diff Across Taxonomy Consensus Scripts

The repository contains three versions of the consensus classifier (`v1`, `v2`, `v2.1`):
* **`v1`**: `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus.py` (1,196 lines)
* **`v2`**: `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus_v2_lineage.py` (1,462 lines)
* **`v2.1`**: `Base_scripts/helper_scripts/pathogen_disco_taxonomy_consensus_v2.1_lineage.py` (1,607 lines)

**Structural Identity Check:** `v2` and `v2.1` are **byte-for-byte identical on lines 1–1024** (including `v2.1` retaining `pathogen_disco_taxonomy_consensus_v2_lineage.py` in its docstring at L4), diverge only in the final reconciliation section (`v2` L1025–1076 vs `v2.1` L1025–1221), and are identical again on `v2` L1077–1462 (`v2.1` L1222–1607, shifted by +145 lines).

### 3.1 Function & Constant Mapping Across Versions

| Component | `v1` Lines | `v2` Lines | `v2.1` Lines | Key Behavioral Change |
|---|---:|---:|---:|---|
| Constants (`RANKS_*`, `BAD_TITLE_TERMS`, `AMBIGUOUS_TITLE_TERMS`) | L12–41 | L48–78 | L48–78 | `v2`/`v2.1` add `MISSING_TAXA` (L60) and `VIRAL_OR_PHAGE_TERMS` (L80–91) |
| `parse_args` | L44–83 | L94–134 | L94–134 | `v2`/`v2.1` add `--orf-species-support` (`0.85`), `--orf-genus-support` (`0.75`), `--orf-family-support` (`0.65`) (L130–132) |
| Taxonomy/lineage helpers (`clean_taxon_name`, `rank_depth`, `looks_viral_or_phage`, `common_lineage`, `boost_confidence`, `conservative_confidence`, `clean_taxid_columns`) | L253–259, L471–474, L935–943 | L142–272 | L142–272 | `v2`/`v2.1` add lineage dict helpers, `looks_viral_or_phage`, `conservative_confidence`, and **change `boost_confidence` (`high`+`low`: `"low"` in `v1` L937–942 -> `"medium"` in `v2` L247–250)** |
| Input readers (`read_blast`, `read_diamond`, `coerce_hit_table`, `read_taxonomy`, `read_orf_map`) | L86–192, L1102–1105 | L280–380 | L280–380 | `v2`/`v2.1` add `path.exists()` guard, extract `read_orf_map()`, strip `.0$` & clean rank names in `read_taxonomy` |
| Hit filtering & scoring (`quality_filter_hits`, `rank_thresholds`, `strict_lca_from_evidence`, `confidence_from_*`, `make_hit_warning`, `weighted_consensus_for_hits`, `assign_grouped_hits`) | L206–563 | L388–752 | L388–752 | `v2`/`v2.1` propagate full 7-rank `assignment_<rank>` & `lca_<rank>` lineages (`representative_lineage`, `choose_representative_taxid`), add `viral_or_phage_like_assignment` warning |
| ORF collapse (`orf_collapse_threshold`, `collapse_orfs_to_contigs`, `diamond_contig_*`) | L566–783 | L760–1017 | L760–1017 | **`v1` matches exact rank only (`rank == rank`, non-lineage-aware); `v2`/`v2.1` sum `orf_weight` across full `assignment_<rank>` lineage** |
| Reconciliation (`shared_assignment` / `reconcile_one`, `nt_specific_evidence_strength`, `truncate_lineage`, `reconcile_final`) | L786–932, L946–1088 | L1025–1366 | L1025–1511 | `v1`: string-split species/genus; `v2`: full lineage LCA + **unconditional collapse to broad ancestor**; `v2.1`: adds `nt_specific_evidence_strength` (L1046–1072) + Cases 1–3 (L1131–1206) |
| `main` | L1091–1192 | L1374–1458 | L1519–1603 | `v2`/`v2.1` fix empty `nt_assign` header loss & empty `nr_orf_assign` `KeyError` before `collapse_orfs_to_contigs` |

---

### 3.2 Exact Scoring Rules, Thresholds, Weighting & Tie-Breakers

1. **CLI Arguments & Quality Filters (`quality_filter_hits`: `v1` L206–227; `v2`/`v2.1` L388–407):**
   * `qcov` (`v1` L154–156; `v2`/`v2.1` L332–333): `clip(length / qlen, upper=1.0)` (uses alignment `length`, not `(qend - qstart + 1)`).
   * **BLAST `nt`:** `evalue <= 1e-10` (`--nt-min-evalue`), `bitscore >= 80` (`--nt-min-bitscore`), `length >= 80` (`--nt-min-aln-len`), `qcov >= 0.20` (`--nt-min-qcov`).
   * **DIAMOND `nr`:** `evalue <= 1e-5` (`--nr-min-evalue`), `bitscore >= 50` (`--nr-min-bitscore`), `length >= 30` (`--nr-min-aln-len`), `qcov >= 0.20` (`--nr-min-qcov`).
   * **Unfiltered field:** `pident` has **no** minimum threshold in `quality_filter_hits` in any version.
2. **Near-Best Window & Hit Weighting (`weighted_consensus_for_hits`: `v1` L316–345; `v2`/`v2.1` L618–640):**
   * Sorts filtered hits by `["bitscore", "pident", "qcov"]` descending (does **not** include `evalue` as tie-breaker); retains `bitscore >= rel_bitscore * best_bitscore` (default `0.90` for both `--nt-rel-bitscore` and `--nr-rel-bitscore`).
   * Hit support: `support = bitscore * qcov * (pident / 100.0)` (`v1` L330; `v2`/`v2.1` L629).
   * Multi-TaxID splitting: `per_taxid_support = support / len(taxids)` after splitting `staxids` on `[;,]` and dropping `"0"` (`v1` L195–203, L336; `v2`/`v2.1` L165–172, L632).
3. **Rank-Walk Consensus (`v1` L377–398; `v2`/`v2.1` L670–683):**
   * Walks `RANKS_SPECIFIC_TO_BROAD` (`species -> genus -> family -> order -> class -> phylum -> domain`), stopping at the **deepest** rank where `max(rank_support) / total_support >= threshold`.
   * Thresholds (`rank_thresholds`, `v1` L230–250; `v2`/`v2.1` L410–429):
     * `nt`: `species=0.85`, `genus=0.75`, `family=0.70`, `order=0.70`, `class=0.65`, `phylum=0.65`, `domain=0.60`.
     * `nr`: `species=0.90`, `genus=0.80`, `family=0.70`, `order=0.70`, `class=0.65`, `phylum=0.65`, `domain=0.60`.
   * Because every threshold is `> 0.50`, ties between competing taxa at a passing rank are mathematically impossible; at sub-threshold ranks, `sort_values(ascending=False)` merely checks `iloc[0]`.
4. **Hit-Level Confidence (`v1` L477–504; `v2`/`v2.1` L512–546):**
   * `nt`: `"high"` if `rank in {species, genus}`, `support >= 0.90`, `median_qcov >= 0.70`, `median_pident >= 90`, `assignment == lca_assignment`; `"medium"` if (`rank in {species, genus}`, `support >= 0.80`, `median_qcov >= 0.40`, `median_pident >= 80`) OR (`rank in {family, order}`, `support >= 0.70`); else `"low"`.
   * `nr`: `"high"` if `rank in {species, genus}`, `support >= 0.95`, `median_qcov >= 0.70`, `median_pident >= 85`, `assignment == lca_assignment`; `"medium"` if (`rank in {species, genus}`, `support >= 0.85`, `median_qcov >= 0.50`, `median_pident >= 60`) OR (`rank in {family, order}`, `support >= 0.70`); else `"low"`.
5. **ORF -> Contig Collapse (`collapse_orfs_to_contigs`: `v1` L566–752; `v2`/`v2.1` L760–986):**
   * Weight per classified ORF: `orf_weight = top_hit_bitscore * top_hit_qcov * (top_hit_pident / 100.0) * log10(aa_length_est + 10)` (`v1` L636–641; `v2`/`v2.1` L809–814), floored to `1.0` if `<= 0` (`v1` L643; `v2`/`v2.1` L815).
   * Thresholds (`v1` L675–683 hardcoded; `v2`/`v2.1` L760–769 CLI-configurable): `species=0.85`, `genus=0.75`, `family=0.65`, `order=0.65`, `class=0.60`, `phylum=0.60`, `domain=0.60`.
   * Fallback if consensus fails (`v1` L691–706; `v2`/`v2.1` L844–855): if top ORF has `orf_weight / total_weight >= 0.70`, adopts top ORF (`single_orf_dominant`); else `ambiguous` (`orf_consensus_failed` / `orf_lineage_consensus_failed`).
   * Contig confidence (`v1` L737–752; `v2`/`v2.1` L976–986): `"high"` requires `rank in {species, genus}`, `support >= 0.90`, `n_classified >= 2`; `"medium"` requires (`rank in {species, genus, family}` & `support >= 0.75`) OR (`rank in {family, order}` & `support >= 0.65`); else `"low"`.

---

### 3.3 Behavioral Evolution, Regressions, Bugs & Silent Failure Modes

#### A. Evolution of Final `nt` + `nr` Reconciliation (`v1` -> `v2` -> `v2.1`)
* **`v1` (`shared_assignment`, L786–932):** Has no lineage columns. Only rescues nesting via `nt_words[0] == nr_assignment` (L820–847), which breaks on `Candidatus ...`, viral multi-word species names, and `species`/`family` nesting. Otherwise arbitrates solely via `nt_conf` vs `nr_conf`.
* **`v2` (`reconcile_one`, L1025–1225):** Introduces full 7-rank lineage reconciliation:
  * *Improvement:* Sibling disagreement (e.g., *Escherichia* vs *Shigella*) sharing `shared_rank >= family` collapses to `shared_name` via `common_lineage` (`v2` L1088–1102). Phage/prophage vs bacterial context (`nt_viral != nr_viral`, `v2` L1130–1153) prefers viral `nt` when `medium`/`high`, or viral `nr` when `nt` is `none`/`low`.
  * ***Severe Regression in `v2` (L1065–1086):*** For any nested compatible pair (`nt_on_nr_lineage or nr_on_nt_lineage`), `v2` unconditionally collapses to the **broader** rank (`rank_depth(nt_rank) < rank_depth(nr_rank)` or vice versa) and sets `final_confidence = boost_confidence(nt_conf, nr_conf)`. Thus a `high`-confidence BLAST `nt` species call (*Serratia marcescens*, 99% id) paired with a conserved-protein DIAMOND `nr` call at `family` (*Yersiniaceae*) or `domain` (*Bacteria*) is **erased to `Yersiniaceae` or `Bacteria` with `"high"` confidence**.
* **`v2.1` (`reconcile_one`, L1080–1370 + helpers L1025–1077):** Patches `v2`'s regression via `nt_specific_evidence_strength` (L1046–1072):
  * `nt` species `"strong"`: `high` conf, `support >= 0.90`, `top_hit_pident >= 95`, `top_hit_qcov >= 0.70`; `"moderate"`: `conf >= medium`, `support >= 0.80`, `pident >= 90`, `qcov >= 0.50`.
  * `nt` genus `"strong"`: `high` conf, `support >= 0.85`, `top_hit_pident >= 90`, `top_hit_qcov >= 0.50`; `"moderate"`: `conf >= medium`, `support >= 0.75`, `pident >= 85`, `qcov >= 0.40`.
  * *Case 1 (`v2.1` L1131–1173):* When `diamond` is a broad ancestor (`family`..`domain`), retains strong `nt` species/genus, collapses moderate `nt` species to `nt` genus (`source_taxid=""` at L1158), and retains moderate `nt` genus.
  * *Case 2 (`v2.1` L1179–1189):* When `nt` is `species` and `diamond` is `genus`, `diamond_is_broad_ancestor_of_nt` (L1075–1077) excludes `genus`, so `v2.1` **unconditionally collapses `nt` species to `diamond` genus** even for 100% identity `strong` `nt` calls (contradicting comment L1176–1177). Furthermore, L1187 mixes `truncate_lineage(nt_lineage, "genus")` with `source_taxid=row.get("diamond_taxid", "")`.
  * *Case 3 (`v2.1` L1195–1206):* Retains `high`-confidence specific `diamond` call when `nt` is a `none`/`low`-confidence broad ancestor (`family`..`domain`).

#### B. Catalog of Bugs, Brittle Parsers, Edge Cases & Silent Failure Modes

| # | Bug / Failure Mode | Affected Versions & Exact Lines | Impact |
|---:|---|---|---|
| 1 | **14/13-column vs 9-column schema mismatch** | `v1` L86–134; `v2`/`v2.1` L280–324 vs `C-blast.pbs` L51 & `D-diamond.pbs` L52 | Feeding Stage C/D outputs directly shifts `evalue`/`bitscore`/`staxids` into `qstart`/`qend`/`sstart`, silently dropping all hits in `quality_filter_hits`. |
| 2 | **Missing `orf_map` & partial `taxonomy` inputs** | `v1` L56, L1102; `v2`/`v2.1` L102, L366–380 | No script in `Base_scripts/` generates `orf_map`; `E-summary.pbs` L131–156 builds `taxonomy` only for single-best hits, causing non-top hits in `near` to fail `tax.index` lookup (`taxonomy_missing`). |
| 3 | **Non-lineage-aware ORF collapse** | `v1` L651–689 (`tmp.loc[tmp["rank"] == rank]`) | Contig with `species` + `genus` ORFs of the same genus fails to sum at `genus` and collapses to `ambiguous` (`orf_consensus_failed`). **Fixed in `v2`/`v2.1` L823–839.** |
| 4 | **Empty DIAMOND crash & missing `nt_assign` headers** | `v1` L1121, L1136–1153, L1102 | Empty `diamond` with non-empty `orf_map` crashes with `KeyError: 'assignment'`; 0-byte `orf_map` crashes `pd.read_csv`; empty `blast` writes 1-column `sample` CSV. **Fixed in `v2`/`v2.1` L368, L1397–1426 / L1542–1571.** |
| 5 | **Missing `retained_for_diamond` KeyError** | `v2` L783; `v2.1` L783 (when `orf_assign` is empty) | If `orf_map` omits `retained_for_diamond`, `groupby.agg` crashes with `KeyError` (whereas L798 guards it with `if "retained_for_diamond" in sub.columns`). |
| 6 | **`total_support` denominator dilution** | `v1` L363, L392; `v2`/`v2.1` L658, L678, L816, L834 | `rank_support / total_support` includes hits/ORFs with empty `""` at that rank (e.g., viruses lacking `order`/`class` or uncultured hits lacking `species`), artificially depressing `top_fraction`. |
| 7 | **`strict_lca_from_evidence` empty-rank asymmetry** | `v1` L458–466; `v2`/`v2.1` L464–477, L220–228, L947–959 | Ignores `""` when checking `len(values) == 1` (so 9 species hits + 1 genus-only hit yield species LCA!), yet `else: break` halts LCA if **all** hits lack an intermediate rank (e.g., viral `order == ""`). |
| 8 | **Multi-TaxID weight leakage** | `v1` L336–340; `v2`/`v2.1` L632–636 | Divides `support / len(taxids)` *before* checking `taxid in tax.index`; hits with 1 missing + 1 valid TaxID lose 50% of their support relative to single-TaxID hits. |
| 9 | **`qcov` gap inflation & missing `pident` floor** | `v1` L155, L206–227; `v2`/`v2.1` L333, L388–407 | `length / qlen` includes alignment gaps instead of query span `(qend - qstart + 1)/qlen`; no minimum `pident` filter allows low-identity noise hits when `bitscore >= 50`/`80`. |
| 10 | **Representative descendant TaxID mislabeling** | `v2`/`v2.1` L474–489, L869, L963–973 | For non-species calls (e.g., `family`), `assignment_taxid` and `lca_taxid` emit a **descendant** species/strain TaxID rather than the true TaxID of the assigned rank (explicitly acknowledged in comments at L474, L487). |
| 11 | **Brittle `looks_viral_or_phage` & ICTV drift** | `v2`/`v2.1` L80–91, L186–198 | Substring checks (`"phage"`, `"virus"`) can false-match substrings; `VIRAL_OR_PHAGE_TERMS` retains abolished families (`siphoviridae`, `myoviridae`, `podoviridae`); checks `domain` against ICTV realms (`Riboviria`, etc.), which fails if `taxonkit reformat2` emits `Viruses` (`acellular root`). |
| 12 | **`nt_specific_evidence_strength` single-hit metric** | `v2.1` L1057–1058 | Evaluates `nt_top_hit_pident` / `nt_top_hit_qcov` (single top hit) rather than median across `near_hits`, and hardcodes `pident >= 95` universally across divergent viruses and conserved rRNA. |
| 13 | **Empty `final` DataFrame schema drop** | `v1` L1079–1080; `v2` L1357–1358; `v2.1` L1502–1503 | When `final` has 0 rows, `pd.DataFrame([reconcile_one(...)])` has 0 columns, omitting all `final_*` and `agreement_level` columns from `.final.contig_taxassign.tsv`. |
| 14 | **`abundance` contigs dropped in `v1`** | `v1` L1005–1011 vs `v2` L1306–1308 / `v2.1` L1451–1453 | `v1` omits abundance-only (unannotated) contigs from `final`; `v2`/`v2.1` fix this by adding `abundance` IDs to `contig_sources`. |

---

## 4. Catalog of Scientifically Valuable Domain Heuristics & Implicit Intent

The legacy codebase encodes hard-won operational and diagnostic domain heuristics that should be preserved in `pathogen-disco` v2.0—re-engineered rather than blindly copied or silently dropped:

| # | Heuristic / Module | Legacy Implementation & Lines | Scientific / Operational Value (Preserve) | Current Implementation Flaws (Fix in v2.0) |
|---:|---|---|---|---|
| 1 | **Host Sex Verification** | `X-check-sex.pbs` L31–78; `config` L51–54 | Built-in sample-swap, metadata-concordance, and cross-sample contamination check reusing Stage A host-mapping stats (`X/Y` ratio). | Calls `0/0` `"Male"` (`y_reads=1` div-by-zero hack, L65); lacks minimum read threshold, chromosome-length/PAR normalization, ZW avian support (`Anser_anser`, `Psittacula_echo`), and unplaced-sex-chr handling; blocked on Stage B instead of Stage A. |
| 2 | **`MetaCOXI` COI Host & Eukaryote Profiling** | `A-filter.pbs` L181–249; `metacoxi.sum.sh`; `metacoxi.plot.py`; `title.metacoxi.txt` | High-resolution mitochondrial COI identification of sample host species (critical for unsequenced wildlife/swab/pool QC), multi-host pooling, and vector/parasite detection prior to host depletion. | Sums `Avg_fold` instead of mapped read counts/RPKM (`A` L235, `metacoxi.sum.sh` L24); `$7>0` drops minus-strand-only hits (`A` L207); AWK header leaks through string comparisons; pie chart unreadable/fragile (`metacoxi.plot.py` L19); hardcodes `${db}/scripts/`. |
| 3 | **Two-Pass Host Depletion** | `A-filter.pbs` L251–295 | Combines custom reference host alignment (`bowtie2 --very-sensitive-local`) with `HPRC_db` pangenome scrub to catch divergent human alleles and human lab/handling contaminants. | Unconditional `HPRC_db` in wildlife mode risks stripping conserved vertebrate loci; `-f 13` (`A` L266) discards pairs where only one mate soft-clips onto host/conserved regions; coordinate-sorted BAM fed to `samtools fastq -n`. |
| 4 | **rRNA Partitioning & Pre-Host / Unassembled Screening** | `A-filter.pbs` L94–179; `B-assemble.pbs` L101–151 | Separates rRNA from non-rRNA (`sortmerna`) to quantify ribo-depletion efficiency and capture 16S/18S/28S signal; screens unassembled reads (`kraken2 pluspf`) so low-abundance/unassembled pathogens are not lost. | Runs `sortmerna` on DNA libraries (stripping diagnostic 16S/18S/ITS); `--dedup` (`A` L65) distorts RNA expression; `16S_SILVA138_db` (`A` L136) misses eukaryotic 18S/28S rRNA; unassembled reads never enter unified Pathogen-Disco summary/consensus. |
| 5 | **Near-Best Bitscore Window & Length-Weighted ORF Collapse** | `consensus*.py` (`v2.1` L588–895) | Rejects arbitrary single-top-hit winner-take-all by weighting hits (`bitscore * qcov * pident/100`) within 90% of best bitscore and weighting ORFs by `log10(aa_length_est + 10)` so short spurious ORFs do not override full-length coding ORFs. | Unwired from `E-summary.pbs` (which still uses single-best-hit collapse); missing `orf_map` generator; lacks `pident` floor and proper `total_support` denominator on missing ranks. |
| 6 | **Lineage-Aware NT/NR Reconciliation & Prophage Guard** | `v2.1` L1046–1370; `v1` L962–965; `parse_mNGS.top10.awk` L112–115 | Preserves strong `nt` specificity when `nr` only hits broad conserved bacterial/eukaryotic families; resolves prophage/viral `nt` vs bacterial `nr` conflicts; flags protein-only `"Dark Matter"` contigs (`nt==0 && nr>0`). | Case 2 (`v2.1` L1179) still forces `nt` species -> `nr` genus; `looks_viral_or_phage` uses outdated ICTV families/substrings; universal `pident >= 95` ignores kingdom divergence rates. |
| 7 | **Contamination & Artifact Title Flagging** | `v1` L25–41, L531–537; `v2`/`v2.1` L62–78, L577–581 | Flags `synthetic construct`, `cloning vector`, `expression vector`, `patent`, `vector`, `plasmid`, `uncultured`, `environmental sample`, `metagenome` on top hits instead of presenting them uncritically. | Applied only as a passive warning string on the top hit (never filters or down-weights vector/contaminated hits before consensus). |
| 8 | **Functional Domain & AMR Context (`rpsblast` CDD, `amrfinder`)** | `C-blast.pbs` L34–38; `F-orf-cdd.pbs` L35–42 | Captures conserved protein domains (viral RdRp/capsid vs cellular housekeeping) and AMR genes on assembled contigs. | Completely orphaned in v1.3.1 (neither Stage E nor consensus scripts read `amrfinder` or `rpsblast` outputs). |

---

## 5. Cross-Track Handoff Notes

### To Track 2 (Scientific Review & Decision Engine)
1. **Unwired consensus & single-best-hit trap:** `E-summary.pbs` L66–122 reduces 50 hits to 1 arbitrary best hit; `v2.1` is unintegrated, lacks `orf_map` generation, and fails on Stage C/D's 9-column `outfmt 6`.
2. **Unit & chimeric bugs to eliminate in v2.0:** Replace `E-summary.pbs` L110 `nr` AA-length `bits_per_kbp` bug and `merge_outputs.py` L38–46 chimeric `consolidate_lineage`.
3. **Consensus math fixes required:** Fix `total_support` dilution on unranked taxa (`v2.1` L678), `strict_lca_from_evidence` empty-rank handling (`v2.1` L464–477), `v2.1` Case 2 unconditional species->genus collapse (L1179), `top_hit` vs `median` inconsistency in `nt_specific_evidence_strength` (L1057–1058), and kingdom-adaptive identity thresholds rather than global `pident >= 95`.
4. **2×2 Operational Matrix gaps in v1.3.1:** Stage A has zero `--mode` or `--input_type` branching—it runs `--dedup`, `sortmerna`, and `HPRC_db` unconditionally on both RNA/DNA and clinical/wildlife.

### To Track 3 (Adversarial Red-Team Review & Test Fixtures)
Target these exact v1.3.1 failure vectors for adversarial fixtures:
1. **9-col vs 14/13-col silent column shift** (`C-blast.pbs` L51 / `D-diamond.pbs` L52 into `v2.1` `read_blast`/`read_diamond`).
2. **Stage X `0/0 -> Male` false call** (`X-check-sex.pbs` L65) and ZW avian / wrong `chrX`/`chrY` config mismatch (`config` L38–54).
3. **`v2` broad-ancestor downgrade** vs **`v2.1` Case 2 `nt=species`/`nr=genus` forced collapse** (`v2.1` L1179).
4. **Empty intermediate rank (`order == ""` in viruses) & mixed-rank `strict_lca_from_evidence` inflation** (`v2.1` L464–477, L678).
5. **Chimeric `consolidate_lineage`** (`merge_outputs.py` L38–46) splicing `nr` species onto `nt` bacterial lineage.
6. **`parse_mNGS.top10.awk` vs `merge_outputs.py` divergence** (AWK ignores `evalue`/`pident` tie-break at L52 and drops non-`Viruses|Eukaryota|Bacteria|Archaea` lineages at L102–110).
7. **`metacoxi` minus-strand-only hit dropped (`$7>0`) & header leak** (`A-filter.pbs` L207–210) + empty pie-chart edge case (`metacoxi.plot.py` L19).
8. **0-contig assembly crash** (`B-assemble.pbs` L88 `kallisto index` under `set -euo pipefail`) and **empty `final` DataFrame schema loss** (`v2.1` L1502–1503).

### To Track 4 (NCI Gadi HPC & Software Architecture)
1. **Monolithic serial PBS bottleneck:** All 7 jobs loop serially over `IDs.list` inside fixed `hugemem` (`24` CPUs, `384GB`, `48h`) allocations (`A`–`F` L2–11); `E-summary.pbs` requests `hugemem` 384 GB for AWK/TaxonKit/Pandas.
2. **Hardcoded site/user state & storage strings:** `config` L31–35 (`/scratch/on47/je1362/...`, `/g/data/xb25/SiftDx`, `/g/data/on47/backup-db`), 6 hardcoded project storage flags in every `.pbs`, `${HOME}/micromamba` activation, and unverified `${db}/scripts/` deployment dependency (`A` L227/239/242, `E` L161/181).
3. **Inconsistent `$PBS_JOBFS` usage:** `A` (SortMeRNA), `B` (MEGAHIT), and `D` (DIAMOND DB) use `$PBS_JOBFS`, whereas `A` (`fastp`, `prinseq++`, `metacoxi`, `remove_host` BAMs), `B` (`kallisto`, `bowtie2` remapping BAMs), and `C` (`blastn` `core_nt`) hit Lustre heavily; `C`, `E`, `F` omit `#PBS -l jobfs`.
4. **Dangling DAG edges & dead config:** `X-check-sex.pbs` waits on Stage B instead of Stage A (`submit` L37); `F-orf-cdd.pbs` and `amrfinder` have no downstream consumer; `r=150` (`config` L61) is unused.

### Open Empirical Questions (Cannot Be Determined From Code Alone)
1. What exact files exist under `/g/data/xb25/SiftDx/scripts/` on Gadi, and is an `orf_map` generator present there outside this repo?
2. Which `taxonkit` and NCBI TaxDump schema (`superkingdom` vs `domain` + `acellular root`) is installed at `/g/data/xb25/SiftDx/taxdump` vs `krona/taxonomy_20251010`?
3. What exact `MetaCOXI_Taxonomy_Metadata.tsv` schema and `Species` formatting (column 26) exist on Gadi?
4. Does `samtools 1.6` coordinate `sort` followed by `samtools fastq -n -f 13 -F 256` without `collate` preserve R1/R2 pairing order under multi-threaded chunk merging on real Gadi BAMs?

---

## Cross-Track Critique & Forensic Reconciliation

This section reconciles `docs/audit/01_legacy_code_forensics.md` (Track 1) against `02_scientific_review_and_decision_engine_spec.md` (Track 2), `03_red_team_failure_modes.md` (Track 3), and `04_gadi_hpc_architecture_rfc.md` (Track 4), with every `Base_scripts/` claim re-verified directly against source files.

### 6.1 Verification of `Base_scripts/` Citations Across Tracks 1–4

Cross-checking all file paths, function names, and 1-based line numbers across `01_`–`04_` confirms high fidelity overall, while identifying **five minor factual/citation discrepancies** in Tracks 2–4 and confirming two non-obvious structural facts from Track 1:

| # | Track & Location | Claimed Behavior / Citation | Direct `Base_scripts/` Verification |
|---:|---|---|---|
| 1 | **`04_` L65** | Lists `D:15-17` for `module purge` / `micromamba activate` in `D-diamond.pbs`. | **1-line offset:** `D-diamond.pbs` places those commands on **L16–18** (`01_` L160 is exact; `C`, `E`, `F`, `X` are L15–17). |
| 2 | **`03_` L259** | Cites `config` L39, 41, 43, 45, 48 as unscreened GenBank draft assemblies (`GCA_*`). | **Prefix slip:** `config` L45 (`Pteropus_alecto`) is **`GCF_000325575.1`** (RefSeq), not `GCA_`; meanwhile L38 (`Anser_anser`, `GCA_964211835.1`), L40 (`Equus_caballus`, `GCA_041296265.1`), and L44 (`Psittacula_echo`, `GCA_963264785.1`) are `GCA_` entries. |
| 3 | **`02_` L94 & `01_` L261** | `02_` cites 4 avian hosts (`config` L38, 43, 44, 48) and `01_` §4 cites 2 (`Anser_anser`, `Psittacula_echo`). | **Incomplete counts:** `03_` L666 accurately identifies **all 5 avian hosts** in `config` L38–48 (`Anser_anser` L38, `Eolophus_roseicapilla` L39, `Nymphicus_hollandicus` L43, `Psittacula_echo` L44, `Trichoglossus_moluccanus` L48). |
| 4 | **`03_` L453 & `02_` L58** | Implies `blastn -max_hsps 1` (`C-blast.pbs` L48) hides a secondary chimeric half hitting a different taxon. | **Mechanism refinement:** `-max_hsps 1` caps HSPs **per `(query, subject)` pair**, so distinct `sseqid` halves on a chimeric contig are still reported by `blastn`; the secondary half is hidden only when (a) one subject has multiple non-contiguous intervals (spliced/inverted regions) or (b) `E-summary.pbs` L84 collapses all subjects to 1 hit per contig. |
| 5 | **`03_` L670** | States `metacoxi.plot.py` L11–24 crashes with `ValueError` or writes an empty pie chart on an empty `metacoxi-summary.tsv`. | **Verified behavior:** On an empty 0-row TSV, `pd.read_csv(..., header=None)` yields shape `(0, 2)` and `plt.pie` (`matplotlib` 3.9+) writes an empty pie chart PDF without raising (`ValueError` requires `NaN` or negative values). |
| 6 | **`01_` L145, L149, L175** | `v2` vs `v2.1` line identity and `65`-column `pipeline-summary.tsv` slice (`E-summary.pbs` L171 `cut -f1,3-5,11,48-56,65`). | **Confirmed:** `v2` L1–1024 == `v2.1` L1–1024 and `v2` L1077–1462 == `v2.1` L1222–1607. `merge_outputs.py` L120–138 retains `nr_bits_per_kbp` alongside `nr_bits_per_bp` (10 `nr_` vs 9 `nt_` cols), yielding `4+3+4+9+10+8+8+1+18 = 65` cols (col 48 = `hit_source`, col 56 = `hit_bits_per_bp`, col 65 = `lineage_consolidated_hit`). |

---

### 6.2 Legacy Bugs & Nuances Missed by Track 1 (`01_`)

Tracks 2, 3, and 4—plus targeted re-verification during reconciliation—identified the following verified legacy defects omitted or under-specified in Sections 2–4 of `01_`:

1. **Omitted `fastp` two-color poly-G/poly-X trimming (`A-filter.pbs` L65; caught by `02_` L138, `03_` L404):** `fastp` omits `--trim_poly_g` and `--trim_poly_x`, allowing NextSeq/NovaSeq poly-G tails attached to 40–60 bp unique prefixes to pass `prinseq++ -lc_dust 0.5` (`A-filter.pbs` L79).
2. **`kraken2` `--confidence 0.0` & `--use-mpa-style` TaxID loss (`A-filter.pbs` L137, L159, L282; `B-assemble.pbs` L141; caught by `02_` L28, L52, L90, `03_` L258):** All four `kraken2` runs use the implicit `--confidence 0.0` default (single 31-mer minimizer triggers classification/HPRC subtraction) and `--use-mpa-style` (stripping TaxIDs from `.report` outputs). `03_` L737 also highlights the DB snapshot skew between `pluspf_20240319` (`A` L158, `B` L138) and `taxonomy_20251010` (`A` L145, L167; `B` L150) alongside unversioned `core_nt`, `clustered_nr.dmnd`, and `taxdump`.
3. **Unconsumed `filtering-summary.txt` & `rRNA-report.log` (`A-filter.pbs` L57, L74, L88, L113, L115, L273, L288; `B-assemble.pbs` L125; caught by `03_` L613, `04_` L87):** Beyond duplicate `>>` appends on re-run, no downstream stage ever reads these files, so failed ribo-depletion (`>70–75%` host rRNA) emits zero QC warning.
4. **`prodigal -p meta` eukaryotic intron & EVE pseudogene fragmentation (`B-assemble.pbs` L70–73; caught by `02_` L37, L56, `03_` L156, L207):** Prokaryotic ORF prediction breaks across eukaryotic spliceosomal introns (fungi/parasites) and splits frameshifted/stop-codon-disrupted EVEs into separate short ORFs, hiding pseudogene signatures.
5. **Additional zero-contig crashes & empty-table schema drop (`B-assemble.pbs` L103, `E-summary.pbs` L38, `merge_outputs.py` L319; caught by `03_` L847–848 + reconciliation):** Under `set -euo pipefail`, `bowtie2-build` (`B` L103) crashes on 0-contig FASTAs alongside `kallisto index` (`B` L88), and `grep ">"` (`E-summary.pbs` L38) exits `1` on an empty contig FASTA, aborting the `IDs.list` batch loop. In `merge_outputs.py` L319, a 0-row `stats` table causes `df.apply(best_hit_row, axis=1)` to return an empty frame without the 18 `hit_*` / `lineage_consolidated_hit` columns.
6. **`blastn -max_target_seqs 50` saturation & `rpsblast -comp_based_stats 0` (`C-blast.pbs` L47, `D-diamond.pbs` L49, `F-orf-cdd.pbs` L38; caught by `02_` L58, L60, `03_` L792):** `-max_target_seqs 50` truncates competing genera when >50 redundant accessions exist (Shah et al., 2019, *Bioinformatics* 35(9):1613–1615, https://doi.org/10.1093/bioinformatics/bty833), while `-comp_based_stats 0` elevates compositional false positives on low-complexity ORFs in CDD searches.
7. **Additional `v2.1_lineage.py` & `parse_mNGS.top10.awk` edge cases (`03_` L53, L456, L731–736, L791 + reconciliation):**
   - *Medium-confidence LCA bypass (`v2.1` L533, L542):* `confidence_from_hit_assignment` checks `lca_agrees` only for `"high"`, still awarding `"medium"` species calls when 45/50 *E. coli* + 5/50 *Shigella* hits collapse LCA to `Enterobacteriaceae`.
   - *Missing-TaxID top-hit hijacking (`v2.1` L635–636):* `if taxid not in tax.index: continue` drops a top hit with a merged/deleted/new TaxID from `ev` and `total_support`, allowing weaker secondary hits (`>= 0.90 * best_bitscore`) to reach 100% support.
   - *Unused alignment intervals (`v2.1` L288–291, L312–315):* `qstart`, `qend`, `sstart`, `send`, and `sskingdoms` are parsed on load and never referenced anywhere in `v1`/`v2`/`v2.1`.
   - *Row-order-dependent ties (`v2.1` L488, L499, L619):* Sorting omits `evalue`, `sseqid`, and `staxids` tie-breakers, making `top_hit_title` and representative TaxID/lineage input-order dependent.
   - *Silent warning erasure in `reconcile_one` (`v2.1` L1099–1370, newly verified):* `final_from_lineage` replaces `final_warning` with reconciliation-only strings (e.g., `"clean"`, `"no_classified_diamond_evidence"`), dropping upstream `bad_or_vector_like_top_title`, `low_query_coverage`, `many_competing_near_best_hits`, and `single_orf_dominant` from `final_warning`.
   - *Unconditional `nt_conf == "high"` override (`v2.1` L1250–1260, L1300–1310, newly verified):* Bypasses `nt_specific_evidence_strength` and promotes `nt_assignment` at `"high"` confidence even on cross-phylum or cross-domain conflicts.
   - *Missing-header `$0` expansion in `parse_mNGS.top10.awk` (L18–38, newly verified):* If a renamed/missing column leaves `col[name]` unset, `$col[name]` evaluates to `$0` (the full row).

---

### 6.3 Reconciliation of Section 4 Domain Heuristics (Details Needed by Tracks 2 & 3)

Re-auditing Section 4's heuristic catalog against Track 2/3 requirements surfaces five concrete precision updates:

1. **`BAD_TITLE_TERMS` / `AMBIGUOUS_TITLE_TERMS` / `VIRAL_OR_PHAGE_TERMS` (`v2.1` L62–91):**
   - `AMBIGUOUS_TITLE_TERMS` (`v1` L34–41; `v2.1` L71–78) also contains **`"hypothetical protein"`** (L76) and **`"partial"`** (L77)—the latter commonly appearing in legitimate viral CDS/genome titles.
   - `BAD_TITLE_TERMS` (`v2.1` L67–68) includes bare **`"plasmid"`** and **`"vector"`**, causing false warnings on natural clinical AMR/virulence plasmids (e.g., `pKPC-2`, Track 3 FM-C2) or `"vector"`-containing descriptions. Moreover, `make_hit_warning` (`v2.1` L577–581) inspects only `top_hit_title`, missing synthetic/vector titles among other `near_hits`, and `looks_viral_or_phage` (`v2.1` L81, L188) uses bare substring matching (`"phage"` matches `"macrophage"`, though applied to taxon/lineage strings rather than `stitle`).
2. **`parse_mNGS.top10.awk` kingdom bucketing & TPM ranking (`parse_mNGS.top10.awk` L47–189):**
   - `Eukaryota` (`L104–105`, `L147–156`) lumps host Metazoa, diet/plants, Fungi, and eukaryotic parasites into a single Top-10 TPM list; `Viruses` (`L102`) misses viral calls if `domain` holds an ICTV realm (e.g., `Riboviria`) rather than `Viruses`, and drops `other sequences`/`artificial sequences` (`TaxID 32630` vectors); `L130` truncates `"Dominant Kingdoms"` to `head -n 5`; `L47`/`L118` (`nt_val == 0 && nr_val == 0`) conflate missing hits with `bitscore == 0`. Notably, `parse_mNGS.top10.awk` L95 formats its sort key as `%f` before `sort -rn` (avoiding the scientific-notation sort failure present in `E-summary.pbs` L175 `sort -t$'\t' -nr -k5,5`), though `kallisto` TPM still inflates short 300–400 bp contigs over multi-kb pathogen contigs.
3. **`X-check-sex` host catalog & HLA/MHC augmentation (`config` L38–54; `X-check-sex.pbs` L59–78):**
   - `config` L38–48 defines **11 hosts** (5 ZW birds, 6 XY mammals): **2 assemblies (`Equus_caballus` L40 `[Chr+X+Mito]`, `Psittacula_echo` L44 `[Chr+Z+Mito]`) lack a Y/W chromosome completely**, and **4 (`Eolophus_roseicapilla` L39, `Nymphicus_hollandicus` L43, `Pteropus_alecto` L45, `Rousettus_aegyptiacus` L46) are marked `[Unknown]`** with unplaced sex scaffolds—requiring autosomal depth normalization ($D_{\text{sex}}/D_{\text{auto}}$) or explicit `sex_check_supported: false`.
   - `config` L42 (`Homo_sapiens`: `T2T-CHM13v2.0 + IPD-IMGT-HLA (v3.55) + Mito`) and L47 (`Sus_scrofa`: `Sscrofa11.1 + IPD-MHC (v3.12)`) encode a valuable **HLA/MHC allele augmentation heuristic** omitted from `01_` §4 that prevents divergent host MHC/HLA haplotypes from escaping Bowtie2 depletion.
   - `X-check-sex.pbs` L61–62 leaves `x_reads` and `y_reads` uninitialized, ensuring any sample whose `chrX`/`chrY` accessions are absent from `host-mapping-report.log` evaluates `0/1 = 0.00 -> "Male"`.
4. **`metacoxi` filters & discarded TaxID metadata (`A-filter.pbs` L187–243; `title.metacoxi.txt` L1; `metacoxi.sum.sh` L24–29):**
   - Beyond `$7>0` (dropping minus-strand-only hits) and header leakage, `A-filter.pbs` L188 (`--end-to-end --no-mixed --no-discordant`) blocks divergent wildlife COI haplotypes; L208–209 (`$5>5`, `$6>50`) permit ~51 bp conserved fragments; L210 (`sort -t$'\t' -g -k2,2`) sorts ascending (placing `#ID` first), while `metacoxi.sum.sh` L26 outputs in unsorted AWK hash order; and L235 (`print $26, $2`) **discards `Species_Taxid` (col 27), higher-rank TaxIDs (cols 15–25), `MitochondrialGeneticCode` (col 28), and `host` (col 31)** already joined in `metacoxi_coverage.filtered.processed.txt`.
5. **`v2.1_lineage.py` edge cases:** Consolidated in §6.2 item 7 above.

---

### 6.4 Retained Cross-Track Disagreements & Open Empirical Uncertainties

In accordance with Phase 0 policy, genuine design disagreements between Tracks 2–4 and unresolved empirical questions are explicitly preserved for Phase 1 benchmarking and human sign-off rather than collapsed into artificial consensus:

1. **Human `HPRC_db` Kraken2 gating in `--mode clinical` (`02_` §1.3.2 vs `03_` FM-B3):** Track 2 proposes `--confidence >= 0.25` with a competitive fungal/parasite k-mer check; Track 3 specifies `--minimum-hit-groups 3` (minimizer dispersion).
2. **Host-depletion alignment strategy for `clinical × rna` (`02_` §1.3.2 vs `03_` FM-B3):** Track 2 recommends `Hostile` (`Bowtie2`, masked T2T-CHM13v2.0 + HLA) as primary; Track 3 warns that `--end-to-end` leaks exon–exon spliced host mRNA and proposes splice-aware (`HISAT2`/`STAR`) alignment or `--very-sensitive-local` gated on `aligned_len >= 0.65 * read_len` (`>= 50 bp`).
3. **Near-best bitscore window formulation (`02_` §2.4 vs `03_` FM-A2/B1/E2):** Track 2 specifies a continuous bounded margin $\Delta B = \min(150, \max(15, 0.10 \cdot B_{\max}))$; Track 3 uses tiered relative cutoffs (`0.99×` for exact-tie LCA, `0.95×` housekeeping, `0.90×` standard, `0.85×` wildlife host-exon bleed).
4. **Ribo-depletion engine & failure thresholds (`02_` §1.4.1 vs `03_` FM-A1/D4):** Track 2 selects `RiboDetector` primary (`SortMeRNA` fallback) with `host_rRNA_pct > 50%` (warn) / `> 75%` (fail); Track 3 frames `SortMeRNA` with `rrna_fraction >= 0.50` (warn) / `>= 0.70` (fail) plus minimum effective non-rRNA read floors.
5. **Conserved-marker (`16S`/`18S`/`ITS`) species promotion (`02_` §2.5 vs `03_` FM-A1):** Track 2 strictly caps rRNA-only calls at `Genus`/`Family`; Track 3 permits a `species` call if corroborated by non-rRNA genomic contigs **or** `pident >= 99.5%` across full-length V1–V9 / ITS1–ITS2 with strict species LCA agreement.
6. **Retained Gadi & legacy deployment uncertainties:** Contents of `/g/data/xb25/SiftDx/scripts/` (e.g., whether an external `orf_map` script exists); exact `TaxDump` / `taxonomy_20251010` schema and `MetaCOXI_Taxonomy_Metadata.tsv` col 1/26 formatting; `samtools 1.6` multi-threaded coordinate-sort ordering of unmapped `(*, 0)` pairs fed to `samtools fastq -n`; and live NCI Gadi queue/Nextflow `pbspro` directive behavior.
