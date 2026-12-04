"""Typer CLI entrypoint exposing all 8 pathogen-disco v2.0 subcommands."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Annotated, Any

import typer
import yaml
from polars.exceptions import PolarsError
from pydantic import ValidationError

from pathogen_disco.accounting.gadi_su import run_accounting
from pathogen_disco.consensus.batch_qc import run_batch_qc
from pathogen_disco.consensus.decision_engine import run_consensus
from pathogen_disco.consensus.orf_map import run_build_orf_map
from pathogen_disco.consensus.query_hits import query_hits
from pathogen_disco.consensus.shadow_audit import run_shadow_audit
from pathogen_disco.preflight.checks import run_preflight
from pathogen_disco.qc import run_qc_host
from pathogen_disco.reporting.exporter import run_report
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.manifest import HostSpec
from pathogen_disco.schemas.reports import ContigDecisionsMode

app = typer.Typer(
    name="pathogen-disco",
    no_args_is_help=True,
    help="pathogen-disco v2.0 core analytical CLI",
)


@contextmanager
def _cli_error_boundary() -> Iterator[None]:
    try:
        yield
    except SchemaValidationError as exc:
        typer.echo(f"Schema validation error: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except (
        ValidationError,
        ValueError,
        FileNotFoundError,
        OSError,
        yaml.YAMLError,
        PolarsError,
    ) as exc:
        typer.echo(f"Error ({type(exc).__name__}): {exc}", err=True)
        raise typer.Exit(code=1) from exc


def _load_yaml_or_json_mapping(path: Path) -> dict[str, Any]:
    loaded = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(loaded, dict):
        raise ValueError(f"Expected mapping object in {path}")
    return loaded


def _load_optional_run_config(path: Path | None) -> RunConfig | None:
    if path is None:
        return None
    return RunConfig.model_validate(_load_yaml_or_json_mapping(path))


@app.command("preflight")
def preflight_cmd(
    samplesheet: Annotated[
        Path,
        typer.Option("--samplesheet", exists=False, help="Samplesheet CSV or TSV path."),
    ],
    manifest: Annotated[
        Path | None,
        typer.Option(
            "--manifest",
            "--db-manifest",
            "--db_manifest",
            help="Database manifest YAML/JSON (defaults to NCI Gadi site defaults).",
        ),
    ] = None,
    run_config: Annotated[
        Path | None,
        typer.Option("--run-config", "--run_config", help="RunConfig YAML/JSON file."),
    ] = None,
    mode: Annotated[
        RunMode | None,
        typer.Option("--mode", help="Analytical operating mode (clinical | wildlife)."),
    ] = None,
    input_type: Annotated[
        InputType | None,
        typer.Option("--input-type", "--input_type", help="Input nucleic acid (rna | dna)."),
    ] = None,
    host: Annotated[
        str | None,
        typer.Option("--host", help="Declared host key in manifest.hosts."),
    ] = None,
    specimen_class: Annotated[
        SpecimenClass | None,
        typer.Option(
            "--specimen-class",
            "--specimen_class",
            help="Specimen sterility class (sterile | non_sterile | unspecified).",
        ),
    ] = None,
    db_override: Annotated[
        Path | None,
        typer.Option(
            "--db-override", "--db_override", help="Key-granularity DB override YAML/JSON."
        ),
    ] = None,
    site_root: Annotated[
        str | None,
        typer.Option("--site-root", "--site_root", help="Override ${site_root} expansion base."),
    ] = None,
    check_gadi: Annotated[
        bool,
        typer.Option("--check-gadi", help="Run live nci_account and quota checks."),
    ] = False,
    gadi_project: Annotated[
        str | None,
        typer.Option("--gadi-project", "--gadi_project", help="NCI Gadi project code."),
    ] = None,
    gadi_storage_projects: Annotated[
        str | None,
        typer.Option(
            "--gadi-storage-projects",
            help="Plus-delimited mounted Gadi storage projects (e.g. gdata/xb25+gdata/on47).",
        ),
    ] = None,
    check_containers: Annotated[
        bool,
        typer.Option("--check-containers", help="Verify offline Singularity .sif images."),
    ] = False,
    singularity_cache_dir: Annotated[
        Path | None,
        typer.Option("--singularity-cache-dir", help="Singularity .sif cache directory."),
    ] = None,
    jobfs_budget_gb: Annotated[
        float | None,
        typer.Option("--jobfs-budget-gb", help="Available $PBS_JOBFS budget in GB."),
    ] = None,
    stage_core_nt_to_jobfs: Annotated[
        bool,
        typer.Option("--stage-core-nt-to-jobfs", help="Allow staging core_nt to $PBS_JOBFS."),
    ] = False,
    check_lane_crosstalk: Annotated[
        bool,
        typer.Option(
            "--check-lane-crosstalk/--no-check-lane-crosstalk",
            help="Require flowcell_lane, i7_index, and i5_index completeness.",
        ),
    ] = True,
    strict_clinical_ntc: Annotated[
        bool,
        typer.Option(
            "--strict-clinical-ntc/--no-strict-clinical-ntc",
            help="Fail clinical preflight if no negative control row is present.",
        ),
    ] = True,
    out: Annotated[
        Path,
        typer.Option("--out", help="Output path for preflight_report.json."),
    ] = Path("preflight_report.json"),
    provenance_out: Annotated[
        Path,
        typer.Option("--provenance-out", help="Output path for frozen provenance.json."),
    ] = Path("provenance.json"),
) -> None:
    """Validate 2x2 configuration, manifest, samplesheet, FASTQs, and Gadi policies."""
    with _cli_error_boundary():
        exit_code, report = run_preflight(
            samplesheet=samplesheet,
            manifest_path=manifest,
            run_config_path=run_config,
            mode=mode,
            input_type=input_type,
            host=host,
            specimen_class=specimen_class,
            db_override_path=db_override,
            site_root=site_root,
            check_gadi=check_gadi,
            gadi_project=gadi_project,
            gadi_storage_projects=gadi_storage_projects,
            check_containers=check_containers,
            singularity_cache_dir=singularity_cache_dir,
            jobfs_budget_gb=jobfs_budget_gb,
            stage_core_nt_to_jobfs=stage_core_nt_to_jobfs,
            check_lane_crosstalk=check_lane_crosstalk,
            strict_clinical_ntc=strict_clinical_ntc,
            out_report=out,
            out_provenance=provenance_out,
        )
    if exit_code != 0:
        errs = report.get("errors", [])
        summary = "; ".join(str(e) for e in errs[:3]) if errs else f"see {out}"
        typer.echo(f"Preflight failed: {summary}", err=True)
    raise typer.Exit(code=exit_code)


@app.command("qc-host")
def qc_host_cmd(
    sample_id: Annotated[str, typer.Option("--sample-id", help="Sample identifier.")],
    mode: Annotated[RunMode, typer.Option("--mode", help="Analytical mode.")],
    input_type: Annotated[
        InputType,
        typer.Option("--input-type", "--input_type", help="Input nucleic acid."),
    ],
    host_spec: Annotated[
        Path | None,
        typer.Option("--host-spec", help="Optional HostSpec YAML/JSON file."),
    ] = None,
    manifest: Annotated[
        Path | None,
        typer.Option("--manifest", "--db-manifest", help="Optional DatabaseManifest YAML/JSON."),
    ] = None,
    host: Annotated[str | None, typer.Option("--host", help="Host name key.")] = None,
    metacoxi_pileup: Annotated[
        Path | None,
        typer.Option("--metacoxi-pileup", help="BBMap pileup.sh MetaCOXI coverage TSV."),
    ] = None,
    metacoxi_metadata: Annotated[
        Path | None,
        typer.Option("--metacoxi-metadata", help="MetaCOXI_Taxonomy_Metadata.tsv path."),
    ] = None,
    host_pileup: Annotated[
        Path | None,
        typer.Option("--host-pileup", help="Host reference pileup TSV for sex check."),
    ] = None,
    fastp_json: Annotated[
        Path | None,
        typer.Option("--fastp-json", help="fastp JSON QC report."),
    ] = None,
    rrna_stats: Annotated[
        Path | None,
        typer.Option("--rrna-stats", help="RiboDetector/SortMeRNA rRNA breakdown JSON/TSV."),
    ] = None,
    taxdump_dir: Annotated[
        Path | None,
        typer.Option("--taxdump-dir", help="NCBI TaxDump directory."),
    ] = None,
    coi_taxid_slice: Annotated[
        Path | None,
        typer.Option("--coi-taxid-slice", help="Optional COI lineage slice TSV."),
    ] = None,
    declared_sex: Annotated[
        str | None,
        typer.Option("--declared-sex", help="Declared sample biological sex."),
    ] = None,
    phix_removed: Annotated[
        int,
        typer.Option("--phix-removed", help="PhiX spike-in reads removed."),
    ] = 0,
    ercc_removed: Annotated[
        int,
        typer.Option("--ercc-removed", help="ERCC spike-in reads removed."),
    ] = 0,
    human_handler_reads_rpm: Annotated[
        float,
        typer.Option("--human-handler-reads-rpm", help="Human handler RPM in wildlife mode."),
    ] = 0.0,
    config: Annotated[
        Path | None,
        typer.Option("--config", help="Optional RunConfig YAML/JSON."),
    ] = None,
    out_dir: Annotated[
        Path | None,
        typer.Option("--out-dir", help="Output directory for QC artifacts."),
    ] = None,
    out_qc_json: Annotated[
        Path | None,
        typer.Option("--out-qc-json", help="Output path for host_qc.json."),
    ] = None,
    out_metacoxi_tsv: Annotated[
        Path | None,
        typer.Option("--out-metacoxi-tsv", help="Output path for metacoxi_summary.tsv."),
    ] = None,
    out_sex_tsv: Annotated[
        Path | None,
        typer.Option("--out-sex-tsv", help="Output path for sex_check.tsv."),
    ] = None,
    is_negative_control: Annotated[
        bool,
        typer.Option(
            "--is-negative-control/--no-is-negative-control",
            help="Mark sample as negative control (skip host COI mismatch alerts).",
        ),
    ] = False,
    is_positive_control: Annotated[
        bool,
        typer.Option(
            "--is-positive-control/--no-is-positive-control",
            help="Mark sample as positive control (skip host COI mismatch alerts).",
        ),
    ] = False,
    coi_blocklist: Annotated[
        Path | None,
        typer.Option("--coi-blocklist", help="Optional contaminated COI accession blocklist TSV."),
    ] = None,
) -> None:
    """Run MetaCOXI host profiling, XY/ZW sex-check, and RiboDepletionQC."""
    with _cli_error_boundary():
        loaded_host_spec = (
            HostSpec.model_validate(_load_yaml_or_json_mapping(host_spec))
            if host_spec is not None
            else None
        )
        loaded_config = _load_optional_run_config(config)
        run_qc_host(
            sample_id=sample_id,
            mode=mode,
            input_type=input_type,
            host_spec=loaded_host_spec,
            host_name=host,
            manifest_path=manifest,
            metacoxi_pileup=metacoxi_pileup,
            metacoxi_metadata=metacoxi_metadata,
            host_pileup=host_pileup,
            fastp_json=fastp_json,
            rrna_stats=rrna_stats,
            taxdump_dir=taxdump_dir,
            coi_taxid_slice=coi_taxid_slice,
            declared_sex=declared_sex,
            phix_removed=phix_removed,
            ercc_removed=ercc_removed,
            human_handler_reads_rpm=human_handler_reads_rpm,
            config=loaded_config,
            out_dir=out_dir,
            out_qc_json=out_qc_json,
            out_metacoxi_tsv=out_metacoxi_tsv,
            out_sex_tsv=out_sex_tsv,
            is_negative_control=is_negative_control,
            is_positive_control=is_positive_control,
            coi_blocklist=coi_blocklist,
        )


@app.command("build-orf-map")
def build_orf_map_cmd(
    sample_id: Annotated[str, typer.Option("--sample-id", help="Sample identifier.")],
    contigs: Annotated[
        Path | None,
        typer.Option("--contigs", help="Assembled contigs FASTA."),
    ] = None,
    prodigal_gff: Annotated[
        Path | None,
        typer.Option("--prodigal-gff", help="Prodigal GFF3 output."),
    ] = None,
    pyrodigal_gff: Annotated[
        Path | None,
        typer.Option("--pyrodigal-gff", help="Pyrodigal/Pyrodigal-gv GFF3 output."),
    ] = None,
    prodigal_faa: Annotated[
        Path | None,
        typer.Option("--prodigal-faa", help="Prodigal/Pyrodigal FAA protein FASTA."),
    ] = None,
    transdecoder_gff: Annotated[
        Path | None,
        typer.Option("--transdecoder-gff", help="TransDecoder GFF3 output."),
    ] = None,
    metaeuk_gff: Annotated[
        Path | None,
        typer.Option("--metaeuk-gff", help="MetaEuk GFF3 output."),
    ] = None,
    min_aa_len: Annotated[
        int,
        typer.Option("--min-aa-len", help="Minimum ORF amino acid length."),
    ] = 30,
    overlap_dedup_frac: Annotated[
        float,
        typer.Option(
            "--overlap-dedup-frac", help="Same-strand CDS overlap deduplication threshold."
        ),
    ] = 0.50,
    out: Annotated[
        Path,
        typer.Option("--out", help="Output Parquet path for 10-column orf_map."),
    ] = Path("orf_map.parquet"),
    out_tsv: Annotated[
        Path | None,
        typer.Option("--out-tsv", help="Optional TSV mirror of orf_map."),
    ] = None,
) -> None:
    """Generate 10-column orf_map.parquet with same-strand CDS deduplication."""
    with _cli_error_boundary():
        run_build_orf_map(
            sample_id=sample_id,
            contigs=contigs,
            prodigal_gff=prodigal_gff,
            pyrodigal_gff=pyrodigal_gff,
            prodigal_faa=prodigal_faa,
            transdecoder_gff=transdecoder_gff,
            metaeuk_gff=metaeuk_gff,
            min_aa_len=min_aa_len,
            overlap_dedup_frac=overlap_dedup_frac,
            out_parquet=out,
            out_tsv=out_tsv,
        )


def _load_tier1_watchlist_file(path: Path | None) -> list[int] | None:
    if path is None:
        return None
    if not path.exists():
        raise FileNotFoundError(f"Tier-1 watchlist file not found: {path}")
    if not path.is_file():
        raise ValueError(f"Tier-1 watchlist path is not a regular file: {path}")
    if path.suffix.lower() in {".yaml", ".yml", ".json"}:
        loaded = yaml.safe_load(path.read_text(encoding="utf-8-sig"))
        if isinstance(loaded, dict):
            entries = loaded.get("entries")
            if isinstance(entries, list):
                return [
                    int(e["taxid"])
                    for e in entries
                    if isinstance(e, dict) and e.get("taxid") is not None
                ]
            wl = loaded.get("tier1_watchlist")
            if isinstance(wl, dict) and isinstance(wl.get("entries"), list):
                return [
                    int(e["taxid"])
                    for e in wl["entries"]
                    if isinstance(e, dict) and e.get("taxid") is not None
                ]
        elif isinstance(loaded, list):
            out_ids: list[int] = []
            for item in loaded:
                if isinstance(item, int) and not isinstance(item, bool):
                    out_ids.append(item)
                elif isinstance(item, dict) and item.get("taxid") is not None:
                    out_ids.append(int(item["taxid"]))
            return out_ids
        raise ValueError(f"Unrecognized structured Tier-1 watchlist format in {path}")
    taxids: list[int] = []
    for raw_line in path.read_text(encoding="utf-8-sig").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        first_tok = line.split()[0].split(",")[0].strip()
        if first_tok.lower() in {"taxid", "taxon_id"}:
            continue
        taxids.append(int(first_tok))
    return taxids


@app.command("consensus")
def consensus_cmd(
    sample_id: Annotated[str, typer.Option("--sample-id", help="Sample identifier.")],
    mode: Annotated[RunMode, typer.Option("--mode", help="Analytical mode.")],
    input_type: Annotated[
        InputType,
        typer.Option("--input-type", "--input_type", help="Input nucleic acid."),
    ],
    specimen_class: Annotated[
        SpecimenClass,
        typer.Option("--specimen-class", "--specimen_class", help="Specimen sterility class."),
    ] = SpecimenClass.UNSPECIFIED,
    taxdump_dir: Annotated[
        Path | None,
        typer.Option("--taxdump-dir", help="NCBI TaxDump directory."),
    ] = None,
    taxonomy_tsv: Annotated[
        Path | None,
        typer.Option("--taxonomy-tsv", help="Optional flattened taxonomy TSV."),
    ] = None,
    ictv_vmr: Annotated[
        Path | None,
        typer.Option("--ictv-vmr", help="Optional ICTV VMR table."),
    ] = None,
    manifest: Annotated[
        Path | None,
        typer.Option("--manifest", "--db-manifest", help="Optional DatabaseManifest YAML/JSON."),
    ] = None,
    tier1_watchlist: Annotated[
        Path | None,
        typer.Option(
            "--tier1-watchlist", help="Optional Tier-1 TaxID watchlist file (TXT/TSV/YAML/JSON)."
        ),
    ] = None,
    cdd_id_table: Annotated[
        Path | None,
        typer.Option("--cdd-id-table", help="Optional NCBI cddid_all.tbl[.gz] mapping table."),
    ] = None,
    blast: Annotated[
        list[Path] | None,
        typer.Option("--blast", help="14-column BLASTn outfmt 6 path (repeatable)."),
    ] = None,
    diamond: Annotated[
        list[Path] | None,
        typer.Option(
            "--diamond",
            help="13-column DIAMOND outfmt 6 path (repeatable; auto-classified as blastp or blastx).",
        ),
    ] = None,
    diamond_blastp: Annotated[
        list[Path] | None,
        typer.Option(
            "--diamond-blastp", help="13-column DIAMOND blastp outfmt 6 path (repeatable)."
        ),
    ] = None,
    diamond_blastx: Annotated[
        list[Path] | None,
        typer.Option(
            "--diamond-blastx", help="13-column DIAMOND blastx outfmt 6 path (repeatable)."
        ),
    ] = None,
    contigs: Annotated[
        Path | None,
        typer.Option(
            "--contigs",
            "--contigs-fasta",
            help="Assembled contigs FASTA for viral/pathogen contig extraction.",
        ),
    ] = None,
    orf_map: Annotated[
        Path | None,
        typer.Option("--orf-map", help="10-column orf_map.parquet or TSV."),
    ] = None,
    cdd: Annotated[
        list[Path] | None,
        typer.Option("--cdd", help="8-column CDD rpsblast path (repeatable)."),
    ] = None,
    amrfinder: Annotated[
        Path | None,
        typer.Option("--amrfinder", help="NCBI AMRFinderPlus TSV."),
    ] = None,
    univec: Annotated[
        Path | None,
        typer.Option("--univec", help="UniVec_Core alignment TSV."),
    ] = None,
    repeat_screen: Annotated[
        Path | None,
        typer.Option("--repeat-screen", help="RepeatMasker/Dfam repeat screen TSV."),
    ] = None,
    contaminant_blocklist: Annotated[
        Path | None,
        typer.Option("--contaminant-blocklist", help="Contaminant accession blocklist TSV."),
    ] = None,
    rdna_tags: Annotated[
        Path | None,
        typer.Option("--rdna-tags", help="rDNA/rRNA marker tag TSV."),
    ] = None,
    abundance: Annotated[
        Path | None,
        typer.Option("--abundance", help="Per-contig abundance TSV/Parquet."),
    ] = None,
    per_base_coverage: Annotated[
        Path | None,
        typer.Option("--per-base-coverage", help="Per-window coverage TSV/Parquet."),
    ] = None,
    unassembled: Annotated[
        Path | None,
        typer.Option("--unassembled", help="Unassembled read-level evidence TSV/Parquet."),
    ] = None,
    host_autosomal_median_depth: Annotated[
        float | None,
        typer.Option("--host-autosomal-median-depth", help="Host autosomal median depth."),
    ] = None,
    expected_host_class: Annotated[
        str | None,
        typer.Option("--expected-host-class", help="Expected host taxonomic class."),
    ] = None,
    raw_read_pairs: Annotated[
        int,
        typer.Option("--raw-read-pairs", help="Total raw read pairs."),
    ] = 0,
    nonhost_read_pairs: Annotated[
        int,
        typer.Option("--nonhost-read-pairs", help="Non-host read pairs."),
    ] = 0,
    config: Annotated[
        Path | None,
        typer.Option("--config", help="Optional RunConfig YAML/JSON."),
    ] = None,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for consensus decisions."),
    ] = Path("consensus_out"),
) -> None:
    """Run deterministic weighted TaxID-DAG LCA consensus and artifact guards."""
    with _cli_error_boundary():
        loaded_config = _load_optional_run_config(config)
        loaded_wl = _load_tier1_watchlist_file(tier1_watchlist)
        run_consensus(
            sample_id=sample_id,
            mode=mode,
            input_type=input_type,
            specimen_class=specimen_class,
            taxdump_dir=taxdump_dir,
            taxonomy_tsv=taxonomy_tsv,
            ictv_vmr=ictv_vmr,
            blast_paths=blast or [],
            diamond_paths=diamond or [],
            diamond_blastp_paths=diamond_blastp or [],
            diamond_blastx_paths=diamond_blastx or [],
            contigs_path=contigs,
            orf_map_path=orf_map,
            cdd_paths=cdd or [],
            amrfinder_path=amrfinder,
            univec_path=univec,
            repeat_screen_path=repeat_screen,
            contaminant_blocklist_path=contaminant_blocklist,
            rdna_tags_path=rdna_tags,
            abundance_path=abundance,
            per_base_coverage_path=per_base_coverage,
            unassembled_path=unassembled,
            host_autosomal_median_depth=host_autosomal_median_depth,
            expected_host_class=expected_host_class,
            raw_read_pairs=raw_read_pairs,
            nonhost_read_pairs=nonhost_read_pairs,
            config=loaded_config,
            out_dir=out_dir,
            manifest_path=manifest,
            tier1_watchlist_taxids=loaded_wl,
            cdd_id_table_path=cdd_id_table,
        )


@app.command("batch-qc")
def batch_qc_cmd(
    batch_id: Annotated[str, typer.Option("--batch-id", help="Batch identifier.")],
    mode: Annotated[RunMode, typer.Option("--mode", help="Analytical mode.")],
    taxon_summaries: Annotated[
        list[Path] | None,
        typer.Option(
            "--taxon-summaries", help="Per-sample TaxonSummaryCall JSON/Parquet (repeatable)."
        ),
    ] = None,
    qc_statuses: Annotated[
        list[Path] | None,
        typer.Option("--qc-statuses", help="Per-sample QCStatus JSON (repeatable)."),
    ] = None,
    sample_contexts: Annotated[
        list[Path] | None,
        typer.Option("--sample-contexts", help="Per-sample SampleContext JSON (repeatable)."),
    ] = None,
    batch_manifest: Annotated[
        Path | None,
        typer.Option("--batch-manifest", "--batch_manifest", help="Batch manifest TSV/CSV/JSON."),
    ] = None,
    ani_matrix: Annotated[
        Path | None,
        typer.Option("--ani-matrix", help="Pairwise donor/recipient ANI matrix TSV."),
    ] = None,
    allow_partial_batch: Annotated[
        bool,
        typer.Option(
            "--allow-partial-batch",
            "--allow_partial_batch",
            help="Allow batch completion with failed non-NTC samples flagged incomplete.",
        ),
    ] = False,
    config: Annotated[
        Path | None,
        typer.Option("--config", help="Optional RunConfig YAML/JSON."),
    ] = None,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for batch-qc outputs."),
    ] = Path("batch_qc_out"),
) -> None:
    """Evaluate NTC/decontam ratios, raw-read index-hopping bleed + ANI, and cohort QC."""
    with _cli_error_boundary():
        loaded_config = _load_optional_run_config(config)
        run_batch_qc(
            batch_id=batch_id,
            mode=mode,
            taxon_summary_paths=taxon_summaries or [],
            qc_status_paths=qc_statuses or [],
            sample_context_paths=sample_contexts or [],
            batch_manifest_path=batch_manifest,
            ani_matrix_path=ani_matrix,
            allow_partial_batch=allow_partial_batch,
            config=loaded_config,
            out_dir=out_dir,
        )


@app.command("report")
def report_cmd(
    taxon_summaries: Annotated[
        list[Path] | None,
        typer.Option("--taxon-summaries", help="TaxonSummaryCall JSON/Parquet paths (repeatable)."),
    ] = None,
    contig_decisions: Annotated[
        list[Path] | None,
        typer.Option(
            "--contig-decisions", help="ContigDecisionRecord JSON/Parquet paths (repeatable)."
        ),
    ] = None,
    qc_statuses: Annotated[
        list[Path] | None,
        typer.Option("--qc-statuses", help="QCStatus JSON paths (repeatable)."),
    ] = None,
    sample_contexts: Annotated[
        list[Path] | None,
        typer.Option("--sample-contexts", help="SampleContext JSON paths (repeatable)."),
    ] = None,
    provenance: Annotated[
        Path | None,
        typer.Option("--provenance", help="Frozen provenance.json path."),
    ] = None,
    batch_qc: Annotated[
        Path | None,
        typer.Option(
            "--batch-qc",
            "--batch-qc-summary",
            help="Optional batch_qc_summary.json path.",
        ),
    ] = None,
    contig_decisions_mode: Annotated[
        ContigDecisionsMode,
        typer.Option(
            "--contig-decisions-mode",
            help="Contig decisions embedded in sample_report.json (none | featured | all).",
        ),
    ] = ContigDecisionsMode.FEATURED,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for HTML/JSON/TSV reports."),
    ] = Path("report_out"),
) -> None:
    """Export minimalist light-mode Arial HTML, JSON, cohort dashboard, and TSV reports."""
    with _cli_error_boundary():
        run_report(
            taxon_summary_paths=taxon_summaries or [],
            contig_decision_paths=contig_decisions or [],
            qc_status_paths=qc_statuses or [],
            sample_context_paths=sample_contexts or [],
            provenance_path=provenance,
            batch_qc_path=batch_qc,
            out_dir=out_dir,
            contig_decisions_mode=contig_decisions_mode,
        )


@app.command("accounting")
def accounting_cmd(
    trace: Annotated[Path, typer.Option("--trace", help="Nextflow trace.txt path.")],
    qstat_json: Annotated[
        list[Path] | None,
        typer.Option("--qstat-json", help="PBS qstat -xf -F json output (repeatable)."),
    ] = None,
    nci_account_before: Annotated[
        Path | None,
        typer.Option("--nci-account-before", help="Pre-run nci_account output."),
    ] = None,
    nci_account_after: Annotated[
        Path | None,
        typer.Option("--nci-account-after", help="Post-run nci_account output."),
    ] = None,
    gadi_project: Annotated[
        str | None,
        typer.Option("--gadi-project", "--gadi_project", help="NCI Gadi project code."),
    ] = None,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for SU accounting reports."),
    ] = Path("accounting_out"),
) -> None:
    """Summarize Nextflow trace.txt, PBS qstat -xf JSON, and NCI SU utilization."""
    with _cli_error_boundary():
        run_accounting(
            trace_path=trace,
            qstat_json_paths=qstat_json or [],
            nci_account_before=nci_account_before,
            nci_account_after=nci_account_after,
            gadi_project=gadi_project,
            out_dir=out_dir,
        )


@app.command("shadow-audit")
def shadow_audit_cmd(
    v1_summary: Annotated[
        list[Path] | None,
        typer.Option("--v1-summary", help="Legacy v1.3.1 pipeline-summary/top10 TSV (repeatable)."),
    ] = None,
    v2_report: Annotated[
        list[Path] | None,
        typer.Option("--v2-report", help="v2.0 sample_report.json path (repeatable)."),
    ] = None,
    sample_id: Annotated[
        str | None,
        typer.Option("--sample-id", help="Optional sample filter."),
    ] = None,
    out_dir: Annotated[
        Path,
        typer.Option("--out-dir", help="Output directory for shadow delta reports."),
    ] = Path("shadow_audit_out"),
) -> None:
    """Compare v1.3.1 legacy calls against v2.0 sample_report.json calls."""
    with _cli_error_boundary():
        run_shadow_audit(
            v1_summary_paths=v1_summary or [],
            v2_report_paths=v2_report or [],
            sample_id=sample_id,
            out_dir=out_dir,
        )


@app.command("query-hits")
def query_hits_cmd(
    contig: Annotated[
        list[str] | None,
        typer.Option(
            "--contig",
            help="Target contig ID (repeatable; resolves split daughters to parent contig).",
        ),
    ] = None,
    taxon: Annotated[
        str | None,
        typer.Option(
            "--taxon",
            help="Case-insensitive substring match against final_name/ictv_binomial/subgenus in contig_calls.",
        ),
    ] = None,
    taxid: Annotated[
        int | None,
        typer.Option(
            "--taxid",
            help="NCBI TaxID filter (matches contig_calls.final_taxid or evidence staxids).",
        ),
    ] = None,
    evidence_dir: Annotated[
        Path | None,
        typer.Option(
            "--evidence-dir",
            help="Results/evidence/consensus directory for auto-discovery.",
        ),
    ] = None,
    blastn: Annotated[
        list[Path] | None,
        typer.Option(
            "--blastn", "--blast", help="BLASTn evidence Parquet/TSV/TSV.GZ (repeatable)."
        ),
    ] = None,
    blastp: Annotated[
        list[Path] | None,
        typer.Option(
            "--blastp",
            "--diamond-blastp",
            help="DIAMOND blastp evidence Parquet/TSV/TSV.GZ (repeatable).",
        ),
    ] = None,
    blastx: Annotated[
        list[Path] | None,
        typer.Option(
            "--blastx",
            "--diamond-blastx",
            help="DIAMOND blastx evidence Parquet/TSV/TSV.GZ (repeatable).",
        ),
    ] = None,
    cdd: Annotated[
        list[Path] | None,
        typer.Option(
            "--cdd",
            "--rpsblast-cdd",
            help="CDD rpsblast evidence Parquet/TSV/TSV.GZ (repeatable).",
        ),
    ] = None,
    contig_calls: Annotated[
        Path | None,
        typer.Option("--contig-calls", help="Optional contig_calls.parquet/tsv/tsv.gz path."),
    ] = None,
    orf_map: Annotated[
        Path | None,
        typer.Option("--orf-map", help="Optional orf_map.parquet/tsv/tsv.gz path."),
    ] = None,
    db: Annotated[
        list[str] | None,
        typer.Option(
            "--db",
            help="DB filter: all|blastn|blastp|blastx|cdd (repeatable or comma-separated).",
        ),
    ] = None,
    output_format: Annotated[
        str,
        typer.Option("--format", help="Output format: table | json | tsv."),
    ] = "table",
    limit: Annotated[
        int,
        typer.Option("--limit", help="Maximum rows to emit (0 = unlimited)."),
    ] = 50,
) -> None:
    """Query BLASTn, DIAMOND, and CDD alignment hits by contig, taxon, or taxid."""
    with _cli_error_boundary():
        _rows, rendered = query_hits(
            contigs=contig or [],
            taxon=taxon,
            taxid=taxid,
            evidence_dir=evidence_dir,
            blastn_paths=blastn or [],
            blastp_paths=blastp or [],
            blastx_paths=blastx or [],
            cdd_paths=cdd or [],
            contig_calls_path=contig_calls,
            orf_map_path=orf_map,
            db=db,
            output_format=output_format,
            limit=limit,
        )
    typer.echo(rendered, nl=False)


if __name__ == "__main__":
    app()
