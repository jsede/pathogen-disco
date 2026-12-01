"""Shared opaque-box E2E test fixtures, CLI runners, and synthetic input builders."""

from __future__ import annotations

import contextlib
import csv
import gzip
import hashlib
import importlib
import json
import os
import re
import subprocess
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import polars as pl
import pytest
import typer.testing
import yaml

PACKAGE_ROOT = Path(__file__).resolve().parents[2]
REPO_ROOT = PACKAGE_ROOT.parent.parent
DOCS_AUDIT_DIR = REPO_ROOT / "docs" / "audit"
BASE_SCRIPTS_DIR = REPO_ROOT / "Base_scripts"

BLAST_OUTFMT6_COLS: tuple[str, ...] = (
    "qseqid",
    "qlen",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "staxids",
    "sskingdoms",
)

DIAMOND_OUTFMT6_COLS: tuple[str, ...] = (
    "qseqid",
    "qlen",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "staxids",
)

CDD_OUTFMT6_COLS: tuple[str, ...] = (
    "qseqid",
    "qstart",
    "qend",
    "sseqid",
    "stitle",
    "evalue",
    "bitscore",
    "pident",
)

ORF_MAP_COLS: tuple[str, ...] = (
    "orf_id",
    "prodigal_id",
    "parent_contig",
    "orf_number",
    "start",
    "end",
    "strand",
    "nt_length",
    "aa_length_est",
    "retained_for_diamond",
)

PILEUP_COLS: tuple[str, ...] = (
    "#ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
)

METACOXI_METADATA_FULL_COLS: tuple[str, ...] = (
    "Accession",
    "Sequence_Length",
    "Kingdom",
    "Kingdom_Taxid",
    "Phylum",
    "Phylum_Taxid",
    "Class",
    "Class_Taxid",
    "Order",
    "Order_Taxid",
    "Family",
    "Family_Taxid",
    "Genus",
    "Genus_Taxid",
    "Species",
    "Species_Taxid",
    "MitochondrialGeneticCode",
    "country",
    "country_address",
    "host",
    "collection_year",
    "collection_complete_date",
    "geographical_coordinates",
    "RetrievalLink",
    "Provenance_DB",
)

TRACE_COLS: tuple[str, ...] = (
    "task_id",
    "hash",
    "native_id",
    "name",
    "status",
    "exit",
    "submit",
    "start",
    "complete",
    "duration",
    "realtime",
    "%cpu",
    "peak_rss",
    "peak_vmem",
    "rchar",
    "wchar",
)

V1_SUMMARY_65_COLS: tuple[str, ...] = (
    "contig_id",
    "flag",
    "coverage",
    "length",
    "reads_avg_fold",
    "reads_length_reads",
    "reads_plus_reads",
    "tpm_length_kal",
    "tpm_eff_length",
    "tpm_est_counts",
    "tpm_tpm",
    "nt_qlen",
    "nt_sseqid",
    "nt_stitle",
    "nt_pident",
    "nt_aln_len",
    "nt_evalue",
    "nt_bitscore",
    "nt_staxid",
    "nt_bits_per_bp",
    "nr_qlen",
    "nr_sseqid",
    "nr_stitle",
    "nr_pident",
    "nr_aln_len_aa",
    "nr_evalue",
    "nr_bitscore",
    "nr_staxid",
    "nr_bits_per_kbp",
    "nr_bits_per_bp",
    "nt_taxid",
    "nt_k",
    "nt_p",
    "nt_c",
    "nt_o",
    "nt_f",
    "nt_g",
    "nt_s",
    "nr_taxid",
    "nr_k",
    "nr_p",
    "nr_c",
    "nr_o",
    "nr_f",
    "nr_g",
    "nr_s",
    "lineage_consolidated",
    "hit_source",
    "hit_sseqid",
    "hit_stitle",
    "hit_staxid",
    "hit_bitscore",
    "hit_evalue",
    "hit_pident",
    "hit_qlen",
    "hit_bits_per_bp",
    "hit_k",
    "hit_p",
    "hit_c",
    "hit_o",
    "hit_f",
    "hit_g",
    "hit_s",
    "hit_name",
    "lineage_consolidated_hit",
)


@dataclass(frozen=True)
class CLIResult:
    """Result returned from opaque-box CLI invocations."""

    exit_code: int
    stdout: str
    stderr: str
    output: str
    command: tuple[str, ...]


@contextlib.contextmanager
def _pushd(target: Path | None) -> Iterator[None]:
    if target is None:
        yield
        return
    prev = Path.cwd()
    os.chdir(target)
    try:
        yield
    finally:
        os.chdir(prev)


def run_cli(
    args: Sequence[str],
    cwd: Path | None = None,
    env: Mapping[str, str] | None = None,
) -> CLIResult:
    """Invoke the public `pathogen_disco.cli:app` entrypoint via Typer CliRunner."""
    cli_module = importlib.import_module("pathogen_disco.cli")
    app = cli_module.app
    runner = typer.testing.CliRunner()
    merged_env = dict(env) if env is not None else None
    with _pushd(cwd):
        result = runner.invoke(app, list(args), env=merged_env)
    try:
        stderr_text = result.stderr
    except ValueError:
        stderr_text = ""
    if result.exception is not None and not isinstance(result.exception, SystemExit):
        stderr_text = f"{stderr_text}\n{result.exception!r}".strip()
    combined = f"{result.stdout}\n{stderr_text}".strip()
    return CLIResult(
        exit_code=result.exit_code,
        stdout=result.stdout,
        stderr=stderr_text,
        output=combined,
        command=("pathogen-disco", *args),
    )


def run_cli_subprocess(
    args: Sequence[str],
    cwd: Path | None = None,
    env: Mapping[str, str] | None = None,
    timeout: int = 60,
) -> CLIResult:
    """Invoke `uv run pathogen-disco <args>` in a clean subprocess."""
    merged_env = os.environ.copy()
    if env is not None:
        merged_env.update(env)
    proc = subprocess.run(
        ["uv", "run", "pathogen-disco", *args],
        cwd=cwd or PACKAGE_ROOT,
        env=merged_env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    combined = f"{proc.stdout}\n{proc.stderr}".strip()
    return CLIResult(
        exit_code=proc.returncode,
        stdout=proc.stdout,
        stderr=proc.stderr,
        output=combined,
        command=("uv", "run", "pathogen-disco", *args),
    )


@pytest.fixture
def cli_runner() -> Any:
    """Provide the opaque-box `run_cli` helper as a pytest fixture."""
    return run_cli


def sha256_file(path: Path) -> str:
    """Compute hex SHA-256 digest for a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_taxdump(
    out_dir: Path,
    nodes: Sequence[tuple[int, int, str]],
    names: Sequence[tuple[int, str, str]] | None = None,
    merged: Sequence[tuple[int, int]] = (),
    delnodes: Sequence[int] = (),
) -> Path:
    """Write minimal NCBI TaxDump `.dmp` files (`\\t|\\t` delimited)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "nodes.dmp").open("w", encoding="utf-8") as fh:
        for tax_id, parent_id, rank in nodes:
            fh.write(f"{tax_id}\t|\t{parent_id}\t|\t{rank}\t|\t\t|\t0\t|\n")

    name_rows = (
        list(names)
        if names is not None
        else [(tax_id, f"Taxon_{tax_id}", "scientific name") for tax_id, _, _ in nodes]
    )
    with (out_dir / "names.dmp").open("w", encoding="utf-8") as fh:
        for tax_id, name_txt, name_class in name_rows:
            fh.write(f"{tax_id}\t|\t{name_txt}\t|\t\t|\t{name_class}\t|\n")

    with (out_dir / "merged.dmp").open("w", encoding="utf-8") as fh:
        for old_id, new_id in merged:
            fh.write(f"{old_id}\t|\t{new_id}\t|\n")

    with (out_dir / "delnodes.dmp").open("w", encoding="utf-8") as fh:
        for del_id in delnodes:
            fh.write(f"{del_id}\t|\n")
    return out_dir


def write_default_clinical_taxdump(out_dir: Path) -> Path:
    """Write a compact realistic TaxDump covering viruses, bacteria, fungi, parasites, and hosts."""
    nodes: list[tuple[int, int, str]] = [
        (1, 1, "no rank"),
        (10239, 1, "acellular root"),
        (2559587, 10239, "realm"),
        (11118, 2559587, "family"),
        (694002, 11118, "genus"),
        (3406825, 694002, "species"),
        (11050, 2559587, "family"),
        (11051, 11050, "genus"),
        (11072, 11051, "species"),
        (11158, 2559587, "family"),
        (11157, 11158, "no rank"),
        (3052225, 11158, "genus"),
        (928303, 3052225, "species"),
        (178830, 2559587, "family"),
        (178822, 178830, "no rank"),
        (186762, 178830, "species"),
        (2732007, 10239, "realm"),
        (10508, 2732007, "family"),
        (10509, 10508, "genus"),
        (10535, 10509, "species"),
        (10357, 2732007, "family"),
        (10359, 10357, "species"),
        (10847, 10239, "species"),
        (11308, 2559587, "family"),
        (11320, 11308, "species"),
        (131567, 1, "cellular root"),
        (2, 131567, "domain"),
        (1224, 2, "phylum"),
        (543, 1224, "family"),
        (561, 543, "genus"),
        (562, 561, "species"),
        (620, 543, "genus"),
        (623, 620, "species"),
        (590, 543, "genus"),
        (28901, 590, "species"),
        (544, 543, "genus"),
        (546, 544, "species"),
        (570, 543, "genus"),
        (573, 570, "species"),
        (547, 543, "genus"),
        (550, 547, "species"),
        (158836, 547, "species"),
        (1239, 2, "phylum"),
        (1301, 1239, "genus"),
        (1313, 1301, "species"),
        (1279, 1239, "genus"),
        (1280, 1279, "species"),
        (329, 1224, "species"),
        (485, 1224, "species"),
        (1747, 2, "species"),
        (2759, 131567, "domain"),
        (4751, 2759, "kingdom"),
        (5475, 4751, "genus"),
        (5476, 5475, "species"),
        (5482, 5475, "species"),
        (5207, 4751, "species"),
        (746128, 4751, "species"),
        (5794, 2759, "phylum"),
        (5820, 5794, "genus"),
        (5833, 5820, "species"),
        (5811, 5794, "species"),
        (5865, 5794, "species"),
        (33208, 2759, "kingdom"),
        (40674, 33208, "class"),
        (9606, 40674, "species"),
        (9402, 40674, "species"),
        (59463, 40674, "species"),
        (9823, 40674, "species"),
        (8782, 33208, "class"),
        (8843, 8782, "species"),
        (33090, 2759, "kingdom"),
        (4530, 33090, "species"),
        (28384, 1, "no rank"),
        (32630, 28384, "species"),
    ]
    names: list[tuple[int, str, str]] = [
        (1, "root", "scientific name"),
        (10239, "Viruses", "scientific name"),
        (2559587, "Riboviria", "scientific name"),
        (11118, "Coronaviridae", "scientific name"),
        (694002, "Betacoronavirus", "scientific name"),
        (3406825, "Betacoronavirus pandemicum", "scientific name"),
        (11050, "Flaviviridae", "scientific name"),
        (11051, "Orthoflavivirus", "scientific name"),
        (11072, "Japanese encephalitis virus", "scientific name"),
        (11158, "Paramyxoviridae", "scientific name"),
        (11157, "Paramyxoviridae legacy", "scientific name"),
        (3052225, "Henipavirus", "scientific name"),
        (928303, "Hendra henipavirus", "scientific name"),
        (178830, "Bornaviridae", "scientific name"),
        (178822, "Bornaviridae legacy", "scientific name"),
        (186762, "Borna disease virus 1", "scientific name"),
        (2732007, "Varidnaviria", "scientific name"),
        (10508, "Adenoviridae", "scientific name"),
        (10509, "Mastadenovirus", "scientific name"),
        (10535, "Bat mastadenovirus", "scientific name"),
        (10357, "Orthoherpesviridae", "scientific name"),
        (10359, "Human betaherpesvirus 5", "scientific name"),
        (10847, "Enterobacteria phage phiX174", "scientific name"),
        (11308, "Orthomyxoviridae", "scientific name"),
        (11320, "Influenza A virus", "scientific name"),
        (131567, "cellular organisms", "scientific name"),
        (2, "Bacteria", "scientific name"),
        (1224, "Pseudomonadota", "scientific name"),
        (543, "Enterobacteriaceae", "scientific name"),
        (561, "Escherichia", "scientific name"),
        (562, "Escherichia coli", "scientific name"),
        (620, "Shigella", "scientific name"),
        (623, "Shigella flexneri", "scientific name"),
        (590, "Salmonella", "scientific name"),
        (28901, "Salmonella enterica", "scientific name"),
        (544, "Citrobacter", "scientific name"),
        (546, "Citrobacter freundii", "scientific name"),
        (570, "Klebsiella", "scientific name"),
        (573, "Klebsiella pneumoniae", "scientific name"),
        (547, "Enterobacter", "scientific name"),
        (550, "Enterobacter cloacae", "scientific name"),
        (158836, "Enterobacter hormaechei", "scientific name"),
        (1239, "Bacillota", "scientific name"),
        (1301, "Streptococcus", "scientific name"),
        (1313, "Streptococcus pneumoniae", "scientific name"),
        (1279, "Staphylococcus", "scientific name"),
        (1280, "Staphylococcus aureus", "scientific name"),
        (329, "Ralstonia pickettii", "scientific name"),
        (485, "Neisseria gonorrhoeae", "scientific name"),
        (1747, "Cutibacterium acnes", "scientific name"),
        (2759, "Eukaryota", "scientific name"),
        (4751, "Fungi", "scientific name"),
        (5475, "Candida", "scientific name"),
        (5476, "Candida albicans", "scientific name"),
        (5482, "Candida tropicalis", "scientific name"),
        (5207, "Cryptococcus neoformans", "scientific name"),
        (746128, "Aspergillus fumigatus", "scientific name"),
        (5794, "Apicomplexa", "scientific name"),
        (5833, "Plasmodium falciparum", "scientific name"),
        (5811, "Toxoplasma gondii", "scientific name"),
        (5865, "Babesia bovis", "scientific name"),
        (33208, "Metazoa", "scientific name"),
        (40674, "Mammalia", "scientific name"),
        (9606, "Homo sapiens", "scientific name"),
        (9402, "Pteropus alecto", "scientific name"),
        (59463, "Myotis lucifugus", "scientific name"),
        (9823, "Sus scrofa", "scientific name"),
        (8782, "Aves", "scientific name"),
        (8843, "Anser anser", "scientific name"),
        (33090, "Viridiplantae", "scientific name"),
        (4530, "Oryza sativa", "scientific name"),
        (28384, "other sequences", "scientific name"),
        (32630, "synthetic construct", "scientific name"),
    ]
    return write_taxdump(
        out_dir,
        nodes=nodes,
        names=names,
        merged=[(999001, 3406825)],
        delnodes=[888888],
    )


def write_taxonomy_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write pre-resolved taxonomy TSV (`taxid`, `domain`..`species`)."""
    cols = ["taxid", "domain", "phylum", "class", "order", "family", "genus", "species"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in cols})
    return path


def write_ictv_vmr_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write ICTV VMR crosswalk TSV."""
    cols = [
        "Realm",
        "Subrealm",
        "Kingdom",
        "Phylum",
        "Class",
        "Order",
        "Family",
        "Subfamily",
        "Genus",
        "Subgenus",
        "Species",
        "Exemplar",
        "Virus GENBANK accession",
        "NCBI_TaxID",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in cols})
    return path


def write_fastq_gz(
    path: Path,
    reads: Sequence[tuple[str, str, str]] | None = None,
    *,
    n_reads: int = 4,
    read_len: int = 150,
) -> Path:
    """Write a valid gzip-compressed FASTQ file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if reads is None:
        seq = ("ACGTACGTAC" * ((read_len // 10) + 1))[:read_len]
        qual = "I" * read_len
        reads = [(f"read_{i}", seq, qual) for i in range(1, n_reads + 1)]
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for read_id, seq, qual in reads:
            fh.write(f"@{read_id}\n{seq}\n+\n{qual}\n")
    return path


def write_samplesheet(
    path: Path,
    rows: Sequence[dict[str, Any]],
    *,
    delimiter: str = ",",
    fieldnames: Sequence[str] | None = None,
) -> Path:
    """Write a samplesheet CSV/TSV."""
    default_cols = [
        "sample_id",
        "fastq_1",
        "fastq_2",
        "batch_id",
        "mode",
        "input_type",
        "specimen_class",
        "host",
        "declared_sex",
        "flowcell_lane",
        "i7_index",
        "i5_index",
        "is_negative_control",
        "is_positive_control",
        "input_dna_rna_ng_ul",
    ]
    cols = list(fieldnames) if fieldnames is not None else default_cols
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in cols})
    return path


def create_dummy_db_tree(site_root: Path) -> dict[str, Any]:
    """Create minimal placeholder reference files under `site_root` with SHA-256 digests."""
    site_root.mkdir(parents=True, exist_ok=True)
    core_nt_dir = site_root / "core_nt"
    core_nt_dir.mkdir(parents=True, exist_ok=True)
    (core_nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")

    nr_file = site_root / "diamond" / "clustered_nr.dmnd"
    nr_file.parent.mkdir(parents=True, exist_ok=True)
    nr_file.write_bytes(b"DMND_STUB")

    kraken_dir = site_root / "kraken2" / "pluspf_20240319"
    kraken_dir.mkdir(parents=True, exist_ok=True)
    (kraken_dir / "hash.k2d").write_bytes(b"K2D")

    cdd_dir = site_root / "blast"
    cdd_dir.mkdir(parents=True, exist_ok=True)
    (cdd_dir / "Cdd.pal").write_text("TITLE Cdd\n", encoding="utf-8")

    taxdump_dir = write_default_clinical_taxdump(site_root / "taxdump")
    ictv_path = write_ictv_vmr_tsv(
        site_root / "ictv" / "VMR_MSL39_v4.tsv",
        [
            {
                "Realm": "Riboviria",
                "Family": "Coronaviridae",
                "Genus": "Betacoronavirus",
                "Species": "Betacoronavirus pandemicum",
                "NCBI_TaxID": "3406825",
            }
        ],
    )
    metacoxi_meta = write_metacoxi_metadata_tsv(
        site_root / "metacoxi" / "MetaCOXI_Taxonomy_Metadata.tsv",
        [
            {
                "Accession": "NC_012920_COI",
                "Kingdom": "Metazoa",
                "Phylum": "Chordata",
                "Class": "Mammalia",
                "Order": "Primates",
                "Family": "Hominidae",
                "Genus": "Homo",
                "Species": "Homo sapiens",
                "Species_Taxid": 9606,
                "MitochondrialGeneticCode": 2,
                "host": "Homo sapiens",
            }
        ],
    )
    human_bt2 = site_root / "hosts" / "Homo_sapiens"
    human_bt2.parent.mkdir(parents=True, exist_ok=True)
    (site_root / "hosts" / "Homo_sapiens.1.bt2").write_bytes(b"BT2")
    (site_root / "hosts" / "Anser_anser.1.bt2").write_bytes(b"BT2")
    (site_root / "hosts" / "Pteropus_alecto.1.bt2").write_bytes(b"BT2")

    return {
        "core_nt_dir": core_nt_dir,
        "core_nt_sha": sha256_file(core_nt_dir / "core_nt.nal"),
        "nr_file": nr_file,
        "nr_sha": sha256_file(nr_file),
        "kraken_dir": kraken_dir,
        "kraken_sha": sha256_file(kraken_dir / "hash.k2d"),
        "cdd_dir": cdd_dir,
        "cdd_sha": sha256_file(cdd_dir / "Cdd.pal"),
        "taxdump_dir": taxdump_dir,
        "ictv_path": ictv_path,
        "ictv_sha": sha256_file(ictv_path),
        "metacoxi_meta": metacoxi_meta,
        "metacoxi_sha": sha256_file(metacoxi_meta),
        "human_bt2_prefix": human_bt2,
    }


def write_manifest_yaml(
    path: Path,
    site_root: Path,
    *,
    use_site_root_var: bool = False,
    gadi_project: str = "on47",
    hosts: dict[str, Any] | None = None,
    databases: dict[str, Any] | None = None,
    taxonomy: dict[str, Any] | None = None,
    extra: dict[str, Any] | None = None,
) -> Path:
    """Write a `DatabaseManifest` v2.0 YAML populated against local dummy DB files."""
    refs = create_dummy_db_tree(site_root)
    prefix = "${site_root}" if use_site_root_var else str(site_root)

    default_hosts: dict[str, Any] = {
        "Homo_sapiens": {
            "host_taxid": 9606,
            "assembly": "T2T-CHM13v2.0",
            "accession": "GCF_009914755.1",
            "fcs_screened": True,
            "hostile_masked_bowtie2_prefix": f"{prefix}/hosts/Homo_sapiens",
            "expected_host_class": "Mammalia",
            "sex_system": "XY",
            "chrX": "NC_060947.1",
            "chrY": "NC_060948.1",
            "chrX_nonpar_len_bp": 151000000,
            "chrY_nonpar_len_bp": 59000000,
            "mito": "NC_012920.1",
            "sex_check_supported": True,
        },
        "Anser_anser": {
            "host_taxid": 8843,
            "assembly": "ASM259213v1",
            "accession": "GCA_002592135.1",
            "fcs_screened": False,
            "hostile_masked_bowtie2_prefix": f"{prefix}/hosts/Anser_anser",
            "expected_host_class": "Aves",
            "sex_system": "ZW",
            "chrX": "NC_ZW_Z.1",
            "chrY": "NC_ZW_W.1",
            "chrX_nonpar_len_bp": 82000000,
            "chrY_nonpar_len_bp": 18000000,
            "sex_check_supported": True,
        },
        "Pteropus_alecto": {
            "host_taxid": 9402,
            "assembly": "ASM32557v1",
            "accession": "GCF_000325575.1",
            "fcs_screened": False,
            "hostile_masked_bowtie2_prefix": f"{prefix}/hosts/Pteropus_alecto",
            "expected_host_class": "Mammalia",
            "sex_system": None,
            "sex_check_supported": False,
        },
    }
    default_databases: dict[str, Any] = {
        "blast_core_nt": {
            "path": f"{prefix}/core_nt",
            "version": "2024-03",
            "sha256": refs["core_nt_sha"],
            "approx_size_gb": 2300.0,
            "stage_to_jobfs_policy": "direct_gdata",
        },
        "diamond_nr": {
            "path": f"{prefix}/diamond/clustered_nr.dmnd",
            "version": "2024-03",
            "sha256": refs["nr_sha"],
            "approx_size_gb": 180.0,
            "stage_to_jobfs_policy": "always",
            "ext_jobfs_gb": 300.0,
        },
        "kraken2_pluspf": {
            "path": f"{prefix}/kraken2/pluspf_20240319",
            "version": "20240319",
            "sha256": refs["kraken_sha"],
            "approx_size_gb": 92.0,
            "stage_to_jobfs_policy": "direct_gdata",
        },
        "cdd_rpsblast": {
            "path": f"{prefix}/blast",
            "version": "3.21",
            "sha256": refs["cdd_sha"],
            "approx_size_gb": 3.6,
            "stage_to_jobfs_policy": "always",
        },
        "metacoxi": {
            "path": f"{prefix}/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv",
            "taxonomy_tsv": f"{prefix}/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv",
            "version": "2024-01",
            "sha256": refs["metacoxi_sha"],
            "approx_size_gb": 0.2,
            "stage_to_jobfs_policy": "always",
        },
    }
    default_taxonomy: dict[str, Any] = {
        "ncbi_taxdump": {
            "path": f"{prefix}/taxdump",
            "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
            "release_date": "2024-03-19",
            "approx_size_gb": 0.498,
            "stage_to_jobfs_policy": "always",
            "sha256_manifest": {
                "nodes.dmp": sha256_file(refs["taxdump_dir"] / "nodes.dmp"),
                "names.dmp": sha256_file(refs["taxdump_dir"] / "names.dmp"),
                "merged.dmp": sha256_file(refs["taxdump_dir"] / "merged.dmp"),
                "delnodes.dmp": sha256_file(refs["taxdump_dir"] / "delnodes.dmp"),
            },
        },
        "ictv_vmr": {
            "path": f"{prefix}/ictv/VMR_MSL39_v4.tsv",
            "version": "MSL39_v4",
            "sha256": refs["ictv_sha"],
        },
    }

    payload: dict[str, Any] = {
        "schema_version": "2.0",
        "manifest_id": "gadi_v2_test_manifest",
        "created_utc": "2026-11-27T00:00:00Z",
        "immutable": True,
        "site_root": str(site_root),
        "gadi_project": gadi_project,
        "nextflow_module": "nextflow/25.10.4",
        "singularity_module": "singularity",
        "singularity_cache_dir": "/scratch/on47/$USER/nxf_singularity_cache",
        "required_gadi_storage": ["gdata/xb25", "gdata/on47"],
        "taxonomy": taxonomy if taxonomy is not None else default_taxonomy,
        "databases": databases if databases is not None else default_databases,
        "hosts": hosts if hosts is not None else default_hosts,
    }
    if extra:
        payload.update(extra)

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
    return path


def write_yaml(path: Path, data: Mapping[str, Any]) -> Path:
    """Write arbitrary mapping to YAML."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(dict(data), sort_keys=False), encoding="utf-8")
    return path


def _write_tsv_rows(
    path: Path,
    rows: Sequence[Sequence[Any]],
    header: Sequence[str] | None = None,
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if header is not None:
            writer.writerow(list(header))
        for row in rows:
            writer.writerow(list(row))
    return path


def write_blastn_tsv(
    path: Path,
    rows: Sequence[Sequence[Any]],
    *,
    include_header: bool = False,
    header: Sequence[str] | None = None,
) -> Path:
    """Write 14-column (or custom-width for negative tests) BLASTn TSV."""
    hdr = header if header is not None else (BLAST_OUTFMT6_COLS if include_header else None)
    return _write_tsv_rows(path, rows, header=hdr)


def write_diamond_tsv(
    path: Path,
    rows: Sequence[Sequence[Any]],
    *,
    include_header: bool = False,
    header: Sequence[str] | None = None,
) -> Path:
    """Write 13-column DIAMOND TSV."""
    hdr = header if header is not None else (DIAMOND_OUTFMT6_COLS if include_header else None)
    return _write_tsv_rows(path, rows, header=hdr)


def write_cdd_tsv(
    path: Path,
    rows: Sequence[Sequence[Any]],
    *,
    include_header: bool = False,
) -> Path:
    """Write 8-column `rpsblast` CDD TSV."""
    return _write_tsv_rows(path, rows, header=CDD_OUTFMT6_COLS if include_header else None)


def _coerce_bool(val: Any) -> bool | None:
    if val is None:
        return None
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.strip().lower() in {"true", "1", "yes", "y"}
    return bool(val)


def write_orf_map(
    path: Path,
    rows: Sequence[dict[str, Any]],
    *,
    fmt: Literal["tsv", "parquet"] = "tsv",
    include_extended: bool = False,
) -> Path:
    """Write 10-column ORF map TSV or Parquet."""
    cols = list(ORF_MAP_COLS)
    if include_extended:
        cols.extend(["caller", "score", "has_internal_stop", "internal_stop_count"])
    path.parent.mkdir(parents=True, exist_ok=True)
    if fmt == "parquet":
        schema: dict[str, pl.DataType] = {
            "orf_id": pl.String(),
            "prodigal_id": pl.String(),
            "parent_contig": pl.String(),
            "orf_number": pl.Int64(),
            "start": pl.Int64(),
            "end": pl.Int64(),
            "strand": pl.String(),
            "nt_length": pl.Int64(),
            "aa_length_est": pl.Int64(),
            "retained_for_diamond": pl.Boolean(),
        }
        if include_extended:
            schema.update(
                {
                    "caller": pl.String(),
                    "score": pl.Float64(),
                    "has_internal_stop": pl.Boolean(),
                    "internal_stop_count": pl.Int64(),
                }
            )
        normalized: list[dict[str, Any]] = []
        for r in rows:
            item = {c: r.get(c) for c in cols}
            item["retained_for_diamond"] = _coerce_bool(item.get("retained_for_diamond"))
            normalized.append(item)
        df = pl.DataFrame(normalized, schema=schema) if normalized else pl.DataFrame(schema=schema)
        df.write_parquet(path)
        return path

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in cols})
    return path


def write_gff3(
    path: Path,
    features: Sequence[tuple[str, str, str, int, int, float | str, str, int | str, str]],
) -> Path:
    """Write a GFF3 file (`seqid, source, type, start, end, score, strand, phase, attributes`)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write("##gff-version 3\n")
        for seqid, source, ftype, start, end, score, strand, phase, attrs in features:
            fh.write(
                f"{seqid}\t{source}\t{ftype}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attrs}\n"
            )
    return path


def write_faa(path: Path, records: Sequence[tuple[str, str, str]]) -> Path:
    """Write protein FASTA (`(header_id, comment, sequence)`)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for header_id, comment, seq in records:
            hdr = f">{header_id} {comment}".strip() if comment else f">{header_id}"
            fh.write(f"{hdr}\n{seq}\n")
    return path


def write_fasta(path: Path, sequences: Sequence[tuple[str, str]]) -> Path:
    """Write nucleotide FASTA."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for seq_id, seq in sequences:
            fh.write(f">{seq_id}\n{seq}\n")
    return path


def write_amrfinder_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write `AMRFinderPlus` headered TSV."""
    cols = [
        "Protein id",
        "Contig id",
        "Start",
        "Stop",
        "Strand",
        "Gene symbol",
        "Sequence name",
        "Scope",
        "Element type",
        "Element subtype",
        "Class",
        "Subclass",
        "% Coverage of reference sequence",
        "% Identity to reference sequence",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in cols})
    return path


def write_univec_tsv(
    path: Path,
    rows: Sequence[Sequence[Any]],
    *,
    include_header: bool = True,
) -> Path:
    """Write `UniVec_Core` screening TSV."""
    header = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "evalue", "bitscore"]
    return _write_tsv_rows(path, rows, header=header if include_header else None)


def write_repeat_screen_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write RepeatMasker/Dfam repeat screen TSV matching M1 REPEAT_SCREEN_COLS."""
    cols = ["contig_id", "repeat_name", "repeat_family", "pident", "aligned_bp", "coverage_pct"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            aligned_bp = row.get("aligned_bp")
            if aligned_bp is None and "qstart" in row and "qend" in row:
                aligned_bp = int(row["qend"]) - int(row["qstart"]) + 1
            normalized = {
                "contig_id": row.get("contig_id", row.get("qseqid", "")),
                "repeat_name": row.get("repeat_name", row.get("repeat_id", "")),
                "repeat_family": row.get("repeat_family", row.get("repeat_class", "")),
                "pident": row.get("pident", 0.0),
                "aligned_bp": aligned_bp if aligned_bp is not None else 0,
                "coverage_pct": row.get("coverage_pct", 0.0),
            }
            writer.writerow(normalized)
    return path


def write_contaminant_blocklist_tsv(
    path: Path,
    rows: Sequence[tuple[str, str]],
) -> Path:
    """Write contaminated accession blocklist TSV."""
    return _write_tsv_rows(path, rows, header=["accession", "reason"])


def write_rdna_tags_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write rDNA/ITS marker annotation TSV matching M1 RDNA_TAG_COLS."""
    cols = ["contig_id", "marker_type", "aligned_bp", "contig_cov_frac", "pident"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            normalized = {
                "contig_id": row.get("contig_id", ""),
                "marker_type": row.get("marker_type", ""),
                "aligned_bp": row.get("aligned_bp", row.get("aligned_len_bp", 0)),
                "contig_cov_frac": row.get("contig_cov_frac", row.get("aligned_fraction", 0.0)),
                "pident": row.get("pident", 100.0),
            }
            writer.writerow(normalized)
    return path


def write_abundance_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write unified contig abundance TSV matching M1 ABUNDANCE_COLS."""
    cols = [
        "contig_id",
        "contig_len_bp",
        "mapped_reads",
        "rpm_total_reads",
        "tpm_nonhost",
        "mean_depth",
        "median_depth",
        "coverage_breadth_pct",
        "read_dispersion_kmer_bins",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            mapped_reads = row.get("mapped_reads", 0)
            mean_depth = row.get("mean_depth", 0.0)
            normalized = {
                "contig_id": row.get("contig_id", ""),
                "contig_len_bp": row.get("contig_len_bp", row.get("length", 0)),
                "mapped_reads": mapped_reads,
                "rpm_total_reads": row.get("rpm_total_reads", float(mapped_reads)),
                "tpm_nonhost": row.get("tpm_nonhost", row.get("tpm", 0.0)),
                "mean_depth": mean_depth,
                "median_depth": row.get("median_depth", mean_depth),
                "coverage_breadth_pct": row.get("coverage_breadth_pct", 0.0),
                "read_dispersion_kmer_bins": row.get("read_dispersion_kmer_bins", 0),
            }
            writer.writerow(normalized)
    return path


def write_per_base_coverage_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write windowed/per-base coverage TSV matching M1 PER_BASE_COVERAGE_COLS."""
    cols = ["contig_id", "start", "end", "median_depth", "spanning_pairs"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            normalized = {
                "contig_id": row.get("contig_id", ""),
                "start": row.get("start", 1),
                "end": row.get("end", 1),
                "median_depth": row.get("median_depth", row.get("depth", 0.0)),
                "spanning_pairs": row.get("spanning_pairs", 0),
            }
            writer.writerow(normalized)
    return path


def write_unassembled_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write verified unassembled read-rescue TSV matching M1 UNASSEMBLED_COLS."""
    cols = [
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
        "best_hit_evalue",
        "is_tier1_alert",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            taxid = row.get("taxid", 0)
            read_pairs = row.get("read_pairs", row.get("unassembled_verified_reads", 0))
            normalized = {
                "sample_id": row.get("sample_id", ""),
                "taxid": taxid,
                "scientific_name": row.get("scientific_name", ""),
                "read_pairs": read_pairs,
                "distinct_kmer_positions": row.get("distinct_kmer_positions", 0),
                "read_dispersion_kmer_bins": row.get("read_dispersion_kmer_bins", 0),
                "verified_by_alignment": row.get("verified_by_alignment", True),
                "best_hit_taxid": row.get("best_hit_taxid", taxid),
                "best_pident": row.get("best_pident", row.get("best_hit_pident", 0.0)),
                "rpm_total_reads": row.get("rpm_total_reads", float(read_pairs)),
                "best_hit_evalue": row.get("best_hit_evalue", 1e-20),
                "is_tier1_alert": row.get("is_tier1_alert", False),
            }
            writer.writerow(normalized)
    return path


def write_pileup_tsv(path: Path, rows: Sequence[Sequence[Any]]) -> Path:
    """Write 11-column BBMap `pileup.sh` TSV."""
    return _write_tsv_rows(path, rows, header=PILEUP_COLS)


def write_metacoxi_metadata_tsv(
    path: Path,
    rows: Sequence[dict[str, Any]],
    *,
    column_order: Sequence[str] | None = None,
    extra_cols: Sequence[str] = (),
) -> Path:
    """Write 25-column `MetaCOXI_Taxonomy_Metadata.tsv` with optional column permutation."""
    base_cols = (
        list(column_order) if column_order is not None else list(METACOXI_METADATA_FULL_COLS)
    )
    cols = base_cols + list(extra_cols)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            defaults: dict[str, Any] = {
                "Sequence_Length": 658,
                "Kingdom": "Metazoa",
                "Kingdom_Taxid": 33208,
                "Phylum": "Chordata",
                "Phylum_Taxid": 7711,
                "Class": "Mammalia",
                "Class_Taxid": 40674,
                "Order": "Primates",
                "Order_Taxid": 9443,
                "Family": "Hominidae",
                "Family_Taxid": 9604,
                "Genus": "Homo",
                "Genus_Taxid": 9605,
                "MitochondrialGeneticCode": 2,
                "country": "Australia",
                "country_address": "",
                "collection_year": 2024,
                "collection_complete_date": "2024-01-01",
                "geographical_coordinates": "",
                "RetrievalLink": "",
                "Provenance_DB": "MetaCOXI",
            }
            merged = {**defaults, **row}
            writer.writerow({col: merged.get(col, "") for col in cols})
    return path


def write_fastp_json(
    path: Path,
    *,
    before_reads: int = 2_000_000,
    after_reads: int = 1_900_000,
    extra: dict[str, Any] | None = None,
) -> Path:
    """Write a minimal `fastp.json` report."""
    payload: dict[str, Any] = {
        "summary": {
            "before_filtering": {
                "total_reads": before_reads,
                "total_bases": before_reads * 150,
                "q20_bases": int(before_reads * 145),
                "q30_bases": int(before_reads * 140),
                "gc_content": 0.45,
            },
            "after_filtering": {
                "total_reads": after_reads,
                "total_bases": after_reads * 150,
                "q20_bases": int(after_reads * 147),
                "q30_bases": int(after_reads * 142),
                "gc_content": 0.45,
            },
        },
        "filtering_result": {
            "passed_filter_reads": after_reads,
            "low_quality_reads": max(0, before_reads - after_reads),
            "too_many_N_reads": 0,
            "too_short_reads": 0,
            "too_long_reads": 0,
        },
    }
    if extra:
        payload.update(extra)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def write_json(path: Path, data: Any) -> Path:
    """Write arbitrary JSON data."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return path


def write_batch_manifest_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write `batch_manifest.tsv` for `batch-qc`."""
    cols = [
        "sample_id",
        "flowcell_lane",
        "i7_index",
        "i5_index",
        "is_negative_control",
        "status",
        "input_dna_rna_ng_ul",
        "raw_read_pairs",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            defaults: dict[str, Any] = {
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": False,
                "status": "COMPLETED",
                "input_dna_rna_ng_ul": 12.0,
                "raw_read_pairs": 1_000_000,
            }
            merged = {**defaults, **row}
            writer.writerow({col: merged.get(col, "") for col in cols})
    return path


def write_ani_matrix_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write pairwise ANI TSV (`taxid`, `sample_a`, `sample_b`, `ani_pct`, `snp_diff`)."""
    cols = ["taxid", "sample_a", "sample_b", "ani_pct", "snp_diff"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in cols})
    return path


def make_taxon_summary_call(
    sample_id: str,
    *,
    taxid: int | None = 573,
    unresolved_taxid_key: str | None = None,
    scientific_name: str = "Klebsiella pneumoniae",
    rank: str = "species",
    kingdom_group: str = "bacteria",
    ictv_binomial: str | None = None,
    confidence_tier: str = "high_confidence",
    quarantine_status: str = "CLEAN",
    evidence_basis: str = "contig_multi_modality",
    assembly_status: str = "assembled",
    n_contigs: int = 1,
    total_assembled_bp: int = 2200,
    max_contig_len_bp: int = 2200,
    unassembled_verified_reads: int = 0,
    distinct_kmer_positions: int = 0,
    total_reads_attributed: int = 250,
    rpm_total_reads: float = 250.0,
    tpm_nonhost_sum: float = 120.0,
    max_contig_coverage_breadth_pct: float = 4.5,
    n_distinct_orfs: int = 2,
    hallmark_domains: Sequence[str] = (),
    amr_genes: Sequence[str] = (),
    clinical_context_flag: str | None = None,
    wildlife_novelty_flag: str | None = None,
    donor_sample_id: str | None = None,
    batch_ntc_ratio: float | None = None,
    batch_lane_max_ratio: float | None = None,
    competing_taxa: Sequence[dict[str, Any]] = (),
    decision_trace: Sequence[str] = (),
    warnings: Sequence[str] = (),
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build a canonical `TaxonSummaryCall` JSON payload dict."""
    payload: dict[str, Any] = {
        "sample_id": sample_id,
        "taxid": taxid,
        "unresolved_taxid_key": unresolved_taxid_key,
        "scientific_name": scientific_name,
        "rank": rank,
        "kingdom_group": kingdom_group,
        "ictv_binomial": ictv_binomial,
        "confidence_tier": confidence_tier,
        "quarantine_status": quarantine_status,
        "evidence_basis": evidence_basis,
        "assembly_status": assembly_status,
        "n_contigs": n_contigs,
        "total_assembled_bp": total_assembled_bp,
        "max_contig_len_bp": max_contig_len_bp,
        "unassembled_verified_reads": unassembled_verified_reads,
        "distinct_kmer_positions": distinct_kmer_positions,
        "total_reads_attributed": total_reads_attributed,
        "rpm_total_reads": rpm_total_reads,
        "tpm_nonhost_sum": tpm_nonhost_sum,
        "max_contig_coverage_breadth_pct": max_contig_coverage_breadth_pct,
        "n_distinct_orfs": n_distinct_orfs,
        "hallmark_domains": list(hallmark_domains),
        "amr_genes": list(amr_genes),
        "clinical_context_flag": clinical_context_flag,
        "wildlife_novelty_flag": wildlife_novelty_flag,
        "donor_sample_id": donor_sample_id,
        "batch_ntc_ratio": batch_ntc_ratio,
        "batch_lane_max_ratio": batch_lane_max_ratio,
        "competing_taxa": list(competing_taxa),
        "decision_trace": list(decision_trace),
        "warnings": list(warnings),
    }
    if extra:
        payload.update(extra)
    return payload


def make_qc_status(
    sample_id: str,
    *,
    host_coi_top_taxid: int | None = 9606,
    host_coi_top_name: str | None = "Homo sapiens",
    host_coi_fraction: float = 0.99,
    host_coi_concordant: bool | None = True,
    coi_status: str = "COI_SIGNAL",
    genetic_sex_call: str = "Female",
    sex_concordant: bool | None = True,
    phix_reads_removed: int = 0,
    ercc_reads_removed: int = 0,
    rrna_total_pct: float | None = 10.0,
    effective_nonrrna_read_pairs: int | None = 1_800_000,
    rrna_reads_discarded: int = 200_000,
    ribo_depletion_status: str = "PASS",
    can_certify_negative: bool = True,
    human_handler_reads_rpm: float = 0.0,
    qc_flags: Sequence[str] = (),
) -> dict[str, Any]:
    """Build a canonical `QCStatus` JSON payload dict."""
    return {
        "sample_id": sample_id,
        "host_coi_top_taxid": host_coi_top_taxid,
        "host_coi_top_name": host_coi_top_name,
        "host_coi_fraction": host_coi_fraction,
        "host_coi_concordant": host_coi_concordant,
        "coi_status": coi_status,
        "genetic_sex_call": genetic_sex_call,
        "sex_concordant": sex_concordant,
        "phix_reads_removed": phix_reads_removed,
        "ercc_reads_removed": ercc_reads_removed,
        "rrna_total_pct": rrna_total_pct,
        "effective_nonrrna_read_pairs": effective_nonrrna_read_pairs,
        "rrna_reads_discarded": rrna_reads_discarded,
        "ribo_depletion_status": ribo_depletion_status,
        "can_certify_negative": can_certify_negative,
        "human_handler_reads_rpm": human_handler_reads_rpm,
        "qc_flags": list(qc_flags),
    }


def make_sample_context(
    sample_id: str,
    *,
    batch_id: str = "B1",
    mode: str = "clinical",
    input_type: str = "rna",
    specimen_class: str = "sterile",
    declared_host_name: str = "Homo_sapiens",
    declared_host_taxid: int = 9606,
    declared_sex: str = "F",
    is_negative_control: bool = False,
    raw_read_pairs: int = 2_000_000,
    nonhost_read_pairs: int = 1_000_000,
) -> dict[str, Any]:
    """Build a `SampleContext` JSON payload dict."""
    return {
        "sample_id": sample_id,
        "batch_id": batch_id,
        "mode": mode,
        "input_type": input_type,
        "specimen_class": specimen_class,
        "declared_host_name": declared_host_name,
        "declared_host_taxid": declared_host_taxid,
        "declared_sex": declared_sex,
        "is_negative_control": is_negative_control,
        "raw_read_pairs": raw_read_pairs,
        "nonhost_read_pairs": nonhost_read_pairs,
    }


def make_provenance_bundle(
    *,
    manifest_id: str = "gadi_v2_test_manifest",
    manifest_sha256: str = "a" * 64,
    mode: str = "clinical",
    input_type: str = "rna",
    specimen_class: str = "unspecified",
    batch_id: str | None = "B1",
    batch_incomplete: bool = False,
    override_reasons: Sequence[str] = (),
    preflight_passed: bool | None = True,
    gadi_project: str = "on47",
) -> dict[str, Any]:
    """Build a `ProvenanceBundle` JSON payload dict."""
    _ = batch_id
    return {
        "schema_version": "2.0",
        "manifest_id": manifest_id,
        "manifest_sha256": manifest_sha256,
        "resolved_manifest": {"gadi_project": gadi_project},
        "override_reasons": list(override_reasons),
        "preflight_passed": preflight_passed,
        "mode": mode,
        "input_type": input_type,
        "specimen_class": specimen_class,
        "batch_incomplete": batch_incomplete,
        "container_digests": {},
        "tool_versions": {"pathogen-disco": "2.0.0"},
        "git_commit": "0000000",
        "created_utc": "2026-11-27T00:00:00Z",
    }


def write_trace_txt(path: Path, rows: Sequence[dict[str, Any]]) -> Path:
    """Write a 16-column Nextflow `trace.txt` TSV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(TRACE_COLS), delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            defaults: dict[str, Any] = {
                "task_id": "1",
                "hash": "ab/123456",
                "native_id": "123456.gadi-pbs",
                "name": "CONSENSUS (S1)",
                "status": "COMPLETED",
                "exit": "0",
                "submit": "2026-11-27 00:00:00.000",
                "start": "2026-11-27 00:00:05.000",
                "complete": "2026-11-27 00:30:05.000",
                "duration": "30m 5s",
                "realtime": "30m",
                "%cpu": "85.0%",
                "peak_rss": "4 GB",
                "peak_vmem": "6 GB",
                "rchar": "100 MB",
                "wchar": "20 MB",
            }
            merged = {**defaults, **row}
            writer.writerow({col: merged.get(col, "") for col in TRACE_COLS})
    return path


def write_qstat_json(path: Path, jobs: dict[str, dict[str, Any]]) -> Path:
    """Write a PBS Pro `qstat -xf -F json` file."""
    return write_json(path, {"Jobs": jobs})


def write_nci_account_txt(
    path: Path,
    *,
    project: str = "on47",
    used_su: float = 1000.0,
    allocation_su: float = 50000.0,
) -> Path:
    """Write a realistic `nci_account -P <project>` text snapshot."""
    remaining = allocation_su - used_su
    text = (
        f"Project: {project}\n"
        f"Allocation: {allocation_su:.2f} SU\n"
        f"Used: {used_su:.2f} SU\n"
        f"Remaining: {remaining:.2f} SU\n"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def write_v1_pipeline_summary_tsv(
    path: Path,
    rows: Sequence[dict[str, Any]],
    *,
    drop_cols: Sequence[str] = (),
) -> Path:
    """Write a legacy v1.3.1 65-column `pipeline-summary.tsv`."""
    cols = [c for c in V1_SUMMARY_65_COLS if c not in set(drop_cols)]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            defaults: dict[str, Any] = {c: "NA" for c in cols}
            defaults.update(
                {
                    "flag": "1",
                    "coverage": "10.0",
                    "length": "1000",
                    "reads_avg_fold": "10.0",
                    "reads_length_reads": "1000",
                    "reads_plus_reads": "50",
                    "tpm_length_kal": "1000",
                    "tpm_eff_length": "850",
                    "tpm_est_counts": "50",
                    "tpm_tpm": "100.0",
                }
            )
            merged = {**defaults, **row}
            writer.writerow({c: merged.get(c, "NA") for c in cols})
    return path


def write_v1_top10_tsv(
    path: Path,
    *,
    overall_rows: Sequence[str] = (),
    eukaryota_rows: Sequence[str] = (),
    bacteria_rows: Sequence[str] = (),
    viral_rows: Sequence[str] = (),
) -> Path:
    """Write a legacy v1.3.1 `pipeline-top10.tsv` section-headed report."""
    sections = [
        "=== Global Metrics ===",
        "total_contigs\t24",
        "=== 1. Top 10 Contigs Overall (by TPM) ===",
        *overall_rows,
        "=== 2. Top 10 Eukaryota Contigs (by TPM) ===",
        *eukaryota_rows,
        "=== 3. Top 10 Bacteria Contigs (by TPM) ===",
        *bacteria_rows,
        "=== 5. Top 10 Viral Contigs (by TPM) ===",
        *viral_rows,
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(sections) + "\n", encoding="utf-8")
    return path


def extract_taxon_calls(json_payload: Any) -> list[dict[str, Any]]:
    """Extract list of `TaxonSummaryCall` dicts from either list or dict wrapper."""
    if isinstance(json_payload, list):
        return [dict(item) for item in json_payload]
    if isinstance(json_payload, dict):
        for key in ("calls", "taxon_calls", "taxon_summaries", "organisms", "results"):
            val = json_payload.get(key)
            if isinstance(val, list):
                return [dict(item) for item in val]
    raise AssertionError(
        f"Unable to locate TaxonSummaryCall list in JSON payload: {json_payload!r}"
    )


def _parse_css_color(token: str) -> tuple[float, float, float] | None:
    cleaned = token.strip().lower()
    named = {"white": (1.0, 1.0, 1.0), "black": (0.0, 0.0, 0.0)}
    if cleaned in named:
        return named[cleaned]
    hex_match = re.fullmatch(r"#([0-9a-f]{3}|[0-9a-f]{6})", cleaned)
    if hex_match:
        h = hex_match.group(1)
        if len(h) == 3:
            r, g, b = (int(c * 2, 16) / 255.0 for c in h)
        else:
            r, g, b = (int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4))
        return (r, g, b)
    rgb_match = re.fullmatch(r"rgb\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", cleaned)
    if rgb_match:
        r, g, b = (int(rgb_match.group(i)) / 255.0 for i in (1, 2, 3))
        return (r, g, b)
    return None


def _relative_luminance(rgb: tuple[float, float, float]) -> float:
    def _lin(c: float) -> float:
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4

    r, g, b = (_lin(v) for v in rgb)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def _parse_css_declarations(block: str) -> dict[str, str]:
    decls: dict[str, str] = {}
    for stmt in block.split(";"):
        if ":" not in stmt:
            continue
        prop, val = stmt.split(":", 1)
        prop_name = prop.strip().lower()
        val_clean = re.sub(r"\s*!important\s*$", "", val.strip(), flags=re.IGNORECASE)
        if prop_name and val_clean:
            decls[prop_name] = val_clean
    return decls


def _extract_css_color_token(val: str, vars_map: Mapping[str, str]) -> str:
    resolved = val.strip()
    var_match = re.fullmatch(r"var\(\s*(--[A-Za-z0-9_-]+)\s*(?:,\s*([^)]+))?\)", resolved)
    if var_match:
        var_name = var_match.group(1).lower()
        resolved = vars_map.get(var_name, var_match.group(2) or "").strip()
    color_match = re.search(
        r"rgb\(\s*\d+\s*,\s*\d+\s*,\s*\d+\s*\)|#[0-9a-fA-F]{3,6}\b|\b(?:white|black)\b",
        resolved,
        flags=re.IGNORECASE,
    )
    return color_match.group(0) if color_match else resolved.split()[0]


def validate_report_html(
    html_path: Path,
    *,
    expect_invalidity_banner: bool | None = None,
    expect_wildlife_advisory: bool | None = None,
    expect_audit_drawer: bool = True,
) -> str:
    """Validate `sample_report.html` structure, Arial typography, and minimalist light-mode CSS."""
    html = html_path.read_text(encoding="utf-8")
    lower = html.lower()
    assert "<!doctype html>" in lower, "Missing HTML5 DOCTYPE"
    assert "<html" in lower and "<head" in lower and "<style" in lower and "<body" in lower

    style_blocks = re.findall(r"<style[^>]*>(.*?)</style>", html, flags=re.IGNORECASE | re.DOTALL)
    assert style_blocks, "Expected inline <style> block in sample_report.html"
    css = re.sub(r"/\*.*?\*/", "", "\n".join(style_blocks), flags=re.DOTALL)

    root_decls: dict[str, str] = {}
    body_decls: dict[str, str] = {}
    has_body_rule = False
    for selector_raw, block in re.findall(r"([^{}@]+)\{([^{}]*)\}", css, flags=re.DOTALL):
        selectors = [s.strip().lower() for s in selector_raw.split(",") if s.strip()]
        parsed = _parse_css_declarations(block)
        if ":root" in selectors:
            root_decls.update(parsed)
        if "body" in selectors:
            has_body_rule = True
            body_decls.update(parsed)

    assert has_body_rule, "Expected explicit body CSS rule in sample_report.html"

    body_font = body_decls.get("font-family", "")
    assert re.match(r"""^\s*['"]?Arial\b""", body_font, flags=re.IGNORECASE), (
        f"Expected Arial as primary font-family on body, got {body_font!r}\nCSS:\n{css}"
    )

    vars_map = {k: v for k, v in {**root_decls, **body_decls}.items() if k.startswith("--")}

    # Check body's background/foreground explicitly when declared on body, falling back to :root only if body omits them.
    bg_raw = (
        body_decls.get("background-color")
        or body_decls.get("background")
        or root_decls.get("background-color")
        or root_decls.get("background")
    )
    assert bg_raw is not None, (
        f"Expected light background color on body/:root: body={body_decls}, root={root_decls}"
    )
    bg_token = _extract_css_color_token(bg_raw, vars_map)
    bg_rgb = _parse_css_color(bg_token)
    assert bg_rgb is not None, f"Unparsed body background color: {bg_raw}"
    assert _relative_luminance(bg_rgb) > 0.85, (
        f"Expected light-mode background luminance > 0.85, got {bg_raw}"
    )

    fg_raw = body_decls.get("color") or root_decls.get("color")
    assert fg_raw is not None, (
        f"Expected dark text color on body/:root: body={body_decls}, root={root_decls}"
    )
    fg_token = _extract_css_color_token(fg_raw, vars_map)
    fg_rgb = _parse_css_color(fg_token)
    assert fg_rgb is not None, f"Unparsed body text color: {fg_raw}"
    assert _relative_luminance(fg_rgb) < 0.25, (
        f"Expected dark readable text luminance < 0.25, got {fg_raw}"
    )

    dark_media = re.search(
        r"@media\s*\(\s*prefers-color-scheme\s*:\s*dark\s*\)",
        css,
        flags=re.IGNORECASE,
    )
    assert dark_media is None, "Minimalist light-mode report must not inject a dark-mode override"

    if expect_audit_drawer:
        assert "<details" in lower, "Expected collapsible <details> Quarantine/Audit Drawer"

    banner_present = (
        "negative-result invalidity" in lower
        or "negative result invalid" in lower
        or "cannot certify negative" in lower
        or "can_certify_negative" in lower
        or "invalidity-banner" in lower
    )
    if expect_invalidity_banner is True:
        assert banner_present, "Expected Negative-Result Invalidity Banner in HTML"
    elif expect_invalidity_banner is False:
        assert not banner_present, "Unexpected Negative-Result Invalidity Banner when valid"

    advisory_present = (
        "wildlife qc sensitivity advisory" in lower or "wildlife-advisory-banner" in lower
    )
    if expect_wildlife_advisory is True:
        assert advisory_present, "Expected Wildlife QC Sensitivity Advisory banner in HTML"
    elif expect_wildlife_advisory is False:
        assert not advisory_present, "Unexpected Wildlife QC Sensitivity Advisory banner in HTML"

    return html
