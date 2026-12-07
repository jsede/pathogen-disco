"""Database manifest, host specification, override, and NCI Gadi site defaults."""

from __future__ import annotations

import hashlib
import json
import os
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

DEFAULT_GADI_PROJECT: str = "on47"
DEFAULT_NEXTFLOW_MODULE: str = "nextflow/25.10.4"
DEFAULT_SINGULARITY_MODULE: str = "singularity"
DEFAULT_SINGULARITY_VERSION: str = "singularity-ce 3.11.3"
DEFAULT_SINGULARITY_CACHE_DIR: str = "/scratch/on47/$USER/nxf_singularity_cache"
DEFAULT_GADI_SITE_ROOT: str = "/g/data/xb25/SiftDx"
DEFAULT_GADI_BACKUP_ROOT: str = "/g/data/on47/backup-db"
DEFAULT_GADI_REQUIRED_STORAGE: list[str] = ["gdata/xb25", "gdata/on47"]
JOBFS_HEADROOM_GB: float = 50.0
DEFAULT_TIER1_WATCHLIST_VERSION: str = "2026.11.2"

StageToJobfsPolicy = Literal["always", "direct_gdata", "never", "if_fits"]
Tier1Category = Literal["virus", "bacteria", "fungi", "parasite"]

OPTIONAL_DB_KEYS: frozenset[str] = frozenset(
    {
        "phix174_ercc92",
        "spikein",
        "kraken2_silva",
        "kraken2_rrna",
        "amrfinder",
        "univec",
        "dfam_repeats",
        "repeat_screen",
        "kraken2_hprc",
        "sortmerna_rrna",
        "ribodetector",
        "contaminant_blocklist",
        "pfam_viral_hmms",
        "ictv_vmr",
    }
)

_DB_LOCATION_STR_FIELDS: tuple[str, ...] = (
    "path",
    "db_prefix",
    "bowtie2_prefix",
    "fasta_prefix",
    "taxonomy_tsv",
    "pfam_hmm",
    "viral_hallmark_hmm",
    "fcs_blocklist_tsv",
    "dfam_host_repeats_fasta",
    "host_class_proteins_dmnd",
    "clinical_commensals_tsv",
)


def _has_nonempty_location(entry_dict: Mapping[str, Any]) -> bool:
    for field_name in _DB_LOCATION_STR_FIELDS:
        val = entry_dict.get(field_name)
        if isinstance(val, str) and val.strip():
            return True
    refs = entry_dict.get("refs")
    return bool(isinstance(refs, list) and any(isinstance(r, str) and r.strip() for r in refs))


def _is_unresolved_placeholder(value: str | None) -> bool:
    if value is None:
        return False
    stripped = value.strip()
    return stripped.startswith("<") and stripped.endswith(">")


class DatabaseEntry(BaseModel):
    """Single reference database entry inside DatabaseManifest."""

    model_config = ConfigDict(extra="allow")

    path: str | None = None
    db_prefix: str | None = None
    bowtie2_prefix: str | None = None
    fasta_prefix: str | None = None
    taxonomy_tsv: str | None = None
    bracken_kmer_distrib: str | None = None
    pfam_hmm: str | None = None
    viral_hallmark_hmm: str | None = None
    fcs_blocklist_tsv: str | None = None
    dfam_host_repeats_fasta: str | None = None
    host_class_proteins_dmnd: str | None = None
    clinical_commensals_tsv: str | None = None
    refs: list[str] = Field(default_factory=list)
    required_files: list[str] = Field(default_factory=list)
    alias_file: str | None = None
    version: str | None = None
    sha256: str | None = None
    approx_size_gb: float | None = Field(default=None, ge=0.0, allow_inf_nan=False)
    stage_to_jobfs_policy: StageToJobfsPolicy = "direct_gdata"
    recommended_jobfs_gb: float | None = Field(default=None, ge=0.0, allow_inf_nan=False)
    required_gadi_storage: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _validate_has_location(self) -> DatabaseEntry:
        has_location = any(
            [
                self.path,
                self.db_prefix,
                self.bowtie2_prefix,
                self.fasta_prefix,
                self.taxonomy_tsv,
                self.refs,
                self.pfam_hmm,
                self.viral_hallmark_hmm,
                self.fcs_blocklist_tsv,
                self.dfam_host_repeats_fasta,
                self.host_class_proteins_dmnd,
                self.clinical_commensals_tsv,
            ]
        )
        if not has_location:
            raise ValueError(
                "DatabaseEntry must define at least one path-bearing field "
                "(path, db_prefix, bowtie2_prefix, fasta_prefix, taxonomy_tsv, refs, etc.)"
            )
        return self


class TaxDumpEntry(BaseModel):
    """NCBI TaxDump snapshot specification."""

    path: str
    required_files: list[str] = Field(
        default_factory=lambda: ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"]
    )
    release_date: str | None = None
    sha256: str | None = None
    sha256_manifest: str | dict[str, str] | None = None
    approx_size_gb: float = Field(default=0.498, ge=0.0, allow_inf_nan=False)
    stage_to_jobfs_policy: StageToJobfsPolicy = "always"
    required_gadi_storage: list[str] = Field(default_factory=list)


class IctvVmrEntry(BaseModel):
    """ICTV Virus Metadata Resource table specification."""

    path: str
    version: str | None = None
    sha256: str | None = None


class TaxonomySnapshot(BaseModel):
    """Pinned taxonomy sources (NCBI TaxDump + optional ICTV VMR)."""

    ncbi_taxdump: TaxDumpEntry
    ictv_vmr: IctvVmrEntry | None = None


class HostSpec(BaseModel):
    """Per-host reference genome and XY/ZW sex-check configuration."""

    host_taxid: int = Field(gt=0)
    assembly: str
    accession: str
    fcs_screened: bool = False
    hostile_masked_bowtie2_prefix: str
    expected_host_class: str
    sex_system: Literal["XY", "ZW"] | None = None
    chrX: str | None = None
    chrY: str | None = None
    chrX_nonpar_len_bp: int | None = Field(default=None, gt=0)
    chrY_nonpar_len_bp: int | None = Field(default=None, gt=0)
    autosome_panel_bed: str | None = None
    autosomal_length_bp: int | None = Field(default=None, gt=0)
    mito: str | None = None
    sex_check_supported: bool = False

    @model_validator(mode="after")
    def _validate_sex_check_fields(self) -> HostSpec:
        if self.sex_check_supported:
            chr_x_ok = bool(
                self.chrX and self.chrX.strip() and not _is_unresolved_placeholder(self.chrX)
            )
            chr_y_ok = bool(
                self.chrY and self.chrY.strip() and not _is_unresolved_placeholder(self.chrY)
            )
            if (
                self.sex_system is None
                or not chr_x_ok
                or not chr_y_ok
                or self.chrX_nonpar_len_bp is None
                or self.chrY_nonpar_len_bp is None
            ):
                raise ValueError(
                    "HostSpec with sex_check_supported=True must define sex_system, "
                    "chrX, chrY, chrX_nonpar_len_bp, and chrY_nonpar_len_bp"
                )
        return self


class Tier1WatchlistEntry(BaseModel):
    """Single curated TaxID entry in the version-pinned Tier-1 high-consequence watchlist."""

    taxid: int = Field(gt=0)
    scientific_name: str = Field(min_length=1)
    rank: str = "species"
    category: Tier1Category
    notes: str | None = None

    @field_validator("scientific_name", "rank")
    @classmethod
    def _validate_nonempty_text(cls, value: str) -> str:
        cleaned = value.strip()
        if not cleaned:
            raise ValueError("Tier1WatchlistEntry text fields must be non-empty")
        return cleaned


def default_tier1_watchlist_entries() -> list[Tier1WatchlistEntry]:
    """Return the bundled 59-TaxID curated clinical/zoonotic/notifiable Tier-1 watchlist."""
    specs: tuple[tuple[int, str, str, Tier1Category, str], ...] = (
        (
            11266,
            "Filoviridae",
            "family",
            "virus",
            "Ebola, Marburg, Lloviu, Cuevavirus (BSL-4 hemorrhagic fevers)",
        ),
        (
            11617,
            "Arenaviridae",
            "family",
            "virus",
            "Lassa, Machupo, Junin, Guanarito, Sabia, LCMV",
        ),
        (1980415, "Nairoviridae", "family", "virus", "Crimean-Congo hemorrhagic fever virus"),
        (1980413, "Hantaviridae", "family", "virus", "Hantaan, Sin Nombre, Andes, Dobrava"),
        (
            11584,
            "Phlebovirus",
            "genus",
            "virus",
            "Rift Valley fever virus, Toscana virus, sandfly fever viruses",
        ),
        (
            2733256,
            "Bandavirus",
            "genus",
            "virus",
            "Dabie bandavirus (SFTSV), Heartland virus, Bhanja virus",
        ),
        (
            11589,
            "Uukuvirus",
            "genus",
            "virus",
            "Uukuniemi and tick-borne phenuiviruses",
        ),
        (
            1980416,
            "Peribunyaviridae",
            "family",
            "virus",
            "Oropouche, La Crosse, Ngari/Bunyamwera",
        ),
        (
            11158,
            "Paramyxoviridae",
            "family",
            "virus",
            "Hendra, Nipah, Measles, Menangle, Cedar",
        ),
        (
            260964,
            "Henipavirus",
            "genus",
            "virus",
            "Henipavirus genus (explicit high-priority zoonotic genus)",
        ),
        (3052223, "Henipavirus hendraense", "species", "virus", "Hendra virus"),
        (
            3052225,
            "Henipavirus nipahense",
            "species",
            "virus",
            "Nipah virus",
        ),
        (
            11286,
            "Lyssavirus",
            "genus",
            "virus",
            "Rabies virus, Australian bat lyssavirus, Duvenhage, Mokola",
        ),
        (
            10242,
            "Orthopoxvirus",
            "genus",
            "virus",
            "Variola (smallpox), Mpox, Vaccinia, Cowpox",
        ),
        (
            11118,
            "Coronaviridae",
            "family",
            "virus",
            "SARS-CoV-2, SARS-CoV, MERS-CoV, bat sarbeco/nobecoviruses",
        ),
        (
            3418604,
            "Betacoronavirus pandemicum",
            "species",
            "virus",
            "SARS-CoV-2 / SARSr-CoV ICTV species",
        ),
        (
            1335626,
            "Middle East respiratory syndrome-related coronavirus",
            "isolate",
            "virus",
            "MERS-CoV",
        ),
        (
            3044782,
            "Orthoflavivirus",
            "genus",
            "virus",
            "Yellow fever, Dengue, JEV, WNV, TBEV, Murray Valley, Zika (excludes Pegivirus/Pestivirus)",
        ),
        (
            11019,
            "Alphavirus",
            "genus",
            "virus",
            "EEEV, VEEV, WEEV, Chikungunya, Ross River",
        ),
        (
            11308,
            "Orthomyxoviridae",
            "family",
            "virus",
            "Influenza A/B/C/D, Thogotovirus",
        ),
        (
            178830,
            "Bornaviridae",
            "family",
            "virus",
            "Borna disease virus 1, variegated squirrel bornavirus 1",
        ),
        (1392, "Bacillus anthracis", "species", "bacteria", "Anthrax (Tier-1 Select Agent)"),
        (632, "Yersinia pestis", "species", "bacteria", "Plague (Tier-1 Select Agent)"),
        (
            263,
            "Francisella tularensis",
            "species",
            "bacteria",
            "Tularemia (Tier-1 Select Agent)",
        ),
        (13373, "Burkholderia mallei", "species", "bacteria", "Glanders (Tier-1 Select Agent)"),
        (
            28450,
            "Burkholderia pseudomallei",
            "species",
            "bacteria",
            "Melioidosis (Tier-1 Select Agent)",
        ),
        (
            777,
            "Coxiella burnetii",
            "species",
            "bacteria",
            "Q fever (Select Agent / notifiable)",
        ),
        (
            29459,
            "Brucella melitensis",
            "species",
            "bacteria",
            "Brucellosis (classical pathogenic Brucella)",
        ),
        (
            235,
            "Brucella abortus",
            "species",
            "bacteria",
            "Brucellosis (classical pathogenic Brucella)",
        ),
        (
            29461,
            "Brucella suis",
            "species",
            "bacteria",
            "Brucellosis (classical pathogenic Brucella)",
        ),
        (
            36855,
            "Brucella canis",
            "species",
            "bacteria",
            "Brucellosis (canine/human pathogen)",
        ),
        (
            236,
            "Brucella ovis",
            "species",
            "bacteria",
            "Brucellosis (ovine pathogen)",
        ),
        (
            120577,
            "Brucella ceti",
            "species",
            "bacteria",
            "Brucellosis (marine mammal pathogen)",
        ),
        (
            120576,
            "Brucella pinnipedialis",
            "species",
            "bacteria",
            "Brucellosis (marine mammal pathogen)",
        ),
        (
            1218315,
            "Brucella inopinata",
            "species",
            "bacteria",
            "Brucellosis (atypical pathogenic Brucella)",
        ),
        (
            1773,
            "Mycobacterium tuberculosis",
            "species",
            "bacteria",
            "Tuberculosis (high-consequence notifiable)",
        ),
        (
            782,
            "Rickettsia prowazekii",
            "species",
            "bacteria",
            "Epidemic typhus (Select Agent)",
        ),
        (784, "Orientia tsutsugamushi", "species", "bacteria", "Scrub typhus"),
        (
            1491,
            "Clostridium botulinum",
            "species",
            "bacteria",
            "Botulism (Tier-1 Select Agent)",
        ),
        (666, "Vibrio cholerae", "species", "bacteria", "Cholera (notifiable)"),
        (173, "Leptospira interrogans", "species", "bacteria", "Leptospirosis"),
        (
            83554,
            "Chlamydia psittaci",
            "species",
            "bacteria",
            "Psittacosis (zoonotic notifiable)",
        ),
        (
            487,
            "Neisseria meningitidis",
            "species",
            "bacteria",
            "Meningococcal disease (sterile/CSF priority)",
        ),
        (
            1639,
            "Listeria monocytogenes",
            "species",
            "bacteria",
            "Listeriosis (sterile/CSF priority)",
        ),
        (
            5833,
            "Plasmodium falciparum",
            "species",
            "parasite",
            "Human malaria (falciparum)",
        ),
        (
            5855,
            "Plasmodium vivax",
            "species",
            "parasite",
            "Human malaria (vivax)",
        ),
        (
            5858,
            "Plasmodium malariae",
            "species",
            "parasite",
            "Human malaria (malariae)",
        ),
        (
            36330,
            "Plasmodium ovale",
            "species",
            "parasite",
            "Human malaria (ovale; covers curtisi/wallikeri)",
        ),
        (
            5850,
            "Plasmodium knowlesi",
            "species",
            "parasite",
            "Zoonotic/human malaria (knowlesi)",
        ),
        (
            5693,
            "Trypanosoma cruzi",
            "species",
            "parasite",
            "Chagas disease",
        ),
        (
            5691,
            "Trypanosoma brucei",
            "species",
            "parasite",
            "African trypanosomiasis (sleeping sickness)",
        ),
        (5658, "Leishmania", "genus", "parasite", "Visceral/cutaneous leishmaniasis"),
        (
            5811,
            "Toxoplasma gondii",
            "species",
            "parasite",
            "Toxoplasmosis (neurotropic/congenital)",
        ),
        (
            5763,
            "Naegleria fowleri",
            "species",
            "parasite",
            "Primary amoebic meningoencephalitis",
        ),
        (
            66527,
            "Balamuthia mandrillaris",
            "species",
            "parasite",
            "Granulomatous amoebic encephalitis",
        ),
        (5207, "Cryptococcus neoformans", "species", "fungi", "Cryptococcal meningitis"),
        (
            498019,
            "Candidozyma auris",
            "species",
            "fungi",
            "Candida auris (urgent AMR fungal threat)",
        ),
        (5501, "Coccidioides immitis", "species", "fungi", "Coccidioidomycosis"),
        (199306, "Coccidioides posadasii", "species", "fungi", "Coccidioidomycosis"),
    )
    return [
        Tier1WatchlistEntry(
            taxid=tid,
            scientific_name=sci_name,
            rank=rank,
            category=category,
            notes=notes,
        )
        for tid, sci_name, rank, category, notes in specs
    ]


class Tier1WatchlistConfig(BaseModel):
    """Version-pinned Tier-1 high-consequence pathogen watchlist configuration."""

    version: str = Field(default=DEFAULT_TIER1_WATCHLIST_VERSION, min_length=1)
    source: str = Field(default="pathogen-disco-curated-default", min_length=1)
    match_descendants: bool = True
    entries: list[Tier1WatchlistEntry] = Field(default_factory=default_tier1_watchlist_entries)

    @field_validator("version", "source")
    @classmethod
    def _validate_nonempty_meta(cls, value: str) -> str:
        cleaned = value.strip()
        if not cleaned:
            raise ValueError("Tier1WatchlistConfig version and source must be non-empty")
        return cleaned

    @model_validator(mode="after")
    def _validate_unique_taxids(self) -> Tier1WatchlistConfig:
        seen: set[int] = set()
        dups: list[int] = []
        for entry in self.entries:
            if entry.taxid in seen:
                dups.append(entry.taxid)
            seen.add(entry.taxid)
        if dups:
            dup_str = ", ".join(str(t) for t in sorted(set(dups)))
            raise ValueError(f"Duplicate TaxID(s) in tier1_watchlist.entries: {dup_str}")
        return self

    @property
    def taxids(self) -> frozenset[int]:
        """Return set of configured Tier-1 watchlist TaxIDs."""
        return frozenset(entry.taxid for entry in self.entries)

    @property
    def entry_by_taxid(self) -> dict[int, Tier1WatchlistEntry]:
        """Return lookup mapping from TaxID to Tier1WatchlistEntry."""
        return {entry.taxid: entry for entry in self.entries}


def default_tier1_watchlist_config() -> Tier1WatchlistConfig:
    """Return the default version-pinned Tier-1 watchlist configuration."""
    return Tier1WatchlistConfig()


class ManifestOverride(BaseModel):
    """Key-granularity database/host override requiring explicit audit reason."""

    override_reason: str
    site_root: str | None = None
    required_gadi_storage: list[str] | None = None
    taxonomy: dict[str, Any] | None = None
    databases: dict[str, dict[str, Any] | None] | None = None
    hosts: dict[str, dict[str, Any]] | None = None
    containers: dict[str, str] | None = None
    tier1_watchlist: dict[str, Any] | None = None

    @field_validator("override_reason")
    @classmethod
    def _validate_override_reason(cls, v: str) -> str:
        if not v.strip():
            raise ValueError("override_reason must be a non-empty string")
        return v.strip()


class DatabaseManifest(BaseModel):
    """Immutable reference database, host, container, and Gadi site manifest."""

    schema_version: str = "2.0"
    manifest_id: str
    created_utc: str
    immutable: bool = True
    site_root: str = DEFAULT_GADI_SITE_ROOT
    gadi_project: str = DEFAULT_GADI_PROJECT
    nextflow_module: str = DEFAULT_NEXTFLOW_MODULE
    singularity_module: str = DEFAULT_SINGULARITY_MODULE
    singularity_cache_dir: str = DEFAULT_SINGULARITY_CACHE_DIR
    required_gadi_storage: list[str] = Field(
        default_factory=lambda: list(DEFAULT_GADI_REQUIRED_STORAGE)
    )
    taxonomy: TaxonomySnapshot
    databases: dict[str, DatabaseEntry] = Field(default_factory=dict)
    hosts: dict[str, HostSpec] = Field(default_factory=dict)
    containers: dict[str, str] = Field(default_factory=dict)
    tier1_watchlist: Tier1WatchlistConfig = Field(default_factory=default_tier1_watchlist_config)
    override_reasons: list[str] = Field(default_factory=list)

    @field_validator("databases", mode="before")
    @classmethod
    def _normalize_optional_databases(cls, value: Any) -> Any:
        if value is None:
            return {}
        if not isinstance(value, Mapping):
            return value
        normalized: dict[str, Any] = {}
        for db_key, db_val in value.items():
            if db_key in OPTIONAL_DB_KEYS:
                if db_val is None:
                    continue
                if isinstance(db_val, Mapping) and not _has_nonempty_location(db_val):
                    continue
            normalized[db_key] = db_val
        return normalized


def compute_file_sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute lowercase hexadecimal SHA256 digest of a file."""
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            hasher.update(chunk)
    return hasher.hexdigest()


def compute_manifest_sha256(manifest: DatabaseManifest) -> str:
    """Compute canonical SHA256 digest of a DatabaseManifest."""
    payload = json.dumps(
        manifest.model_dump(mode="json"),
        sort_keys=True,
        separators=(",", ":"),
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _expand_value(value: Any, site_root: str, user_name: str | None) -> Any:
    if isinstance(value, str):
        expanded = value.replace("${site_root}", site_root)
        if user_name is not None:
            expanded = expanded.replace("${USER}", user_name)
            expanded = re.sub(r"\$USER(?![A-Za-z0-9_])", lambda _: user_name, expanded)
        return expanded
    if isinstance(value, list):
        return [_expand_value(item, site_root, user_name) for item in value]
    if isinstance(value, dict):
        return {k: _expand_value(v, site_root, user_name) for k, v in value.items()}
    return value


def expand_site_root(
    manifest: DatabaseManifest,
    site_root_override: str | None = None,
    env: Mapping[str, str] | None = None,
) -> DatabaseManifest:
    """Recursively expand ${site_root} (and $USER in singularity_cache_dir)."""
    data = manifest.model_dump(mode="python")
    effective_site_root = (
        site_root_override if site_root_override is not None else data["site_root"]
    )
    data["site_root"] = effective_site_root
    active_env = env if env is not None else os.environ
    user_name = active_env.get("USER")
    expanded = _expand_value(data, effective_site_root, user_name)
    return DatabaseManifest.model_validate(expanded)


def apply_manifest_override(
    manifest: DatabaseManifest,
    override: ManifestOverride,
) -> DatabaseManifest:
    """Apply a ManifestOverride at key granularity and record override_reason."""
    data = manifest.model_dump(mode="python")

    if override.site_root is not None:
        data["site_root"] = override.site_root
    if override.required_gadi_storage is not None:
        data["required_gadi_storage"] = list(override.required_gadi_storage)

    if override.taxonomy is not None:
        tax_data = dict(data["taxonomy"])
        for key, patch in override.taxonomy.items():
            if isinstance(patch, dict) and isinstance(tax_data.get(key), dict):
                merged = dict(tax_data[key])
                merged.update(patch)
                tax_data[key] = merged
            else:
                tax_data[key] = patch
        data["taxonomy"] = tax_data

    if override.databases is not None:
        dbs = dict(data["databases"])
        for db_key, db_patch in override.databases.items():
            if db_patch is None:
                dbs.pop(db_key, None)
                continue
            existing = dict(dbs.get(db_key, {}))
            existing.update(db_patch)
            dbs[db_key] = existing
        data["databases"] = dbs

    if override.hosts is not None:
        hosts = dict(data["hosts"])
        for host_key, host_patch in override.hosts.items():
            existing = dict(hosts.get(host_key, {}))
            existing.update(host_patch)
            hosts[host_key] = existing
        data["hosts"] = hosts

    if override.containers is not None:
        containers = dict(data["containers"])
        containers.update(override.containers)
        data["containers"] = containers

    if override.tier1_watchlist is not None:
        wl_data = dict(data["tier1_watchlist"])
        wl_data.update(override.tier1_watchlist)
        data["tier1_watchlist"] = wl_data

    reasons = list(data.get("override_reasons", []))
    reasons.append(override.override_reason)
    data["override_reasons"] = reasons
    data["immutable"] = False

    return DatabaseManifest.model_validate(data)


def _read_yaml_or_json(path: Path) -> dict[str, Any]:
    raw_text = path.read_text(encoding="utf-8-sig")
    loaded = yaml.safe_load(raw_text)
    if not isinstance(loaded, dict):
        raise ValueError(f"Expected mapping object in {path}, got {type(loaded).__name__}")
    return loaded


def load_manifest(
    manifest_path: Path | None = None,
    override_path: Path | None = None,
    site_root: str | None = None,
) -> tuple[DatabaseManifest, str]:
    """Load, optionally override, expand site_root, and hash a DatabaseManifest."""
    if manifest_path is None:
        manifest = default_gadi_manifest()
    else:
        manifest_data = _read_yaml_or_json(manifest_path)
        manifest = DatabaseManifest.model_validate(manifest_data)

    if override_path is not None:
        override_data = _read_yaml_or_json(override_path)
        override = ManifestOverride.model_validate(override_data)
        manifest = apply_manifest_override(manifest, override)

    resolved = expand_site_root(manifest, site_root_override=site_root)
    return resolved, compute_manifest_sha256(resolved)


def default_gadi_manifest() -> DatabaseManifest:
    """Return verified NCI Gadi site defaults (project on47)."""
    return DatabaseManifest(
        schema_version="2.0",
        manifest_id="gadi_on47_v2_default",
        created_utc="2026-11-27T00:00:00Z",
        immutable=True,
        site_root=DEFAULT_GADI_SITE_ROOT,
        gadi_project=DEFAULT_GADI_PROJECT,
        nextflow_module=DEFAULT_NEXTFLOW_MODULE,
        singularity_module=DEFAULT_SINGULARITY_MODULE,
        singularity_cache_dir=DEFAULT_SINGULARITY_CACHE_DIR,
        required_gadi_storage=list(DEFAULT_GADI_REQUIRED_STORAGE),
        taxonomy=TaxonomySnapshot(
            ncbi_taxdump=TaxDumpEntry(
                path=f"{DEFAULT_GADI_BACKUP_ROOT}/taxdump/",
                required_files=["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                approx_size_gb=0.498,
                stage_to_jobfs_policy="always",
                required_gadi_storage=["gdata/on47"],
            ),
            ictv_vmr=None,
        ),
        databases={
            "blast_core_nt": DatabaseEntry(
                db_prefix="${site_root}/core_nt/core_nt",
                path="${site_root}/core_nt/",
                alias_file="core_nt.nal",
                approx_size_gb=2300.0,
                stage_to_jobfs_policy="direct_gdata",
                required_gadi_storage=["gdata/xb25"],
            ),
            "diamond_nr": DatabaseEntry(
                path="${site_root}/diamond/clustered_nr.dmnd",
                approx_size_gb=180.0,
                stage_to_jobfs_policy="direct_gdata",
                recommended_jobfs_gb=20.0,
                required_gadi_storage=["gdata/xb25"],
            ),
            "kraken2_pluspfp": DatabaseEntry(
                path="${site_root}/kraken2/pluspf_20240319/",
                approx_size_gb=92.0,
                stage_to_jobfs_policy="direct_gdata",
                recommended_jobfs_gb=150.0,
                required_gadi_storage=["gdata/xb25"],
            ),
            "kraken2_hprc": DatabaseEntry(
                path="${site_root}/kraken2/HPRC_db/",
                approx_size_gb=4.7,
                stage_to_jobfs_policy="direct_gdata",
                recommended_jobfs_gb=10.0,
                required_gadi_storage=["gdata/xb25"],
            ),
            "cdd_rpsblast": DatabaseEntry(
                db_prefix=f"{DEFAULT_GADI_BACKUP_ROOT}/blast/cdd",
                path=f"{DEFAULT_GADI_BACKUP_ROOT}/blast/",
                approx_size_gb=3.6,
                stage_to_jobfs_policy="always",
                required_gadi_storage=["gdata/on47"],
            ),
            "metacoxi": DatabaseEntry(
                bowtie2_prefix="${site_root}/bowtie2/metacoxi/MetaCOXI",
                taxonomy_tsv="${site_root}/bowtie2/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv",
                stage_to_jobfs_policy="always",
                required_gadi_storage=["gdata/xb25"],
            ),
        },
        hosts={
            "Anser_anser": HostSpec(
                host_taxid=8843,
                assembly="bAnsAns1.hap1.1",
                accession="GCA_964211835.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Anser_anser/Anser_anser"
                ),
                expected_host_class="Aves",
                sex_system="ZW",
                sex_check_supported=False,
            ),
            "Eolophus_roseicapilla": HostSpec(
                host_taxid=176039,
                assembly="ASM4020769v1",
                accession="GCA_040207695.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Eolophus_roseicapilla/Eolophus_roseicapilla"
                ),
                expected_host_class="Aves",
                sex_check_supported=False,
            ),
            "Equus_caballus": HostSpec(
                host_taxid=9796,
                assembly="TB-T2T",
                accession="GCA_041296265.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Equus_caballus/Equus_caballus"
                ),
                expected_host_class="Mammalia",
                sex_check_supported=False,
            ),
            "Felis_catus": HostSpec(
                host_taxid=9685,
                assembly="F.catus_OcraZ1_1.0",
                accession="GCA_051911835.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Felis_catus/Felis_catus"
                ),
                expected_host_class="Mammalia",
                sex_system="XY",
                sex_check_supported=False,
            ),
            "Homo_sapiens": HostSpec(
                host_taxid=9606,
                assembly="T2T-CHM13v2.0+IPD-IMGT-HLA-v3.55+MT",
                accession="GCF_009914755.1",
                fcs_screened=True,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Homo_sapiens/Homo_sapiens"
                ),
                expected_host_class="Mammalia",
                sex_system="XY",
                chrX="NC_060947.1",
                chrY="NC_060948.1",
                chrX_nonpar_len_bp=151_000_000,
                chrY_nonpar_len_bp=59_000_000,
                mito="NC_012920.1",
                sex_check_supported=True,
            ),
            "Nymphicus_hollandicus": HostSpec(
                host_taxid=13180,
                assembly="ASM982343v2",
                accession="GCA_009823435.2",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Nymphicus_hollandicus/Nymphicus_hollandicus"
                ),
                expected_host_class="Aves",
                sex_check_supported=False,
            ),
            "Psittacula_echo": HostSpec(
                host_taxid=232653,
                assembly="bPsiEch3.1",
                accession="GCA_963264785.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Psittacula_echo/Psittacula_echo"
                ),
                expected_host_class="Aves",
                sex_check_supported=False,
            ),
            "Pteropus_alecto": HostSpec(
                host_taxid=9402,
                assembly="ASM32557v1",
                accession="GCF_000325575.1",
                fcs_screened=True,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Pteropus_alecto/Pteropus_alecto"
                ),
                expected_host_class="Mammalia",
                sex_check_supported=False,
            ),
            "Rousettus_aegyptiacus": HostSpec(
                host_taxid=9407,
                assembly="mRouAeg1.p",
                accession="GCF_014176215.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Rousettus_aegyptiacus/Rousettus_aegyptiacus"
                ),
                expected_host_class="Mammalia",
                sex_check_supported=False,
            ),
            "Sus_scrofa": HostSpec(
                host_taxid=9823,
                assembly="Sscrofa11.1+IPD-MHC-v3.12",
                accession="GCF_000003025.6",
                fcs_screened=True,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Sus_scrofa/Sus_scrofa"
                ),
                expected_host_class="Mammalia",
                sex_system="XY",
                chrX="NC_010461.5",
                chrY="NC_010462.3",
                sex_check_supported=False,
            ),
            "Trichoglossus_moluccanus": HostSpec(
                host_taxid=1549204,
                assembly="ASM4105322v1",
                accession="GCA_041053225.1",
                fcs_screened=False,
                hostile_masked_bowtie2_prefix=(
                    f"{DEFAULT_GADI_BACKUP_ROOT}/bowtie2/Trichoglossus_moluccanus/"
                    "Trichoglossus_moluccanus"
                ),
                expected_host_class="Aves",
                sex_check_supported=False,
            ),
        },
        containers={},
        override_reasons=[],
    )
