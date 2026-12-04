"""Configuration, sample context, and batch manifest schemas (Trade-Offs 1-7)."""

from __future__ import annotations

from enum import StrEnum
from typing import Any, Literal

from pydantic import (
    AliasChoices,
    BaseModel,
    ConfigDict,
    Field,
    field_validator,
    model_validator,
)


class RunMode(StrEnum):
    """Analytical operating mode."""

    CLINICAL = "clinical"
    WILDLIFE = "wildlife"


class InputType(StrEnum):
    """Nucleic acid input modality."""

    RNA = "rna"
    DNA = "dna"


class SpecimenClass(StrEnum):
    """Anatomical compartment / sterility class."""

    STERILE = "sterile"
    NON_STERILE = "non_sterile"
    UNSPECIFIED = "unspecified"


class ReadLayout(StrEnum):
    """Sequencing read layout."""

    PAIRED_END = "paired_end"
    SINGLE_END = "single_end"
    LONG_READ = "long_read"


def normalize_declared_sex(value: Any) -> Literal["M", "F", "Unknown"] | None:
    """Normalize declared sex labels to canonical M / F / Unknown / None."""
    if value is None:
        return None
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in {"", "none", "na", "null"}:
            return None
        if lowered in {"m", "male"}:
            return "M"
        if lowered in {"f", "female"}:
            return "F"
        if lowered in {"unknown", "u", "undetermined"}:
            return "Unknown"
    raise ValueError(f"Invalid declared_sex value: {value!r}")


def normalize_sex_system(value: Any) -> Literal["XY", "ZW"] | None:
    """Normalize sex chromosome system strings."""
    if value is None:
        return None
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in {"", "none", "na", "null"}:
            return None
        if lowered == "xy":
            return "XY"
        if lowered == "zw":
            return "ZW"
    raise ValueError(f"Invalid sex_system value: {value!r}")


class SampleContext(BaseModel):
    """Per-sample biological, sequencing, and control metadata."""

    model_config = ConfigDict(populate_by_name=True, extra="ignore")

    sample_id: str = Field(min_length=1)
    batch_id: str = Field(min_length=1)
    flowcell_lane: str | None = None
    i7_index: str | None = None
    i5_index: str | None = None
    mode: RunMode
    input_type: InputType
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED
    declared_host_taxid: int | None = Field(default=None, ge=1)
    declared_host_name: str | None = None
    declared_sex: Literal["M", "F", "Unknown"] | None = None
    sex_system: Literal["XY", "ZW"] | None = None
    is_negative_control: bool = Field(
        default=False,
        validation_alias=AliasChoices("is_negative_control", "is_ntc"),
    )
    is_positive_control: bool = False
    input_dna_rna_ng_ul: float | None = Field(default=None, ge=0.0, allow_inf_nan=False)
    raw_read_pairs: int = Field(ge=0)
    post_fastp_read_pairs: int | None = Field(default=None, ge=0)
    nonhost_read_pairs: int = Field(ge=0)
    skipped_optional_dbs: list[str] = Field(default_factory=list)
    sequencing_platform: str = Field(default="illumina", min_length=1)
    read_layout: ReadLayout = ReadLayout.PAIRED_END

    @field_validator("declared_sex", mode="before")
    @classmethod
    def _validate_declared_sex(cls, v: Any) -> Literal["M", "F", "Unknown"] | None:
        return normalize_declared_sex(v)

    @field_validator("sex_system", mode="before")
    @classmethod
    def _validate_sex_system(cls, v: Any) -> Literal["XY", "ZW"] | None:
        return normalize_sex_system(v)

    @model_validator(mode="after")
    def _validate_read_counts(self) -> SampleContext:
        if self.nonhost_read_pairs > self.raw_read_pairs:
            raise ValueError(
                f"nonhost_read_pairs ({self.nonhost_read_pairs}) cannot exceed "
                f"raw_read_pairs ({self.raw_read_pairs})"
            )
        return self


class RunConfig(BaseModel):
    """Centralized configuration and Trade-Offs 1-7 thresholds."""

    model_config = ConfigDict(extra="ignore")

    # Core Run
    mode: RunMode = RunMode.CLINICAL
    input_type: InputType = InputType.RNA
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED
    host: str | None = None
    expected_host_class: str | None = None
    allow_partial_batch: bool = False
    stage_core_nt_to_jobfs: bool = False
    rrna_engine: Literal["ribodetector", "sortmerna"] = "ribodetector"
    domain_engine: Literal["rpsblast"] = "rpsblast"
    strict_rrna_marker_cap: bool = True
    enable_chimera_split_rescue: bool = True

    # Alignment Quality
    nt_min_evalue: float = 1e-10
    nt_min_bitscore: float = 80.0
    nt_min_aln_len: int = 80
    nt_min_qcov: float = 0.20
    nr_min_evalue: float = 1e-5
    nr_min_bitscore: float = 50.0
    nr_min_aln_len: int = 30
    nr_min_qcov: float = 0.20

    # Weights & Pre-Quarantine
    alpha_nt: float = 2.0
    alpha_nr: float = 1.0
    w_ambiguous: float = 0.25
    univec_min_pident: float = 90.0
    univec_min_aln_len: int = 60
    synthetic_top_band_frac: float = 0.90
    synthetic_natural_protect_frac: float = 0.95
    host_repeat_min_pident: float = 85.0
    spikein_min_pident: float = 95.0

    # Length-Scaled Delta B
    delta_b_min: float = 15.0
    delta_b_short_cap: float = 150.0
    rho_short: float = 0.90
    rho_long: float = 0.97
    long_contig_bp: int = 2000
    exact_tie_rel_bitscore: float = 0.99

    # Mode/Species Gates
    clinical_nt_pident: float = 97.0
    clinical_nr_pident: float = 95.0
    clinical_support_species: float = 0.90
    wildlife_nt_pident: float = 95.0
    wildlife_support_species: float = 0.85
    support_genus: float = 0.75
    support_family: float = 0.70
    support_higher_rank: float = 0.65
    support_domain: float = 0.60
    wildlife_divergent_nr_pident: float = 30.0
    wildlife_divergent_support: float = 0.70
    min_delta_bitscore_runner_up_frac: float = 0.02
    min_delta_bitscore_runner_up_abs: float = 15.0
    strong_nt_median_pident: float = 95.0
    strong_nt_median_qcov: float = 0.70
    strong_nt_support: float = 0.90
    short_contig_clinical_bp: int = 300
    high_conf_contig_min_bp: int = 500
    draft_contig_max_bp: int = 1000

    # Host Depletion (Trade-Off 3)
    host_cigar_aligned_frac_dna: float = 0.70
    host_cigar_aligned_frac_rna: float = 0.65
    host_max_nm_frac: float = 0.08
    hprc_kraken2_confidence: float = 0.25
    hprc_min_hit_groups: int = 3
    skip_hprc_in_wildlife: bool = True

    # Batch-QC (Trade-Off 5)
    r_ntc_threshold: float = 10.0
    r_ntc_likely_kitome: float = 2.0
    decontam_p_threshold: float = 0.05
    decontam_min_ntcs: int = 3
    hop_udi_ceiling: float = 0.02
    hop_combinatorial_ceiling: float = 0.05
    hop_ani_min: float = 99.8
    hop_donor_min_reads: int = 1000
    hop_donor_min_rpm: float = 100.0
    ntc_asm_rescue_min_bp: int = 5000
    ntc_asm_rescue_min_contigs: int = 3
    ntc_asm_rescue_min_reads: int = 1000
    ntc_asm_rescue_ratio: float = 20.0
    ntc_asm_rescue_floor_bp: int = 250

    # Unassembled (Trade-Offs 5 & 6)
    unassembled_probable_min_pairs: int = 5
    unassembled_trace_min_pairs: int = 1
    unassembled_dispersion_ratio_min: float = 2.0
    unassembled_dispersion_bins_min: int = 2
    unassembled_kraken2_conf_clinical: float = 0.15
    unassembled_kraken2_conf_wildlife: float = 0.10
    unassembled_tier1_min_confirmed: int = 3
    unassembled_tier1_min_verified_fraction: float = 0.50
    unassembled_tier1_min_bins: int = 3
    clinical_short_viral_rescue_min_bp: int = 200
    clinical_short_viral_rescue_min_verified_reads: int = 5
    clinical_viral_read_rescue_min_pairs: int = 20
    clinical_viral_read_rescue_min_bins: int = 15
    clinical_viral_read_rescue_min_verified_fraction: float = 0.80
    clinical_viral_read_rescue_min_pident: float = 97.0

    # Wildlife Bleed & COI
    wildlife_host_bleed_rel_bitscore: float = 0.85
    wildlife_euk_nt_corroboration_pident: float = 90.0
    wildlife_euk_nt_corroboration_qcov: float = 0.50
    pooled_coi_declared_max: float = 0.20
    pooled_coi_foreign_vert_min: float = 0.50
    single_coi_swap_min: float = 0.50
    coi_parasite_signal_min_frac: float = 0.05

    # Ribo-Depletion QC
    rrna_warn_pct: float = 50.0
    rrna_fail_pct: float = 70.0
    rrna_host_fail_pct: float = 75.0
    rrna_other_audit_pct: float = 10.0
    min_effective_nonrrna_clinical: int = 1_000_000
    min_effective_nonrrna_wildlife_warn: int = 250_000
    min_effective_nonrrna_wildlife_fail: int = 100_000

    # MetaCOXI
    metacoxi_min_reads: int = 10
    metacoxi_min_cov_pct: float = 25.0
    metacoxi_min_cov_bases: int = 150

    # Sex Check
    sex_min_autosomal_reads: int = 1000
    sex_min_xy_reads: int = 100
    sex_min_heterogametic_reads: int = 20
    sex_homogametic_ratio_max: float = 0.05
    sex_heterogametic_ratio_min: float = 0.20
    sex_heterogametic_ratio_max: float = 2.50

    # Chimera / ORF / EVE
    chimera_min_contig_bp: int = 600
    chimera_min_window_bp: int = 250
    chimera_max_overlap_bp: int = 50
    chimera_min_bitscore: float = 100.0
    chimera_coverage_jump_ratio: float = 5.0
    orf_min_aa_len: int = 30
    orf_overlap_dedup_frac: float = 0.50
    eve_min_internal_stops: int = 2
    eve_prf_exempt_max_stops: int = 3
    eve_host_flank_max_bp: int = 500
    eve_diploid_ratio_min: float = 0.5
    eve_diploid_ratio_max: float = 2.0
    rrna_marker_min_cov_frac: float = 0.40

    @model_validator(mode="after")
    def _validate_threshold_invariants(self) -> RunConfig:
        if not (0.0 < self.rho_short <= self.rho_long < 1.0):
            raise ValueError(
                f"Expected 0 < rho_short ({self.rho_short}) <= rho_long ({self.rho_long}) < 1.0"
            )
        if not (self.delta_b_min > 0.0 and self.delta_b_short_cap >= self.delta_b_min):
            raise ValueError(
                f"Expected delta_b_min ({self.delta_b_min}) > 0 and "
                f"delta_b_short_cap ({self.delta_b_short_cap}) >= delta_b_min"
            )
        if not (0.0 < self.w_ambiguous <= 1.0):
            raise ValueError(f"Expected 0 < w_ambiguous ({self.w_ambiguous}) <= 1.0")
        if not (0.0 <= self.r_ntc_likely_kitome <= self.r_ntc_threshold):
            raise ValueError(
                f"Expected 0 <= r_ntc_likely_kitome ({self.r_ntc_likely_kitome}) <= "
                f"r_ntc_threshold ({self.r_ntc_threshold})"
            )
        if not (0.0 < self.hop_udi_ceiling <= self.hop_combinatorial_ceiling <= 1.0):
            raise ValueError(
                f"Expected 0 < hop_udi_ceiling ({self.hop_udi_ceiling}) <= "
                f"hop_combinatorial_ceiling ({self.hop_combinatorial_ceiling}) <= 1.0"
            )
        if self.unassembled_trace_min_pairs > self.unassembled_probable_min_pairs:
            raise ValueError(
                f"Expected unassembled_trace_min_pairs ({self.unassembled_trace_min_pairs}) <= "
                f"unassembled_probable_min_pairs ({self.unassembled_probable_min_pairs})"
            )
        if not (0.0 <= self.rrna_warn_pct <= self.rrna_fail_pct <= 100.0):
            raise ValueError(
                f"Expected 0 <= rrna_warn_pct ({self.rrna_warn_pct}) <= "
                f"rrna_fail_pct ({self.rrna_fail_pct}) <= 100.0"
            )
        if not (0.0 < self.synthetic_natural_protect_frac <= 1.0):
            raise ValueError(
                "Expected 0 < synthetic_natural_protect_frac "
                f"({self.synthetic_natural_protect_frac}) <= 1.0"
            )
        if not (
            0
            <= self.min_effective_nonrrna_wildlife_fail
            <= self.min_effective_nonrrna_wildlife_warn
        ):
            raise ValueError(
                "Expected 0 <= min_effective_nonrrna_wildlife_fail "
                f"({self.min_effective_nonrrna_wildlife_fail}) <= "
                f"min_effective_nonrrna_wildlife_warn ({self.min_effective_nonrrna_wildlife_warn})"
            )
        return self

    @property
    def min_effective_nonrrna_wildlife(self) -> int:
        """Backward-compatible alias for wildlife non-rRNA warning threshold."""
        return self.min_effective_nonrrna_wildlife_warn


class BatchManifestRow(BaseModel):
    """Per-sample row in the batch-level synchronization manifest."""

    model_config = ConfigDict(populate_by_name=True, extra="ignore")

    sample_id: str = Field(min_length=1)
    batch_id: str | None = None
    flowcell_lane: str | None = None
    i7_index: str | None = None
    i5_index: str | None = None
    is_negative_control: bool = Field(
        default=False,
        validation_alias=AliasChoices("is_negative_control", "is_ntc"),
    )
    is_positive_control: bool = False
    status: str = "COMPLETED"
    input_dna_rna_ng_ul: float | None = Field(default=None, ge=0.0, allow_inf_nan=False)
    raw_read_pairs: int | None = Field(
        default=None,
        ge=0,
        validation_alias=AliasChoices("raw_read_pairs", "total_raw_reads", "total_reads"),
    )
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED
    declared_host_taxid: int | None = Field(default=None, ge=1)
    declared_host_name: str | None = None
    declared_sex: Literal["M", "F", "Unknown"] | None = None

    @field_validator(
        "batch_id", "flowcell_lane", "i7_index", "i5_index", "declared_host_name", mode="before"
    )
    @classmethod
    def _strip_optional_str(cls, v: Any) -> str | None:
        if v is None:
            return None
        cleaned = str(v).strip()
        return cleaned if cleaned else None

    @field_validator("sample_id", mode="before")
    @classmethod
    def _strip_sample_id(cls, v: Any) -> str:
        if v is None:
            return ""
        return str(v).strip()

    @field_validator("status", mode="before")
    @classmethod
    def _normalize_status(cls, v: Any) -> str:
        if v is None:
            return "COMPLETED"
        cleaned = str(v).strip().upper()
        return cleaned if cleaned else "COMPLETED"

    @field_validator("declared_sex", mode="before")
    @classmethod
    def _validate_declared_sex(cls, v: Any) -> Literal["M", "F", "Unknown"] | None:
        return normalize_declared_sex(v)
