"""Canonical orthogonal output schemas (Trade-Off 7 Option A) and normalized 02_/03_ aliases."""

from __future__ import annotations

import re
from collections.abc import Sequence
from enum import StrEnum
from typing import Any

from pydantic import (
    AliasChoices,
    BaseModel,
    ConfigDict,
    Field,
    computed_field,
    field_validator,
    model_validator,
)

from pathogen_disco.schemas.config import InputType, RunMode, SpecimenClass


class KingdomGroup(StrEnum):
    """Top-level biological grouping for report stratification."""

    VIRUSES = "viruses"
    BACTERIA = "bacteria"
    FUNGI = "fungi"
    EUK_PARASITE = "eukaryotic_parasite"
    HOST_METAZOA = "host_metazoa"
    ARCHAEA = "archaea"
    OTHER_EUK = "other_eukaryota"
    UNCLASSIFIED = "unclassified"

    @classmethod
    def _missing_(cls, value: object) -> KingdomGroup | None:
        if not isinstance(value, str):
            return None
        normalized = value.strip().lower()
        alias_map = {
            "eukaryotic_parasites": cls.EUK_PARASITE,
            "host_vertebrata": cls.HOST_METAZOA,
            "metazoa": cls.HOST_METAZOA,
            "virus": cls.VIRUSES,
        }
        if normalized in alias_map:
            return alias_map[normalized]
        for member in cls:
            if member.value == normalized:
                return member
        return None


class TaxIDResolutionStatus(StrEnum):
    """NCBI TaxDump resolution status."""

    ACTIVE = "active"
    MERGED = "merged"
    DELETED = "deleted"
    MISSING_OR_ZERO = "missing_or_zero"

    @classmethod
    def _missing_(cls, value: object) -> TaxIDResolutionStatus | None:
        if not isinstance(value, str):
            return None
        normalized = value.strip().lower()
        alias_map = {
            "merged_remapped": cls.MERGED,
            "deleted_taxid": cls.DELETED,
        }
        if normalized in alias_map:
            return alias_map[normalized]
        for member in cls:
            if member.value == normalized:
                return member
        return None


class ConfidenceTier(StrEnum):
    """Analytical confidence tier (orthogonal to QuarantineStatus)."""

    HIGH_CONFIDENCE = "high_confidence"
    MODERATE_CONFIDENCE = "moderate_confidence"
    LOW_CONFIDENCE_CANDIDATE = "low_confidence_candidate"
    FLAGGED_ARTIFACT_OR_BACKGROUND = "flagged_artifact_or_background"


class QuarantineStatus(StrEnum):
    """Ten-state artifact/contamination quarantine classification."""

    CLEAN = "CLEAN"
    POSSIBLE_KITOME = "POSSIBLE_KITOME"
    LIKELY_KITOME = "LIKELY_KITOME"
    INDEX_HOP_SUSPECT = "INDEX_HOP_SUSPECT"
    EVE_ARTIFACT = "EVE_ARTIFACT"
    VECTOR_OR_SPIKEIN_ARTIFACT = "VECTOR_OR_SPIKEIN_ARTIFACT"
    HOST_EXON_BLEED = "HOST_EXON_BLEED"
    CHIMERIC_SPLIT_QUARANTINE = "CHIMERIC_SPLIT_QUARANTINE"
    DB_CONTAMINANT_OR_REPEAT = "DB_CONTAMINANT_OR_REPEAT"
    CLONAL_STACK_ARTIFACT = "CLONAL_STACK_ARTIFACT"

    @classmethod
    def _missing_(cls, value: object) -> QuarantineStatus | None:
        if not isinstance(value, str):
            return None
        normalized = value.strip().upper()
        alias_map = {
            "HOST_BLEED_SUSPECT": cls.HOST_EXON_BLEED,
            "CHIMERIC_CONTIG": cls.CHIMERIC_SPLIT_QUARANTINE,
        }
        if normalized in alias_map:
            return alias_map[normalized]
        for member in cls:
            if member.value == normalized:
                return member
        return None


class EvidenceBasis(StrEnum):
    """Primary analytical evidence modality supporting a call."""

    CONTIG_MULTI_MODALITY = "contig_multi_modality"
    CONTIG_NT_ONLY = "contig_nt_only"
    CONTIG_NR_ONLY = "contig_nr_only"
    READ_ONLY_VERIFIED = "read_only_verified"
    READ_ONLY_KMER = "read_only_kmer"
    RRNA_MARKER_ONLY = "rrna_marker_only"


EMPTY_RUN_STATUS: str = "COMPLETED_NO_CONTIGS"
EMPTY_STATUS_ALIASES: set[str] = {
    "EMPTY_NO_CONTIGS",
    "COMPLETED_EMPTY_INPUT",
    "COMPLETED_NO_CONTIGS",
}

CALL_TIER_ALIASES: dict[str, str] = {
    "QUARANTINED_KITOME": "QUARANTINED_KITOME_NTC",
    "CHIMERIC_REVIEW": "QUARANTINED_CHIMERA",
    "QUARANTINED_VECTOR_OR_SPIKEIN": "QUARANTINED_VECTOR_ARTIFACT",
    "LOW_CONFIDENCE_READ_CANDIDATE": "TRACE_ALERT_REVIEW",
    "MARKER_ONLY_REVIEW": "LOW_CONFIDENCE_CANDIDATE",
}

TAXID_RESOLUTION_FLAG_ALIASES: dict[str, str] = {
    "merged_taxid_resolved": "TAXID_REDIRECTED",
    "deleted_or_missing_taxid_in_top_hit": "TAXID_DELETED",
}


def normalize_call_tier(tier: str) -> str:
    """Normalize legacy/alternate call tier strings to canonical labels."""
    return CALL_TIER_ALIASES.get(tier, tier)


def normalize_empty_status(status: str) -> str:
    """Normalize empty-sample status strings to COMPLETED_NO_CONTIGS."""
    return EMPTY_RUN_STATUS if status in EMPTY_STATUS_ALIASES else status


def _coerce_optional_taxid(value: Any) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError("taxid cannot be boolean")
    if isinstance(value, float):
        raise ValueError(f"taxid cannot be float: {value!r}")
    if isinstance(value, int):
        return None if value <= 0 else value
    if isinstance(value, str):
        cleaned = value.strip()
        if cleaned == "":
            return None
        if not re.fullmatch(r"[+-]?[0-9]+", cleaned):
            raise ValueError(f"Invalid integer taxid string: {value!r}")
        parsed = int(cleaned)
        return None if parsed <= 0 else parsed
    parsed = int(value)
    return None if parsed <= 0 else parsed


def _dedup_ordered(items: Sequence[str]) -> list[str]:
    seen: set[str] = set()
    result: list[str] = []
    for item in items:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result


def compute_final_confidence(
    confidence_tier: ConfidenceTier,
    quarantine_status: QuarantineStatus,
) -> str:
    """Map orthogonal ConfidenceTier + QuarantineStatus to legacy final_confidence string."""
    if confidence_tier == ConfidenceTier.HIGH_CONFIDENCE:
        return "high"
    if confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE:
        return "medium"
    if confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE:
        return "low"
    if quarantine_status in {
        QuarantineStatus.EVE_ARTIFACT,
        QuarantineStatus.HOST_EXON_BLEED,
        QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
        QuarantineStatus.POSSIBLE_KITOME,
    }:
        return "low"
    return "none"


def compute_call_tier(
    *,
    confidence_tier: ConfidenceTier,
    quarantine_status: QuarantineStatus,
    kingdom_group: KingdomGroup,
    evidence_basis: EvidenceBasis,
    assembly_status: str = "assembled",
    total_reads_attributed: int = 0,
    warnings: Sequence[str] = (),
    decision_trace: Sequence[str] = (),
    taxid: int | None = None,
    is_univec_vector_artifact: bool = False,
    is_spikein_artifact: bool = False,
    is_split_daughter: bool = False,
    is_tier1_alert: bool = False,
) -> str:
    """Compute discriminated call_tier string from orthogonal v2.0 state."""
    if quarantine_status != QuarantineStatus.CLEAN:
        if quarantine_status == QuarantineStatus.INDEX_HOP_SUSPECT:
            return "QUARANTINED_INDEX_HOP"
        if quarantine_status == QuarantineStatus.CLONAL_STACK_ARTIFACT:
            return "REJECTED_NTC_OR_CLONAL_STACK"
        if quarantine_status == QuarantineStatus.LIKELY_KITOME:
            if (
                assembly_status == "unassembled_read_rescue"
                or "CLONAL_UNASSEMBLED_STACK" in warnings
            ):
                return "REJECTED_NTC_OR_CLONAL_STACK"
            return "QUARANTINED_KITOME_NTC"
        if quarantine_status == QuarantineStatus.POSSIBLE_KITOME:
            return "POSSIBLE_KITOME_REVIEW"
        if quarantine_status == QuarantineStatus.EVE_ARTIFACT:
            return "SUSPECTED_EVE"
        if quarantine_status == QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT:
            joined = " ".join([*warnings, *decision_trace]).lower()
            if (
                is_spikein_artifact
                or taxid in {10847, 2844188}
                or any(tok in joined for tok in ("spikein", "phix", "ercc"))
            ):
                return "QUARANTINED_SPIKEIN_ARTIFACT"
            if is_univec_vector_artifact or any(
                tok in joined for tok in ("vector", "univec", "synthetic_construct")
            ):
                return "QUARANTINED_VECTOR_ARTIFACT"
            return "QUARANTINED_VECTOR_OR_SPIKEIN"
        if quarantine_status == QuarantineStatus.HOST_EXON_BLEED:
            return "QUARANTINED_HOST_BLEED"
        if quarantine_status == QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE:
            return "QUARANTINED_CHIMERA"
        if quarantine_status == QuarantineStatus.DB_CONTAMINANT_OR_REPEAT:
            return "REJECTED_DB_CONTAMINATION"

    if kingdom_group == KingdomGroup.HOST_METAZOA:
        return "HOST_BACKGROUND"

    if (
        is_split_daughter or "derived_from_chimeric_split" in warnings
    ) and confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE:
        return "SPLIT_LOW_CONFIDENCE"

    if evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED:
        if confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE:
            return "PROBABLE_UNASSEMBLED"
        if (
            is_tier1_alert
            or (1 <= total_reads_attributed <= 4)
            or "HIGH_CONSEQUENCE_TRACE_ALERT" in warnings
        ):
            return "TRACE_ALERT_REVIEW"
        return "LOW_CONFIDENCE_READ_CANDIDATE"

    if confidence_tier == ConfidenceTier.HIGH_CONFIDENCE:
        return "CONFIRMED_PATHOGEN"
    if confidence_tier == ConfidenceTier.MODERATE_CONFIDENCE:
        return "PROBABLE_PATHOGEN"
    return "LOW_CONFIDENCE_CANDIDATE"


class QCStatus(BaseModel):
    """Per-sample host, COI, sex-check, and rRNA depletion QC state."""

    model_config = ConfigDict(extra="ignore")

    sample_id: str | None = None
    host_coi_top_taxid: int | None = None
    host_coi_top_name: str | None = None
    host_coi_fraction: float = Field(default=0.0, ge=0.0)
    host_coi_concordant: bool | None = None
    coi_status: str = "NOT_RUN"
    species_table: dict[str, Any] = Field(default_factory=dict)
    genetic_sex_call: str = "INDETERMINATE"
    sex_concordant: bool | None = None
    phix_reads_removed: int = Field(default=0, ge=0)
    ercc_reads_removed: int = Field(default=0, ge=0)
    polyx_length_dropped: int = Field(default=0, ge=0)
    rrna_reads_discarded: int = Field(default=0, ge=0)
    rrna_total_pct: float | None = Field(default=None, ge=0.0)
    rrna_host_pct: float | None = Field(default=None, ge=0.0)
    rrna_bacterial_pct: float | None = Field(default=None, ge=0.0)
    rrna_euk_microbial_pct: float | None = Field(default=None, ge=0.0)
    rrna_other_pct: float | None = Field(default=None, ge=0.0)
    effective_nonrrna_read_pairs: int | None = Field(default=None, ge=0)
    ribo_depletion_status: str = "NOT_APPLICABLE"
    can_certify_negative: bool = True
    human_handler_reads_rpm: float = Field(default=0.0, ge=0.0)
    qc_flags: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _sync_qc_flag_aliases(self) -> QCStatus:
        flags = list(self.qc_flags)
        if (
            "HOST_COI_MISMATCH" in flags
            and "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" not in flags
        ):
            flags.append("SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION")
        elif (
            "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" in flags
            and "HOST_COI_MISMATCH" not in flags
        ):
            flags.append("HOST_COI_MISMATCH")

        if "SEX_DISCORDANCE" in flags and "SEX_MISMATCH_ALERT" not in flags:
            flags.append("SEX_MISMATCH_ALERT")
        elif "SEX_MISMATCH_ALERT" in flags and "SEX_DISCORDANCE" not in flags:
            flags.append("SEX_DISCORDANCE")

        self.qc_flags = _dedup_ordered(flags)
        return self

    @computed_field  # type: ignore[prop-decorator]
    @property
    def ribo_depletion_qc_status(self) -> str:
        mapping = {
            "FAIL": "FAIL_RIBO_DEPLETION",
            "WARN": "PARTIAL_RIBO_DEPLETION_WARN",
            "NOT_APPLICABLE": "NOT_APPLICABLE_DNA",
            "PASS": "PASS",
        }
        return mapping.get(self.ribo_depletion_status, self.ribo_depletion_status)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def called_sex(self) -> str:
        if self.genetic_sex_call in {"INDETERMINATE_LOW_DEPTH", "INDETERMINATE"}:
            return "Undetermined_Low_Depth"
        return self.genetic_sex_call


class CompetingTaxon(BaseModel):
    """Runner-up taxon summary preserved for audit and borderline calls."""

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
    """Per-contig consensus taxonomy and artifact/quarantine decision record."""

    model_config = ConfigDict(populate_by_name=True, extra="ignore")

    sample_id: str
    contig_id: str
    split_parent_contig_id: str | None = None
    contig_len_bp: int
    mapped_reads: int
    rpm_total_reads: float
    tpm_nonhost: float | None = None
    mean_depth: float | None = None
    host_autosomal_median_depth: float | None = None
    coverage_breadth_pct: float = 0.0
    read_dispersion_kmer_bins: int | None = None
    is_chimeric_suspect: bool = False
    is_rrna_or_its_locus: bool = False
    is_conserved_housekeeping: bool = False
    is_univec_vector_artifact: bool = False
    is_db_contaminant_or_host_repeat: bool = False
    is_spikein_artifact: bool = False
    amr_suppressed_vector: bool = False
    eve_risk_flags: list[str] = Field(default_factory=list)
    cdd_domains: list[str] = Field(default_factory=list)
    amr_genes: list[str] = Field(default_factory=list)
    final_taxid: int | None = None
    final_name: str
    final_rank: str
    final_kingdom_group: KingdomGroup
    ictv_binomial: str | None = None
    vernacular_alias: str | None = None
    taxid_resolution_status: TaxIDResolutionStatus = TaxIDResolutionStatus.ACTIVE
    confidence_tier: ConfidenceTier
    quarantine_status: QuarantineStatus = Field(
        default=QuarantineStatus.CLEAN,
        validation_alias=AliasChoices("quarantine_status", "contamination_status"),
    )
    evidence_basis: EvidenceBasis
    support_fraction: float
    nt_support_summary: dict[str, Any] | None = None
    nr_support_summary: dict[str, Any] | None = None
    competing_taxa: list[CompetingTaxon] = Field(default_factory=list)
    decision_trace: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)

    @field_validator("final_taxid", mode="before")
    @classmethod
    def _validate_final_taxid(cls, v: Any) -> int | None:
        return _coerce_optional_taxid(v)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def contamination_status(self) -> str:
        return self.quarantine_status.value

    @computed_field  # type: ignore[prop-decorator]
    @property
    def final_assignment(self) -> str:
        return self.final_name

    @computed_field  # type: ignore[prop-decorator]
    @property
    def final_confidence(self) -> str:
        return compute_final_confidence(self.confidence_tier, self.quarantine_status)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def is_chimeric(self) -> bool:
        return self.is_chimeric_suspect

    @computed_field  # type: ignore[prop-decorator]
    @property
    def is_rrna_marker(self) -> bool:
        return self.is_rrna_or_its_locus

    @computed_field  # type: ignore[prop-decorator]
    @property
    def flags(self) -> list[str]:
        derived: list[str] = []
        if self.is_db_contaminant_or_host_repeat:
            derived.append("db_contaminant_or_host_repeat")
        if self.is_rrna_or_its_locus:
            derived.append("conserved_rrna_marker")
        if self.is_chimeric_suspect:
            derived.append("cross_domain_chimeric_contig")
        if self.split_parent_contig_id is not None:
            derived.append("derived_from_chimeric_split")
        return _dedup_ordered([*self.warnings, *self.eve_risk_flags, *derived])

    @computed_field  # type: ignore[prop-decorator]
    @property
    def call_tier(self) -> str:
        return compute_call_tier(
            confidence_tier=self.confidence_tier,
            quarantine_status=self.quarantine_status,
            kingdom_group=self.final_kingdom_group,
            evidence_basis=self.evidence_basis,
            total_reads_attributed=self.mapped_reads,
            warnings=self.warnings,
            decision_trace=self.decision_trace,
            taxid=self.final_taxid,
            is_univec_vector_artifact=self.is_univec_vector_artifact,
            is_spikein_artifact=self.is_spikein_artifact,
            is_split_daughter=(self.split_parent_contig_id is not None),
        )


class TaxonSummaryCall(BaseModel):
    """Per-sample, per-taxon aggregated analytical call (Trade-Off 7 Option A)."""

    model_config = ConfigDict(populate_by_name=True, extra="ignore")

    sample_id: str
    taxid: int | None = None
    unresolved_taxid_key: str | None = None
    taxid_resolution_status: TaxIDResolutionStatus = TaxIDResolutionStatus.ACTIVE
    scientific_name: str
    rank: str
    kingdom_group: KingdomGroup
    ictv_binomial: str | None = None
    confidence_tier: ConfidenceTier
    quarantine_status: QuarantineStatus = Field(
        default=QuarantineStatus.CLEAN,
        validation_alias=AliasChoices("quarantine_status", "contamination_status"),
    )
    evidence_basis: EvidenceBasis
    assembly_status: str = "assembled"
    n_contigs: int = 0
    total_assembled_bp: int = 0
    max_contig_len_bp: int = 0
    unassembled_verified_reads: int = 0
    distinct_kmer_positions: int | None = None
    total_reads_attributed: int = 0
    rpm_total_reads: float = 0.0
    tpm_nonhost_sum: float | None = None
    estimated_genome_breadth_pct: float | None = None
    n_distinct_orfs: int = 0
    hallmark_domains: list[str] = Field(default_factory=list)
    amr_genes: list[str] = Field(default_factory=list)
    clinical_context_flag: str | None = None
    wildlife_novelty_flag: str | None = None
    donor_sample_id: str | None = None
    batch_ntc_ratio: float | None = None
    batch_lane_max_ratio: float | None = None
    is_univec_vector_artifact: bool = False
    is_spikein_artifact: bool = False
    is_split_daughter: bool = False
    is_tier1_alert: bool = False
    eve_risk_flags: list[str] = Field(default_factory=list)
    qc_flags: list[str] = Field(default_factory=list)
    competing_taxa: list[CompetingTaxon] = Field(default_factory=list)
    decision_trace: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)

    @field_validator("taxid", mode="before")
    @classmethod
    def _validate_taxid(cls, v: Any) -> int | None:
        return _coerce_optional_taxid(v)

    @model_validator(mode="after")
    def _ensure_unresolved_key(self) -> TaxonSummaryCall:
        if self.taxid is None and self.unresolved_taxid_key is None:
            self.unresolved_taxid_key = (
                f"{self.taxid_resolution_status.value.upper()}:{self.scientific_name}"
            )
        return self

    @computed_field  # type: ignore[prop-decorator]
    @property
    def contamination_status(self) -> str:
        return self.quarantine_status.value

    @computed_field  # type: ignore[prop-decorator]
    @property
    def call_tier(self) -> str:
        return compute_call_tier(
            confidence_tier=self.confidence_tier,
            quarantine_status=self.quarantine_status,
            kingdom_group=self.kingdom_group,
            evidence_basis=self.evidence_basis,
            assembly_status=self.assembly_status,
            total_reads_attributed=self.total_reads_attributed,
            warnings=self.warnings,
            decision_trace=self.decision_trace,
            taxid=self.taxid,
            is_univec_vector_artifact=self.is_univec_vector_artifact,
            is_spikein_artifact=self.is_spikein_artifact,
            is_split_daughter=self.is_split_daughter,
            is_tier1_alert=self.is_tier1_alert,
        )

    @computed_field  # type: ignore[prop-decorator]
    @property
    def final_confidence(self) -> str:
        return compute_final_confidence(self.confidence_tier, self.quarantine_status)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def read_pairs(self) -> int:
        return self.total_reads_attributed

    @computed_field  # type: ignore[prop-decorator]
    @property
    def donor_sample(self) -> str | None:
        return self.donor_sample_id

    @computed_field  # type: ignore[prop-decorator]
    @property
    def flags(self) -> list[str]:
        return _dedup_ordered([*self.warnings, *self.eve_risk_flags, *self.qc_flags])

    @computed_field  # type: ignore[prop-decorator]
    @property
    def status(self) -> str:
        if (
            self.evidence_basis == EvidenceBasis.RRNA_MARKER_ONLY
            or "uncorroborated_marker_only" in self.warnings
        ):
            return "marker_only_review"
        return self.call_tier.lower()

    @computed_field  # type: ignore[prop-decorator]
    @property
    def reported_as_pathogen(self) -> bool:
        return (
            self.quarantine_status == QuarantineStatus.CLEAN
            and self.kingdom_group
            not in {
                KingdomGroup.HOST_METAZOA,
                KingdomGroup.OTHER_EUK,
                KingdomGroup.UNCLASSIFIED,
            }
            and self.confidence_tier
            in {
                ConfidenceTier.HIGH_CONFIDENCE,
                ConfidenceTier.MODERATE_CONFIDENCE,
            }
        )


class ProvenanceBundle(BaseModel):
    """Frozen run provenance bundle emitted by preflight and report."""

    schema_version: str = "2.0"
    manifest_id: str | None = None
    manifest_sha256: str
    resolved_manifest: dict[str, Any] = Field(default_factory=dict)
    override_reasons: list[str] = Field(default_factory=list)
    preflight_passed: bool | None = None
    mode: RunMode
    input_type: InputType
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED
    batch_incomplete: bool = False
    container_digests: dict[str, str] = Field(default_factory=dict)
    tool_versions: dict[str, str] = Field(default_factory=dict)
    git_commit: str | None = None
    created_utc: str
    tradeoffs_applied: dict[str, str] = Field(
        default_factory=lambda: {
            "1": "B",
            "2": "A",
            "3": "A",
            "4": "A",
            "5": "B",
            "6": "A",
            "7": "A",
        }
    )

    @computed_field  # type: ignore[prop-decorator]
    @property
    def override_applied(self) -> bool:
        return len(self.override_reasons) > 0


class ShadowDeltaCategory(StrEnum):
    """v1.3.1 vs v2.0 shadow-mode comparison categories."""

    CONCORDANT = "CONCORDANT"
    RESCUED_UNASSEMBLED = "RESCUED_UNASSEMBLED"
    RESCUED_FROM_TOP10_OCCLUSION = "RESCUED_FROM_TOP10_OCCLUSION"
    QUARANTINED_VECTOR_OR_SPIKEIN = "QUARANTINED_VECTOR_OR_SPIKEIN"
    QUARANTINED_KITOME = "QUARANTINED_KITOME"
    QUARANTINED_INDEX_HOP = "QUARANTINED_INDEX_HOP"
    QUARANTINED_EVE = "QUARANTINED_EVE"
    QUARANTINED_HOST_BLEED = "QUARANTINED_HOST_BLEED"
    QUARANTINED_DB_CONTAMINATION = "QUARANTINED_DB_CONTAMINATION"
    QUARANTINED_CHIMERA = "QUARANTINED_CHIMERA"
    UNIT_BUG_FIXED = "UNIT_BUG_FIXED"
    RANK_REFINED = "RANK_REFINED"
    V1_ONLY_UNEXPLAINED = "V1_ONLY_UNEXPLAINED"
    V2_ONLY_NEW_CALL = "V2_ONLY_NEW_CALL"


class ShadowDeltaRecord(BaseModel):
    """Per-taxon comparison record between v1.3.1 and v2.0 calls."""

    sample_id: str
    taxid: int | None = None
    scientific_name: str
    kingdom_group: KingdomGroup | None = None
    delta_category: ShadowDeltaCategory
    v1_present: bool = False
    v1_rank: str | None = None
    v1_confidence: str | None = None
    v1_top10_included: bool | None = None
    v1_tpm: float | None = None
    v2_present: bool = False
    v2_rank: str | None = None
    v2_confidence_tier: ConfidenceTier | None = None
    v2_quarantine_status: QuarantineStatus | None = None
    v2_call_tier: str | None = None
    v2_rpm: float | None = None
    rationale: str = ""
    decision_trace: list[str] = Field(default_factory=list)
