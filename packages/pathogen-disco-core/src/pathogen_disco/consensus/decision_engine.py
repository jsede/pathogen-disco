"""Mode-adaptive consensus decision engine (M3)."""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import polars as pl
import yaml

from pathogen_disco.consensus.cdd_resolver import (
    CONSERVED_HOUSEKEEPING_DOMAINS,
    CddIdEntry,
    ResolvedCddDomain,
    load_cdd_id_table,
    resolve_cdd_hits,
    summarize_taxon_cdd_domains,
)
from pathogen_disco.consensus.lca import (
    MergedHit,
    ModalityPlacement,
    check_pre_quarantine,
    hit_matches_blocklist,
    infer_parent_contig,
    merge_multi_hsp_hits,
    normalize_blocked_accessions,
    place_modality_hits,
)
from pathogen_disco.consensus.taxdump import (
    TaxDumpIndex,
    ancestor_path,
    canonical_species_taxid,
    classify_kingdom_group,
    compile_watchlist_taxids,
    is_clinical_bacteriophage,
    is_clinical_curated_virus,
    is_clinical_human_parasite,
    is_descendant_or_equal,
    lineage_has_name_or_taxid,
    load_taxdump,
    match_taxid_against_watchlist,
    name_of,
    phylum_of,
    rank_of,
    resolve_taxid,
    strict_lca,
    subgenus_of,
)
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import (
    BLAST_SCHEMA,
    CDD_SCHEMA,
    DIAMOND_SCHEMA,
    SchemaValidationError,
    normalize_empty_schema,
    read_abundance,
    read_amrfinder,
    read_blast_hits,
    read_cdd_hits,
    read_contaminant_blocklist,
    read_diamond_hits,
    read_orf_map,
    read_per_base_coverage,
    read_rdna_tags,
    read_repeat_screen,
    read_unassembled_evidence,
    read_univec_hits,
)
from pathogen_disco.schemas.manifest import DatabaseManifest, default_tier1_watchlist_entries
from pathogen_disco.schemas.reports import (
    EMPTY_RUN_STATUS,
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    TaxIDResolutionStatus,
    TaxonSummaryCall,
)

RRNA_TITLE_RE = re.compile(
    r"(?:\b(?:12s|16s|18s|23s|26s|28s|5\.8s|its1|its2|ssu|lsu|mt-?rrna|rrna)\b|"
    r"\binternal\s+transcribed\s+spacer\b|"
    r"5s\s+r(?:ibosomal\s+)?rna|(?:small|large)\s+subunit\s+ribosomal|ribosomal\s+rna)",
    re.IGNORECASE,
)

_BUILTIN_BLOCKED_ACCESSIONS: frozenset[str] = normalize_blocked_accessions(
    {
        "OD957322.1",
        "OD957740.1",
        "MBX4378110.1",
        "ETN79591.1",
        "VDP97579.1",
    }
)

_CATCHALL_VIRAL_TAXIDS: frozenset[int] = frozenset({10239, 12429, 12333})


def _max_homopolymer_run(seq_upper: str) -> int:
    if not seq_upper:
        return 0
    best = 1
    cur = 1
    prev = seq_upper[0]
    for ch in seq_upper[1:]:
        if ch == prev and ch in {"A", "C", "G", "T"}:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = ch
            cur = 1
    return best


def _kmer_shannon_entropy(seq_upper: str, k: int) -> float:
    n = len(seq_upper) - k + 1
    if n <= 0:
        return 0.0
    counts = Counter(seq_upper[i : i + k] for i in range(n))
    inv_n = 1.0 / float(n)
    return -sum((cnt * inv_n) * math.log2(cnt * inv_n) for cnt in counts.values())


def _is_low_complexity_or_tandem_repeat(seq: str) -> tuple[bool, str | None, int]:
    """Detect satellite tandem repeats, low-entropy sequences, and long homopolymers."""
    if len(seq) < 80:
        return (False, None, 0)
    sub = seq[:4000].upper()
    max_hp = _max_homopolymer_run(sub)
    h2 = _kmer_shannon_entropy(sub, 2)
    h3 = _kmer_shannon_entropy(sub, 3)
    if max_hp >= 20 and (max_hp >= 0.20 * len(sub) or h3 < 4.50):
        return (True, "homopolymer_run", max_hp)
    if h2 < 3.00 and h3 < 4.30:
        return (True, "low_nucleotide_entropy", max_hp)
    n5 = len(sub) - 4
    if n5 > 0:
        k5_counts = Counter(sub[i : i + 5] for i in range(n5))
        top3_5mer_frac = sum(cnt for _k, cnt in k5_counts.most_common(3)) / float(n5)
    else:
        top3_5mer_frac = 0.0
    max_tandem_frac = max(
        sum(1 for a, b in zip(sub[p:], sub[:-p], strict=False) if a == b) / float(len(sub) - p)
        for p in range(1, 13)
        if len(sub) > p
    )
    if max_tandem_frac >= 0.50 and h3 < 4.60 and top3_5mer_frac >= 0.18:
        return (True, "tandem_repeat_satellite", max_hp)
    return (False, None, max_hp)

HOST_TE_TITLE_RE = re.compile(
    r"\b(?:line-?1|sine|ltr|erv|endogenous\s+retrovirus|retrotransposon|transposon)\b",
    re.IGNORECASE,
)

PRF_TITLE_RE = re.compile(
    r"(?:orf1a/1b|orf1ab|gag-pro-pol|frameshift|ribosomal\s+slippage)",
    re.IGNORECASE,
)

PRF_EXEMPT_FAMILY_NAMES: frozenset[str] = frozenset(
    {"coronaviridae", "retroviridae", "astroviridae"}
)

EVE_PRONE_FAMILY_NAMES: frozenset[str] = frozenset(
    {
        "retroviridae",
        "metaviridae",
        "pseudoviridae",
        "parvoviridae",
        "circoviridae",
        "bornaviridae",
    }
)


@dataclass(slots=True)
class _PendingContigEval:
    cid: str
    contig_len: int
    mapped_reads: int
    rpm_total: float
    tpm_nonhost: float | None
    mean_depth: float | None
    cov_breadth: float
    disp_bins: int | None
    contig_amr: list[str]
    resolved_cdd: list[ResolvedCddDomain]
    cdd_ids: list[str]
    had_blocked_hit: bool
    repeat_flagged: bool
    c_nt_clean: list[MergedHit]
    c_nr_clean: list[MergedHit]
    p_nt: ModalityPlacement | None
    p_nr: ModalityPlacement | None
    chosen: ModalityPlacement
    evidence_basis: EvidenceBasis
    housekeeping_doms: list[str]
    only_housekeeping_domains: bool
    warnings: list[str]
    trace: list[str]


_CONTIG_TSV_COLS: list[str] = [
    "sample_id",
    "contig_id",
    "split_parent_contig_id",
    "contig_len_bp",
    "mapped_reads",
    "rpm_total_reads",
    "tpm_nonhost",
    "mean_depth",
    "host_autosomal_median_depth",
    "coverage_breadth_pct",
    "read_dispersion_kmer_bins",
    "is_chimeric_suspect",
    "is_rrna_or_its_locus",
    "is_conserved_housekeeping",
    "is_univec_vector_artifact",
    "is_db_contaminant_or_host_repeat",
    "is_spikein_artifact",
    "amr_suppressed_vector",
    "eve_risk_flags",
    "cdd_domains",
    "amr_genes",
    "final_taxid",
    "final_name",
    "final_rank",
    "final_kingdom_group",
    "ictv_binomial",
    "subgenus",
    "vernacular_alias",
    "top_reference_accession",
    "top_reference_title",
    "taxid_resolution_status",
    "confidence_tier",
    "quarantine_status",
    "evidence_basis",
    "support_fraction",
    "nt_support_summary",
    "nr_support_summary",
    "competing_taxa",
    "decision_trace",
    "warnings",
    "mode",
    "specimen_class",
    "is_curated_pathogen",
    "is_tier1_alert",
    "contamination_status",
    "final_assignment",
    "final_confidence",
    "is_chimeric",
    "is_rrna_marker",
    "flags",
    "call_tier",
]

_CONTIG_PARQUET_SCHEMA: dict[str, pl.DataType] = {
    "sample_id": pl.Utf8(),
    "contig_id": pl.Utf8(),
    "split_parent_contig_id": pl.Utf8(),
    "contig_len_bp": pl.Int64(),
    "mapped_reads": pl.Int64(),
    "rpm_total_reads": pl.Float64(),
    "tpm_nonhost": pl.Float64(),
    "mean_depth": pl.Float64(),
    "host_autosomal_median_depth": pl.Float64(),
    "coverage_breadth_pct": pl.Float64(),
    "read_dispersion_kmer_bins": pl.Int64(),
    "is_chimeric_suspect": pl.Boolean(),
    "is_rrna_or_its_locus": pl.Boolean(),
    "is_conserved_housekeeping": pl.Boolean(),
    "is_univec_vector_artifact": pl.Boolean(),
    "is_db_contaminant_or_host_repeat": pl.Boolean(),
    "is_spikein_artifact": pl.Boolean(),
    "amr_suppressed_vector": pl.Boolean(),
    "eve_risk_flags": pl.Utf8(),
    "cdd_domains": pl.Utf8(),
    "amr_genes": pl.Utf8(),
    "final_taxid": pl.Int64(),
    "final_name": pl.Utf8(),
    "final_rank": pl.Utf8(),
    "final_kingdom_group": pl.Utf8(),
    "ictv_binomial": pl.Utf8(),
    "subgenus": pl.Utf8(),
    "vernacular_alias": pl.Utf8(),
    "top_reference_accession": pl.Utf8(),
    "top_reference_title": pl.Utf8(),
    "taxid_resolution_status": pl.Utf8(),
    "confidence_tier": pl.Utf8(),
    "quarantine_status": pl.Utf8(),
    "evidence_basis": pl.Utf8(),
    "support_fraction": pl.Float64(),
    "nt_support_summary": pl.Utf8(),
    "nr_support_summary": pl.Utf8(),
    "competing_taxa": pl.Utf8(),
    "decision_trace": pl.Utf8(),
    "warnings": pl.Utf8(),
    "mode": pl.Utf8(),
    "specimen_class": pl.Utf8(),
    "is_curated_pathogen": pl.Boolean(),
    "is_tier1_alert": pl.Boolean(),
    "contamination_status": pl.Utf8(),
    "final_assignment": pl.Utf8(),
    "final_confidence": pl.Utf8(),
    "is_chimeric": pl.Boolean(),
    "is_rrna_marker": pl.Boolean(),
    "flags": pl.Utf8(),
    "call_tier": pl.Utf8(),
}

_TAXON_PARQUET_SCHEMA: dict[str, pl.DataType] = {
    "sample_id": pl.Utf8(),
    "taxid": pl.Int64(),
    "unresolved_taxid_key": pl.Utf8(),
    "taxid_resolution_status": pl.Utf8(),
    "scientific_name": pl.Utf8(),
    "rank": pl.Utf8(),
    "kingdom_group": pl.Utf8(),
    "ictv_binomial": pl.Utf8(),
    "subgenus": pl.Utf8(),
    "confidence_tier": pl.Utf8(),
    "quarantine_status": pl.Utf8(),
    "evidence_basis": pl.Utf8(),
    "assembly_status": pl.Utf8(),
    "n_contigs": pl.Int64(),
    "total_assembled_bp": pl.Int64(),
    "max_contig_len_bp": pl.Int64(),
    "unassembled_verified_reads": pl.Int64(),
    "distinct_kmer_positions": pl.Int64(),
    "total_reads_attributed": pl.Int64(),
    "rpm_total_reads": pl.Float64(),
    "tpm_nonhost_sum": pl.Float64(),
    "max_contig_coverage_breadth_pct": pl.Float64(),
    "n_distinct_orfs": pl.Int64(),
    "total_unique_domains": pl.Int64(),
    "hallmark_domains": pl.Utf8(),
    "top_reference_accession": pl.Utf8(),
    "top_reference_title": pl.Utf8(),
    "amr_genes": pl.Utf8(),
    "clinical_context_flag": pl.Utf8(),
    "wildlife_novelty_flag": pl.Utf8(),
    "donor_sample_id": pl.Utf8(),
    "batch_ntc_ratio": pl.Float64(),
    "batch_lane_max_ratio": pl.Float64(),
    "is_univec_vector_artifact": pl.Boolean(),
    "is_spikein_artifact": pl.Boolean(),
    "is_split_daughter": pl.Boolean(),
    "is_tier1_alert": pl.Boolean(),
    "is_curated_pathogen": pl.Boolean(),
    "mode": pl.Utf8(),
    "specimen_class": pl.Utf8(),
    "eve_risk_flags": pl.Utf8(),
    "qc_flags": pl.Utf8(),
    "competing_taxa": pl.Utf8(),
    "decision_trace": pl.Utf8(),
    "warnings": pl.Utf8(),
    "contamination_status": pl.Utf8(),
    "call_tier": pl.Utf8(),
    "final_confidence": pl.Utf8(),
    "read_pairs": pl.Int64(),
    "donor_sample": pl.Utf8(),
    "flags": pl.Utf8(),
    "status": pl.Utf8(),
    "reported_as_pathogen": pl.Boolean(),
}

_TIER_RANK: dict[ConfidenceTier, int] = {
    ConfidenceTier.HIGH_CONFIDENCE: 4,
    ConfidenceTier.MODERATE_CONFIDENCE: 3,
    ConfidenceTier.LOW_CONFIDENCE_CANDIDATE: 2,
    ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND: 1,
}


def _dedup_list(items: Sequence[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _concat_or_empty(dfs: Sequence[pl.DataFrame]) -> pl.DataFrame | None:
    non_empty = [df for df in dfs if df.height > 0]
    if not non_empty:
        return None
    if len(non_empty) == 1:
        return non_empty[0]
    return pl.concat(non_empty, how="diagonal_relaxed")


def _deduplicate_orf_map(df: pl.DataFrame, overlap_frac: float) -> pl.DataFrame:
    if df.height <= 1:
        return df
    rows = list(df.iter_rows(named=True))
    rows.sort(
        key=lambda r: (
            str(r["parent_contig"]),
            str(r["strand"]),
            -float(r.get("score") or 0.0),
            -int(r["nt_length"]),
            int(r["start"]),
            int(r["end"]),
            str(r["orf_id"]),
        )
    )
    kept: list[dict[str, Any]] = []
    by_group: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)

    for row in rows:
        key = (str(row["parent_contig"]), str(row["strand"]))
        s1 = int(row["start"])
        e1 = int(row["end"])
        len1 = max(1, e1 - s1 + 1)
        duplicate = False
        for s2, e2 in by_group[key]:
            ov = max(0, min(e1, e2) - max(s1, s2) + 1)
            len2 = max(1, e2 - s2 + 1)
            if (ov / min(len1, len2)) >= overlap_frac:
                duplicate = True
                break
        if not duplicate:
            by_group[key].append((s1, e1))
            kept.append(row)

    if not kept:
        return df.head(0)
    kept.sort(
        key=lambda r: (str(r["parent_contig"]), int(r["start"]), int(r["end"]), str(r["orf_id"]))
    )
    return pl.DataFrame(kept, schema=df.schema)


def _format_tsv_cell(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, float) and not math.isfinite(val):
        return ""
    if isinstance(val, (list, dict)):
        return json.dumps(val, sort_keys=True, allow_nan=False)
    return str(val)


_ACTIONABLE_FASTA_TIERS: frozenset[str] = frozenset(
    {
        "CONFIRMED_PATHOGEN",
        "PROBABLE_PATHOGEN",
        "CONFIRMED_VIRAL_DETECTION",
        "PROBABLE_VIRAL_CANDIDATE",
        "DIVERGENT_VIRAL_CANDIDATE",
        "CURATED_PATHOGEN",
        "TRACE_ALERT_REVIEW",
    }
)

_SPLIT_COORD_RE = re.compile(r"__split_(\d+)_(\d+)$")


def _normalize_table_schema(
    df: pl.DataFrame | None,
    schema: Mapping[str, pl.DataType],
) -> pl.DataFrame:
    if df is None or df.height == 0:
        return normalize_empty_schema(schema)
    return df.select([pl.col(col).cast(dtype) for col, dtype in schema.items()])


def _write_evidence_parquets(
    out_dir: Path,
    *,
    blast_df: pl.DataFrame,
    blastp_df: pl.DataFrame,
    blastx_df: pl.DataFrame,
    cdd_df: pl.DataFrame,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    blast_df.write_parquet(
        out_dir / "blastn_core_nt.parquet", compression="zstd", compression_level=6
    )
    blastp_df.write_parquet(
        out_dir / "diamond_blastp.parquet", compression="zstd", compression_level=6
    )
    blastx_df.write_parquet(
        out_dir / "diamond_blastx.parquet", compression="zstd", compression_level=6
    )
    cdd_df.write_parquet(out_dir / "rpsblast_cdd.parquet", compression="zstd", compression_level=6)


def _parse_fasta_lines(fh: Any) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur_id: str | None = None
    parts: list[str] = []
    for raw in fh:
        line = str(raw).strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                seqs[cur_id] = "".join(parts)
            hdr = line[1:].strip()
            cur_id = hdr.split()[0] if hdr else ""
            parts = []
        else:
            parts.append(line)
    if cur_id is not None:
        seqs[cur_id] = "".join(parts)
    return seqs


def _read_fasta_dict(path: Path) -> dict[str, str]:
    if not path.exists():
        raise FileNotFoundError(f"Contigs FASTA not found: {path}")
    if path.stat().st_size == 0:
        return {}
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return _parse_fasta_lines(fh)
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return _parse_fasta_lines(fh)


def _sanitize_fasta_token(val: str) -> str:
    cleaned = val.replace("|", "").replace("\t", "").replace("\r", "").replace("\n", "").strip()
    return cleaned.replace(" ", "_") or "NA"


def _is_viral_or_pathogen_contig(rec: ContigDecisionRecord) -> bool:
    if rec.quarantine_status != QuarantineStatus.CLEAN:
        return False
    if rec.final_kingdom_group in {KingdomGroup.VIRUSES, KingdomGroup.EUK_PARASITE}:
        return True
    if rec.is_tier1_alert or rec.is_curated_pathogen:
        return True
    return rec.call_tier in _ACTIONABLE_FASTA_TIERS


def _extract_contig_sequence(
    rec: ContigDecisionRecord,
    contigs_by_id: Mapping[str, str],
) -> str | None:
    if rec.split_parent_contig_id is not None:
        parent_seq = contigs_by_id.get(rec.split_parent_contig_id)
        if parent_seq is None:
            return None
        match = _SPLIT_COORD_RE.search(rec.contig_id)
        if match is not None:
            seg_start = int(match.group(1))
            seg_end = int(match.group(2))
            if 1 <= seg_start <= seg_end and seg_start <= len(parent_seq):
                return parent_seq[seg_start - 1 : min(len(parent_seq), seg_end)]
        return parent_seq
    return contigs_by_id.get(rec.contig_id)


_FASTA_CALL_TIER_PRIORITY: dict[str, int] = {
    "CONFIRMED_PATHOGEN": 0,
    "CONFIRMED_VIRAL_DETECTION": 0,
    "PROBABLE_PATHOGEN": 1,
    "PROBABLE_VIRAL_CANDIDATE": 1,
    "PROBABLE_UNASSEMBLED": 1,
    "DIVERGENT_VIRAL_CANDIDATE": 2,
    "TRACE_ALERT_REVIEW": 3,
    "CURATED_PATHOGEN": 4,
    "DETECTED_ORGANISM": 5,
    "LOW_CONFIDENCE_CANDIDATE": 6,
    "LOW_CONFIDENCE_READ_CANDIDATE": 6,
    "SPLIT_LOW_CONFIDENCE": 7,
}


def _write_viral_and_pathogen_contigs_fasta(
    out_dir: Path,
    *,
    contigs_by_id: Mapping[str, str],
    records: Sequence[ContigDecisionRecord],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "viral_and_pathogen_contigs.fa"
    if not contigs_by_id or not records:
        out_path.write_bytes(b"")
        return

    eligible = [rec for rec in records if _is_viral_or_pathogen_contig(rec)]
    eligible.sort(
        key=lambda rec: (
            _FASTA_CALL_TIER_PRIORITY.get(rec.call_tier, 8),
            -int(rec.contig_len_bp),
            rec.contig_id,
        )
    )

    chunks: list[str] = []
    for rec in eligible:
        seq = _extract_contig_sequence(rec, contigs_by_id)
        if not seq:
            continue
        taxid_str = str(rec.final_taxid) if rec.final_taxid is not None else "NA"
        header = (
            f">{_sanitize_fasta_token(rec.contig_id)}"
            f"|{_sanitize_fasta_token(rec.final_name)}"
            f"|{taxid_str}"
            f"|{rec.contig_len_bp}"
            f"|{rec.mapped_reads}"
            f"|{_sanitize_fasta_token(rec.call_tier)}"
        )
        chunks.append(header + "\n")
        for pos in range(0, len(seq), 80):
            chunks.append(seq[pos : pos + 80] + "\n")

    if not chunks:
        out_path.write_bytes(b"")
    else:
        out_path.write_text("".join(chunks), encoding="utf-8")


def _write_contig_outputs(out_dir: Path, records: Sequence[ContigDecisionRecord]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "contig_calls.tsv"
    dumped = [rec.model_dump(mode="json") for rec in records]
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=_CONTIG_TSV_COLS,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in dumped:
            writer.writerow({col: _format_tsv_cell(row.get(col)) for col in _CONTIG_TSV_COLS})

    tsv_gz_path = out_dir / "contig_calls.tsv.gz"
    tsv_gz_path.write_bytes(gzip.compress(tsv_path.read_bytes(), mtime=0))

    pq_path = out_dir / "contig_calls.parquet"
    if dumped:
        pq_rows = [
            {
                col: (
                    json.dumps(row.get(col), sort_keys=True, allow_nan=False)
                    if isinstance(row.get(col), (list, dict))
                    else row.get(col)
                )
                for col in _CONTIG_PARQUET_SCHEMA
            }
            for row in dumped
        ]
        pl.DataFrame(pq_rows, schema=_CONTIG_PARQUET_SCHEMA).write_parquet(
            pq_path, compression="zstd", compression_level=6
        )
    else:
        pl.DataFrame(schema=_CONTIG_PARQUET_SCHEMA).write_parquet(
            pq_path, compression="zstd", compression_level=6
        )


def _write_taxon_outputs(
    out_dir: Path,
    *,
    sample_id: str,
    status: str,
    n_contigs: int,
    calls: Sequence[TaxonSummaryCall],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    dumped = [call.model_dump(mode="json") for call in calls]
    payload = {
        "sample_id": sample_id,
        "status": status,
        "n_contigs": n_contigs,
        "calls": dumped,
    }
    (out_dir / "taxon_summary.json").write_text(
        json.dumps(payload, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    pq_path = out_dir / "taxon_summary.parquet"
    if dumped:
        pq_rows = [
            {
                col: (
                    json.dumps(row.get(col), sort_keys=True, allow_nan=False)
                    if isinstance(row.get(col), (list, dict))
                    else row.get(col)
                )
                for col in _TAXON_PARQUET_SCHEMA
            }
            for row in dumped
        ]
        pl.DataFrame(pq_rows, schema=_TAXON_PARQUET_SCHEMA).write_parquet(
            pq_path, compression="zstd", compression_level=6
        )
    else:
        pl.DataFrame(schema=_TAXON_PARQUET_SCHEMA).write_parquet(
            pq_path, compression="zstd", compression_level=6
        )


def _detect_spatial_chimera(
    contig_id: str,
    contig_len: int,
    c_nt: Sequence[MergedHit],
    c_nr: Sequence[MergedHit],
    orf_coords: dict[str, tuple[int, int]],
    cov_windows: Sequence[dict[str, Any]],
    taxdump: TaxDumpIndex,
    cfg: RunConfig,
    input_type: InputType,
) -> tuple[bool, bool, list[tuple[int, int, list[MergedHit], list[MergedHit]]]]:
    """Detect cross-domain spatial chimeras and return (is_chimera, has_cov_breakpoint, intervals)."""
    if contig_len < cfg.chimera_min_contig_bp:
        return (False, False, [])

    has_cov_breakpoint = False
    if len(cov_windows) >= 2:
        depths = [float(w["median_depth"]) for w in cov_windows]
        min_d = max(0.01, min(depths))
        max_d = max(depths)
        zero_span = any(int(w["spanning_pairs"]) == 0 for w in cov_windows)
        if (max_d / min_d) > cfg.chimera_coverage_jump_ratio or zero_span:
            has_cov_breakpoint = True

    # Collect high-confidence top-band interval hits on contig coordinates
    iv_hits: list[tuple[int, int, KingdomGroup, MergedHit]] = []
    nt_candidates: list[MergedHit] = []
    for h in c_nt:
        if h.S_nr < cfg.chimera_min_bitscore or h.pident < 80.0:
            continue
        iv_len = h.qend - h.qstart + 1
        if iv_len < cfg.chimera_min_window_bp:
            continue
        nt_candidates.append(h)

    nt_candidates.sort(key=lambda h: (-round(h.S_nr, 6), h.qstart, h.qend, h.sseqid))
    kept_nt: list[MergedHit] = []
    for h in nt_candidates:
        len_h = max(1, h.qend - h.qstart + 1)
        suppressed = False
        for k in kept_nt:
            ov = max(0, min(h.qend, k.qend) - max(h.qstart, k.qstart) + 1)
            len_k = max(1, k.qend - k.qstart + 1)
            if ov >= 0.50 * min(len_h, len_k) and h.S_nr < cfg.synthetic_top_band_frac * k.S_nr:
                suppressed = True
                break
        if suppressed:
            continue
        kept_nt.append(h)
        for raw_tid in h.parsed_taxids:
            res_tid, _ = resolve_taxid(raw_tid, taxdump)
            kg = classify_kingdom_group(res_tid, taxdump)
            if kg != KingdomGroup.UNCLASSIFIED:
                iv_hits.append((h.qstart, h.qend, kg, h))
                break

    nr_by_orf: dict[str, list[tuple[tuple[int, int], MergedHit]]] = defaultdict(list)
    for h in c_nr:
        if h.S_nr < cfg.chimera_min_bitscore or h.pident < 60.0:
            continue
        coords = orf_coords.get(h.qseqid)
        if coords is None:
            continue
        iv_len = coords[1] - coords[0] + 1
        if iv_len < cfg.chimera_min_window_bp:
            continue
        nr_by_orf[h.qseqid].append((coords, h))

    for _orf_id, orf_items in nr_by_orf.items():
        b_max_orf = max(h.S_nr for _coords, h in orf_items)
        for coords, h in orf_items:
            if h.S_nr < cfg.synthetic_top_band_frac * b_max_orf:
                continue
            for raw_tid in h.parsed_taxids:
                res_tid, _ = resolve_taxid(raw_tid, taxdump)
                kg = classify_kingdom_group(res_tid, taxdump)
                if kg != KingdomGroup.UNCLASSIFIED:
                    iv_hits.append((coords[0], coords[1], kg, h))
                    break

    if len(iv_hits) < 2:
        return (False, has_cov_breakpoint, [])

    # Merge intervals across ALL non-UNCLASSIFIED kingdoms BEFORE host exclusion
    all_by_kg: dict[KingdomGroup, list[tuple[int, int]]] = defaultdict(list)
    for s, e, kg, _ in sorted(iv_hits, key=lambda x: (x[0], x[1])):
        if kg == KingdomGroup.UNCLASSIFIED:
            continue
        all_by_kg[kg].append((s, e))

    all_merged_by_kg: list[tuple[int, int, KingdomGroup]] = []
    for kg, spans in all_by_kg.items():
        cur_merged: list[tuple[int, int]] = []
        for s, e in sorted(spans):
            if not cur_merged:
                cur_merged.append((s, e))
                continue
            ps, pe = cur_merged[-1]
            if s <= pe:
                cur_merged[-1] = (ps, max(pe, e))
            else:
                cur_merged.append((s, e))
        for ms, me in cur_merged:
            all_merged_by_kg.append((ms, me, kg))

    all_merged_by_kg.sort(
        key=lambda x: (
            -(x[1] - x[0]),
            x[0],
            x[1],
            0 if x[2] == KingdomGroup.VIRUSES else 1,
            x[2].value,
        )
    )
    all_dedup_segments: list[tuple[int, int, KingdomGroup]] = []
    seen_bounds: set[tuple[int, int]] = set()
    for ms, me, kg in all_merged_by_kg:
        if (ms, me) in seen_bounds:
            continue
        seg_len_cur = max(1, me - ms + 1)
        duplicate_overlap = False
        for prev_s, prev_e, _prev_kg in all_dedup_segments:
            ov = max(0, min(me, prev_e) - max(ms, prev_s) + 1)
            if ov <= 0:
                continue
            prev_len = max(1, prev_e - prev_s + 1)
            if (ov / float(min(seg_len_cur, prev_len))) >= 0.80:
                duplicate_overlap = True
                break
        if duplicate_overlap:
            continue
        seen_bounds.add((ms, me))
        all_dedup_segments.append((ms, me, kg))

    if len(all_dedup_segments) < 2 or len({kg for _, _, kg in all_dedup_segments}) < 2:
        return (False, has_cov_breakpoint, [])

    # Check if any pair of non-overlapping intervals belong to different broad kingdoms
    found_pair = False
    for i in range(len(all_dedup_segments)):
        s1, e1, kg1 = all_dedup_segments[i]
        for j in range(i + 1, len(all_dedup_segments)):
            s2, e2, kg2 = all_dedup_segments[j]
            ov = max(0, min(e1, e2) - max(s1, s2) + 1)
            if ov >= cfg.chimera_max_overlap_bp:
                continue
            if kg1 != kg2:
                # In DNA mode without coverage breakpoint, let host-viral EVE classifier handle viral+host junctions
                is_host_viral_dna = (
                    input_type == InputType.DNA
                    and not has_cov_breakpoint
                    and {kg1, kg2} == {KingdomGroup.VIRUSES, KingdomGroup.HOST_METAZOA}
                )
                if not is_host_viral_dna:
                    found_pair = True
                    break
        if found_pair:
            break

    if not found_pair:
        return (False, has_cov_breakpoint, [])

    dedup_segments = [
        seg
        for seg in all_dedup_segments
        if seg[2] not in {KingdomGroup.HOST_METAZOA, KingdomGroup.OTHER_EUK, KingdomGroup.UNCLASSIFIED}
    ]

    split_segments: list[tuple[int, int, list[MergedHit], list[MergedHit]]] = []
    for s, e, _kg in dedup_segments:
        seg_nt = [
            h
            for h in c_nt
            if max(0, min(e, h.qend) - max(s, h.qstart) + 1) >= cfg.chimera_min_window_bp // 2
        ]
        seg_nr: list[MergedHit] = []
        for h in c_nr:
            coords = orf_coords.get(h.qseqid)
            if coords is None:
                continue
            ov = max(0, min(e, coords[1]) - max(s, coords[0]) + 1)
            o_len = max(1, coords[1] - coords[0] + 1)
            if ov >= cfg.chimera_min_window_bp // 2 or (
                ov > cfg.chimera_max_overlap_bp and ov >= 0.5 * o_len
            ):
                seg_nr.append(h)
        split_segments.append((s, e, seg_nt, seg_nr))

    return (True, has_cov_breakpoint, split_segments)


def _clip_hit_to_split_segment(
    hit: MergedHit,
    seg_start: int,
    seg_end: int,
    cfg: RunConfig,
    orf_coords: dict[str, tuple[int, int]] | None = None,
) -> MergedHit:
    """Recompute alignment length and qcov_nr relative to the split daughter window."""
    if hit.modality == "nr":
        coords = orf_coords.get(hit.qseqid) if orf_coords is not None else None
        if coords is None:
            return hit
        o_len = max(1, coords[1] - coords[0] + 1)
        ov = max(0, min(seg_end, coords[1]) - max(seg_start, coords[0]) + 1)
        if ov >= o_len:
            return hit
        orf_frac = max(1, ov) / float(o_len)
        adj_qlen_raw = max(1, round(hit.qlen_raw * orf_frac))
        adj_qlen_nt = max(1, round(hit.qlen_nt * orf_frac))
        adj_aln_len = max(1, round(hit.aln_len * orf_frac))
        adj_s_nr = hit.S_nr * orf_frac
        adj_qcov = min(1.0, adj_aln_len / float(adj_qlen_raw))
        adj_w = adj_s_nr * adj_qcov * ((hit.pident / 100.0) ** cfg.alpha_nr) * hit.w_hygiene
        return replace(
            hit,
            qlen_raw=adj_qlen_raw,
            qlen_nt=adj_qlen_nt,
            aln_len=adj_aln_len,
            S_nr=adj_s_nr,
            qcov_nr=adj_qcov,
            W_hit=adj_w,
        )

    seg_len = max(1, seg_end - seg_start + 1)
    clipped_bp = sum(
        max(0, min(seg_end, iv_e) - max(seg_start, iv_s) + 1) for iv_s, iv_e, _ in hit.intervals
    )
    seg_aln = clipped_bp if clipped_bp > 0 else min(hit.aln_len, seg_len)
    seg_qcov = min(1.0, seg_aln / float(seg_len))
    alpha_m = cfg.alpha_nt
    seg_w = hit.S_nr * seg_qcov * ((hit.pident / 100.0) ** alpha_m) * hit.w_hygiene
    return replace(
        hit,
        qlen_raw=seg_len,
        qlen_nt=seg_len,
        aln_len=seg_aln,
        qcov_nr=seg_qcov,
        W_hit=seg_w,
    )


def _reconcile_modalities(
    p_nt: ModalityPlacement | None,
    p_nr: ModalityPlacement | None,
    *,
    resolved_cdd: Sequence[ResolvedCddDomain] = (),
    contig_cdd_rows: Sequence[Mapping[str, Any]] | None = None,
    taxdump: TaxDumpIndex,
    cfg: RunConfig | None = None,
) -> tuple[ModalityPlacement, EvidenceBasis, list[str], list[str]]:
    """Reconcile NT and NR placements (Track 3 Math Patch 4: v2.1 Case 2 fix)."""
    eff_cfg = cfg if cfg is not None else RunConfig()
    warnings: list[str] = []
    trace: list[str] = []
    if p_nt is not None and p_nr is not None:
        evidence_basis = EvidenceBasis.CONTIG_MULTI_MODALITY
        if p_nt.best_taxid is None and p_nr.best_taxid is None:
            chosen: ModalityPlacement = p_nt
        elif p_nt.best_taxid is None:
            chosen = p_nr
        elif p_nr.best_taxid is None:
            chosen = p_nt
        elif p_nt.best_taxid == p_nr.best_taxid:
            chosen = p_nt
            trace.append("MULTI_MODALITY_EXACT_AGREEMENT")
        elif is_descendant_or_equal(p_nt.best_taxid, p_nr.best_taxid, taxdump):
            if p_nt.strong_nt:
                chosen = p_nt
                trace.append("V21_CASE2_STRONG_NT_PRESERVED")
            else:
                chosen = p_nr
                trace.append("COMPATIBLE_NR_ANCESTOR_SELECTED")
        elif is_descendant_or_equal(p_nr.best_taxid, p_nt.best_taxid, taxdump):
            species_ranks = {"species", "subspecies", "strain", "serotype"}
            if not p_nt.strong_nt:
                chosen = p_nr
            elif (
                p_nt.kingdom_group == KingdomGroup.VIRUSES
                and p_nr.kingdom_group == KingdomGroup.VIRUSES
                and rank_of(p_nr.best_taxid, taxdump) in species_ranks
                and rank_of(p_nt.best_taxid, taxdump) not in species_ranks
                and p_nr.support_fraction >= eff_cfg.clinical_support_species
                and p_nr.best_pident >= eff_cfg.clinical_nr_pident
                and p_nt.best_pident >= 94.0
            ):
                nr_sp = canonical_species_taxid(p_nr.best_taxid, taxdump)
                min_delta = max(
                    eff_cfg.min_delta_bitscore_runner_up_abs,
                    eff_cfg.min_delta_bitscore_runner_up_frac * p_nt.best_bitscore,
                )
                competing_nt_sp = any(
                    sp != nr_sp and bits >= (p_nt.best_bitscore - min_delta)
                    for sp, bits in p_nt.species_best_bitscore.items()
                )
                if not competing_nt_sp:
                    chosen = p_nr
                    trace.append("VIRAL_NR_SPECIES_CONSOLIDATED")
                else:
                    chosen = p_nt
            else:
                chosen = p_nt
        else:
            effective_cdd = resolved_cdd
            if not effective_cdd and contig_cdd_rows:
                effective_cdd = resolve_cdd_hits(contig_cdd_rows)
            has_viral_cdd = any(d.is_viral_hallmark for d in effective_cdd)
            lca_tid = strict_lca([p_nt.best_taxid, p_nr.best_taxid], taxdump)
            chosen = ModalityPlacement(
                modality="multi",
                best_taxid=lca_tid,
                best_name=name_of(lca_tid, taxdump) if lca_tid else "Unclassified",
                best_rank=rank_of(lca_tid, taxdump) if lca_tid else "none",
                kingdom_group=(
                    classify_kingdom_group(lca_tid, taxdump)
                    if lca_tid
                    else KingdomGroup.UNCLASSIFIED
                ),
                resolution_status=p_nt.resolution_status,
                support_fraction=min(p_nt.support_fraction, p_nr.support_fraction),
                best_bitscore=p_nt.best_bitscore,
                best_pident=p_nt.best_pident,
                median_pident=p_nt.median_pident,
                median_qcov=p_nt.median_qcov,
                best_qcov_nr=p_nt.best_qcov_nr,
                bits_per_kbp_nt=p_nt.bits_per_kbp_nt,
                hit_count=p_nt.hit_count,
                competing_taxa=p_nt.competing_taxa,
                warnings=_dedup_list([*p_nt.warnings, *p_nr.warnings]),
                decision_trace=_dedup_list([*p_nt.decision_trace, *p_nr.decision_trace]),
                h_near_hits=[*p_nt.h_near_hits, *p_nr.h_near_hits],
                all_valid_hits=[*p_nt.all_valid_hits, *p_nr.all_valid_hits],
                n_distinct_orfs=p_nr.n_distinct_orfs,
                top_accession=p_nt.top_accession or p_nr.top_accession,
                top_title=p_nt.top_title or p_nr.top_title,
            )
            if (
                p_nt.kingdom_group == KingdomGroup.VIRUSES
                and p_nr.kingdom_group == KingdomGroup.VIRUSES
            ):
                trace.append("INTRA_VIRAL_LINEAGE_DISAGREEMENT")
            elif {p_nt.kingdom_group, p_nr.kingdom_group} == {
                KingdomGroup.BACTERIA,
                KingdomGroup.VIRUSES,
            } and has_viral_cdd:
                trace.append("PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT")
            elif (
                p_nt.kingdom_group == p_nr.kingdom_group
                and p_nt.kingdom_group != KingdomGroup.UNCLASSIFIED
            ):
                trace.append("INTRA_KINGDOM_LINEAGE_DISAGREEMENT")
            else:
                trace.append("CONFLICT_CROSS_KINGDOM")
    elif p_nt is not None:
        chosen = p_nt
        evidence_basis = EvidenceBasis.CONTIG_NT_ONLY
    else:
        assert p_nr is not None
        chosen = p_nr
        evidence_basis = EvidenceBasis.CONTIG_NR_ONLY

    warnings.extend(chosen.warnings)
    trace.extend(chosen.decision_trace)
    return (chosen, evidence_basis, warnings, trace)


def _evaluate_eve_flags(
    *,
    cid: str,
    contig_len: int,
    best_taxid: int | None,
    c_nt: Sequence[MergedHit],
    c_nr: Sequence[MergedHit],
    orf_coords: dict[str, tuple[int, int]],
    internal_stops: int,
    n_distinct_orfs: int,
    mean_depth: float | None,
    host_autosomal_median_depth: float | None,
    input_type: InputType,
    taxdump: TaxDumpIndex,
    cfg: RunConfig,
) -> tuple[bool, list[str]]:
    """Track 3 Math Patch 5: PRF-exempt EVE pseudogene classifier."""
    if best_taxid is None or classify_kingdom_group(best_taxid, taxdump) != KingdomGroup.VIRUSES:
        return (False, [])

    eve_flags: list[str] = []

    # Rule 1: Non-retroviral RNA virus (Riboviria excl. Pararnavirae / Retroviridae) in DNA library
    in_riboviria = lineage_has_name_or_taxid(
        best_taxid, taxdump, target_taxids={2559587}, target_names_lower={"riboviria"}
    )
    in_pararnavirae_or_retro = lineage_has_name_or_taxid(
        best_taxid,
        taxdump,
        target_taxids={2732397, 11632},
        target_names_lower={"pararnavirae", "retroviridae"},
    )
    if input_type == InputType.DNA and in_riboviria and not in_pararnavirae_or_retro:
        eve_flags.append("rna_virus_in_dna_library_eve")

    # Criterion (a): Host / TE flank within eve_host_flank_max_bp of viral interval
    viral_ivs: list[tuple[int, int]] = []
    host_te_ivs: list[tuple[int, int]] = []
    for h in c_nt:
        is_host_te = bool(HOST_TE_TITLE_RE.search(h.stitle))
        for raw_tid in h.parsed_taxids:
            res_tid, _ = resolve_taxid(raw_tid, taxdump)
            kg = classify_kingdom_group(res_tid, taxdump)
            if kg == KingdomGroup.VIRUSES and not is_host_te:
                viral_ivs.append((h.qstart, h.qend))
            elif kg in {KingdomGroup.HOST_METAZOA, KingdomGroup.OTHER_EUK} or is_host_te:
                host_te_ivs.append((h.qstart, h.qend))
    for h in c_nr:
        coords = orf_coords.get(h.qseqid)
        if coords is None:
            continue
        is_host_te = bool(HOST_TE_TITLE_RE.search(h.stitle))
        for raw_tid in h.parsed_taxids:
            res_tid, _ = resolve_taxid(raw_tid, taxdump)
            kg = classify_kingdom_group(res_tid, taxdump)
            if kg == KingdomGroup.VIRUSES and not is_host_te:
                viral_ivs.append(coords)
            elif kg in {KingdomGroup.HOST_METAZOA, KingdomGroup.OTHER_EUK} or is_host_te:
                host_te_ivs.append(coords)

    has_junction = False
    for vs, ve in viral_ivs:
        for hs, he in host_te_ivs:
            gap = max(0, max(vs, hs) - min(ve, he))
            if gap <= cfg.eve_host_flank_max_bp:
                has_junction = True
                break
        if has_junction:
            break
    if has_junction:
        eve_flags.append("host_viral_junction_eve_or_chimera")

    # Criterion (b): PRF-exempt pseudogenized premature internal stop codons
    is_prf_lineage = lineage_has_name_or_taxid(
        best_taxid, taxdump, target_names_lower=PRF_EXEMPT_FAMILY_NAMES
    ) or any(PRF_TITLE_RE.search(h.stitle) for h in c_nr)
    if internal_stops >= cfg.eve_min_internal_stops and not (
        is_prf_lineage and internal_stops <= cfg.eve_prf_exempt_max_stops
    ):
        eve_flags.append("pseudogenized_internal_stops")

    # Criterion (c): Diploid host autosomal coverage parity
    if (
        host_autosomal_median_depth is not None
        and host_autosomal_median_depth > 0.0
        and mean_depth is not None
        and cfg.eve_diploid_ratio_min
        <= (mean_depth / host_autosomal_median_depth)
        <= cfg.eve_diploid_ratio_max
    ):
        eve_flags.append("diploid_coverage_parity")

    # Criterion (d): EVE-prone viral family without exogenous completeness
    eve_prior = lineage_has_name_or_taxid(
        best_taxid, taxdump, target_names_lower=EVE_PRONE_FAMILY_NAMES
    ) and (n_distinct_orfs < 2 or contig_len < cfg.long_contig_bp)

    n_structural = len(eve_flags) + (1 if eve_prior else 0)
    triggered = (
        "rna_virus_in_dna_library_eve" in eve_flags
        or (input_type == InputType.DNA and n_structural >= 2)
        or (
            input_type == InputType.RNA
            and "host_viral_junction_eve_or_chimera" in eve_flags
            and "pseudogenized_internal_stops" in eve_flags
        )
    )
    return (triggered, eve_flags)


def run_consensus(
    sample_id: str,
    mode: RunMode,
    input_type: InputType,
    specimen_class: SpecimenClass = SpecimenClass.UNSPECIFIED,
    taxdump_dir: Path | None = None,
    taxonomy_tsv: Path | None = None,
    ictv_vmr: Path | None = None,
    blast_paths: Sequence[Path] = (),
    diamond_paths: Sequence[Path] = (),
    orf_map_path: Path | None = None,
    cdd_paths: Sequence[Path] = (),
    amrfinder_path: Path | None = None,
    univec_path: Path | None = None,
    repeat_screen_path: Path | None = None,
    contaminant_blocklist_path: Path | None = None,
    rdna_tags_path: Path | None = None,
    abundance_path: Path | None = None,
    per_base_coverage_path: Path | None = None,
    unassembled_path: Path | None = None,
    host_autosomal_median_depth: float | None = None,
    expected_host_class: str | None = None,
    raw_read_pairs: int = 0,
    nonhost_read_pairs: int = 0,
    config: RunConfig | None = None,
    out_dir: Path | None = None,
    manifest_path: Path | None = None,
    tier1_watchlist_taxids: Sequence[int] | None = None,
    cdd_id_table_path: Path | None = None,
    cdd_id_map: Mapping[int, CddIdEntry] | None = None,
    diamond_blastp_paths: Sequence[Path] = (),
    diamond_blastx_paths: Sequence[Path] = (),
    contigs_path: Path | None = None,
) -> tuple[list[ContigDecisionRecord], list[TaxonSummaryCall], str]:
    """Run deterministic taxonomy consensus, guards, and unassembled rescue (M3)."""
    _ = nonhost_read_pairs
    if contigs_path is not None and not contigs_path.exists():
        raise FileNotFoundError(f"Contigs FASTA not found: {contigs_path}")
    if host_autosomal_median_depth is not None and (
        not math.isfinite(host_autosomal_median_depth) or host_autosomal_median_depth < 0.0
    ):
        raise SchemaValidationError(
            f"Invalid host_autosomal_median_depth: {host_autosomal_median_depth!r}"
        )
    cfg = config or RunConfig(
        mode=mode,
        input_type=input_type,
        specimen_class=specimen_class,
        expected_host_class=expected_host_class,
    )
    eff_expected_host_class = expected_host_class or cfg.expected_host_class

    taxdump = load_taxdump(
        taxdump_dir=taxdump_dir,
        taxonomy_tsv=taxonomy_tsv,
        ictv_vmr=ictv_vmr,
    )

    loaded_manifest: DatabaseManifest | None = None
    if manifest_path is not None:
        if not manifest_path.exists():
            raise FileNotFoundError(f"Manifest file not found: {manifest_path}")
        raw_manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8-sig"))
        if not isinstance(raw_manifest, dict):
            raise SchemaValidationError(f"Expected mapping object in manifest {manifest_path}")
        loaded_manifest = DatabaseManifest.model_validate(raw_manifest)

    if tier1_watchlist_taxids is not None:
        eff_wl_taxids = [int(t) for t in tier1_watchlist_taxids if int(t) > 0]
        wl_match_descendants = True
    elif loaded_manifest is not None:
        eff_wl_taxids = list(loaded_manifest.tier1_watchlist.taxids)
        wl_match_descendants = loaded_manifest.tier1_watchlist.match_descendants
    else:
        eff_wl_taxids = [entry.taxid for entry in default_tier1_watchlist_entries()]
        wl_match_descendants = True

    compiled_watchlist = compile_watchlist_taxids(eff_wl_taxids, taxdump)

    def _watchlist_match(tid: int | None) -> int | None:
        if tid is None or not compiled_watchlist:
            return None
        return match_taxid_against_watchlist(
            tid,
            taxdump,
            compiled_watchlist,
            match_descendants=wl_match_descendants,
        )

    eff_cdd_id_map: Mapping[int, CddIdEntry] | None = cdd_id_map
    if eff_cdd_id_map is None and cdd_id_table_path is not None:
        eff_cdd_id_map = load_cdd_id_table(cdd_id_table_path)
    elif eff_cdd_id_map is None and loaded_manifest is not None:
        cdd_entry = loaded_manifest.databases.get("cdd_rpsblast")
        if cdd_entry is not None and cdd_entry.path:
            cdd_dir = Path(cdd_entry.path)
            for cand_name in ("cddid_all.tbl", "cddid_all.tbl.gz"):
                cand_tbl = cdd_dir / cand_name
                if cand_tbl.is_file():
                    eff_cdd_id_map = load_cdd_id_table(cand_tbl)
                    break

    raw_blast_df = _normalize_table_schema(
        _concat_or_empty([read_blast_hits(p) for p in blast_paths]), BLAST_SCHEMA
    )
    raw_cdd_df = _normalize_table_schema(
        _concat_or_empty([read_cdd_hits(p) for p in cdd_paths]), CDD_SCHEMA
    )

    orf_df_raw = read_orf_map(orf_map_path) if orf_map_path is not None else None
    abund_df = read_abundance(abundance_path) if abundance_path is not None else None
    contigs_by_id: dict[str, str] = (
        _read_fasta_dict(contigs_path) if contigs_path is not None else {}
    )

    known_orf_qids: set[str] = set()
    if orf_df_raw is not None and orf_df_raw.height > 0:
        for oid in orf_df_raw["orf_id"].to_list():
            if oid is not None:
                s_oid = str(oid).strip()
                if s_oid:
                    known_orf_qids.add(s_oid)
        if "prodigal_id" in orf_df_raw.columns:
            for pid in orf_df_raw["prodigal_id"].to_list():
                if pid is not None:
                    s_pid = str(pid).strip()
                    if s_pid:
                        known_orf_qids.add(s_pid)

    known_contig_ids: set[str] = set(contigs_by_id.keys())
    if abund_df is not None and abund_df.height > 0:
        for cid in abund_df["contig_id"].to_list():
            if cid is not None:
                s_cid = str(cid).strip()
                if s_cid:
                    known_contig_ids.add(s_cid)
    if raw_blast_df.height > 0:
        for qid in raw_blast_df["qseqid"].to_list():
            if qid is not None:
                s_qid = str(qid).strip()
                if s_qid:
                    known_contig_ids.add(s_qid)

    blastp_dfs: list[pl.DataFrame] = [read_diamond_hits(p) for p in diamond_blastp_paths]
    blastx_dfs: list[pl.DataFrame] = [read_diamond_hits(p) for p in diamond_blastx_paths]
    sorted_known_orfs = sorted(known_orf_qids)
    sorted_known_contigs = sorted(known_contig_ids)
    for p in diamond_paths:
        df_d = read_diamond_hits(p)
        name_low = p.name.lower()
        if "blastx" in name_low and "blastp" not in name_low:
            blastx_dfs.append(df_d)
        elif ("blastp" in name_low and "blastx" not in name_low) or df_d.height == 0:
            blastp_dfs.append(df_d)
        else:
            q_col = pl.col("qseqid").cast(pl.Utf8)
            is_blastx_expr = (
                ~q_col.is_in(sorted_known_orfs)
                & ~q_col.is_in(sorted_known_contigs)
                & q_col.str.ends_with("_0")
            )
            bx_part = df_d.filter(is_blastx_expr)
            bp_part = df_d.filter(~is_blastx_expr)
            if bx_part.height > 0:
                blastx_dfs.append(bx_part)
            if bp_part.height > 0:
                blastp_dfs.append(bp_part)

    raw_blastp_df = _normalize_table_schema(_concat_or_empty(blastp_dfs), DIAMOND_SCHEMA)
    raw_blastx_df = _normalize_table_schema(_concat_or_empty(blastx_dfs), DIAMOND_SCHEMA)

    blast_df: pl.DataFrame | None = raw_blast_df if raw_blast_df.height > 0 else None
    diamond_df = _concat_or_empty([raw_blastp_df, raw_blastx_df])
    cdd_df: pl.DataFrame | None = raw_cdd_df if raw_cdd_df.height > 0 else None

    orf_df = (
        _deduplicate_orf_map(orf_df_raw, cfg.orf_overlap_dedup_frac)
        if orf_df_raw is not None and orf_df_raw.height > 0
        else orf_df_raw
    )
    raw_prodigal_counts: dict[str, int] = defaultdict(int)
    dropped_orf_ids: set[str] = set()
    if orf_df_raw is not None and orf_df_raw.height > 0:
        has_prodigal_col = "prodigal_id" in orf_df_raw.columns
        raw_rows = list(orf_df_raw.iter_rows(named=True))
        if has_prodigal_col:
            for row in raw_rows:
                pid_raw = row.get("prodigal_id")
                if pid_raw is not None:
                    pid = str(pid_raw).strip()
                    if pid:
                        raw_prodigal_counts[pid] += 1
        kept_orf_ids = (
            {str(oid) for oid in orf_df["orf_id"].to_list()}
            if orf_df is not None and orf_df.height > 0
            else set()
        )
        dropped_rows = [row for row in raw_rows if str(row["orf_id"]) not in kept_orf_ids]
        dropped_orf_ids = {str(row["orf_id"]) for row in dropped_rows}
        if has_prodigal_col:
            dropped_prodigal_ids = {
                str(row["prodigal_id"]).strip()
                for row in dropped_rows
                if row.get("prodigal_id") is not None and str(row["prodigal_id"]).strip()
            }
            dropped_orf_ids |= dropped_prodigal_ids - kept_orf_ids
    if dropped_orf_ids:
        dropped_list = sorted(dropped_orf_ids)
        if diamond_df is not None and diamond_df.height > 0:
            diamond_df = diamond_df.filter(~pl.col("qseqid").cast(pl.Utf8).is_in(dropped_list))
        if cdd_df is not None and cdd_df.height > 0:
            cdd_df = cdd_df.filter(~pl.col("qseqid").cast(pl.Utf8).is_in(dropped_list))
    amr_df = read_amrfinder(amrfinder_path) if amrfinder_path is not None else None
    univec_df = read_univec_hits(univec_path) if univec_path is not None else None
    repeat_df = read_repeat_screen(repeat_screen_path) if repeat_screen_path is not None else None
    blocklist_df = (
        read_contaminant_blocklist(contaminant_blocklist_path)
        if contaminant_blocklist_path is not None
        else None
    )
    rdna_df = read_rdna_tags(rdna_tags_path) if rdna_tags_path is not None else None
    cov_df = (
        read_per_base_coverage(per_base_coverage_path)
        if per_base_coverage_path is not None
        else None
    )
    unasm_df = read_unassembled_evidence(unassembled_path) if unassembled_path is not None else None

    # Build ORF lookup maps
    orf_to_contig: dict[str, str] = {}
    orf_nt_lengths: dict[str, int] = {}
    orf_aa_lengths: dict[str, int] = {}
    orf_coords: dict[str, tuple[int, int]] = {}
    canonical_orf_id: dict[str, str] = {}
    contig_internal_stops: dict[str, int] = defaultdict(int)
    contig_orf_ids: dict[str, set[str]] = defaultdict(set)

    if orf_df is not None and orf_df.height > 0:
        kept_rows = list(orf_df.iter_rows(named=True))
        for row in kept_rows:
            oid = str(row["orf_id"])
            pcid = str(row["parent_contig"])
            orf_to_contig[oid] = pcid
            orf_nt_lengths[oid] = int(row["nt_length"])
            orf_aa_lengths[oid] = int(row["aa_length_est"])
            orf_coords[oid] = (int(row["start"]), int(row["end"]))
            contig_orf_ids[pcid].add(oid)
            stop_cnt = int(row.get("internal_stop_count") or 0)
            if stop_cnt == 0 and bool(row.get("has_internal_stop")):
                stop_cnt = 1
            contig_internal_stops[pcid] += stop_cnt
        for row in kept_rows:
            pid_raw = row.get("prodigal_id")
            if pid_raw is None:
                continue
            pid = str(pid_raw).strip()
            if not pid or raw_prodigal_counts.get(pid, 0) != 1 or pid in orf_to_contig:
                continue
            oid = str(row["orf_id"])
            pcid = str(row["parent_contig"])
            orf_to_contig[pid] = pcid
            orf_nt_lengths[pid] = int(row["nt_length"])
            orf_aa_lengths[pid] = int(row["aa_length_est"])
            orf_coords[pid] = (int(row["start"]), int(row["end"]))
            canonical_orf_id[pid] = oid

    nt_hits = merge_multi_hsp_hits(blast_df, modality="nt", config=cfg)
    nr_hits = merge_multi_hsp_hits(
        diamond_df,
        modality="nr",
        config=cfg,
        orf_to_contig=orf_to_contig,
        orf_nt_lengths=orf_nt_lengths,
    )

    nt_by_contig: dict[str, list[MergedHit]] = defaultdict(list)
    nr_by_contig: dict[str, list[MergedHit]] = defaultdict(list)
    for h in nt_hits:
        nt_by_contig[h.contig_id].append(h)
    for h in nr_hits:
        nr_by_contig[h.contig_id].append(h)
        contig_orf_ids[h.contig_id].add(canonical_orf_id.get(h.qseqid, h.qseqid))

    # Side-channel lookup maps
    loaded_blocked = (
        normalize_blocked_accessions([str(x) for x in blocklist_df["accession"].to_list()])
        if blocklist_df is not None and blocklist_df.height > 0
        else frozenset()
    )
    blocked_accessions: frozenset[str] = _BUILTIN_BLOCKED_ACCESSIONS | loaded_blocked

    univec_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    if univec_df is not None and univec_df.height > 0:
        for row in univec_df.iter_rows(named=True):
            univec_by_contig[str(row["qseqid"])].append(row)

    repeat_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    if repeat_df is not None and repeat_df.height > 0:
        for row in repeat_df.iter_rows(named=True):
            repeat_by_contig[str(row["contig_id"])].append(row)

    rdna_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    if rdna_df is not None and rdna_df.height > 0:
        for row in rdna_df.iter_rows(named=True):
            rdna_by_contig[str(row["contig_id"])].append(row)

    cdd_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    if cdd_df is not None and cdd_df.height > 0:
        for row in cdd_df.iter_rows(named=True):
            pcid = infer_parent_contig(str(row["qseqid"]), orf_to_contig)
            cdd_by_contig[pcid].append(row)

    amr_by_contig: dict[str, list[str]] = defaultdict(list)
    if amr_df is not None and amr_df.height > 0:
        for row in amr_df.iter_rows(named=True):
            cid = str(row["contig_id"])
            sym = str(row["gene_symbol"]).strip()
            if sym and sym not in amr_by_contig[cid]:
                amr_by_contig[cid].append(sym)

    abund_by_contig: dict[str, dict[str, Any]] = {}
    if abund_df is not None and abund_df.height > 0:
        for row in abund_df.iter_rows(named=True):
            abund_by_contig[str(row["contig_id"])] = row

    cov_by_contig: dict[str, list[dict[str, Any]]] = defaultdict(list)
    if cov_df is not None and cov_df.height > 0:
        for row in cov_df.iter_rows(named=True):
            cov_by_contig[str(row["contig_id"])].append(row)

    all_contigs = sorted(
        set(nt_by_contig)
        | set(nr_by_contig)
        | set(univec_by_contig)
        | set(rdna_by_contig)
        | set(abund_by_contig)
    )

    if not all_contigs and (unasm_df is None or unasm_df.height == 0):
        if out_dir is not None:
            _write_contig_outputs(out_dir, [])
            _write_taxon_outputs(
                out_dir,
                sample_id=sample_id,
                status=EMPTY_RUN_STATUS,
                n_contigs=0,
                calls=[],
            )
            _write_evidence_parquets(
                out_dir,
                blast_df=raw_blast_df,
                blastp_df=raw_blastp_df,
                blastx_df=raw_blastx_df,
                cdd_df=raw_cdd_df,
            )
            _write_viral_and_pathogen_contigs_fasta(
                out_dir,
                contigs_by_id=contigs_by_id,
                records=[],
            )
        return ([], [], EMPTY_RUN_STATUS)

    contig_records: list[ContigDecisionRecord] = []
    pending_evals: list[_PendingContigEval] = []
    contig_order: dict[str, int] = {cid: idx for idx, cid in enumerate(all_contigs)}
    contig_resolved_cdd: dict[str, list[ResolvedCddDomain]] = {}
    contig_placements: dict[str, tuple[ModalityPlacement | None, ModalityPlacement | None]] = {}

    for cid in all_contigs:
        c_nt = nt_by_contig.get(cid, [])
        c_nr = nr_by_contig.get(cid, [])
        all_c = [*c_nt, *c_nr]
        ab = abund_by_contig.get(cid, {})
        contig_len = int(ab.get("contig_len_bp") or max((h.qlen_nt for h in all_c), default=0))
        mapped_reads = int(ab.get("mapped_reads") or 0)
        rpm_raw = ab.get("rpm_total_reads")
        rpm_total = (
            float(rpm_raw)
            if rpm_raw is not None
            else (
                (mapped_reads / (2.0 * raw_read_pairs)) * 1_000_000.0 if raw_read_pairs > 0 else 0.0
            )
        )
        tpm_nonhost = float(ab["tpm_nonhost"]) if ab.get("tpm_nonhost") is not None else None
        mean_depth = float(ab["mean_depth"]) if ab.get("mean_depth") is not None else None
        cov_breadth = float(ab.get("coverage_breadth_pct") or 0.0)
        disp_bins = (
            int(ab["read_dispersion_kmer_bins"])
            if ab.get("read_dispersion_kmer_bins") is not None
            else None
        )
        contig_amr = list(amr_by_contig.get(cid, []))
        contig_cdd_rows = cdd_by_contig.get(cid, [])
        resolved_cdd = resolve_cdd_hits(contig_cdd_rows, cdd_id_map=eff_cdd_id_map)
        contig_resolved_cdd[cid] = resolved_cdd
        cdd_ids = _dedup_list([d.label for d in resolved_cdd])

        # 1. Pre-H_near Spike-in & UniVec/Synthetic Vector Quarantine
        has_univec = any(
            float(u["pident"]) >= cfg.univec_min_pident
            and int(u["length"]) >= cfg.univec_min_aln_len
            for u in univec_by_contig.get(cid, [])
        )
        pre_kind, pre_tid, pre_name = check_pre_quarantine(
            all_c, taxdump=taxdump, config=cfg, has_univec_hit=has_univec
        )
        if pre_kind == "spikein":
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=mapped_reads,
                    rpm_total_reads=rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    is_spikein_artifact=True,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=pre_tid,
                    final_name=pre_name or "PhiX174/ERCC spike-in",
                    final_rank=rank_of(pre_tid, taxdump) if pre_tid else "none",
                    final_kingdom_group=(
                        classify_kingdom_group(pre_tid, taxdump)
                        if pre_tid
                        else KingdomGroup.UNCLASSIFIED
                    ),
                    subgenus=subgenus_of(pre_tid, taxdump) if pre_tid else None,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt
                    else EvidenceBasis.CONTIG_NR_ONLY,
                    support_fraction=1.0,
                    warnings=["SPIKEIN_CONTROL_ARTIFACT"],
                    decision_trace=["PRE_H_NEAR_SPIKEIN_QUARANTINE"],
                    mode=mode,
                    specimen_class=specimen_class,
                )
            )
            continue

        if pre_kind == "vector":
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=mapped_reads,
                    rpm_total_reads=rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    is_univec_vector_artifact=True,
                    amr_suppressed_vector=True,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=pre_tid,
                    final_name=pre_name or "synthetic_vector_artifact",
                    final_rank=rank_of(pre_tid, taxdump) if pre_tid else "none",
                    final_kingdom_group=KingdomGroup.UNCLASSIFIED,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt
                    else EvidenceBasis.CONTIG_NR_ONLY,
                    support_fraction=1.0,
                    warnings=["VECTOR_OR_SYNTHETIC_ARTIFACT"],
                    decision_trace=["PRE_H_NEAR_VECTOR_QUARANTINE"],
                    mode=mode,
                    specimen_class=specimen_class,
                )
            )
            continue

        # 2. Blocklist & Dfam Host Repeat Screen
        had_blocked_hit = any(hit_matches_blocklist(h.sseqid, blocked_accessions) for h in all_c)
        repeat_flagged = any(
            float(r["pident"]) >= cfg.host_repeat_min_pident
            or float(r["coverage_pct"]) >= cfg.host_repeat_min_pident
            for r in repeat_by_contig.get(cid, [])
        )
        c_nt_clean = [h for h in c_nt if not hit_matches_blocklist(h.sseqid, blocked_accessions)]
        c_nr_clean = [h for h in c_nr if not hit_matches_blocklist(h.sseqid, blocked_accessions)]

        # 3. Spatial Chimera Detection
        is_chimera, has_cov_breakpoint, split_segments = _detect_spatial_chimera(
            cid,
            contig_len,
            c_nt_clean,
            c_nr_clean,
            orf_coords,
            cov_by_contig.get(cid, []),
            taxdump,
            cfg,
            input_type,
        )
        if is_chimera:
            chimera_warnings = ["cross_domain_chimeric_contig"]
            if has_cov_breakpoint:
                chimera_warnings.append("coverage_breakpoint_detected")
            chimera_trace = ["CHIMERIC_CONTIG_SPLIT_REQUIRED"]

            # Emit quarantined parent record (preventing chimeric host/virus contig from calling HIGH_CONFIDENCE)
            parent_p = (
                place_modality_hits(
                    c_nt_clean,
                    modality="nt",
                    taxdump=taxdump,
                    mode=mode,
                    config=cfg,
                )
                if c_nt_clean
                else place_modality_hits(
                    c_nr_clean,
                    modality="nr",
                    taxdump=taxdump,
                    mode=mode,
                    config=cfg,
                    orf_collapse_mode=True,
                    orf_lengths_aa=orf_aa_lengths,
                )
            )
            parent_taxid = (
                None
                if (cfg.enable_chimera_split_rescue and split_segments)
                else (parent_p.best_taxid if parent_p is not None else None)
            )
            parent_name = (
                "Chimeric Contig (Split)"
                if parent_taxid is None
                else name_of(parent_taxid, taxdump)
            )
            parent_kg = (
                KingdomGroup.UNCLASSIFIED
                if parent_taxid is None
                else classify_kingdom_group(parent_taxid, taxdump)
            )
            parent_basis = (
                EvidenceBasis.CONTIG_MULTI_MODALITY
                if (c_nt_clean and c_nr_clean)
                else (EvidenceBasis.CONTIG_NT_ONLY if c_nt_clean else EvidenceBasis.CONTIG_NR_ONLY)
            )
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=0
                    if (cfg.enable_chimera_split_rescue and split_segments)
                    else mapped_reads,
                    rpm_total_reads=0.0
                    if (cfg.enable_chimera_split_rescue and split_segments)
                    else rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    is_chimeric_suspect=True,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=parent_taxid,
                    final_name=parent_name,
                    final_rank=rank_of(parent_taxid, taxdump) if parent_taxid else "none",
                    final_kingdom_group=parent_kg,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
                    evidence_basis=parent_basis,
                    support_fraction=round(parent_p.support_fraction, 4) if parent_p else 0.0,
                    warnings=chimera_warnings,
                    decision_trace=chimera_trace,
                    mode=mode,
                    specimen_class=specimen_class,
                )
            )

            if cfg.enable_chimera_split_rescue and split_segments:
                pending_daughters: list[dict[str, Any]] = []
                seen_daughter_cids: set[str] = set()
                for seg_start, seg_end, seg_nt, seg_nr in split_segments:
                    if not seg_nt and not seg_nr:
                        continue
                    daughter_cid = f"{cid}__split_{seg_start}_{seg_end}"
                    if daughter_cid in seen_daughter_cids:
                        continue
                    seg_nt_adj = [
                        _clip_hit_to_split_segment(
                            h, seg_start, seg_end, cfg, orf_coords=orf_coords
                        )
                        for h in seg_nt
                    ]
                    seg_nr_adj = [
                        _clip_hit_to_split_segment(
                            h, seg_start, seg_end, cfg, orf_coords=orf_coords
                        )
                        for h in seg_nr
                    ]
                    seg_p_nt = (
                        place_modality_hits(
                            seg_nt_adj, modality="nt", taxdump=taxdump, mode=mode, config=cfg
                        )
                        if seg_nt_adj
                        else None
                    )
                    seg_p_nr = (
                        place_modality_hits(
                            seg_nr_adj,
                            modality="nr",
                            taxdump=taxdump,
                            mode=mode,
                            config=cfg,
                            orf_collapse_mode=True,
                            orf_lengths_aa={h.qseqid: h.qlen_raw for h in seg_nr_adj},
                        )
                        if seg_nr_adj
                        else None
                    )
                    if seg_p_nt is None and seg_p_nr is None:
                        continue
                    daughter_orfs: set[str] = set()
                    for oid in contig_orf_ids.get(cid, set()):
                        coords = orf_coords.get(oid)
                        if coords is not None and min(seg_end, coords[1]) >= max(
                            seg_start, coords[0]
                        ):
                            daughter_orfs.add(oid)
                    for h in seg_nr_adj:
                        daughter_orfs.add(canonical_orf_id.get(h.qseqid, h.qseqid))

                    if daughter_orfs:
                        daughter_cdd_rows = [
                            r
                            for r in contig_cdd_rows
                            if str(r["qseqid"]).strip() in daughter_orfs
                            or canonical_orf_id.get(str(r["qseqid"]).strip()) in daughter_orfs
                            or str(r["qseqid"]).strip() == cid
                        ]
                    else:
                        daughter_cdd_rows = [
                            r for r in contig_cdd_rows if str(r["qseqid"]).strip() == cid
                        ]
                    daughter_resolved_cdd = resolve_cdd_hits(
                        daughter_cdd_rows, cdd_id_map=eff_cdd_id_map
                    )
                    seg_p, seg_basis, seg_rec_warnings, seg_rec_trace = _reconcile_modalities(
                        seg_p_nt,
                        seg_p_nr,
                        resolved_cdd=daughter_resolved_cdd,
                        taxdump=taxdump,
                        cfg=cfg,
                    )
                    if seg_p.best_taxid is None:
                        continue
                    seen_daughter_cids.add(daughter_cid)
                    seg_len = max(1, seg_end - seg_start + 1)
                    pending_daughters.append(
                        {
                            "daughter_cid": daughter_cid,
                            "seg_start": seg_start,
                            "seg_end": seg_end,
                            "seg_len": seg_len,
                            "seg_nt_adj": seg_nt_adj,
                            "seg_p_nt": seg_p_nt,
                            "seg_p_nr": seg_p_nr,
                            "seg_p": seg_p,
                            "seg_basis": seg_basis,
                            "seg_rec_warnings": seg_rec_warnings,
                            "seg_rec_trace": seg_rec_trace,
                            "daughter_orfs": daughter_orfs,
                            "daughter_resolved_cdd": daughter_resolved_cdd,
                        }
                    )

                if pending_daughters:
                    total_seg_len = sum(d["seg_len"] for d in pending_daughters)
                    denom_len = max(contig_len, total_seg_len, 1)
                    fracs = [d["seg_len"] / float(denom_len) for d in pending_daughters]
                    target_reads = min(mapped_reads, round(mapped_reads * sum(fracs)))
                    exact_reads = [mapped_reads * f for f in fracs]
                    alloc_reads = [math.floor(x) for x in exact_reads]
                    rem_reads = max(0, target_reads - sum(alloc_reads))
                    if rem_reads > 0:
                        rem_order = sorted(
                            range(len(pending_daughters)),
                            key=lambda idx: (
                                -(exact_reads[idx] - alloc_reads[idx]),
                                -pending_daughters[idx]["seg_len"],
                                idx,
                            ),
                        )
                        for idx in rem_order[:rem_reads]:
                            alloc_reads[idx] += 1

                    parent_rdna = rdna_by_contig.get(cid, [])
                    for idx, d_info in enumerate(pending_daughters):
                        frac = fracs[idx]
                        daughter_cid = d_info["daughter_cid"]
                        seg_start = int(d_info["seg_start"])
                        seg_end = int(d_info["seg_end"])
                        seg_len = d_info["seg_len"]
                        seg_nt_adj = d_info["seg_nt_adj"]
                        seg_p_nt = d_info["seg_p_nt"]
                        seg_p_nr = d_info["seg_p_nr"]
                        seg_p = d_info["seg_p"]
                        seg_basis = d_info["seg_basis"]
                        seg_rec_warnings = list(d_info["seg_rec_warnings"])
                        seg_rec_trace = list(d_info["seg_rec_trace"])
                        daughter_resolved_cdd = d_info["daughter_resolved_cdd"]
                        daughter_cdd_ids = _dedup_list([d.label for d in daughter_resolved_cdd])
                        contig_resolved_cdd[daughter_cid] = daughter_resolved_cdd
                        contig_orf_ids[daughter_cid] = d_info["daughter_orfs"]
                        contig_placements[daughter_cid] = (seg_p_nt, seg_p_nr)

                        daughter_viral_hallmark = any(
                            d.is_viral_hallmark for d in daughter_resolved_cdd
                        )
                        inherited_rdna: list[dict[str, Any]] = []
                        if (
                            parent_rdna
                            and seg_p.kingdom_group != KingdomGroup.VIRUSES
                            and not daughter_viral_hallmark
                        ):
                            for r_row in parent_rdna:
                                if "start" in r_row and "end" in r_row and r_row["start"] is not None and r_row["end"] is not None:
                                    ov_bp = max(
                                        0,
                                        min(seg_end, int(r_row["end"]))
                                        - max(seg_start, int(r_row["start"]))
                                        + 1,
                                    )
                                    if ov_bp <= 0:
                                        continue
                                    cov_f = min(1.0, ov_bp / float(max(1, seg_len)))
                                    inherited_rdna.append(
                                        {
                                            **r_row,
                                            "contig_id": daughter_cid,
                                            "aligned_bp": ov_bp,
                                            "contig_cov_frac": cov_f,
                                        }
                                    )
                                elif (
                                    any(RRNA_TITLE_RE.search(h.stitle) for h in seg_nt_adj)
                                    or (seg_len / float(max(1, contig_len))) >= 0.80
                                ):
                                    ov_bp = min(seg_len, int(r_row["aligned_bp"]))
                                    cov_f = min(1.0, ov_bp / float(max(1, seg_len)))
                                    inherited_rdna.append(
                                        {
                                            **r_row,
                                            "contig_id": daughter_cid,
                                            "aligned_bp": ov_bp,
                                            "contig_cov_frac": cov_f,
                                        }
                                    )
                        if inherited_rdna:
                            rdna_by_contig[daughter_cid] = inherited_rdna

                        d_top_nt = (
                            seg_p_nt.h_near_hits
                            if (seg_p_nt is not None and seg_p_nt.h_near_hits)
                            else seg_nt_adj
                        )
                        d_weak_nr = (seg_p_nr is None) or (
                            seg_p_nr.n_distinct_orfs <= 1
                            and seg_p_nr.best_bitscore < 120.0
                            and seg_len <= 2500
                        )
                        d_rrna_title_all = bool(seg_nt_adj) and all(
                            RRNA_TITLE_RE.search(h.stitle) for h in seg_nt_adj
                        )
                        d_rrna_top_dom = (
                            bool(d_top_nt)
                            and d_weak_nr
                            and not daughter_viral_hallmark
                            and sum(1 for h in d_top_nt if RRNA_TITLE_RE.search(h.stitle))
                            >= (len(d_top_nt) / 2.0)
                            and any(RRNA_TITLE_RE.search(h.stitle) for h in d_top_nt)
                        )
                        daughter_is_rrna = (
                            any(
                                float(r["contig_cov_frac"]) >= cfg.rrna_marker_min_cov_frac
                                for r in inherited_rdna
                            )
                            or (d_rrna_title_all and not daughter_viral_hallmark and d_weak_nr)
                            or d_rrna_top_dom
                        )
                        d_final_taxid = seg_p.best_taxid
                        d_final_name = seg_p.best_name
                        d_final_rank = seg_p.best_rank
                        d_final_kg = seg_p.kingdom_group
                        if daughter_is_rrna:
                            seg_basis = EvidenceBasis.RRNA_MARKER_ONLY
                            seg_rec_warnings.extend(
                                ["conserved_rrna_marker", "uncorroborated_marker_only"]
                            )
                            if (
                                cfg.strict_rrna_marker_cap
                                and d_final_taxid is not None
                                and d_final_rank in {"species", "subspecies", "strain", "serotype"}
                            ):
                                d_path = ancestor_path(d_final_taxid, taxdump)
                                d_capped: int | None = None
                                for anc in reversed(d_path[:-1]):
                                    if rank_of(anc, taxdump) in {"genus", "family"}:
                                        d_capped = anc
                                        break
                                if d_capped is not None:
                                    d_final_taxid = d_capped
                                    d_final_name = name_of(d_capped, taxdump)
                                    d_final_rank = rank_of(d_capped, taxdump)
                                    d_final_kg = classify_kingdom_group(d_capped, taxdump)

                        d_is_phage = (
                            mode == RunMode.CLINICAL
                            and d_final_kg == KingdomGroup.VIRUSES
                            and is_clinical_bacteriophage(
                                d_final_taxid, taxdump, name_or_title=seg_p.top_title
                            )
                        )
                        d_wl_match = _watchlist_match(d_final_taxid)
                        d_is_tier1 = (d_wl_match is not None) and (not d_is_phage)
                        if mode == RunMode.CLINICAL:
                            d_is_curated = (not d_is_phage) and (
                                d_is_tier1
                                or (
                                    d_final_kg == KingdomGroup.VIRUSES
                                    and is_clinical_curated_virus(d_final_taxid, taxdump)
                                )
                                or (
                                    d_final_kg == KingdomGroup.EUK_PARASITE
                                    and is_clinical_human_parasite(d_final_taxid, taxdump)
                                )
                            )
                        else:
                            d_is_curated = d_is_tier1

                        d_trace = _dedup_list(
                            [
                                *chimera_trace,
                                *seg_rec_trace,
                                "SPLIT_DAUGHTER_RESCUE",
                                *([f"TIER1_ALERT:{d_wl_match}"] if d_is_tier1 else []),
                            ]
                        )

                        seg_nt_sum = (
                            {
                                "best_bitscore": round(seg_p_nt.best_bitscore, 2),
                                "qcov_nr": round(seg_p_nt.best_qcov_nr, 4),
                                "median_pident": round(seg_p_nt.median_pident, 2),
                                "hit_count": seg_p_nt.hit_count,
                            }
                            if seg_p_nt is not None
                            else None
                        )
                        seg_nr_sum = (
                            {
                                "best_bitscore": round(seg_p_nr.best_bitscore, 2),
                                "qcov_nr": round(seg_p_nr.best_qcov_nr, 4),
                                "median_pident": round(seg_p_nr.median_pident, 2),
                                "bits_per_kbp_nt": seg_p_nr.bits_per_kbp_nt,
                                "hit_count": seg_p_nr.hit_count,
                            }
                            if seg_p_nr is not None
                            else None
                        )
                        contig_records.append(
                            ContigDecisionRecord(
                                sample_id=sample_id,
                                contig_id=daughter_cid,
                                split_parent_contig_id=cid,
                                contig_len_bp=seg_len,
                                mapped_reads=alloc_reads[idx],
                                rpm_total_reads=round(rpm_total * frac, 4),
                                tpm_nonhost=round(tpm_nonhost * frac, 4)
                                if tpm_nonhost is not None
                                else None,
                                mean_depth=mean_depth,
                                host_autosomal_median_depth=host_autosomal_median_depth,
                                coverage_breadth_pct=cov_breadth,
                                read_dispersion_kmer_bins=disp_bins,
                                is_chimeric_suspect=True,
                                is_rrna_or_its_locus=daughter_is_rrna,
                                cdd_domains=daughter_cdd_ids,
                                final_taxid=d_final_taxid,
                                final_name=d_final_name,
                                final_rank=d_final_rank,
                                final_kingdom_group=d_final_kg,
                                ictv_binomial=taxdump.ictv_binomials.get(d_final_taxid)
                                if d_final_taxid
                                else None,
                                subgenus=subgenus_of(d_final_taxid, taxdump)
                                if d_final_taxid
                                else None,
                                top_reference_accession=seg_p.top_accession,
                                top_reference_title=seg_p.top_title,
                                taxid_resolution_status=seg_p.resolution_status,
                                confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                                quarantine_status=QuarantineStatus.CLEAN,
                                evidence_basis=seg_basis,
                                support_fraction=round(seg_p.support_fraction, 4),
                                nt_support_summary=seg_nt_sum,
                                nr_support_summary=seg_nr_sum,
                                competing_taxa=seg_p.competing_taxa,
                                warnings=_dedup_list(
                                    [
                                        "derived_from_chimeric_split",
                                        *chimera_warnings,
                                        *seg_rec_warnings,
                                    ]
                                ),
                                decision_trace=d_trace,
                                mode=mode,
                                specimen_class=specimen_class,
                                is_curated_pathogen=d_is_curated,
                                is_tier1_alert=d_is_tier1,
                            )
                        )
            continue

        # 4. Score NT & NR modalities
        p_nt = (
            place_modality_hits(c_nt_clean, modality="nt", taxdump=taxdump, mode=mode, config=cfg)
            if c_nt_clean
            else None
        )
        p_nr = (
            place_modality_hits(
                c_nr_clean,
                modality="nr",
                taxdump=taxdump,
                mode=mode,
                config=cfg,
                orf_collapse_mode=True,
                orf_lengths_aa=orf_aa_lengths,
            )
            if c_nr_clean
            else None
        )

        algo_low_comp, algo_reason, _algo_max_hp = _is_low_complexity_or_tandem_repeat(
            contigs_by_id.get(cid, "")
        )
        algo_repeat_flagged = algo_low_comp and p_nr is None and not resolved_cdd
        if algo_repeat_flagged:
            rep_p = p_nt or p_nr
            rep_tid = rep_p.best_taxid if rep_p is not None else None
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=mapped_reads,
                    rpm_total_reads=rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    is_db_contaminant_or_host_repeat=True,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=rep_tid,
                    final_name=name_of(rep_tid, taxdump)
                    if rep_tid
                    else "Low-complexity / tandem repeat",
                    final_rank=rank_of(rep_tid, taxdump) if rep_tid else "none",
                    final_kingdom_group=(
                        classify_kingdom_group(rep_tid, taxdump)
                        if rep_tid
                        else KingdomGroup.UNCLASSIFIED
                    ),
                    subgenus=subgenus_of(rep_tid, taxdump) if rep_tid else None,
                    top_reference_accession=rep_p.top_accession if rep_p is not None else None,
                    top_reference_title=rep_p.top_title if rep_p is not None else None,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt_clean
                    else (EvidenceBasis.CONTIG_NR_ONLY if c_nr_clean else EvidenceBasis.NO_HIT),
                    support_fraction=round(rep_p.support_fraction, 4) if rep_p else 1.0,
                    warnings=_dedup_list(
                        ["algorithmic_tandem_repeat_or_low_entropy", algo_reason or "repeat"]
                    ),
                    decision_trace=["ALGORITHMIC_REPEAT_QUARANTINE"],
                    mode=mode,
                    specimen_class=specimen_class,
                    is_curated_pathogen=False,
                    is_tier1_alert=False,
                )
            )
            continue

        # If blocklist/repeat left nothing or only host metazoa, quarantine as DB_CONTAMINANT_OR_REPEAT
        if (had_blocked_hit or repeat_flagged) and (
            (p_nt is None and p_nr is None)
            or (
                (
                    p_nt is None
                    or p_nt.kingdom_group in {KingdomGroup.HOST_METAZOA, KingdomGroup.UNCLASSIFIED}
                )
                and (
                    p_nr is None
                    or p_nr.kingdom_group in {KingdomGroup.HOST_METAZOA, KingdomGroup.UNCLASSIFIED}
                )
            )
        ):
            host_p = p_nt or p_nr
            host_tid = host_p.best_taxid if host_p is not None else None
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=mapped_reads,
                    rpm_total_reads=rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    is_db_contaminant_or_host_repeat=True,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=host_tid,
                    final_name=name_of(host_tid, taxdump)
                    if host_tid
                    else "DB contaminant / host repeat",
                    final_rank=rank_of(host_tid, taxdump) if host_tid else "none",
                    final_kingdom_group=(
                        classify_kingdom_group(host_tid, taxdump)
                        if host_tid
                        else KingdomGroup.UNCLASSIFIED
                    ),
                    subgenus=subgenus_of(host_tid, taxdump) if host_tid else None,
                    top_reference_accession=host_p.top_accession if host_p is not None else None,
                    top_reference_title=host_p.top_title if host_p is not None else None,
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt_clean
                    else EvidenceBasis.CONTIG_NR_ONLY,
                    support_fraction=round(host_p.support_fraction, 4) if host_p else 1.0,
                    warnings=["db_contaminant_or_host_repeat"],
                    decision_trace=["PRE_H_NEAR_BLOCKLIST_REPEAT_QUARANTINE"],
                    mode=mode,
                    specimen_class=specimen_class,
                )
            )
            continue

        if p_nt is None and p_nr is None:
            contig_records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=mapped_reads,
                    rpm_total_reads=rpm_total,
                    tpm_nonhost=tpm_nonhost,
                    mean_depth=mean_depth,
                    host_autosomal_median_depth=host_autosomal_median_depth,
                    coverage_breadth_pct=cov_breadth,
                    read_dispersion_kmer_bins=disp_bins,
                    cdd_domains=cdd_ids,
                    amr_genes=contig_amr,
                    final_taxid=None,
                    final_name="Unclassified",
                    final_rank="none",
                    final_kingdom_group=KingdomGroup.UNCLASSIFIED,
                    taxid_resolution_status=TaxIDResolutionStatus.MISSING_OR_ZERO,
                    confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
                    quarantine_status=QuarantineStatus.CLEAN,
                    evidence_basis=EvidenceBasis.NO_HIT,
                    support_fraction=0.0,
                    warnings=(
                        ["no_alignment_hit"] if not all_c else ["no_hits_passing_quality_floor"]
                    ),
                    decision_trace=["NO_HIT_CONTIG_RETAINED"],
                    mode=mode,
                    specimen_class=specimen_class,
                )
            )
            continue

        # Determine initial modality reconciliation (Track 3 Math Patch 4: v2.1 Case 2 fix)
        warnings: list[str] = []
        trace: list[str] = []
        if had_blocked_hit or repeat_flagged:
            warnings.append("db_contaminant_or_host_repeat")

        chosen, evidence_basis, rec_warnings, rec_trace = _reconcile_modalities(
            p_nt, p_nr, resolved_cdd=resolved_cdd, taxdump=taxdump, cfg=cfg
        )
        warnings.extend(rec_warnings)
        trace.extend(rec_trace)
        contig_placements[cid] = (p_nt, p_nr)

        housekeeping_doms = [d.label for d in resolved_cdd if d.is_housekeeping]
        non_housekeeping_doms = [d.label for d in resolved_cdd if not d.is_housekeeping]
        only_housekeeping_domains = bool(housekeeping_doms) and not non_housekeeping_doms

        pending_evals.append(
            _PendingContigEval(
                cid=cid,
                contig_len=contig_len,
                mapped_reads=mapped_reads,
                rpm_total=rpm_total,
                tpm_nonhost=tpm_nonhost,
                mean_depth=mean_depth,
                cov_breadth=cov_breadth,
                disp_bins=disp_bins,
                contig_amr=contig_amr,
                resolved_cdd=resolved_cdd,
                cdd_ids=cdd_ids,
                had_blocked_hit=had_blocked_hit,
                repeat_flagged=repeat_flagged,
                c_nt_clean=c_nt_clean,
                c_nr_clean=c_nr_clean,
                p_nt=p_nt,
                p_nr=p_nr,
                chosen=chosen,
                evidence_basis=evidence_basis,
                housekeeping_doms=housekeeping_doms,
                only_housekeeping_domains=only_housekeeping_domains,
                warnings=warnings,
                trace=trace,
            )
        )

    def _eval_is_rrna(ev: _PendingContigEval) -> bool:
        contig_rdna = rdna_by_contig.get(ev.cid, [])
        has_viral_hallmark = any(d.is_viral_hallmark for d in ev.resolved_cdd)
        top_nt_hits = (
            ev.p_nt.h_near_hits if (ev.p_nt is not None and ev.p_nt.h_near_hits) else ev.c_nt_clean
        )
        weak_shadow_nr = (not ev.c_nr_clean) or (
            ev.p_nr is not None
            and ev.p_nr.n_distinct_orfs <= 1
            and ev.p_nr.best_bitscore < 120.0
            and ev.contig_len <= 2500
        )
        rrna_title_all = bool(ev.c_nt_clean) and all(
            RRNA_TITLE_RE.search(h.stitle) for h in ev.c_nt_clean
        )
        rrna_top_dominant = (
            bool(top_nt_hits)
            and weak_shadow_nr
            and not has_viral_hallmark
            and sum(1 for h in top_nt_hits if RRNA_TITLE_RE.search(h.stitle))
            >= (len(top_nt_hits) / 2.0)
            and any(RRNA_TITLE_RE.search(h.stitle) for h in top_nt_hits)
        )
        return (
            any(float(r["contig_cov_frac"]) >= cfg.rrna_marker_min_cov_frac for r in contig_rdna)
            or (rrna_title_all and not has_viral_hallmark and weak_shadow_nr)
            or rrna_top_dominant
        )

    def _eval_clinical_nr_only_capped(
        ev: _PendingContigEval,
        target_taxid: int | None,
        target_kg: KingdomGroup,
    ) -> bool:
        p_nr = ev.p_nr
        if p_nr is None or target_kg == KingdomGroup.VIRUSES:
            return False
        max_nr_aa_aln = max((h.aln_len for h in p_nr.h_near_hits), default=0)
        contig_nr_cov = min(1.0, (3.0 * max_nr_aa_aln) / float(max(1, ev.contig_len)))
        low_nr_quality = (
            p_nr.best_bitscore < 100.0
            or p_nr.best_qcov_nr < 0.40
            or (ev.contig_len < 1500 and contig_nr_cov < 0.40)
        )
        if low_nr_quality:
            return True
        final_phylum = phylum_of(target_taxid, taxdump) if target_taxid is not None else None
        for h in p_nr.all_valid_hits:
            if h.S_nr < 0.65 * p_nr.best_bitscore:
                continue
            for raw_tid in h.parsed_taxids:
                res_tid, _ = resolve_taxid(raw_tid, taxdump)
                if res_tid is None:
                    continue
                h_kg = classify_kingdom_group(res_tid, taxdump)
                if target_kg != KingdomGroup.BACTERIA and h_kg == KingdomGroup.BACTERIA:
                    return True
                if (
                    target_kg == KingdomGroup.BACTERIA
                    and final_phylum is not None
                    and h_kg == KingdomGroup.BACTERIA
                ):
                    h_phy = phylum_of(res_tid, taxdump)
                    if h_phy is not None and h_phy != final_phylum:
                        return True
        if ev.c_nt_clean:
            for h in ev.c_nt_clean:
                if h.S_nr < 50.0:
                    continue
                for raw_tid in h.parsed_taxids:
                    res_tid, _ = resolve_taxid(raw_tid, taxdump)
                    if res_tid is None:
                        continue
                    h_kg = classify_kingdom_group(res_tid, taxdump)
                    if target_kg != KingdomGroup.BACTERIA and h_kg == KingdomGroup.BACTERIA:
                        return True
                    if (
                        target_kg == KingdomGroup.BACTERIA
                        and final_phylum is not None
                        and h_kg == KingdomGroup.BACTERIA
                    ):
                        h_phy = phylum_of(res_tid, taxdump)
                        if h_phy is not None and h_phy != final_phylum:
                            return True
        return False

    def _finalize_pending_eval(
        ev: _PendingContigEval,
        corroborated_taxa: set[int],
        corroborated_euk_parasites: set[int],
    ) -> ContigDecisionRecord:
        cid = ev.cid
        chosen = ev.chosen
        p_nt = ev.p_nt
        p_nr = ev.p_nr
        evidence_basis = ev.evidence_basis
        warnings = list(ev.warnings)
        trace = list(ev.trace)

        final_taxid = chosen.best_taxid
        final_name = chosen.best_name
        final_rank = chosen.best_rank
        final_kg = chosen.kingdom_group
        n_orfs = max(len(contig_orf_ids.get(cid, set())), p_nr.n_distinct_orfs if p_nr else 0)

        # 5. Conserved Housekeeping Domain Guard (FM-A2, T4-02)
        all_h_near_phyla = (p_nt.h_near_species_phyla if p_nt is not None else set()) | (
            p_nr.h_near_species_phyla if p_nr is not None else set()
        )
        is_corroborated = (
            final_taxid is not None
            and final_rank in {"species", "subspecies", "strain", "serotype"}
            and len(all_h_near_phyla) <= 1
            and canonical_species_taxid(final_taxid, taxdump) in corroborated_taxa
        )
        is_housekeeping = ev.only_housekeeping_domains and not is_corroborated
        if is_housekeeping:
            for dom in _dedup_list(ev.housekeeping_doms):
                warnings.append(f"conserved_housekeeping_domain:{dom}")
            all_h_near_species = set(p_nt.species_weights if p_nt is not None else {}) | set(
                p_nr.species_weights if p_nr is not None else {}
            )
            if len(all_h_near_phyla) > 1 or final_rank in {"domain", "kingdom", "none"}:
                if len(all_h_near_phyla) > 1:
                    warnings.append("cross_phylum_homology_tie")
                # Force LCA across all resolved species in H_near
                if all_h_near_species:
                    forced_lca = strict_lca(all_h_near_species, taxdump)
                    if forced_lca is not None:
                        final_taxid = forced_lca
                        final_name = name_of(forced_lca, taxdump)
                        final_rank = rank_of(forced_lca, taxdump)
                        final_kg = classify_kingdom_group(forced_lca, taxdump)
            elif final_taxid is not None and final_rank in {
                "species",
                "subspecies",
                "strain",
                "serotype",
            }:
                path = ancestor_path(final_taxid, taxdump)
                capped_hk: int | None = None
                for anc in reversed(path[:-1]):
                    if rank_of(anc, taxdump) in {"genus", "family"}:
                        capped_hk = anc
                        break
                if capped_hk is None:
                    for anc in reversed(path[:-1]):
                        if rank_of(anc, taxdump) in {"order", "class", "phylum", "domain"}:
                            capped_hk = anc
                            break
                if capped_hk is not None:
                    final_taxid = capped_hk
                    final_name = name_of(capped_hk, taxdump)
                    final_rank = rank_of(capped_hk, taxdump)
                    final_kg = classify_kingdom_group(capped_hk, taxdump)
                    trace.append("CONSERVED_LOCUS_SPECIES_CAP")

        # 6. Conserved rRNA / ITS Marker Cap (FM-A1, T4-01, T3-08)
        has_viral_hallmark = any(d.is_viral_hallmark for d in ev.resolved_cdd)
        is_rrna = _eval_is_rrna(ev)
        if is_rrna:
            evidence_basis = EvidenceBasis.RRNA_MARKER_ONLY
            warnings.extend(["conserved_rrna_marker", "uncorroborated_marker_only"])
            if (
                cfg.strict_rrna_marker_cap
                and final_taxid is not None
                and final_rank in {"species", "subspecies", "strain", "serotype"}
            ):
                path = ancestor_path(final_taxid, taxdump)
                capped_node: int | None = None
                for anc in reversed(path[:-1]):
                    if rank_of(anc, taxdump) in {"genus", "family"}:
                        capped_node = anc
                        break
                if capped_node is not None:
                    final_taxid = capped_node
                    final_name = name_of(capped_node, taxdump)
                    final_rank = rank_of(capped_node, taxdump)
                    final_kg = classify_kingdom_group(capped_node, taxdump)

        # 7. Determine Baseline Confidence Tier
        is_phage_contig = (
            mode == RunMode.CLINICAL
            and final_kg == KingdomGroup.VIRUSES
            and is_clinical_bacteriophage(final_taxid, taxdump, name_or_title=chosen.top_title)
        )
        short_clinical_viral_rescue = (
            mode == RunMode.CLINICAL
            and cfg.clinical_short_viral_rescue_min_bp <= ev.contig_len < cfg.short_contig_clinical_bp
            and final_kg == KingdomGroup.VIRUSES
            and final_rank in {"species", "subspecies", "strain", "serotype"}
            and evidence_basis == EvidenceBasis.CONTIG_MULTI_MODALITY
            and p_nt is not None
            and p_nt.best_pident >= cfg.clinical_nt_pident
            and p_nr is not None
            and p_nr.best_pident >= cfg.clinical_nr_pident
            and chosen.support_fraction >= cfg.clinical_support_species
            and not is_housekeeping
            and not is_rrna
            and not is_phage_contig
            and has_viral_hallmark
        )

        if final_taxid is None or is_housekeeping or is_rrna or "CONFLICT_CROSS_KINGDOM" in trace:
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
        elif short_clinical_viral_rescue:
            conf_tier = ConfidenceTier.MODERATE_CONFIDENCE
            trace.append("CLINICAL_SHORT_CONTIG_VIRAL_RESCUE")
        elif mode == RunMode.CLINICAL and ev.contig_len < cfg.short_contig_clinical_bp:
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            trace.append("CLINICAL_SHORT_CONTIG_CAP")
        elif (
            final_rank in {"species", "subspecies", "strain", "serotype"}
            and chosen.support_fraction
            >= (
                cfg.clinical_support_species
                if mode == RunMode.CLINICAL
                else cfg.wildlife_support_species
            )
            and ev.contig_len >= cfg.high_conf_contig_min_bp
            and (
                evidence_basis
                in {EvidenceBasis.CONTIG_MULTI_MODALITY, EvidenceBasis.CONTIG_NT_ONLY}
                or (
                    final_kg == KingdomGroup.VIRUSES
                    and chosen.best_pident >= cfg.clinical_nr_pident
                )
            )
        ):
            conf_tier = ConfidenceTier.HIGH_CONFIDENCE
        elif (
            final_rank in {"species", "subspecies", "strain", "serotype", "genus"}
            and chosen.support_fraction >= cfg.support_genus
        ):
            conf_tier = ConfidenceTier.MODERATE_CONFIDENCE
        else:
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE

        # 8. Wildlife Divergent Viral Hallmark Promotion (T1-F5-04)
        # Guard catch-all viral nodes {10239, 12429, 12333} from nr-only promotion without viral CDD hallmarks
        # so uncharacterized phage fragments hitting nr alone do not inflate viral alerts.
        strong_viral_nr = (
            p_nr is not None
            and p_nr.kingdom_group == KingdomGroup.VIRUSES
            and p_nr.best_bitscore >= cfg.chimera_min_bitscore
            and (final_taxid not in _CATCHALL_VIRAL_TAXIDS or has_viral_hallmark)
        )
        higher_viral_ranks = {
            "realm",
            "kingdom",
            "phylum",
            "class",
            "subclass",
            "order",
            "suborder",
            "family",
            "subfamily",
            "genus",
            "subgenus",
        }
        if (
            mode == RunMode.WILDLIFE
            and final_kg == KingdomGroup.VIRUSES
            and final_rank in higher_viral_ranks
            and not is_housekeeping
            and not is_rrna
            and chosen.best_pident >= cfg.wildlife_divergent_nr_pident
            and chosen.support_fraction >= cfg.wildlife_divergent_support
            and (has_viral_hallmark or n_orfs >= 2 or strong_viral_nr)
        ):
            conf_tier = ConfidenceTier.MODERATE_CONFIDENCE
            if "NOVEL_LINEAGE_CANDIDATE" not in trace:
                trace.append("NOVEL_LINEAGE_CANDIDATE")
            if (has_viral_hallmark or strong_viral_nr) and "DIVERGENT_VIRAL_HALLMARK" not in trace:
                trace.append("DIVERGENT_VIRAL_HALLMARK")

        if (
            final_kg == KingdomGroup.VIRUSES
            and not is_housekeeping
            and not is_rrna
            and (has_viral_hallmark or strong_viral_nr)
            and conf_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            and "CLINICAL_SHORT_CONTIG_CAP" not in trace
            and (p_nt is None or p_nt.best_pident < 85.0)
            and "CONFLICT_CROSS_KINGDOM" not in trace
            and "DIVERGENT_VIRAL_HALLMARK" not in trace
        ):
            trace.append("DIVERGENT_VIRAL_HALLMARK")

        # 9. Wildlife Novelty Tag for non-viral or divergent wildlife calls
        if (
            mode == RunMode.WILDLIFE
            and final_taxid is not None
            and final_rank in {"genus", "family", "order"}
            and final_kg not in {KingdomGroup.HOST_METAZOA, KingdomGroup.UNCLASSIFIED}
            and not is_housekeeping
            and not is_rrna
            and "NOVEL_LINEAGE_CANDIDATE" not in trace
        ):
            trace.append("NOVEL_LINEAGE_CANDIDATE")

        quarantine_status = QuarantineStatus.CLEAN
        eve_risk_flags: list[str] = []

        # 10. Track 3 Math Patch 5: PRF-Exempt EVE Classifier (FM-B2, T4-03, T3-10)
        is_eve, eve_flags = _evaluate_eve_flags(
            cid=cid,
            contig_len=ev.contig_len,
            best_taxid=final_taxid,
            c_nt=ev.c_nt_clean,
            c_nr=ev.c_nr_clean,
            orf_coords=orf_coords,
            internal_stops=contig_internal_stops.get(cid, 0),
            n_distinct_orfs=n_orfs,
            mean_depth=ev.mean_depth,
            host_autosomal_median_depth=host_autosomal_median_depth,
            input_type=input_type,
            taxdump=taxdump,
            cfg=cfg,
        )
        if is_eve:
            quarantine_status = QuarantineStatus.EVE_ARTIFACT
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            eve_risk_flags = eve_flags

        # 11. Wildlife Host-Exon Bleed Guard (FM-B1, T4-02, T3-09)
        if (
            mode == RunMode.WILDLIFE
            and quarantine_status == QuarantineStatus.CLEAN
            and final_kg in {KingdomGroup.FUNGI, KingdomGroup.EUK_PARASITE, KingdomGroup.OTHER_EUK}
            and p_nr is not None
        ):
            nt_corroborated = (
                p_nt is not None
                and p_nt.best_pident >= cfg.wildlife_euk_nt_corroboration_pident
                and p_nt.best_qcov_nr >= cfg.wildlife_euk_nt_corroboration_qcov
            )
            if not nt_corroborated:
                bleed_floor = cfg.wildlife_host_bleed_rel_bitscore * p_nr.best_bitscore
                host_in_window = False
                for h in p_nr.all_valid_hits:
                    if h.S_nr < bleed_floor:
                        continue
                    for raw_tid in h.parsed_taxids:
                        res_tid, _ = resolve_taxid(raw_tid, taxdump)
                        if res_tid is None:
                            continue
                        if classify_kingdom_group(res_tid, taxdump) == KingdomGroup.HOST_METAZOA:
                            host_in_window = True
                            break
                        if eff_expected_host_class and lineage_has_name_or_taxid(
                            res_tid, taxdump, target_names_lower={eff_expected_host_class}
                        ):
                            host_in_window = True
                            break
                    if host_in_window:
                        break
                if host_in_window or ev.had_blocked_hit or ev.repeat_flagged:
                    quarantine_status = QuarantineStatus.HOST_EXON_BLEED
                    conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    warnings.extend(
                        ["suspected_unsequenced_host_exon", "diamond_only_eukaryote_uncorroborated"]
                    )
                elif evidence_basis == EvidenceBasis.CONTIG_NR_ONLY:
                    conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    warnings.append("diamond_only_eukaryote_uncorroborated")

        # 12. Clean Wildlife Novelty Step-Up (nt/multi < wildlife_nt_pident or nr < 85.0%)
        needs_novelty_step_up = False
        if (
            mode == RunMode.WILDLIFE
            and quarantine_status == QuarantineStatus.CLEAN
            and final_taxid is not None
            and final_rank in {"species", "subspecies", "strain", "serotype"}
            and not is_housekeeping
            and not is_rrna
            and final_kg not in {KingdomGroup.HOST_METAZOA, KingdomGroup.UNCLASSIFIED}
        ):
            if evidence_basis in {
                EvidenceBasis.CONTIG_NT_ONLY,
                EvidenceBasis.CONTIG_MULTI_MODALITY,
            }:
                nt_pid = p_nt.best_pident if p_nt is not None else chosen.best_pident
                if nt_pid < cfg.wildlife_nt_pident or (
                    p_nr is not None and p_nr.best_pident < 85.0
                ):
                    needs_novelty_step_up = True
            elif evidence_basis == EvidenceBasis.CONTIG_NR_ONLY:
                nr_pid = p_nr.best_pident if p_nr is not None else chosen.best_pident
                if nr_pid < 85.0:
                    needs_novelty_step_up = True

        if needs_novelty_step_up and final_taxid is not None:
            path = ancestor_path(final_taxid, taxdump)
            for anc in reversed(path[:-1]):
                if rank_of(anc, taxdump) in {"genus", "family"}:
                    final_taxid = anc
                    final_name = name_of(anc, taxdump)
                    final_rank = rank_of(anc, taxdump)
                    final_kg = classify_kingdom_group(anc, taxdump)
                    conf_tier = ConfidenceTier.MODERATE_CONFIDENCE
                    if "NOVEL_LINEAGE_CANDIDATE" not in trace:
                        trace.append("NOVEL_LINEAGE_CANDIDATE")
                    break

        # 13. Draft-Scaffold Cap (< 1000 bp GCA_*-only)
        if (
            quarantine_status == QuarantineStatus.CLEAN
            and final_kg in {KingdomGroup.BACTERIA, KingdomGroup.FUNGI, KingdomGroup.EUK_PARASITE}
            and ev.contig_len < cfg.draft_contig_max_bp
            and chosen.draft_gca_only
        ):
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            warnings.append("unverified_draft_contig_only")

        # 14. Clinical contig_nt_only Parasite Corroboration Gate & contig_nr_only Quality/Competitor Gate
        suppress_tier1_for_contig = False
        if (
            mode == RunMode.CLINICAL
            and quarantine_status == QuarantineStatus.CLEAN
            and final_kg == KingdomGroup.EUK_PARASITE
            and evidence_basis == EvidenceBasis.CONTIG_NT_ONLY
            and ev.contig_len < 2000
            and n_orfs == 0
            and not ev.resolved_cdd
            and (
                final_taxid is None
                or canonical_species_taxid(final_taxid, taxdump) not in corroborated_euk_parasites
            )
        ):
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            warnings.append("uncorroborated_nt_only_parasite_locus")
            trace.append("UNCORROBORATED_NT_ONLY_PARASITE_CAP")
            suppress_tier1_for_contig = True

        if (
            mode == RunMode.CLINICAL
            and quarantine_status == QuarantineStatus.CLEAN
            and evidence_basis == EvidenceBasis.CONTIG_NR_ONLY
            and p_nr is not None
            and final_kg != KingdomGroup.VIRUSES
            and _eval_clinical_nr_only_capped(ev, final_taxid, final_kg)
        ):
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            warnings.append("nr_only_low_quality_or_competitor")
            trace.append("CLINICAL_NR_ONLY_QUALITY_CAP")
            suppress_tier1_for_contig = True

        nt_sum = (
            {
                "best_bitscore": round(p_nt.best_bitscore, 2),
                "qcov_nr": round(p_nt.best_qcov_nr, 4),
                "median_pident": round(p_nt.median_pident, 2),
                "hit_count": p_nt.hit_count,
            }
            if p_nt is not None
            else None
        )
        nr_sum = (
            {
                "best_bitscore": round(p_nr.best_bitscore, 2),
                "qcov_nr": round(p_nr.best_qcov_nr, 4),
                "median_pident": round(p_nr.median_pident, 2),
                "bits_per_kbp_nt": p_nr.bits_per_kbp_nt,
                "hit_count": p_nr.hit_count,
            }
            if p_nr is not None
            else None
        )

        # Preserve unresolved DELETED:<tid> tag in trace for TaxonSummaryCall key generation
        if final_taxid is None and chosen.top_deleted_taxid is not None:
            del_tag = f"DELETED:{chosen.top_deleted_taxid}"
            if del_tag not in trace:
                trace.append(del_tag)

        matched_wl = _watchlist_match(final_taxid)
        contig_is_tier1 = (
            matched_wl is not None
            and quarantine_status == QuarantineStatus.CLEAN
            and not suppress_tier1_for_contig
            and not is_phage_contig
        )
        if contig_is_tier1:
            wl_tag = f"TIER1_ALERT:{matched_wl}"
            if wl_tag not in trace:
                trace.append(wl_tag)

        if quarantine_status == QuarantineStatus.CLEAN and not is_phage_contig and not suppress_tier1_for_contig:
            if mode == RunMode.CLINICAL:
                contig_is_curated = (
                    contig_is_tier1
                    or (final_kg == KingdomGroup.VIRUSES and is_clinical_curated_virus(final_taxid, taxdump))
                    or (final_kg == KingdomGroup.EUK_PARASITE and is_clinical_human_parasite(final_taxid, taxdump))
                )
            else:
                contig_is_curated = contig_is_tier1
        else:
            contig_is_curated = False

        return ContigDecisionRecord(
            sample_id=sample_id,
            contig_id=cid,
            contig_len_bp=ev.contig_len,
            mapped_reads=ev.mapped_reads,
            rpm_total_reads=ev.rpm_total,
            tpm_nonhost=ev.tpm_nonhost,
            mean_depth=ev.mean_depth,
            host_autosomal_median_depth=host_autosomal_median_depth,
            coverage_breadth_pct=ev.cov_breadth,
            read_dispersion_kmer_bins=ev.disp_bins,
            is_chimeric_suspect=False,
            is_rrna_or_its_locus=is_rrna,
            is_conserved_housekeeping=is_housekeeping,
            is_univec_vector_artifact=False,
            is_db_contaminant_or_host_repeat=(ev.had_blocked_hit or ev.repeat_flagged),
            is_spikein_artifact=False,
            amr_suppressed_vector=False,
            eve_risk_flags=_dedup_list(eve_risk_flags),
            cdd_domains=ev.cdd_ids,
            amr_genes=ev.contig_amr,
            final_taxid=final_taxid,
            final_name=final_name,
            final_rank=final_rank,
            final_kingdom_group=final_kg,
            ictv_binomial=taxdump.ictv_binomials.get(final_taxid) if final_taxid else None,
            subgenus=subgenus_of(final_taxid, taxdump) if final_taxid else None,
            top_reference_accession=chosen.top_accession,
            top_reference_title=chosen.top_title,
            taxid_resolution_status=chosen.resolution_status,
            confidence_tier=conf_tier,
            quarantine_status=quarantine_status,
            evidence_basis=evidence_basis,
            support_fraction=round(chosen.support_fraction, 4),
            nt_support_summary=nt_sum,
            nr_support_summary=nr_sum,
            competing_taxa=chosen.competing_taxa,
            decision_trace=_dedup_list(trace),
            warnings=_dedup_list(warnings),
            mode=mode,
            specimen_class=specimen_class,
            is_curated_pathogen=contig_is_curated,
            is_tier1_alert=contig_is_tier1,
        )

    euk_parasite_contig_counts: dict[int, int] = defaultdict(int)
    corroborated_euk_parasite_species: set[int] = set()
    for ev in pending_evals:
        ev_tid = ev.chosen.best_taxid
        if (
            ev_tid is None
            or ev.chosen.kingdom_group != KingdomGroup.EUK_PARASITE
            or ev.repeat_flagged
            or "CONFLICT_CROSS_KINGDOM" in ev.trace
            or _eval_is_rrna(ev)
        ):
            continue
        if (
            mode == RunMode.CLINICAL
            and ev.evidence_basis == EvidenceBasis.CONTIG_NR_ONLY
            and ev.p_nr is not None
            and _eval_clinical_nr_only_capped(ev, ev_tid, ev.chosen.kingdom_group)
        ):
            continue
        sp = canonical_species_taxid(ev_tid, taxdump)
        euk_parasite_contig_counts[sp] += 1
        if (
            ev.evidence_basis in {EvidenceBasis.CONTIG_MULTI_MODALITY, EvidenceBasis.CONTIG_NR_ONLY}
            or ev.contig_len >= 2000
        ):
            corroborated_euk_parasite_species.add(sp)
    for sp, cnt in euk_parasite_contig_counts.items():
        if cnt >= 2:
            corroborated_euk_parasite_species.add(sp)

    for ev in pending_evals:
        if not ev.only_housekeeping_domains:
            contig_records.append(
                _finalize_pending_eval(ev, set(), corroborated_euk_parasite_species)
            )

    # Corroboration check: if sample has >= 1 non-rRNA, non-housekeeping contig confirming same species
    corroborated_species: set[int] = {
        canonical_species_taxid(rec.final_taxid, taxdump)
        for rec in contig_records
        if rec.final_taxid is not None
        and rec.quarantine_status == QuarantineStatus.CLEAN
        and not rec.is_rrna_or_its_locus
        and not rec.is_conserved_housekeeping
        and rec.split_parent_contig_id is None
        and rec.final_rank in {"species", "subspecies", "strain", "serotype"}
    }

    for ev in pending_evals:
        if ev.only_housekeeping_domains:
            contig_records.append(
                _finalize_pending_eval(ev, corroborated_species, corroborated_euk_parasite_species)
            )

    contig_records.sort(
        key=lambda rec: (
            contig_order.get(rec.split_parent_contig_id or rec.contig_id, 0),
            0 if rec.split_parent_contig_id is None else 1,
            rec.contig_id,
        )
    )

    def _has_catchall_multilineage_divergence(
        rep_rec: ContigDecisionRecord,
        recs: Sequence[ContigDecisionRecord],
    ) -> bool:
        if rep_rec.final_taxid is None or len(recs) < 2:
            return False
        is_catchall = rep_rec.final_name.endswith((" sp.", " sp")) or rep_rec.final_rank not in {
            "species",
            "subspecies",
            "strain",
            "serotype",
        }
        if not is_catchall:
            return False

        nt_entries: list[ModalityPlacement] = []
        nr_entries: list[ModalityPlacement] = []
        for r in recs:
            p_nt_r, p_nr_r = contig_placements.get(r.contig_id, (None, None))
            if p_nt_r is not None and p_nt_r.top_accession:
                nt_entries.append(p_nt_r)
            if p_nr_r is not None and p_nr_r.top_accession:
                nr_entries.append(p_nr_r)

        if len({p.top_accession for p in nt_entries}) >= 2:
            for i in range(len(nt_entries)):
                p1 = nt_entries[i]
                h1_accs = {h.sseqid for h in p1.h_near_hits}
                for j in range(i + 1, len(nt_entries)):
                    p2 = nt_entries[j]
                    if p1.top_accession == p2.top_accession:
                        continue
                    h2_accs = {h.sseqid for h in p2.h_near_hits}
                    if (p2.top_accession not in h1_accs and p1.top_accession not in h2_accs) or abs(
                        p1.best_pident - p2.best_pident
                    ) >= 5.0:
                        return True

        if len({p.top_accession for p in nr_entries}) >= 2:
            pidents = [p.best_pident for p in nr_entries]
            if (max(pidents) - min(pidents)) >= 10.0:
                return True
            org_tags: set[str] = set()
            for p in nr_entries:
                if p.top_title:
                    m = re.search(r"\[([^\]]+)\]\s*$", p.top_title.strip())
                    if m:
                        org_tags.add(m.group(1).strip().lower())
            if len(org_tags) >= 2:
                return True

        return False

    # Aggregate ContigDecisionRecords -> TaxonSummaryCall
    grouped_contigs: dict[
        tuple[int | None, str | None, QuarantineStatus], list[ContigDecisionRecord]
    ] = defaultdict(list)
    for rec in contig_records:
        unresolved_key: str | None = None
        if rec.final_taxid is None:
            del_trace = next((t for t in rec.decision_trace if t.startswith("DELETED:")), None)
            unresolved_key = (
                del_trace or f"{rec.taxid_resolution_status.value.upper()}:{rec.final_name}"
            )
        grouped_contigs[(rec.final_taxid, unresolved_key, rec.quarantine_status)].append(rec)

    taxon_calls_map: dict[tuple[int | None, str | None, QuarantineStatus], TaxonSummaryCall] = {}
    taxon_best_pidents: dict[tuple[int | None, str | None, QuarantineStatus], tuple[float, float]] = {}
    for (tid, unres_key, q_status), recs in sorted(
        grouped_contigs.items(),
        key=lambda item: (item[0][0] or 0, item[0][1] or "", item[0][2].value),
    ):
        rep = recs[0]
        best_ref_rec = max(
            recs,
            key=lambda r: (
                1 if r.top_reference_accession else 0,
                float(
                    (r.nt_support_summary or {}).get("best_bitscore")
                    or (r.nr_support_summary or {}).get("best_bitscore")
                    or 0.0
                ),
                r.contig_len_bp,
                r.mapped_reads,
            ),
        )
        best_conf = max(
            (r.confidence_tier for r in recs),
            key=lambda ct: _TIER_RANK[ct],
        )
        primary_rec = max(
            (r for r in recs if r.confidence_tier == best_conf),
            key=lambda r: (
                1 if r.top_reference_accession else 0,
                float(
                    (r.nt_support_summary or {}).get("best_bitscore")
                    or (r.nr_support_summary or {}).get("best_bitscore")
                    or 0.0
                ),
                r.contig_len_bp,
                r.mapped_reads,
            ),
        )
        # Collect AMR genes strictly excluding amr_suppressed_vector contigs
        amr_all: list[str] = []
        for rec_item in recs:
            if rec_item.amr_suppressed_vector:
                continue
            for gene in rec_item.amr_genes:
                if gene not in amr_all:
                    amr_all.append(gene)

        taxon_resolved_cdd = [dom for r in recs for dom in contig_resolved_cdd.get(r.contig_id, ())]
        cdd_summary = summarize_taxon_cdd_domains(
            taxon_resolved_cdd,
            is_viral=(rep.final_kingdom_group == KingdomGroup.VIRUSES),
            viral_k=15,
            other_k=5,
        )
        all_warnings = _dedup_list([w for r in recs for w in r.warnings])
        all_trace = _dedup_list([t for r in recs for t in r.decision_trace])
        max_contig_len_bp = max((r.contig_len_bp for r in recs), default=0)
        if max_contig_len_bp >= cfg.short_contig_clinical_bp:
            all_trace = [t for t in all_trace if t != "CLINICAL_SHORT_CONTIG_CAP"]
        if (
            rep.final_kingdom_group == KingdomGroup.VIRUSES
            and best_conf == ConfidenceTier.MODERATE_CONFIDENCE
            and "DIVERGENT_VIRAL_HALLMARK" not in primary_rec.decision_trace
            and "NOVEL_LINEAGE_CANDIDATE" not in primary_rec.decision_trace
        ):
            all_trace = [
                t
                for t in all_trace
                if t not in {"DIVERGENT_VIRAL_HALLMARK", "NOVEL_LINEAGE_CANDIDATE"}
            ]
        all_eve = _dedup_list([e for r in recs for e in r.eve_risk_flags])
        distinct_orfs_for_taxon: set[tuple[str, str]] = set()
        for rec_item in recs:
            orfs_for_rec = contig_orf_ids.get(rec_item.contig_id, set())
            if orfs_for_rec:
                parent_or_self = rec_item.split_parent_contig_id or rec_item.contig_id
                for oid in orfs_for_rec:
                    distinct_orfs_for_taxon.add((parent_or_self, oid))
            elif rec_item.nr_support_summary is not None:
                distinct_orfs_for_taxon.add((rec_item.contig_id, f"__nr_{rec_item.contig_id}"))
        n_distinct_orfs = len(distinct_orfs_for_taxon)

        bases = {r.evidence_basis for r in recs}
        if EvidenceBasis.CONTIG_MULTI_MODALITY in bases or (
            EvidenceBasis.CONTIG_NT_ONLY in bases and EvidenceBasis.CONTIG_NR_ONLY in bases
        ):
            basis = EvidenceBasis.CONTIG_MULTI_MODALITY
        else:
            basis = rep.evidence_basis

        tpm_vals = [r.tpm_nonhost for r in recs if r.tpm_nonhost is not None]
        tpm_sum = round(sum(tpm_vals), 4) if tpm_vals else None
        max_breadth = max((r.coverage_breadth_pct for r in recs), default=0.0)
        novelty = "NOVEL_LINEAGE_CANDIDATE" if "NOVEL_LINEAGE_CANDIDATE" in all_trace else None

        if _has_catchall_multilineage_divergence(rep, recs):
            if "multi_lineage_divergence_under_catchall_taxid" not in all_warnings:
                all_warnings.append("multi_lineage_divergence_under_catchall_taxid")
            if "MULTI_LINEAGE_DIVERGENCE_CATCHALL" not in all_trace:
                all_trace.append("MULTI_LINEAGE_DIVERGENCE_CATCHALL")

        is_phage_taxon = (
            mode == RunMode.CLINICAL
            and rep.final_kingdom_group == KingdomGroup.VIRUSES
            and is_clinical_bacteriophage(
                tid,
                taxdump,
                name_or_title=best_ref_rec.top_reference_title or rep.final_name,
            )
        )
        matched_wl_taxon = _watchlist_match(tid)
        taxon_is_tier1 = (
            matched_wl_taxon is not None
            and q_status == QuarantineStatus.CLEAN
            and any(r.is_tier1_alert for r in recs)
            and not is_phage_taxon
        )
        if taxon_is_tier1 and f"TIER1_ALERT:{matched_wl_taxon}" not in all_trace:
            all_trace.append(f"TIER1_ALERT:{matched_wl_taxon}")
        elif not taxon_is_tier1:
            all_trace = [t for t in all_trace if not t.startswith("TIER1_ALERT:")]

        if q_status == QuarantineStatus.CLEAN and not is_phage_taxon:
            if mode == RunMode.CLINICAL:
                taxon_is_curated = (
                    taxon_is_tier1
                    or any(r.is_curated_pathogen for r in recs)
                    or (
                        rep.final_kingdom_group == KingdomGroup.VIRUSES
                        and is_clinical_curated_virus(tid, taxdump)
                    )
                    or (
                        rep.final_kingdom_group == KingdomGroup.EUK_PARASITE
                        and is_clinical_human_parasite(tid, taxdump)
                    )
                )
            else:
                taxon_is_curated = taxon_is_tier1
        else:
            taxon_is_curated = False

        taxon_clin_flag: str | None = None
        if is_phage_taxon and q_status == QuarantineStatus.CLEAN and not taxon_is_tier1:
            taxon_clin_flag = "BACTERIOPHAGE"
            if "clinical_bacteriophage_suppressed" not in all_warnings:
                all_warnings.append("clinical_bacteriophage_suppressed")
        elif (
            mode == RunMode.CLINICAL
            and rep.final_kingdom_group == KingdomGroup.EUK_PARASITE
            and not is_clinical_human_parasite(tid, taxdump)
        ):
            taxon_clin_flag = "NON_HUMAN_EUK_PARASITE"

        max_nt_pid = max(
            (float((r.nt_support_summary or {}).get("median_pident") or 0.0) for r in recs),
            default=0.0,
        )
        max_nr_pid = max(
            (float((r.nr_support_summary or {}).get("median_pident") or 0.0) for r in recs),
            default=0.0,
        )
        taxon_best_pidents[(tid, unres_key, q_status)] = (max_nt_pid, max_nr_pid)

        taxon_calls_map[(tid, unres_key, q_status)] = TaxonSummaryCall(
            sample_id=sample_id,
            taxid=tid,
            unresolved_taxid_key=unres_key,
            taxid_resolution_status=rep.taxid_resolution_status,
            scientific_name=rep.final_name,
            rank=rep.final_rank,
            kingdom_group=rep.final_kingdom_group,
            ictv_binomial=rep.ictv_binomial,
            subgenus=subgenus_of(tid, taxdump) if tid is not None else rep.subgenus,
            confidence_tier=best_conf,
            quarantine_status=q_status,
            evidence_basis=basis,
            assembly_status="assembled",
            n_contigs=len(recs),
            total_assembled_bp=sum(r.contig_len_bp for r in recs),
            max_contig_len_bp=max_contig_len_bp,
            total_reads_attributed=sum(r.mapped_reads for r in recs),
            rpm_total_reads=round(sum(r.rpm_total_reads for r in recs), 4),
            tpm_nonhost_sum=tpm_sum,
            max_contig_coverage_breadth_pct=(round(max_breadth, 2) if max_breadth > 0.0 else None),
            n_distinct_orfs=n_distinct_orfs,
            total_unique_domains=cdd_summary.total_unique_domains,
            hallmark_domains=cdd_summary.hallmark_domains,
            top_reference_accession=best_ref_rec.top_reference_accession,
            top_reference_title=best_ref_rec.top_reference_title,
            amr_genes=amr_all,
            clinical_context_flag=taxon_clin_flag,
            wildlife_novelty_flag=novelty,
            is_univec_vector_artifact=any(r.is_univec_vector_artifact for r in recs),
            is_spikein_artifact=any(r.is_spikein_artifact for r in recs),
            is_split_daughter=all(r.split_parent_contig_id is not None for r in recs),
            is_tier1_alert=taxon_is_tier1,
            is_curated_pathogen=taxon_is_curated,
            mode=mode,
            specimen_class=specimen_class,
            eve_risk_flags=all_eve,
            competing_taxa=rep.competing_taxa,
            decision_trace=all_trace,
            warnings=all_warnings,
        )

    # 13. Sterile Unassembled Read Rescue & Mate-Exclusive Attribution (FM-D2, FM-T2-4, T2-F5-05, T4-08)
    if unasm_df is not None and unasm_df.height > 0:
        for row in unasm_df.iter_rows(named=True):
            raw_tid = int(row["taxid"])
            res_tid, res_status = resolve_taxid(raw_tid, taxdump)
            read_pairs = int(row["read_pairs"])
            distinct_kmers = int(row["distinct_kmer_positions"])
            kmer_bins = int(row["read_dispersion_kmer_bins"])
            verified = bool(row["verified_by_alignment"])
            raw_sampled = row.get("reads_sampled_for_verify")
            n_sampled_u = int(raw_sampled) if raw_sampled is not None else 0
            raw_confirmed = row.get("reads_taxon_confirmed")
            n_confirmed_u = int(raw_confirmed) if raw_confirmed is not None else None
            raw_vfrac = row.get("verified_fraction")
            vfrac_u = float(raw_vfrac) if raw_vfrac is not None else None
            raw_best_pid = row.get("best_pident")
            best_pident_u = float(raw_best_pid) if raw_best_pid is not None else None
            raw_rpm_val = float(row["rpm_total_reads"])
            if (
                read_pairs < 0
                or distinct_kmers < 0
                or kmer_bins < 0
                or not math.isfinite(raw_rpm_val)
                or raw_rpm_val < 0.0
            ):
                raise SchemaValidationError(
                    f"Negative or non-finite unassembled evidence counts for taxid={raw_tid}"
                )
            rpm_val = (
                (read_pairs / float(raw_read_pairs)) * 1_000_000.0
                if raw_read_pairs > 0
                else raw_rpm_val
            )
            matched_wl_u = _watchlist_match(res_tid)
            sci_name = (
                name_of(res_tid, taxdump) if res_tid is not None else str(row["scientific_name"])
            )
            unres_key_u: str | None = (
                None if res_tid is not None else f"{res_status.value.upper()}:{raw_tid}"
            )
            u_kg = (
                classify_kingdom_group(res_tid, taxdump)
                if res_tid is not None
                else KingdomGroup.UNCLASSIFIED
            )
            u_is_phage = (
                mode == RunMode.CLINICAL
                and u_kg == KingdomGroup.VIRUSES
                and is_clinical_bacteriophage(res_tid, taxdump, name_or_title=sci_name)
            )
            dispersed = (
                (distinct_kmers / max(1, read_pairs)) >= cfg.unassembled_dispersion_ratio_min
                and kmer_bins >= cfg.unassembled_dispersion_bins_min
            )
            if specimen_class == SpecimenClass.STERILE:
                tier1_alert = (matched_wl_u is not None) and verified and dispersed and (not u_is_phage)
            else:
                tier1_alert = (
                    (matched_wl_u is not None)
                    and verified
                    and dispersed
                    and (not u_is_phage)
                    and (n_confirmed_u is None or n_confirmed_u >= cfg.unassembled_tier1_min_confirmed)
                    and (vfrac_u is None or vfrac_u >= cfg.unassembled_tier1_min_verified_fraction)
                    and kmer_bins >= cfg.unassembled_tier1_min_bins
                )
            if verified and dispersed and not u_is_phage:
                if mode == RunMode.CLINICAL:
                    u_is_curated = (
                        tier1_alert
                        or (u_kg == KingdomGroup.VIRUSES and is_clinical_curated_virus(res_tid, taxdump))
                        or (
                            u_kg == KingdomGroup.EUK_PARASITE
                            and is_clinical_human_parasite(res_tid, taxdump)
                        )
                    )
                else:
                    u_is_curated = tier1_alert
            else:
                u_is_curated = False
            ver_reads = read_pairs if verified else 0
            attr_reads = read_pairs if verified else 0
            attr_rpm = round(rpm_val, 4) if verified else 0.0

            # Check if an assembled CLEAN call already exists for this taxon (mate-exclusive add).
            # Never add unverified Kraken2 reads/RPM onto an assembled CLEAN call or flip it to mixed.
            existing_clean_key = (res_tid, unres_key_u, QuarantineStatus.CLEAN)
            if existing_clean_key in taxon_calls_map and taxon_calls_map[
                existing_clean_key
            ].assembly_status in {"assembled", "mixed"}:
                if not verified:
                    continue
                existing = taxon_calls_map[existing_clean_key]
                existing.unassembled_verified_reads += ver_reads
                existing.total_reads_attributed += attr_reads
                existing.rpm_total_reads = round(existing.rpm_total_reads + attr_rpm, 4)
                existing.assembly_status = "mixed"
                existing.distinct_kmer_positions = max(
                    existing.distinct_kmer_positions or 0, distinct_kmers
                )
                existing.is_tier1_alert = existing.is_tier1_alert or tier1_alert
                existing.is_curated_pathogen = existing.is_curated_pathogen or u_is_curated
                if (
                    tier1_alert
                    and matched_wl_u is not None
                    and f"TIER1_ALERT:{matched_wl_u}" not in existing.decision_trace
                ):
                    existing.decision_trace.append(f"TIER1_ALERT:{matched_wl_u}")
                if dispersed and "dispersed_genomic_reads" not in existing.warnings:
                    existing.warnings.append("dispersed_genomic_reads")
                max_nt_pid, max_nr_pid = taxon_best_pidents.get(existing_clean_key, (0.0, 0.0))
                if (
                    mode == RunMode.CLINICAL
                    and existing.kingdom_group == KingdomGroup.VIRUSES
                    and existing.confidence_tier == ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    and existing.evidence_basis == EvidenceBasis.CONTIG_MULTI_MODALITY
                    and existing.max_contig_len_bp >= cfg.clinical_short_viral_rescue_min_bp
                    and existing.unassembled_verified_reads
                    >= cfg.clinical_short_viral_rescue_min_verified_reads
                    and dispersed
                    and (existing.is_curated_pathogen or existing.is_tier1_alert)
                    and max_nt_pid >= cfg.clinical_nt_pident
                    and max_nr_pid >= cfg.clinical_nr_pident
                ):
                    existing.confidence_tier = ConfidenceTier.MODERATE_CONFIDENCE
                    existing.decision_trace = [
                        t for t in existing.decision_trace if t != "CLINICAL_SHORT_CONTIG_CAP"
                    ]
                    if "CLINICAL_SHORT_VIRAL_MULTI_MODALITY_RESCUE" not in existing.decision_trace:
                        existing.decision_trace.append("CLINICAL_SHORT_VIRAL_MULTI_MODALITY_RESCUE")
                continue

            ev_basis = (
                EvidenceBasis.READ_ONLY_VERIFIED if verified else EvidenceBasis.READ_ONLY_KMER
            )
            u_warnings: list[str] = []
            u_trace: list[str] = []
            clin_flag: str | None = None

            if not verified:
                # Quarantine unverified / BLASTn-disproved Kraken2 ghost taxa out of CLEAN calls
                # with 0 attributed reads and 0.0 RPM so they never pollute clean detections.
                unver_warn = (
                    "UNVERIFIED_KMER_DISPROVED"
                    if n_sampled_u > 0
                    else "UNVERIFIED_KMER_NOT_SAMPLED"
                )
                if not dispersed:
                    u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    u_quarantine = QuarantineStatus.CLONAL_STACK_ARTIFACT
                    u_warnings.extend(["CLONAL_UNASSEMBLED_STACK", unver_warn])
                    u_trace.extend(["CLONAL_STACK_REJECTED", "UNVERIFIED_KMER_QUARANTINED"])
                else:
                    u_conf = ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND
                    u_quarantine = QuarantineStatus.DB_CONTAMINANT_OR_REPEAT
                    u_warnings.append(unver_warn)
                    u_trace.append("UNVERIFIED_KMER_QUARANTINED")
            elif not dispersed:
                u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                u_quarantine = QuarantineStatus.CLONAL_STACK_ARTIFACT
                u_warnings.append("CLONAL_UNASSEMBLED_STACK")
                u_trace.append("CLONAL_STACK_REJECTED")
            elif mode == RunMode.CLINICAL and specimen_class == SpecimenClass.STERILE:
                u_quarantine = QuarantineStatus.CLEAN
                u_warnings.append("dispersed_genomic_reads")
                if read_pairs >= cfg.unassembled_probable_min_pairs:
                    u_conf = ConfidenceTier.MODERATE_CONFIDENCE
                    clin_flag = "PATHOGEN_PRIORITY"
                    u_trace.append("STERILE_UNASSEMBLED_PROBABLE_RESCUE")
                elif read_pairs >= cfg.unassembled_trace_min_pairs:
                    u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    if tier1_alert and matched_wl_u is not None:
                        u_warnings.append("HIGH_CONSEQUENCE_TRACE_ALERT")
                        u_trace.append(f"TIER1_ALERT:{matched_wl_u}")
                    u_trace.append("STERILE_UNASSEMBLED_TRACE_ALERT")
                else:
                    u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            else:
                u_quarantine = QuarantineStatus.CLEAN
                u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                if dispersed:
                    u_warnings.append("dispersed_genomic_reads")
                if (
                    mode == RunMode.CLINICAL
                    and specimen_class == SpecimenClass.NON_STERILE
                    and verified
                    and dispersed
                    and u_kg == KingdomGroup.VIRUSES
                    and not u_is_phage
                    and u_is_curated
                    and read_pairs >= cfg.clinical_viral_read_rescue_min_pairs
                    and (n_confirmed_u is None or n_confirmed_u >= cfg.clinical_viral_read_rescue_min_pairs)
                    and kmer_bins >= cfg.clinical_viral_read_rescue_min_bins
                    and (
                        vfrac_u is None
                        or vfrac_u >= cfg.clinical_viral_read_rescue_min_verified_fraction
                    )
                    and best_pident_u is not None
                    and best_pident_u >= cfg.clinical_viral_read_rescue_min_pident
                ):
                    u_conf = ConfidenceTier.MODERATE_CONFIDENCE
                    clin_flag = "PATHOGEN_PRIORITY"
                    u_trace.append("CLINICAL_CURATED_VIRAL_UNASSEMBLED_RESCUE")
                if (
                    dispersed
                    and tier1_alert
                    and matched_wl_u is not None
                    and read_pairs >= cfg.unassembled_trace_min_pairs
                ):
                    u_warnings.append("HIGH_CONSEQUENCE_TRACE_ALERT")
                    u_trace.append(f"TIER1_ALERT:{matched_wl_u}")

            if u_is_phage and u_quarantine == QuarantineStatus.CLEAN and not tier1_alert:
                clin_flag = "BACTERIOPHAGE"
                if "clinical_bacteriophage_suppressed" not in u_warnings:
                    u_warnings.append("clinical_bacteriophage_suppressed")
            elif (
                mode == RunMode.CLINICAL
                and u_kg == KingdomGroup.EUK_PARASITE
                and not is_clinical_human_parasite(res_tid, taxdump)
                and clin_flag is None
            ):
                clin_flag = "NON_HUMAN_EUK_PARASITE"

            target_key = (res_tid, unres_key_u, u_quarantine)
            if target_key in taxon_calls_map:
                existing = taxon_calls_map[target_key]
                existing.unassembled_verified_reads += ver_reads
                existing.total_reads_attributed += attr_reads
                existing.rpm_total_reads = round(existing.rpm_total_reads + attr_rpm, 4)
                existing.distinct_kmer_positions = max(
                    existing.distinct_kmer_positions or 0, distinct_kmers
                )
                existing.is_tier1_alert = existing.is_tier1_alert or tier1_alert
                existing.is_curated_pathogen = existing.is_curated_pathogen or u_is_curated
                if ev_basis == EvidenceBasis.READ_ONLY_VERIFIED:
                    existing.evidence_basis = EvidenceBasis.READ_ONLY_VERIFIED
                if (
                    u_quarantine == QuarantineStatus.CLEAN
                    and mode == RunMode.CLINICAL
                    and specimen_class == SpecimenClass.STERILE
                    and existing.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
                    and existing.unassembled_verified_reads >= cfg.unassembled_probable_min_pairs
                ):
                    u_conf = ConfidenceTier.MODERATE_CONFIDENCE
                    clin_flag = "PATHOGEN_PRIORITY"
                    if "STERILE_UNASSEMBLED_PROBABLE_RESCUE" not in u_trace:
                        u_trace.append("STERILE_UNASSEMBLED_PROBABLE_RESCUE")
                if _TIER_RANK[u_conf] > _TIER_RANK[existing.confidence_tier]:
                    existing.confidence_tier = u_conf
                if clin_flag is not None and existing.clinical_context_flag is None:
                    existing.clinical_context_flag = clin_flag
                for w in u_warnings:
                    if w not in existing.warnings:
                        existing.warnings.append(w)
                for t in u_trace:
                    if t not in existing.decision_trace:
                        existing.decision_trace.append(t)
                continue

            taxon_calls_map[target_key] = TaxonSummaryCall(
                sample_id=sample_id,
                taxid=res_tid,
                unresolved_taxid_key=unres_key_u,
                taxid_resolution_status=res_status,
                scientific_name=sci_name,
                rank=rank_of(res_tid, taxdump) if res_tid is not None else "none",
                kingdom_group=u_kg,
                ictv_binomial=taxdump.ictv_binomials.get(res_tid) if res_tid is not None else None,
                subgenus=subgenus_of(res_tid, taxdump) if res_tid is not None else None,
                confidence_tier=u_conf,
                quarantine_status=u_quarantine,
                evidence_basis=ev_basis,
                assembly_status="unassembled_read_rescue",
                unassembled_verified_reads=ver_reads,
                distinct_kmer_positions=distinct_kmers,
                total_reads_attributed=attr_reads,
                rpm_total_reads=attr_rpm,
                clinical_context_flag=clin_flag,
                is_tier1_alert=tier1_alert,
                is_curated_pathogen=u_is_curated,
                mode=mode,
                specimen_class=specimen_class,
                decision_trace=u_trace,
                warnings=u_warnings,
            )

    taxon_calls = sorted(
        taxon_calls_map.values(),
        key=lambda c: (
            c.kingdom_group.value,
            c.taxid or 0,
            c.unresolved_taxid_key or "",
            c.scientific_name,
            c.quarantine_status.value,
        ),
    )

    if out_dir is not None:
        _write_contig_outputs(out_dir, contig_records)
        _write_taxon_outputs(
            out_dir,
            sample_id=sample_id,
            status="COMPLETED",
            n_contigs=len(contig_records),
            calls=taxon_calls,
        )
        _write_evidence_parquets(
            out_dir,
            blast_df=raw_blast_df,
            blastp_df=raw_blastp_df,
            blastx_df=raw_blastx_df,
            cdd_df=raw_cdd_df,
        )
        _write_viral_and_pathogen_contigs_fasta(
            out_dir,
            contigs_by_id=contigs_by_id,
            records=contig_records,
        )

    return (contig_records, taxon_calls, "COMPLETED")


__all__ = ["CONSERVED_HOUSEKEEPING_DOMAINS", "place_modality_hits", "run_consensus"]
