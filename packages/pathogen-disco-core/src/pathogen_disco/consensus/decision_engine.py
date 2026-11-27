"""Mode-adaptive consensus decision engine (M3)."""

from __future__ import annotations

import csv
import json
import math
import re
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import polars as pl

from pathogen_disco.consensus.lca import (
    MergedHit,
    ModalityPlacement,
    check_pre_quarantine,
    infer_parent_contig,
    merge_multi_hsp_hits,
    place_modality_hits,
)
from pathogen_disco.consensus.taxdump import (
    TaxDumpIndex,
    ancestor_path,
    canonical_species_taxid,
    classify_kingdom_group,
    is_descendant_or_equal,
    lineage_has_name_or_taxid,
    load_taxdump,
    name_of,
    rank_of,
    resolve_taxid,
    strict_lca,
)
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode, SpecimenClass
from pathogen_disco.schemas.evidence import (
    SchemaValidationError,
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
from pathogen_disco.schemas.reports import (
    EMPTY_RUN_STATUS,
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    TaxonSummaryCall,
)

CONSERVED_HOUSEKEEPING_DOMAINS: frozenset[str] = frozenset(
    {
        "COG0050",
        "COG0085",
        "COG0459",
        "PFAM00012",
        "PFAM00022",
        "PFAM00091",
        "PFAM02800",
        "PFAM00240",
        "PF00012",
        "PF00022",
        "PF00091",
        "PF02800",
        "PF00240",
    }
)

HOUSEKEEPING_TITLE_RE = re.compile(
    r"\b(?:hsp70|heat\s+shock\s+70|ef-?tu|elongation\s+factor\s+tu|rpob|groel|chaperonin|"
    r"actin|tubulin|gapdh|ubiquitin|histone)\b",
    re.IGNORECASE,
)

VIRAL_HALLMARK_CDD_RE = re.compile(
    r"(?:pfam00680|pf00680|rdrp|rna_dep_rnapol|rna-dependent\s+rna\s+polymerase|"
    r"capsid|helicase|polymerase|replicase|glycoprotein|envelope)",
    re.IGNORECASE,
)

RRNA_TITLE_RE = re.compile(
    r"\b(?:16s|18s|23s|28s|5\.8s|its1|its2|ribosomal\s+rna|rrna)\b",
    re.IGNORECASE,
)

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
    contig_cdd_rows: list[dict[str, Any]]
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
    "vernacular_alias",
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
    "vernacular_alias": pl.Utf8(),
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
    "estimated_genome_breadth_pct": pl.Float64(),
    "n_distinct_orfs": pl.Int64(),
    "hallmark_domains": pl.Utf8(),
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
        pl.DataFrame(pq_rows, schema=_CONTIG_PARQUET_SCHEMA).write_parquet(pq_path)
    else:
        pl.DataFrame(schema=_CONTIG_PARQUET_SCHEMA).write_parquet(pq_path)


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
        pl.DataFrame(pq_rows, schema=_TAXON_PARQUET_SCHEMA).write_parquet(pq_path)
    else:
        pl.DataFrame(schema=_TAXON_PARQUET_SCHEMA).write_parquet(pq_path)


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

    # Collect high-confidence interval hits on contig coordinates
    iv_hits: list[tuple[int, int, KingdomGroup, MergedHit]] = []
    for h in c_nt:
        if h.S_nr < cfg.chimera_min_bitscore or h.pident < 80.0:
            continue
        iv_len = h.qend - h.qstart + 1
        if iv_len < cfg.chimera_min_window_bp:
            continue
        for raw_tid in h.parsed_taxids:
            res_tid, _ = resolve_taxid(raw_tid, taxdump)
            kg = classify_kingdom_group(res_tid, taxdump)
            if kg != KingdomGroup.UNCLASSIFIED:
                iv_hits.append((h.qstart, h.qend, kg, h))
                break

    for h in c_nr:
        if h.S_nr < cfg.chimera_min_bitscore or h.pident < 60.0:
            continue
        coords = orf_coords.get(h.qseqid)
        if coords is None:
            continue
        iv_len = coords[1] - coords[0] + 1
        if iv_len < cfg.chimera_min_window_bp:
            continue
        for raw_tid in h.parsed_taxids:
            res_tid, _ = resolve_taxid(raw_tid, taxdump)
            kg = classify_kingdom_group(res_tid, taxdump)
            if kg != KingdomGroup.UNCLASSIFIED:
                iv_hits.append((coords[0], coords[1], kg, h))
                break

    if len(iv_hits) < 2:
        return (False, has_cov_breakpoint, [])

    # Check if any pair of non-overlapping intervals belong to different broad kingdoms
    found_pair = False
    for i in range(len(iv_hits)):
        s1, e1, kg1, _ = iv_hits[i]
        for j in range(i + 1, len(iv_hits)):
            s2, e2, kg2, _ = iv_hits[j]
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

    # Merge overlapping non-host intervals per broad kingdom group for optional split rescue
    by_kg: dict[KingdomGroup, list[tuple[int, int]]] = defaultdict(list)
    for s, e, kg, _ in sorted(iv_hits, key=lambda x: (x[0], x[1])):
        if kg in {KingdomGroup.HOST_METAZOA, KingdomGroup.OTHER_EUK, KingdomGroup.UNCLASSIFIED}:
            continue
        by_kg[kg].append((s, e))

    merged_by_kg: list[tuple[int, int, KingdomGroup]] = []
    for kg, spans in by_kg.items():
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
            merged_by_kg.append((ms, me, kg))

    merged_by_kg.sort(key=lambda x: (x[0], x[1], x[2].value))
    split_segments: list[tuple[int, int, list[MergedHit], list[MergedHit]]] = []
    for s, e, _kg in merged_by_kg:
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
    contig_cdd_rows: Sequence[dict[str, Any]],
    taxdump: TaxDumpIndex,
) -> tuple[ModalityPlacement, EvidenceBasis, list[str], list[str]]:
    """Reconcile NT and NR placements (Track 3 Math Patch 4: v2.1 Case 2 fix)."""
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
            chosen = p_nr if not p_nt.strong_nt else p_nt
        else:
            has_viral_cdd = any(
                VIRAL_HALLMARK_CDD_RE.search(f"{r['sseqid']} {r['stitle']}")
                for r in contig_cdd_rows
            )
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
            )
            if has_viral_cdd:
                trace.append("PROPHAGE_OR_INTEGRATED_VIRAL_CONTEXT")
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
        is_prf_lineage and internal_stops == 0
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
) -> tuple[list[ContigDecisionRecord], list[TaxonSummaryCall], str]:
    """Run deterministic taxonomy consensus, guards, and unassembled rescue (M3)."""
    _ = nonhost_read_pairs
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

    blast_df = _concat_or_empty([read_blast_hits(p) for p in blast_paths])
    diamond_df = _concat_or_empty([read_diamond_hits(p) for p in diamond_paths])
    cdd_df = _concat_or_empty([read_cdd_hits(p) for p in cdd_paths])

    orf_df_raw = read_orf_map(orf_map_path) if orf_map_path is not None else None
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
    abund_df = read_abundance(abundance_path) if abundance_path is not None else None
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
    blocked_accessions: frozenset[str] = (
        frozenset(str(x) for x in blocklist_df["accession"].to_list())
        if blocklist_df is not None and blocklist_df.height > 0
        else frozenset()
    )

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
        set(nt_by_contig) | set(nr_by_contig) | set(univec_by_contig) | set(rdna_by_contig)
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
        return ([], [], EMPTY_RUN_STATUS)

    contig_records: list[ContigDecisionRecord] = []
    pending_evals: list[_PendingContigEval] = []
    contig_order: dict[str, int] = {cid: idx for idx, cid in enumerate(all_contigs)}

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
            else (mapped_reads / (raw_read_pairs / 1_000_000.0) if raw_read_pairs > 0 else 0.0)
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
        cdd_ids = _dedup_list([str(r["sseqid"]) for r in contig_cdd_rows])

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
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt
                    else EvidenceBasis.CONTIG_NR_ONLY,
                    support_fraction=1.0,
                    warnings=["SPIKEIN_CONTROL_ARTIFACT"],
                    decision_trace=["PRE_H_NEAR_SPIKEIN_QUARANTINE"],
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
                )
            )
            continue

        # 2. Blocklist & Dfam Host Repeat Screen
        had_blocked_hit = any(h.sseqid in blocked_accessions for h in all_c)
        repeat_flagged = any(
            float(r["pident"]) >= cfg.host_repeat_min_pident
            or float(r["coverage_pct"]) >= cfg.host_repeat_min_pident
            for r in repeat_by_contig.get(cid, [])
        )
        c_nt_clean = [h for h in c_nt if h.sseqid not in blocked_accessions]
        c_nr_clean = [h for h in c_nr if h.sseqid not in blocked_accessions]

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
                )
            )

            if cfg.enable_chimera_split_rescue and split_segments:
                for seg_start, seg_end, seg_nt, seg_nr in split_segments:
                    if not seg_nt and not seg_nr:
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
                    seg_p, seg_basis, seg_rec_warnings, seg_rec_trace = _reconcile_modalities(
                        seg_p_nt, seg_p_nr, contig_cdd_rows=contig_cdd_rows, taxdump=taxdump
                    )
                    if seg_p.best_taxid is None:
                        continue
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
                    seg_len = seg_end - seg_start + 1
                    frac = min(1.0, seg_len / max(1, contig_len))
                    daughter_cid = f"{cid}__split_{seg_start}_{seg_end}"
                    daughter_orfs: set[str] = set()
                    for oid in contig_orf_ids.get(cid, set()):
                        coords = orf_coords.get(oid)
                        if coords is not None and min(seg_end, coords[1]) >= max(
                            seg_start, coords[0]
                        ):
                            daughter_orfs.add(oid)
                    for h in seg_nr_adj:
                        daughter_orfs.add(canonical_orf_id.get(h.qseqid, h.qseqid))
                    contig_orf_ids[daughter_cid] = daughter_orfs
                    contig_records.append(
                        ContigDecisionRecord(
                            sample_id=sample_id,
                            contig_id=daughter_cid,
                            split_parent_contig_id=cid,
                            contig_len_bp=seg_len,
                            mapped_reads=round(mapped_reads * frac),
                            rpm_total_reads=round(rpm_total * frac, 4),
                            tpm_nonhost=round(tpm_nonhost * frac, 4)
                            if tpm_nonhost is not None
                            else None,
                            mean_depth=mean_depth,
                            host_autosomal_median_depth=host_autosomal_median_depth,
                            coverage_breadth_pct=cov_breadth,
                            read_dispersion_kmer_bins=disp_bins,
                            is_chimeric_suspect=True,
                            cdd_domains=cdd_ids,
                            final_taxid=seg_p.best_taxid,
                            final_name=seg_p.best_name,
                            final_rank=seg_p.best_rank,
                            final_kingdom_group=seg_p.kingdom_group,
                            ictv_binomial=taxdump.ictv_binomials.get(seg_p.best_taxid),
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
                            decision_trace=_dedup_list(
                                [*chimera_trace, *seg_rec_trace, "SPLIT_DAUGHTER_RESCUE"]
                            ),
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
                    confidence_tier=ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
                    quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT,
                    evidence_basis=EvidenceBasis.CONTIG_NT_ONLY
                    if c_nt_clean
                    else EvidenceBasis.CONTIG_NR_ONLY,
                    support_fraction=round(host_p.support_fraction, 4) if host_p else 1.0,
                    warnings=["db_contaminant_or_host_repeat"],
                    decision_trace=["PRE_H_NEAR_BLOCKLIST_REPEAT_QUARANTINE"],
                )
            )
            continue

        if p_nt is None and p_nr is None:
            continue

        # Determine initial modality reconciliation (Track 3 Math Patch 4: v2.1 Case 2 fix)
        warnings: list[str] = []
        trace: list[str] = []
        if had_blocked_hit or repeat_flagged:
            warnings.append("db_contaminant_or_host_repeat")

        chosen, evidence_basis, rec_warnings, rec_trace = _reconcile_modalities(
            p_nt, p_nr, contig_cdd_rows=contig_cdd_rows, taxdump=taxdump
        )
        warnings.extend(rec_warnings)
        trace.extend(rec_trace)

        housekeeping_doms: list[str] = []
        non_housekeeping_doms: list[str] = []
        for r in contig_cdd_rows:
            dom_id = str(r["sseqid"]).strip()
            dom_title = str(r.get("stitle") or "")
            if dom_id.upper() in CONSERVED_HOUSEKEEPING_DOMAINS or HOUSEKEEPING_TITLE_RE.search(
                f"{dom_id} {dom_title}"
            ):
                housekeeping_doms.append(dom_id)
            else:
                non_housekeeping_doms.append(dom_id)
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
                contig_cdd_rows=contig_cdd_rows,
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

    def _finalize_pending_eval(
        ev: _PendingContigEval,
        corroborated_taxa: set[int],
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
        contig_rdna = rdna_by_contig.get(cid, [])
        is_rrna = any(
            float(r["contig_cov_frac"]) >= cfg.rrna_marker_min_cov_frac for r in contig_rdna
        ) or (
            bool(ev.c_nt_clean)
            and all(RRNA_TITLE_RE.search(h.stitle) for h in ev.c_nt_clean)
            and n_orfs == 0
        )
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
        if final_taxid is None or is_housekeeping or is_rrna or "CONFLICT_CROSS_KINGDOM" in trace:
            conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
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
        if (
            mode == RunMode.WILDLIFE
            and final_kg == KingdomGroup.VIRUSES
            and final_rank in {"family", "genus", "order"}
            and not is_housekeeping
            and not is_rrna
            and chosen.best_pident >= cfg.wildlife_divergent_nr_pident
            and chosen.support_fraction >= cfg.wildlife_divergent_support
        ):
            has_hallmark = any(
                VIRAL_HALLMARK_CDD_RE.search(f"{r['sseqid']} {r['stitle']}")
                for r in ev.contig_cdd_rows
            )
            if has_hallmark or n_orfs >= 2:
                conf_tier = ConfidenceTier.MODERATE_CONFIDENCE
                trace.append("NOVEL_LINEAGE_CANDIDATE")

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
            and final_kg in {KingdomGroup.FUNGI, KingdomGroup.EUK_PARASITE}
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
                if host_in_window or evidence_basis == EvidenceBasis.CONTIG_NR_ONLY:
                    quarantine_status = QuarantineStatus.HOST_EXON_BLEED
                    conf_tier = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    warnings.extend(
                        ["suspected_unsequenced_host_exon", "diamond_only_eukaryote_uncorroborated"]
                    )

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
        )

    for ev in pending_evals:
        if not ev.only_housekeeping_domains:
            contig_records.append(_finalize_pending_eval(ev, set()))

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
            contig_records.append(_finalize_pending_eval(ev, corroborated_species))

    contig_records.sort(
        key=lambda rec: (
            contig_order.get(rec.split_parent_contig_id or rec.contig_id, 0),
            0 if rec.split_parent_contig_id is None else 1,
            rec.contig_id,
        )
    )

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
    for (tid, unres_key, q_status), recs in sorted(
        grouped_contigs.items(),
        key=lambda item: (item[0][0] or 0, item[0][1] or "", item[0][2].value),
    ):
        rep = recs[0]
        best_conf = max(
            (r.confidence_tier for r in recs),
            key=lambda ct: _TIER_RANK[ct],
        )
        # Collect AMR genes strictly excluding amr_suppressed_vector contigs
        amr_all: list[str] = []
        for rec_item in recs:
            if rec_item.amr_suppressed_vector:
                continue
            for gene in rec_item.amr_genes:
                if gene not in amr_all:
                    amr_all.append(gene)

        all_domains = _dedup_list([d for r in recs for d in r.cdd_domains])
        all_warnings = _dedup_list([w for r in recs for w in r.warnings])
        all_trace = _dedup_list([t for r in recs for t in r.decision_trace])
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

        taxon_calls_map[(tid, unres_key, q_status)] = TaxonSummaryCall(
            sample_id=sample_id,
            taxid=tid,
            unresolved_taxid_key=unres_key,
            taxid_resolution_status=rep.taxid_resolution_status,
            scientific_name=rep.final_name,
            rank=rep.final_rank,
            kingdom_group=rep.final_kingdom_group,
            ictv_binomial=rep.ictv_binomial,
            confidence_tier=best_conf,
            quarantine_status=q_status,
            evidence_basis=basis,
            assembly_status="assembled",
            n_contigs=len(recs),
            total_assembled_bp=sum(r.contig_len_bp for r in recs),
            max_contig_len_bp=max((r.contig_len_bp for r in recs), default=0),
            total_reads_attributed=sum(r.mapped_reads for r in recs),
            rpm_total_reads=round(sum(r.rpm_total_reads for r in recs), 4),
            tpm_nonhost_sum=tpm_sum,
            estimated_genome_breadth_pct=round(max_breadth, 2) if max_breadth > 0.0 else None,
            n_distinct_orfs=n_distinct_orfs,
            hallmark_domains=all_domains,
            amr_genes=amr_all,
            wildlife_novelty_flag=novelty,
            is_univec_vector_artifact=any(r.is_univec_vector_artifact for r in recs),
            is_spikein_artifact=any(r.is_spikein_artifact for r in recs),
            is_split_daughter=all(r.split_parent_contig_id is not None for r in recs),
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
            rpm_val = float(row["rpm_total_reads"])
            if (
                read_pairs < 0
                or distinct_kmers < 0
                or kmer_bins < 0
                or not math.isfinite(rpm_val)
                or rpm_val < 0.0
            ):
                raise SchemaValidationError(
                    f"Negative or non-finite unassembled evidence counts for taxid={raw_tid}"
                )
            tier1_alert = bool(row.get("is_tier1_alert", False))
            sci_name = (
                name_of(res_tid, taxdump) if res_tid is not None else str(row["scientific_name"])
            )
            unres_key_u: str | None = (
                None if res_tid is not None else f"{res_status.value.upper()}:{raw_tid}"
            )
            dispersed = (
                (distinct_kmers / max(1, read_pairs)) >= cfg.unassembled_dispersion_ratio_min
                and kmer_bins >= cfg.unassembled_dispersion_bins_min
            )

            # Check if an assembled CLEAN call already exists for this taxon (mate-exclusive add)
            existing_clean_key = (res_tid, unres_key_u, QuarantineStatus.CLEAN)
            if existing_clean_key in taxon_calls_map and taxon_calls_map[
                existing_clean_key
            ].assembly_status in {"assembled", "mixed"}:
                existing = taxon_calls_map[existing_clean_key]
                existing.unassembled_verified_reads += read_pairs
                existing.total_reads_attributed += read_pairs
                existing.rpm_total_reads = round(existing.rpm_total_reads + rpm_val, 4)
                existing.assembly_status = "mixed"
                existing.distinct_kmer_positions = max(
                    existing.distinct_kmer_positions or 0, distinct_kmers
                )
                existing.is_tier1_alert = existing.is_tier1_alert or tier1_alert
                if dispersed and "dispersed_genomic_reads" not in existing.warnings:
                    existing.warnings.append("dispersed_genomic_reads")
                continue

            ev_basis = (
                EvidenceBasis.READ_ONLY_VERIFIED if verified else EvidenceBasis.READ_ONLY_KMER
            )
            u_warnings: list[str] = []
            u_trace: list[str] = []
            clin_flag: str | None = None

            if not dispersed:
                u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                u_quarantine = QuarantineStatus.CLONAL_STACK_ARTIFACT
                u_warnings.append("CLONAL_UNASSEMBLED_STACK")
                u_trace.append("CLONAL_STACK_REJECTED")
            elif verified and mode == RunMode.CLINICAL and specimen_class == SpecimenClass.STERILE:
                u_quarantine = QuarantineStatus.CLEAN
                u_warnings.append("dispersed_genomic_reads")
                if read_pairs >= cfg.unassembled_probable_min_pairs:
                    u_conf = ConfidenceTier.MODERATE_CONFIDENCE
                    clin_flag = "PATHOGEN_PRIORITY"
                    u_trace.append("STERILE_UNASSEMBLED_PROBABLE_RESCUE")
                elif read_pairs >= cfg.unassembled_trace_min_pairs:
                    u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                    if tier1_alert:
                        u_warnings.append("HIGH_CONSEQUENCE_TRACE_ALERT")
                    u_trace.append("STERILE_UNASSEMBLED_TRACE_ALERT")
                else:
                    u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            else:
                u_quarantine = QuarantineStatus.CLEAN
                u_conf = ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
                if dispersed:
                    u_warnings.append("dispersed_genomic_reads")

            target_key = (res_tid, unres_key_u, u_quarantine)
            if target_key in taxon_calls_map:
                existing = taxon_calls_map[target_key]
                existing.unassembled_verified_reads += read_pairs
                existing.total_reads_attributed += read_pairs
                existing.rpm_total_reads = round(existing.rpm_total_reads + rpm_val, 4)
                existing.distinct_kmer_positions = max(
                    existing.distinct_kmer_positions or 0, distinct_kmers
                )
                existing.is_tier1_alert = existing.is_tier1_alert or tier1_alert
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
                kingdom_group=(
                    classify_kingdom_group(res_tid, taxdump)
                    if res_tid is not None
                    else KingdomGroup.UNCLASSIFIED
                ),
                ictv_binomial=taxdump.ictv_binomials.get(res_tid) if res_tid is not None else None,
                confidence_tier=u_conf,
                quarantine_status=u_quarantine,
                evidence_basis=ev_basis,
                assembly_status="unassembled_read_rescue",
                unassembled_verified_reads=read_pairs,
                distinct_kmer_positions=distinct_kmers,
                total_reads_attributed=read_pairs,
                rpm_total_reads=round(rpm_val, 4),
                clinical_context_flag=clin_flag,
                is_tier1_alert=tier1_alert,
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

    return (contig_records, taxon_calls, "COMPLETED")


__all__ = ["CONSERVED_HOUSEKEEPING_DOMAINS", "run_consensus"]
