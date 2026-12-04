"""Modular offline HTML builders for single-sample and cohort Pathogen-Disco reports (M4)."""

from __future__ import annotations

import functools
import html
import json
import math
from collections.abc import Sequence
from importlib import resources
from typing import Any

from pathogen_disco.schemas.config import RunMode, SampleContext
from pathogen_disco.schemas.reports import (
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    TaxonSummaryCall,
)

_TEMPLATE_PKG = "pathogen_disco.reporting.templates"
_MAX_DESC_LEN = 80
_SSR_CLEAN_FALLBACK_MAX_CALLS = 25
_SAMPLE_HTML_MAX_BYTES = 250_000
_ACTIONABLE_NONVIRAL_TIERS = frozenset(
    {
        "CONFIRMED_PATHOGEN",
        "PROBABLE_PATHOGEN",
        "CURATED_PATHOGEN",
        "TRACE_ALERT_REVIEW",
    }
)


def safe_json_dumps(obj: Any) -> str:
    """Serialize JSON safely for inline HTML <script type='application/json'> embedding."""
    raw = json.dumps(obj, separators=(",", ":"), allow_nan=False)
    return (
        raw.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


@functools.lru_cache(maxsize=8)
def load_template_asset(filename: str) -> str:
    """Load packaged CSS/JS asset via importlib.resources (cached)."""
    return resources.files(_TEMPLATE_PKG).joinpath(filename).read_text(encoding="utf-8")


def _esc(val: object) -> str:
    return html.escape("" if val is None else str(val), quote=True)


def _fmt_num(val: float | None, digits: int = 2) -> str:
    if val is None or not math.isfinite(val):
        return "-"
    return f"{val:.{digits}f}"


def _fmt_int(val: int | None) -> str:
    if val is None:
        return "-"
    return f"{val:,}"


def _round_opt(val: float | None, digits: int = 2) -> float | None:
    if val is None or not math.isfinite(val):
        return None
    return round(float(val), digits)


def _truncate_desc(desc: str) -> str:
    cleaned = " ".join(desc.strip().split())
    if len(cleaned) <= _MAX_DESC_LEN:
        return cleaned
    return cleaned[: _MAX_DESC_LEN - 3] + "..."


def _parse_domain_entry(raw: str) -> tuple[str, str, str]:
    """Parse resolved or legacy CDD domain label into (acc, short_name, desc<=80)."""
    text = raw.strip()
    if not text:
        return ("", "", "")
    if "|" in text and not text.startswith("gnl|"):
        acc_part, rest = text.split("|", 1)
        acc = acc_part.strip()
        if ":" in rest:
            short_part, desc_part = rest.split(":", 1)
            return (acc, short_part.strip(), _truncate_desc(desc_part))
        return (acc, rest.strip(), "")
    if ":" in text and not text.startswith("gnl|"):
        acc_part, rest = text.split(":", 1)
        return (acc_part.strip(), rest.strip(), "")
    if ", " in text:
        parts = [p.strip() for p in text.split(", ", 2)]
        acc = parts[0]
        short_name = parts[1] if len(parts) > 1 else ""
        desc = _truncate_desc(parts[2]) if len(parts) > 2 else ""
        return (acc, short_name, desc)
    return (text, "", "")


class _AssetIndexer:
    """Intern vocabulary strings and resolved CDD domains into compact integer tables."""

    def __init__(self) -> None:
        self.vocab_maps: dict[str, dict[str, int]] = {
            k: {} for k in ("kg", "ct", "cf", "eb", "qs", "as", "rk", "tk")
        }
        self.vocab_lists: dict[str, list[str]] = {
            k: [] for k in ("kg", "ct", "cf", "eb", "qs", "as", "rk", "tk")
        }
        self.dom_map: dict[tuple[str, str, str], int] = {}
        self.dom_list: list[list[str]] = []

    def intern(self, kind: str, value: str) -> int:
        bucket = self.vocab_maps[kind]
        idx = bucket.get(value)
        if idx is None:
            idx = len(self.vocab_lists[kind])
            bucket[value] = idx
            self.vocab_lists[kind].append(value)
        return idx

    def intern_many(self, kind: str, values: Sequence[str]) -> list[int]:
        return [self.intern(kind, v) for v in values if v]

    def intern_domain(self, raw: str) -> int | None:
        parsed = _parse_domain_entry(raw)
        if not parsed[0]:
            return None
        idx = self.dom_map.get(parsed)
        if idx is None:
            idx = len(self.dom_list)
            self.dom_map[parsed] = idx
            entry = [parsed[0]]
            if parsed[1] or parsed[2]:
                entry.append(parsed[1])
            if parsed[2]:
                entry.append(parsed[2])
            self.dom_list.append(entry)
        return idx


def _taxon_key_str(call: TaxonSummaryCall) -> str:
    if call.taxid is not None:
        return f"T:{call.taxid}"
    return call.unresolved_taxid_key or f"U:{call.scientific_name}"


def _contig_taxon_key_str(rec: ContigDecisionRecord) -> str:
    if rec.final_taxid is not None:
        return f"T:{rec.final_taxid}"
    return f"U:{rec.final_name}"


def _is_tier1_alert(call: TaxonSummaryCall) -> bool:
    return call.quarantine_status == QuarantineStatus.CLEAN and (
        call.is_tier1_alert or call.call_tier == "TRACE_ALERT_REVIEW"
    )


def _is_unassembled_or_trace(call: TaxonSummaryCall) -> bool:
    return (
        call.call_tier
        in {"TRACE_ALERT_REVIEW", "PROBABLE_UNASSEMBLED", "LOW_CONFIDENCE_READ_CANDIDATE"}
        or call.assembly_status == "unassembled_read_rescue"
        or (call.assembly_status == "mixed" and call.n_contigs == 0)
        or call.evidence_basis == EvidenceBasis.READ_ONLY_VERIFIED
    )


def _is_commensal_or_background(call: TaxonSummaryCall) -> bool:
    if call.quarantine_status != QuarantineStatus.CLEAN:
        return False
    if _is_tier1_alert(call):
        return False
    if call.call_tier in {
        "HOST_BACKGROUND",
        "BACKGROUND_EUKARYOTE",
        "UNCLASSIFIED_BACKGROUND",
        "COMMENSAL_BACKGROUND",
        "DETECTED_ORGANISM",
        "LOW_CONFIDENCE_CANDIDATE",
        "LOW_CONFIDENCE_READ_CANDIDATE",
        "SPLIT_LOW_CONFIDENCE",
    }:
        return True
    if call.clinical_context_flag == "COMMENSAL_FLORA":
        return True
    if call.kingdom_group in {
        KingdomGroup.HOST_METAZOA,
        KingdomGroup.OTHER_EUK,
        KingdomGroup.UNCLASSIFIED,
    }:
        return True
    return not call.reported_as_pathogen


def _assign_sample_tab(call: TaxonSummaryCall) -> int:
    if call.kingdom_group == KingdomGroup.VIRUSES:
        return 0
    if call.quarantine_status == QuarantineStatus.CLEAN and call.call_tier == "TRACE_ALERT_REVIEW":
        return 2
    if call.call_tier in {
        "HOST_BACKGROUND",
        "BACKGROUND_EUKARYOTE",
        "UNCLASSIFIED_BACKGROUND",
    } or call.kingdom_group in {
        KingdomGroup.HOST_METAZOA,
        KingdomGroup.OTHER_EUK,
        KingdomGroup.UNCLASSIFIED,
    }:
        return 3
    if _is_unassembled_or_trace(call):
        return 2
    if not _is_commensal_or_background(call):
        return 1
    return 3


def _build_read_funnel(
    ctx: SampleContext | None,
    qc: QCStatus,
    all_calls: Sequence[TaxonSummaryCall],
    featured_contigs: Sequence[ContigDecisionRecord],
) -> list[dict[str, Any]]:
    if ctx is None or ctx.raw_read_pairs <= 0:
        return []
    raw = int(ctx.raw_read_pairs)
    spike_pairs = max(0, int(qc.phix_reads_removed) + int(qc.ercc_reads_removed))
    polyx_pairs = max(0, int(qc.polyx_length_dropped) // 2)
    nonhost = min(raw, max(0, int(ctx.nonhost_read_pairs)))

    if ctx.post_fastp_read_pairs is not None:
        post_fastp = min(raw, max(nonhost, int(ctx.post_fastp_read_pairs)))
    else:
        rrna_est = (
            (int(qc.effective_nonrrna_read_pairs or 0) + int(qc.rrna_reads_discarded) + spike_pairs)
            if (qc.effective_nonrrna_read_pairs is not None or qc.rrna_reads_discarded > 0)
            else 0
        )
        poly_est = max(0, raw - polyx_pairs)
        post_fastp = min(raw, max(nonhost, rrna_est, poly_est if polyx_pairs > 0 else raw))

    post_spike = min(post_fastp, max(nonhost, post_fastp - spike_pairs))
    if qc.effective_nonrrna_read_pairs is not None:
        nonrrna = min(post_spike, max(nonhost, int(qc.effective_nonrrna_read_pairs)))
    else:
        nonrrna = min(post_spike, max(nonhost, post_spike - int(qc.rrna_reads_discarded)))

    if all_calls:
        asm_single = sum(
            max(0, int(c.total_reads_attributed) - int(c.unassembled_verified_reads))
            for c in all_calls
            if c.n_contigs > 0
        )
        unasm_pairs_raw = sum(max(0, int(c.unassembled_verified_reads)) for c in all_calls)
    else:
        asm_single = sum(max(0, int(r.mapped_reads)) for r in featured_contigs)
        unasm_pairs_raw = 0

    asm_pairs = min(nonhost, asm_single // 2)
    unasm_pairs = min(max(0, nonhost - asm_pairs), unasm_pairs_raw)

    nonrrna_lbl = "Post-QC / Complex Pairs" if ctx.input_type.value == "dna" else "Non-rRNA Pairs"
    stages = [
        ("raw", "Raw Input Pairs", raw, "#0f766e"),
        ("fastp", "Post-fastp / Poly-X", post_fastp, "#0d9488"),
        ("spike", "Post-Spike-in Screen", post_spike, "#14b8a6"),
        ("nonrrna", nonrrna_lbl, nonrrna, "#0284c7"),
        ("nonhost", "Non-Host Pairs", nonhost, "#2563eb"),
        ("asm", "Assembled Mapped Pairs", asm_pairs, "#4f46e5"),
        ("unasm", "Unassembled Verified Pairs", unasm_pairs, "#7c3aed"),
    ]
    return [
        {
            "id": sid,
            "lbl": lbl,
            "n": n,
            "pct": round(100.0 * n / raw, 2),
            "col": col,
        }
        for sid, lbl, n, col in stages
    ]


def _render_funnel_svg(stages: Sequence[dict[str, Any]]) -> str:
    if not stages:
        return (
            '<div class="pd-funnel-card">'
            '<div class="pd-kpi-title">Read-Fate Funnel</div>'
            '<p class="muted">Read-fate funnel unavailable (SampleContext read counts not supplied).</p>'
            "</div>"
        )
    lines = [
        '<div class="pd-funnel-card">',
        '<div class="pd-kpi-title">Read-Fate Funnel (Paired-End Read Retention)</div>',
        '<div class="pd-funnel-list" role="img" aria-label="Read-Fate Funnel">',
    ]
    for st in stages:
        pct = max(0.0, min(100.0, float(st["pct"])))
        bar_w = max(0.5 if st["n"] > 0 else 0.0, pct)
        fill_rect = (
            f'<rect x="0" y="0" width="{bar_w:.2f}" height="12" rx="0" fill="{_esc(st["col"])}" />'
            if bar_w > 0
            else ""
        )
        lines.append(
            '<div class="pd-funnel-row">'
            f'<span class="pd-funnel-label">{_esc(st["lbl"])}</span>'
            '<div class="pd-funnel-bar-wrap">'
            '<svg class="pd-funnel-bar" viewBox="0 0 100 12" preserveAspectRatio="none" aria-hidden="true">'
            '<rect x="0" y="0" width="100" height="12" rx="0" fill="#e5e7eb" />'
            f"{fill_rect}"
            "</svg>"
            "</div>"
            f'<span class="pd-funnel-val">{_esc(_fmt_int(st["n"]))} ({pct:.1f}%)</span>'
            "</div>"
        )
    lines.append("</div></div>")
    return "\n".join(lines)


def _encode_call_record(
    call: TaxonSummaryCall,
    idx: _AssetIndexer,
    *,
    is_quarantined: bool,
    sample_qc_flags: set[str],
) -> dict[str, Any]:
    dom_cap = 15 if call.kingdom_group == KingdomGroup.VIRUSES else 5
    dom_indices: list[int] = []
    for raw_dom in call.hallmark_domains[:dom_cap]:
        d_idx = idx.intern_domain(raw_dom)
        if d_idx is not None and d_idx not in dom_indices:
            dom_indices.append(d_idx)

    # Keep per-taxon flags concise; exclude redundant sample-level QC flags already shown in QC card
    taxon_flags = [f for f in call.flags if f not in sample_qc_flags]
    if not taxon_flags and call.flags:
        taxon_flags = list(call.flags)

    assigned_tab = -1 if is_quarantined else _assign_sample_tab(call)
    obj: dict[str, Any] = {
        "k": _taxon_key_str(call),
        "name": call.scientific_name,
        "rk": idx.intern("rk", call.rank),
        "kg": idx.intern("kg", call.kingdom_group.value),
        "cf": idx.intern("cf", call.confidence_tier.value),
        "qs": idx.intern("qs", call.quarantine_status.value),
        "ct": idx.intern("ct", call.call_tier),
        "eb": idx.intern("eb", call.evidence_basis.value),
        "as": idx.intern("as", call.assembly_status),
        "nc": int(call.n_contigs),
        "bp": int(call.total_assembled_bp),
        "rd": int(call.total_reads_attributed),
        "rpm": round(float(call.rpm_total_reads), 3)
        if math.isfinite(call.rpm_total_reads)
        else 0.0,
        "udom": int(call.total_unique_domains or len(call.hallmark_domains)),
        "tab": assigned_tab,
    }
    if call.taxid is not None:
        obj["tid"] = int(call.taxid)
    if call.unresolved_taxid_key:
        obj["ukey"] = call.unresolved_taxid_key
    if call.subgenus:
        obj["subg"] = call.subgenus
    if call.ictv_binomial:
        obj["ictv"] = call.ictv_binomial
    if call.max_contig_len_bp:
        obj["maxbp"] = int(call.max_contig_len_bp)
    if call.unassembled_verified_reads:
        obj["ur"] = int(call.unassembled_verified_reads)
    tpm_r = _round_opt(call.tpm_nonhost_sum, 3)
    if tpm_r is not None:
        obj["tpm"] = tpm_r
    brd_r = _round_opt(call.max_contig_coverage_breadth_pct, 2)
    if brd_r is not None:
        obj["brd"] = brd_r
    if call.n_distinct_orfs:
        obj["orfs"] = int(call.n_distinct_orfs)
    if dom_indices:
        obj["doms"] = dom_indices
    if call.amr_genes:
        obj["amr"] = list(call.amr_genes)
    if call.top_reference_accession:
        obj["racc"] = call.top_reference_accession
    if call.top_reference_title:
        obj["rtit"] = _truncate_desc(call.top_reference_title)
    if call.clinical_context_flag:
        obj["ccf"] = call.clinical_context_flag
    if call.wildlife_novelty_flag:
        obj["nov"] = call.wildlife_novelty_flag
    if _is_tier1_alert(call):
        obj["t1"] = True
    if call.is_curated_pathogen:
        obj["cur"] = True
    if call.reported_as_pathogen:
        obj["rap"] = True
    if not is_quarantined and assigned_tab != 3 and _is_unassembled_or_trace(call):
        obj["unasm"] = True
    if taxon_flags:
        obj["tk"] = idx.intern_many("tk", taxon_flags)
    if is_quarantined:
        if call.donor_sample_id:
            obj["donor"] = call.donor_sample_id
        ntc_r = _round_opt(call.batch_ntc_ratio, 3)
        if ntc_r is not None:
            obj["ntc_r"] = ntc_r
        lane_r = _round_opt(call.batch_lane_max_ratio, 3)
        if lane_r is not None:
            obj["lane_r"] = lane_r
    return obj


def _support_tuple(summary: dict[str, Any] | None, *, include_bpkb: bool) -> list[Any] | None:
    if not summary:
        return None
    bits = _round_opt(summary.get("best_bitscore"), 1)
    qcov = _round_opt(summary.get("qcov_nr"), 3)
    pident = _round_opt(summary.get("median_pident"), 2)
    hits = int(summary.get("hit_count") or 0)
    if include_bpkb:
        bpkb = _round_opt(summary.get("bits_per_kbp_nt"), 2)
        return [bits, qcov, pident, bpkb, hits]
    return [bits, qcov, pident, hits]


def _is_priority_contig(rec: ContigDecisionRecord) -> bool:
    return (
        rec.final_kingdom_group in {KingdomGroup.VIRUSES, KingdomGroup.EUK_PARASITE}
        or rec.is_tier1_alert
        or rec.is_curated_pathogen
        or rec.split_parent_contig_id is not None
    )


def _is_actionable_contig_call(
    rec: ContigDecisionRecord,
    clean_call_map: dict[tuple[str, int | str], TaxonSummaryCall],
) -> bool:
    if rec.quarantine_status != QuarantineStatus.CLEAN:
        return False
    gkey: tuple[str, int | str] = (
        ("TAXID", rec.final_taxid) if rec.final_taxid is not None else ("NAME", rec.final_name)
    )
    call = clean_call_map.get(gkey)
    if call is None or _is_commensal_or_background(call):
        return False
    return bool(call.reported_as_pathogen or call.call_tier in _ACTIONABLE_NONVIRAL_TIERS)


def _encode_contig_record(
    rec: ContigDecisionRecord,
    idx: _AssetIndexer,
    *,
    dom_cap: int = 35,
) -> dict[str, Any]:
    dom_indices: list[int] = []
    for raw_dom in rec.cdd_domains[:dom_cap]:
        d_idx = idx.intern_domain(raw_dom)
        if d_idx is not None and d_idx not in dom_indices:
            dom_indices.append(d_idx)

    obj: dict[str, Any] = {
        "cid": rec.contig_id,
        "len": int(rec.contig_len_bp),
        "rd": int(rec.mapped_reads),
        "rpm": round(float(rec.rpm_total_reads), 3) if math.isfinite(rec.rpm_total_reads) else 0.0,
    }
    if rec.split_parent_contig_id:
        obj["sp"] = rec.split_parent_contig_id
    dep = _round_opt(rec.mean_depth, 2)
    if dep is not None:
        obj["dep"] = dep
    brd = _round_opt(rec.coverage_breadth_pct, 2)
    if brd is not None and brd > 0:
        obj["brd"] = brd
    nt_s = _support_tuple(rec.nt_support_summary, include_bpkb=False)
    if nt_s is not None:
        obj["nt"] = nt_s
    nr_s = _support_tuple(rec.nr_support_summary, include_bpkb=True)
    if nr_s is not None:
        obj["nr"] = nr_s
    if dom_indices:
        obj["doms"] = dom_indices
    if rec.flags:
        obj["tk"] = idx.intern_many("tk", rec.flags)
    return obj


def _format_taxid_cell(taxid: int | None, unresolved_key: str | None) -> str:
    if taxid is not None:
        return str(taxid)
    if unresolved_key and "chimeric" in unresolved_key.lower():
        return "— (Chimera)"
    return unresolved_key or "—"


def _render_ssr_table(calls: Sequence[TaxonSummaryCall], *, quarantined: bool = False) -> str:
    rows: list[str] = []
    for c in calls:
        subg = f" Subgenus: {_esc(c.subgenus)}" if c.subgenus else ""
        ref = (
            f" {_esc(c.top_reference_accession)} {_esc(c.top_reference_title or '')}"
            if c.top_reference_accession
            else ""
        )
        doms = "; ".join(c.hallmark_domains[:15])
        if c.total_unique_domains > len(c.hallmark_domains):
            doms = f"{doms} ({c.total_unique_domains} total domains)"
        donor = f"<td>{_esc(c.donor_sample_id or '-')}</td>" if quarantined else ""
        rows.append(
            "<tr>"
            f"<td>{_esc(c.scientific_name)}{subg}{ref}</td>"
            f"<td>{_esc(_format_taxid_cell(c.taxid, c.unresolved_taxid_key))}</td>"
            f"<td>{_esc(c.call_tier)}</td>"
            f"{donor}"
            f"<td>{_esc(doms)}</td>"
            f"<td>{_esc('; '.join(c.flags))}</td>"
            "</tr>"
        )
    return (
        "<table><thead><tr><th>Organism</th><th>TaxID</th><th>Tier</th>"
        + ("<th>Donor</th>" if quarantined else "")
        + "<th>Domains</th><th>Flags</th></tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table>"
    )


def render_sample_html(
    *,
    sample_id: str,
    status: str,
    n_contigs: int,
    clean_calls: Sequence[TaxonSummaryCall],
    quarantined_calls: Sequence[TaxonSummaryCall],
    featured_contigs: Sequence[ContigDecisionRecord],
    contig_calls_parquet: str | None,
    qc: QCStatus,
    ctx: SampleContext | None,
    provenance: ProvenanceBundle,
) -> str:
    """Render compact (<250 KB), offline, interactive single-sample HTML report."""
    effective_mode = ctx.mode if ctx is not None else provenance.mode
    input_label = ctx.input_type.value if ctx is not None else provenance.input_type.value
    specimen_label = (
        ctx.specimen_class.value if ctx is not None else provenance.specimen_class.value
    )
    batch_label = ctx.batch_id if ctx is not None else "-"
    declared_host = (
        ctx.declared_host_name
        if ctx is not None and ctx.declared_host_name
        else (str(ctx.declared_host_taxid) if ctx is not None and ctx.declared_host_taxid else "-")
    )

    has_wildlife_depth_advisory = (
        effective_mode == RunMode.WILDLIFE and "LOW_NONRRNA_DEPTH_ADVISORY" in qc.qc_flags
    )
    show_banner = (not qc.can_certify_negative) or has_wildlife_depth_advisory
    banner_html = ""
    is_wildlife_nonfatal = False
    if show_banner:
        causes = list(qc.qc_flags)
        if qc.ribo_depletion_status == "FAIL" and "RIBO_DEPLETION_FAILURE" not in causes:
            causes.append("RIBO_DEPLETION_FAILURE")
        if provenance.batch_incomplete and "BATCH_CONTROLS_INCOMPLETE" not in causes:
            causes.append("BATCH_CONTROLS_INCOMPLETE")
        cause_str = ", ".join(causes) if causes else qc.ribo_depletion_qc_status
        is_wildlife_nonfatal = (
            effective_mode == RunMode.WILDLIFE
            and not provenance.batch_incomplete
            and not any(
                f
                in {
                    "HOST_COI_MISMATCH",
                    "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION",
                    "SEX_DISCORDANCE",
                    "SEX_MISMATCH_ALERT",
                    "BATCH_CONTROLS_INCOMPLETE",
                }
                for f in causes
            )
        )
        if is_wildlife_nonfatal:
            advisory_copy = (
                "Low non-host/sequencing depth or ribo-depletion variance limits negative certification; "
                if not qc.can_certify_negative
                else (
                    "Reduced non-rRNA sequencing depth may limit sensitivity for low-abundance taxa "
                    "(minimum negative-certification threshold met); "
                )
            )
            banner_html = (
                '<div class="pd-banner pd-banner-warn wildlife-advisory-banner" role="status">'
                "<strong>Wildlife QC Sensitivity Advisory:</strong> "
                f"{advisory_copy}"
                f"detected viral/parasite findings remain valid (<span>{_esc(cause_str)}</span>)."
                "</div>"
            )
        else:
            banner_html = (
                '<div class="pd-banner pd-banner-crit invalidity-banner" role="alert">'
                "<strong>Negative-Result Invalidity Banner:</strong> "
                "Cannot certify negative result for this sample due to QC/control failure(s): "
                f"<span>{_esc(cause_str)}</span>."
                "</div>"
            )

    if not qc.can_certify_negative:
        cert_status_text = "Withheld (see alert banner above)"
    elif show_banner and is_wildlife_nonfatal:
        cert_status_text = "Valid with sensitivity advisory (see advisory banner above)"
    elif show_banner:
        cert_status_text = "Withheld (see alert banner above)"
    else:
        cert_status_text = "Valid (QC and batch controls passed)"

    clean_call_map: dict[tuple[str, int | str], TaxonSummaryCall] = {
        (("TAXID", c.taxid) if c.taxid is not None else ("NAME", c.scientific_name)): c
        for c in clean_calls
    }
    sample_qc_flag_set = set(qc.qc_flags)

    coi_tbl_rows: list[list[Any]] = []
    for sp_name, sp_info in sorted(
        qc.species_table.items(),
        key=lambda item: -float(item[1].get("fraction", 0.0) if isinstance(item[1], dict) else 0.0),
    ):
        if not isinstance(sp_info, dict):
            continue
        coi_tbl_rows.append(
            [
                sp_name,
                sp_info.get("taxid"),
                sp_info.get("phylum") or "",
                sp_info.get("class_name") or "",
                int(sp_info.get("total_reads") or 0),
                _round_opt(sp_info.get("fraction"), 4) or 0.0,
                _round_opt(sp_info.get("avg_fold_sum"), 2) or 0.0,
                bool(sp_info.get("is_declared_host", False)),
                bool(sp_info.get("is_parasite_or_vector", False)),
            ]
        )

    funnel_stages = _build_read_funnel(
        ctx, qc, [*clean_calls, *quarantined_calls], featured_contigs
    )

    # KPI aggregations
    viral_calls = [c for c in clean_calls if c.kingdom_group == KingdomGroup.VIRUSES]
    top_viral_rpm = max((c.rpm_total_reads for c in viral_calls), default=0.0)
    actionable_nonviral = [
        c
        for c in clean_calls
        if c.kingdom_group != KingdomGroup.VIRUSES
        and not _is_commensal_or_background(c)
        and not _is_tier1_alert(c)
    ]
    amr_total = sum(len(c.amr_genes) for c in clean_calls)
    tier1_alerts = [c for c in clean_calls if _is_tier1_alert(c)]
    nonviral_tier1_alerts = [c for c in tier1_alerts if c.kingdom_group != KingdomGroup.VIRUSES]
    skipped_dbs = list(ctx.skipped_optional_dbs) if ctx is not None else []
    sex_conc_str = "N/A" if qc.sex_concordant is None else str(qc.sex_concordant)
    coi_conc_str = "N/A" if qc.host_coi_concordant is None else str(qc.host_coi_concordant)
    qc_flags_str = ", ".join(qc.qc_flags) if qc.qc_flags else "None"

    # Hero Spotlight (Tier-1 Alert Review + Top Viral Discoveries)
    spotlight_parts: list[str] = []
    if tier1_alerts:
        t1_cards: list[str] = []
        for c in tier1_alerts[:6]:
            tkey = _taxon_key_str(c)
            t1_cards.append(
                '<div class="pd-hero-card pd-hero-card-alert">'
                '<div class="pd-hero-head">'
                f'<span class="pd-hero-name">{_esc(c.scientific_name)}</span>'
                f'<span class="badge badge-warn">{_esc(c.call_tier)}</span>'
                "</div>"
                f'<div class="pd-hero-metrics">TaxID: {_esc(c.taxid or c.unresolved_taxid_key)} | '
                f"Reads: {_esc(_fmt_int(c.total_reads_attributed))} | RPM: {_esc(_fmt_num(c.rpm_total_reads))}</div>"
                f'<button type="button" class="pd-btn pd-btn-sm" data-focus-taxon="{_esc(tkey)}">Inspect Evidence</button>'
                "</div>"
            )
        spotlight_parts.append(
            '<section class="alert-box">'
            "<h2>Tier-1 High-Consequence Alert Review</h2>"
            "<p>Tier-1 watchlist detections and trace alerts requiring immediate clinical/biosecurity review.</p>"
            f'<div class="pd-hero-grid">{"".join(t1_cards)}</div>'
            "</section>"
        )

    hero_viruses = sorted(
        viral_calls,
        key=lambda c: (
            0 if c.reported_as_pathogen else 1,
            -float(c.rpm_total_reads if math.isfinite(c.rpm_total_reads) else 0.0),
            -int(c.total_assembled_bp),
            c.scientific_name.lower(),
        ),
    )[:6]
    if hero_viruses:
        v_cards: list[str] = []
        for c in hero_viruses:
            tkey = _taxon_key_str(c)
            subg_txt = f" ({_esc(c.subgenus)})" if c.subgenus else ""
            fallback_sub = (
                c.ictv_binomial
                or (c.rank if c.rank and c.rank.strip().lower() != "none" else None)
                or ("Unassembled read rescue" if c.n_contigs == 0 else "")
            )
            ref_txt = (
                f"{c.top_reference_accession} — {_truncate_desc(c.top_reference_title or '')}"
                if c.top_reference_accession
                else fallback_sub
            )
            dom_badges = "".join(
                f'<span class="pd-dom-badge">{_esc(d)}</span>' for d in c.hallmark_domains[:3]
            )
            inspect_lbl = "Inspect Contigs" if c.n_contigs > 0 else "Inspect Evidence"
            v_cards.append(
                '<div class="pd-hero-card">'
                '<div class="pd-hero-head">'
                f'<span class="pd-hero-name">{_esc(c.scientific_name)}{subg_txt}</span>'
                f'<span class="badge">{_esc(c.call_tier)}</span>'
                "</div>"
                + (f'<div class="muted">{_esc(ref_txt)}</div>' if ref_txt else "")
                + f'<div class="pd-hero-metrics">{_esc(c.n_contigs)} contigs | '
                f"{_esc(_fmt_int(c.total_assembled_bp))} bp | {_esc(_fmt_int(c.total_reads_attributed))} reads | "
                f"{_esc(_fmt_num(c.rpm_total_reads))} RPM</div>"
                + (f'<div class="pd-dom-list">{dom_badges}</div>' if dom_badges else "")
                + f'<button type="button" class="pd-btn pd-btn-sm pd-btn-primary" data-focus-taxon="{_esc(tkey)}">{inspect_lbl}</button>'
                "</div>"
            )
        spotlight_parts.append(
            '<section class="pd-spotlight">'
            "<h2>Hero Viral Discovery Spotlight</h2>"
            f'<div class="pd-hero-grid">{"".join(v_cards)}</div>'
            "</section>"
        )
    elif not clean_calls:
        spotlight_parts.append(
            '<section class="pd-spotlight">'
            '<p class="empty-note">No pathogens detected above actionable reporting thresholds.</p>'
            "</section>"
        )

    ssr_clean_html = ""
    if 0 < len(clean_calls) <= _SSR_CLEAN_FALLBACK_MAX_CALLS:
        ssr_clean_html = f'<div id="pd-ssr-clean">{_render_ssr_table(clean_calls)}</div>'

    ssr_quar_html = ""
    if 0 < len(quarantined_calls) <= _SSR_CLEAN_FALLBACK_MAX_CALLS:
        ssr_quar_html = (
            f'<div id="pd-ssr-quar">{_render_ssr_table(quarantined_calls, quarantined=True)}</div>'
        )
    elif not quarantined_calls:
        ssr_quar_html = (
            '<p class="empty-note">No quarantined artifact or contamination calls recorded.</p>'
        )

    css_text = load_template_asset("sample_report.css")
    js_text = load_template_asset("sample_report.js")
    funnel_svg = _render_funnel_svg(funnel_stages)

    ntc_pill = (
        '<span class="pd-pill pd-pill-ntc">NTC</span>'
        if (ctx is not None and ctx.is_negative_control)
        else ""
    )
    pos_pill = (
        '<span class="pd-pill">POS CTRL</span>'
        if (ctx is not None and ctx.is_positive_control)
        else ""
    )

    html_prefix = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Pathogen-Disco Report — {_esc(sample_id)}</title>
  <style>
{css_text}
  </style>
</head>
<body>
  <header class="pd-header">
    <div>
      <h1>Pathogen-Disco Sample Report: {_esc(sample_id)}</h1>
      <div class="pd-pills">
        <span class="pd-pill">Batch: {_esc(batch_label)}</span>
        <span class="pd-pill">Mode: {_esc(effective_mode.value)}</span>
        <span class="pd-pill">Input: {_esc(input_label)}</span>
        <span class="pd-pill">Specimen: {_esc(specimen_label)}</span>
        <span class="pd-pill">Status: {_esc(status)} ({_esc(_fmt_int(n_contigs))} contigs)</span>
        <span class="pd-pill">Host: {_esc(declared_host)}</span>
        {ntc_pill}{pos_pill}
      </div>
    </div>
    <div class="pd-header-actions">
      <button type="button" class="pd-btn" id="pd-btn-print">Print / PDF</button>
    </div>
  </header>

  {banner_html}

  <section class="pd-bento" aria-label="Executive QC and Detection KPIs">
    <div class="pd-kpi">
      <div class="pd-kpi-title">1. Viruses</div>
      <div class="pd-kpi-val">{_esc(len(viral_calls))}</div>
      <div class="pd-kpi-sub">Clean viral taxa (Top RPM: {_esc(_fmt_num(top_viral_rpm))})</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">2. Curated / Actionable Non-Viral</div>
      <div class="pd-kpi-val">{_esc(len(actionable_nonviral) + len(nonviral_tier1_alerts))}</div>
      <div class="pd-kpi-sub">Actionable: {_esc(len(actionable_nonviral))} | Tier-1 alerts: {_esc(len(tier1_alerts))} | AMR hits: {_esc(amr_total)}</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">3. Host COI Check</div>
      <div class="pd-kpi-val">{_esc(qc.coi_status)}</div>
      <div class="pd-kpi-sub">{_esc(qc.host_coi_top_name or "-")} ({_esc(_fmt_num(qc.host_coi_fraction, 3))}) | concordant: {_esc(coi_conc_str)}</div>
      <div id="pd-coi-table-wrap"></div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">4. Sex &amp; Handler QC</div>
      <div class="pd-kpi-val">{_esc(qc.called_sex)}</div>
      <div class="pd-kpi-sub">concordant: {_esc(sex_conc_str)} | Handler: {_esc(_fmt_num(qc.human_handler_reads_rpm))} RPM</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">5. Ribo-Depletion &amp; Depth</div>
      <div class="pd-kpi-val">{_esc(qc.ribo_depletion_qc_status)}</div>
      <div class="pd-kpi-sub">{_esc(_fmt_num(qc.rrna_total_pct))}% rRNA | Non-rRNA: {_esc(_fmt_int(qc.effective_nonrrna_read_pairs))} | {_esc(cert_status_text)}</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">6. Quarantine &amp; Controls</div>
      <div class="pd-kpi-val">{_esc(len(quarantined_calls))}</div>
      <div class="pd-kpi-sub">Quarantined calls | Skipped DBs: {_esc(len(skipped_dbs))} | Flags: {_esc(qc_flags_str)}</div>
    </div>
  </section>

  {funnel_svg}

  {"".join(spotlight_parts)}

  <section aria-label="Taxon Calls Explorer">
    <div id="pd-tabs" class="pd-tabs"></div>
    <div id="pd-toolbar" class="pd-toolbar"></div>
    {ssr_clean_html}
    <div id="pd-table-wrap" class="pd-table-wrap"></div>
  </section>

  <details class="audit-drawer">
    <summary>Quarantine &amp; Artifact Audit Drawer ({_esc(len(quarantined_calls))} quarantined calls)</summary>
    <p class="muted">Segregated vector/spike-in, kitome, index-hop, EVE, host-bleed, repeat, and chimeric calls.</p>
    {ssr_quar_html}
    <div id="pd-audit-wrap" class="pd-table-wrap"></div>
  </details>

  <footer>
    <strong>Provenance:</strong> Schema v{_esc(provenance.schema_version)} |
    Manifest: {_esc(provenance.manifest_id or "default")} ({_esc(provenance.manifest_sha256[:12])}...) |
    Batch Incomplete: {_esc(provenance.batch_incomplete)} |
    Created UTC: {_esc(provenance.created_utc)}
  </footer>

  <script id="pd-data" type="application/json">"""

    html_suffix = f"""</script>
  <script>
{js_text}
  </script>
</body>
</html>
"""

    def _build_encoded_html(
        contigs_subset: Sequence[ContigDecisionRecord],
        *,
        clean_subset: Sequence[TaxonSummaryCall] = clean_calls,
        quar_subset: Sequence[TaxonSummaryCall] = quarantined_calls,
        non_priority_dom_cap: int | None = None,
        strip_bg_call_details: bool = False,
    ) -> str:
        indexer = _AssetIndexer()
        encoded_clean = []
        for c in clean_subset:
            rec_obj = _encode_call_record(
                c, indexer, is_quarantined=False, sample_qc_flags=sample_qc_flag_set
            )
            if strip_bg_call_details and _is_commensal_or_background(c):
                rec_obj.pop("rtit", None)
                rec_obj.pop("doms", None)
            encoded_clean.append(rec_obj)
        encoded_quar = []
        for c in quar_subset:
            rec_obj = _encode_call_record(
                c, indexer, is_quarantined=True, sample_qc_flags=sample_qc_flag_set
            )
            if strip_bg_call_details and c.quarantine_status not in {
                QuarantineStatus.INDEX_HOP_SUSPECT,
                QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
                QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
                QuarantineStatus.EVE_ARTIFACT,
                QuarantineStatus.HOST_EXON_BLEED,
            }:
                rec_obj.pop("rtit", None)
                rec_obj.pop("doms", None)
            encoded_quar.append(rec_obj)

        contigs_grouped: dict[str, list[dict[str, Any]]] = {}
        for rec in contigs_subset:
            is_p1 = _is_priority_contig(rec)
            if is_p1:
                dom_cap = 35
            elif non_priority_dom_cap is not None:
                dom_cap = non_priority_dom_cap
            elif _is_actionable_contig_call(rec, clean_call_map):
                dom_cap = 35
            else:
                dom_cap = 5
            q_suf = "|Q" if rec.quarantine_status != QuarantineStatus.CLEAN else "|C"
            grp_key = _contig_taxon_key_str(rec) + q_suf
            contigs_grouped.setdefault(grp_key, []).append(
                _encode_contig_record(rec, indexer, dom_cap=dom_cap)
            )

        payload: dict[str, Any] = {
            "v": "2.0",
            "meta": {
                "sid": sample_id,
                "bid": batch_label,
                "mode": effective_mode.value,
                "inp": input_label,
                "spec": specimen_label,
                "stat": status,
                "n_ctg": int(n_contigs),
                "n_ctg_emb": len(contigs_subset),
                "ctg_pq": contig_calls_parquet,
                "host": declared_host,
                "htax": ctx.declared_host_taxid if ctx is not None else None,
                "dsex": ctx.declared_sex if ctx is not None else None,
                "ssys": ctx.sex_system if ctx is not None else None,
                "lane": ctx.flowcell_lane if ctx is not None else None,
                "i7": ctx.i7_index if ctx is not None else None,
                "i5": ctx.i5_index if ctx is not None else None,
                "ntc": bool(ctx.is_negative_control) if ctx is not None else False,
                "pos": bool(ctx.is_positive_control) if ctx is not None else False,
                "ng": _round_opt(ctx.input_dna_rna_ng_ul, 2) if ctx is not None else None,
                "skip_dbs": skipped_dbs,
                "prov": {
                    "sv": provenance.schema_version,
                    "mid": provenance.manifest_id,
                    "sha": provenance.manifest_sha256[:12],
                    "bi": provenance.batch_incomplete,
                    "utc": provenance.created_utc,
                },
            },
            "qc": {
                "ccn": bool(qc.can_certify_negative),
                "cert": cert_status_text,
                "flags": list(qc.qc_flags),
                "coi_s": qc.coi_status,
                "coi_n": qc.host_coi_top_name,
                "coi_t": qc.host_coi_top_taxid,
                "coi_f": _round_opt(qc.host_coi_fraction, 4),
                "coi_c": qc.host_coi_concordant,
                "coi_tbl": coi_tbl_rows,
                "sex_call": qc.genetic_sex_call,
                "csex": qc.called_sex,
                "sex_c": qc.sex_concordant,
                "ribo_s": qc.ribo_depletion_status,
                "ribo_qc": qc.ribo_depletion_qc_status,
                "rrna_pct": _round_opt(qc.rrna_total_pct, 2),
                "nonrrna": qc.effective_nonrrna_read_pairs,
                "rrna_disc": int(qc.rrna_reads_discarded),
                "phix": int(qc.phix_reads_removed),
                "ercc": int(qc.ercc_reads_removed),
                "polyx": int(qc.polyx_length_dropped),
                "hrpm": _round_opt(qc.human_handler_reads_rpm, 3) or 0.0,
            },
            "vocab": indexer.vocab_lists,
            "dom": indexer.dom_list,
            "calls": encoded_clean,
            "qcalls": encoded_quar,
            "contigs": contigs_grouped,
        }
        return html_prefix + safe_json_dumps(payload) + html_suffix

    rendered = _build_encoded_html(featured_contigs)
    if len(rendered.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
        return rendered

    # Pre-M2 raw-CDD fallback: keep 100% of priority contigs and trim lowest-priority non-P1 tail
    rendered = _build_encoded_html(featured_contigs, non_priority_dom_cap=5)
    if len(rendered.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
        return rendered

    priority_indices = {idx for idx, rec in enumerate(featured_contigs) if _is_priority_contig(rec)}
    non_priority_ranked = sorted(
        [(idx, rec) for idx, rec in enumerate(featured_contigs) if idx not in priority_indices],
        key=lambda item: (
            0 if _is_actionable_contig_call(item[1], clean_call_map) else 1,
            -(float(item[1].rpm_total_reads) if math.isfinite(item[1].rpm_total_reads) else 0.0),
            -int(item[1].mapped_reads),
            item[0],
        ),
    )

    def _subset_for_keep(k: int) -> list[ContigDecisionRecord]:
        keep = set(priority_indices)
        for idx, _ in non_priority_ranked[:k]:
            keep.add(idx)
        return [rec for idx, rec in enumerate(featured_contigs) if idx in keep]

    base_html = _build_encoded_html(_subset_for_keep(0), non_priority_dom_cap=5)
    if len(base_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
        if not non_priority_ranked:
            return base_html
        lo = 0
        hi = len(non_priority_ranked)
        best_html = base_html
        while lo <= hi:
            mid = (lo + hi) // 2
            cand_html = _build_encoded_html(_subset_for_keep(mid), non_priority_dom_cap=5)
            if len(cand_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
                best_html = cand_html
                lo = mid + 1
            else:
                hi = mid - 1
        return best_html

    # Direct-call safety cap on priority contigs (>25 per (taxon, quarantine_status)) + M2 calls/qcalls budget
    def _cap_priority_contigs(per_taxon_cap: int) -> list[ContigDecisionRecord]:
        if per_taxon_cap <= 0:
            return []
        buckets: dict[tuple[str, bool], list[tuple[int, ContigDecisionRecord]]] = {}
        for idx in sorted(priority_indices):
            rec = featured_contigs[idx]
            key = (_contig_taxon_key_str(rec), rec.quarantine_status != QuarantineStatus.CLEAN)
            buckets.setdefault(key, []).append((idx, rec))
        keep_p: set[int] = set()
        for bucket in buckets.values():
            bucket.sort(
                key=lambda item: (-item[1].mapped_reads, -item[1].contig_len_bp, item[1].contig_id)
            )
            for idx, _ in bucket[:per_taxon_cap]:
                keep_p.add(idx)
        return [featured_contigs[idx] for idx in sorted(keep_p)]

    capped_prio = _cap_priority_contigs(25)
    if len(capped_prio) < len(priority_indices):
        prio_only_html = _build_encoded_html(capped_prio, non_priority_dom_cap=5)
        if len(prio_only_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
            if not non_priority_ranked:
                return prio_only_html
            prio_keep_ids = {id(rec) for rec in capped_prio}
            lo = 0
            hi = len(non_priority_ranked)
            best_html = prio_only_html
            while lo <= hi:
                mid = (lo + hi) // 2
                keep_np = {idx for idx, _ in non_priority_ranked[:mid]}
                cand_contigs = [
                    rec
                    for idx, rec in enumerate(featured_contigs)
                    if (id(rec) in prio_keep_ids) or (idx in keep_np)
                ]
                cand_html = _build_encoded_html(cand_contigs, non_priority_dom_cap=5)
                if len(cand_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
                    best_html = cand_html
                    lo = mid + 1
                else:
                    hi = mid - 1
            return best_html

    # Partition calls & qcalls: retain 100% of priority calls & INDEX_HOP_SUSPECT, compact background
    prio_clean: list[TaxonSummaryCall] = []
    bg_clean: list[TaxonSummaryCall] = []
    for c in clean_calls:
        if (
            c.kingdom_group == KingdomGroup.VIRUSES
            or _is_tier1_alert(c)
            or c.is_tier1_alert
            or c.is_curated_pathogen
            or c.reported_as_pathogen
            or not _is_commensal_or_background(c)
        ):
            prio_clean.append(c)
        else:
            bg_clean.append(c)
    bg_clean.sort(
        key=lambda c: (
            0 if c.n_contigs > 0 else 1,
            0 if c.call_tier in {"DETECTED_ORGANISM", "COMMENSAL_BACKGROUND"} else 1,
            -(float(c.rpm_total_reads) if math.isfinite(c.rpm_total_reads) else 0.0),
            -int(c.total_reads_attributed),
            -int(c.total_assembled_bp),
            c.scientific_name.lower(),
            _taxon_key_str(c),
        )
    )

    _bg_quar_rank = {
        QuarantineStatus.POSSIBLE_KITOME: 0,
        QuarantineStatus.LIKELY_KITOME: 1,
        QuarantineStatus.CLONAL_STACK_ARTIFACT: 2,
        QuarantineStatus.DB_CONTAMINANT_OR_REPEAT: 3,
    }
    _prio_quar_statuses = {
        QuarantineStatus.INDEX_HOP_SUSPECT,
        QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
        QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE,
        QuarantineStatus.EVE_ARTIFACT,
        QuarantineStatus.HOST_EXON_BLEED,
    }
    prio_quar: list[TaxonSummaryCall] = []
    bg_quar: list[TaxonSummaryCall] = []
    for c in quarantined_calls:
        if c.quarantine_status in _prio_quar_statuses or c.is_tier1_alert or c.is_curated_pathogen:
            prio_quar.append(c)
        else:
            bg_quar.append(c)
    bg_quar.sort(
        key=lambda c: (
            _bg_quar_rank.get(c.quarantine_status, 4),
            0 if c.n_contigs > 0 else 1,
            -(float(c.rpm_total_reads) if math.isfinite(c.rpm_total_reads) else 0.0),
            -int(c.total_reads_attributed),
            c.scientific_name.lower(),
            _taxon_key_str(c),
        )
    )

    def _call_contig_key(c: TaxonSummaryCall, is_quar: bool) -> tuple[str, bool]:
        tstr = f"T:{c.taxid}" if c.taxid is not None else f"U:{c.scientific_name}"
        return (tstr, is_quar)

    def _render_with_budget(
        prio_pool: Sequence[ContigDecisionRecord],
        non_prio_pool: Sequence[ContigDecisionRecord],
        k_bg: int,
        *,
        strip_bg: bool = False,
    ) -> str:
        max_bg_c = min(len(bg_clean), 300)
        max_bg_q = min(len(bg_quar), 150)
        n_c = min(max_bg_c, (k_bg * 3 + 2) // 5)
        n_q = min(max_bg_q, k_bg - n_c)
        if n_c + n_q < k_bg:
            n_c = min(max_bg_c, k_bg - n_q)
        kept_clean = [*prio_clean, *bg_clean[:n_c]]
        kept_quar = [*prio_quar, *bg_quar[:n_q]]
        kept_keys = {_call_contig_key(c, False) for c in kept_clean} | {
            _call_contig_key(c, True) for c in kept_quar
        }
        kept_ids = {id(rec) for rec in prio_pool} | {id(rec) for rec in non_prio_pool}
        contigs_sub = [
            rec
            for rec in featured_contigs
            if id(rec) in kept_ids
            and (_contig_taxon_key_str(rec), rec.quarantine_status != QuarantineStatus.CLEAN)
            in kept_keys
        ]
        return _build_encoded_html(
            contigs_sub,
            clean_subset=kept_clean,
            quar_subset=kept_quar,
            non_priority_dom_cap=5,
            strip_bg_call_details=strip_bg,
        )

    max_k_bg = min(len(bg_clean), 300) + min(len(bg_quar), 150)
    non_prio_cap_pool = [rec for _, rec in non_priority_ranked[:150]]
    for np_pool in (non_prio_cap_pool, []):
        zero_html = _render_with_budget(capped_prio, np_pool, 0)
        if len(zero_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
            lo = 0
            hi = max_k_bg
            best_html = zero_html
            while lo <= hi:
                mid = (lo + hi) // 2
                cand_html = _render_with_budget(capped_prio, np_pool, mid)
                if len(cand_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
                    best_html = cand_html
                    lo = mid + 1
                else:
                    hi = mid - 1
            return best_html

    for p_cap in (10, 5, 2, 1, 0):
        for strip_bg in (False, True):
            cand_html = _render_with_budget(
                _cap_priority_contigs(p_cap), [], 0, strip_bg=strip_bg
            )
            if len(cand_html.encode("utf-8")) < _SAMPLE_HTML_MAX_BYTES:
                return cand_html

    return _build_encoded_html(
        [],
        clean_subset=prio_clean,
        quar_subset=prio_quar,
        non_priority_dom_cap=0,
        strip_bg_call_details=True,
    )


def render_cohort_html(
    *,
    batch_summary: dict[str, Any],
    sample_records: Sequence[dict[str, Any]],
    taxa_records: Sequence[dict[str, Any]],
    matrix_cells: Sequence[list[Any]],
    events: dict[str, Any],
    provenance: ProvenanceBundle,
) -> str:
    """Render offline interactive Cohort QC & Pathogen Heatmap HTML dashboard."""
    bid = str(batch_summary.get("batch_id") or "-")
    mode = str(batch_summary.get("mode") or provenance.mode.value)
    n_exp = int(batch_summary.get("n_samples_expected") or len(sample_records))
    n_comp = int(batch_summary.get("n_samples_completed") or len(sample_records))
    n_ntcs = int(batch_summary.get("n_ntcs") or 0)
    batch_inc = bool(batch_summary.get("batch_incomplete", provenance.batch_incomplete))
    ctrl_inc = bool(batch_summary.get("controls_incomplete", False))
    missing = list(batch_summary.get("missing_or_failed_samples") or [])
    coi_mm = list(batch_summary.get("coi_mismatches") or [])
    sex_mm = list(batch_summary.get("sex_discordances") or [])
    q_counts = dict(batch_summary.get("quarantined_counts") or {})

    has_alert = batch_inc or ctrl_inc or bool(missing) or bool(coi_mm) or bool(sex_mm)
    alert_parts: list[str] = []
    if batch_inc:
        alert_parts.append(f"Batch incomplete ({n_comp}/{n_exp} completed)")
    if ctrl_inc:
        alert_parts.append("Controls incomplete (NTC missing or failed)")
    if missing:
        alert_parts.append("Missing/failed samples: " + ", ".join(str(x) for x in missing))
    if coi_mm:
        alert_parts.append("COI mismatches: " + ", ".join(str(x) for x in coi_mm))
    if sex_mm:
        alert_parts.append("Sex discordances: " + ", ".join(str(x) for x in sex_mm))

    if has_alert:
        banner_cls = (
            "pd-banner pd-banner-crit"
            if (batch_inc or ctrl_inc or coi_mm)
            else "pd-banner pd-banner-warn"
        )
        banner_html = (
            f'<div class="{banner_cls}" role="alert">'
            "<strong>Batch Completeness &amp; Cohort QC Alert:</strong> "
            + _esc("; ".join(alert_parts))
            + "</div>"
        )
    else:
        banner_html = (
            '<div class="pd-banner pd-banner-ok" role="status">'
            "<strong>Batch QC Status:</strong> All expected samples completed with concordant COI/sex checks and controls."
            "</div>"
        )

    total_viruses = sum(
        1
        for t in taxa_records
        if t.get("kg") == "viruses"
        and (
            int(t["n_clean"]) > 0
            if "n_clean" in t
            else int(t.get("n_pos", 0)) > int(t.get("n_quar", 0))
        )
    )
    total_t1 = sum(int(s.get("n_t1") or 0) for s in sample_records)
    total_path = sum(int(s.get("n_path") or 0) for s in sample_records)
    ribo_fails = sum(1 for s in sample_records if s.get("ribo_s") == "FAIL")
    total_quar = sum(int(s.get("n_quar") or 0) for s in sample_records)

    kitome_count = sum(int(v) for k, v in q_counts.items() if "KITOME" in str(k))
    clonal_count = sum(int(v) for k, v in q_counts.items() if "CLONAL" in str(k))
    hop_count = sum(int(v) for k, v in q_counts.items() if "INDEX_HOP" in str(k))
    other_q_count = max(
        0, sum(int(v) for v in q_counts.values()) - kitome_count - clonal_count - hop_count
    )

    payload = {
        "v": "2.0",
        "batch": {
            "bid": bid,
            "mode": mode,
            "bi": batch_inc,
            "ci": ctrl_inc,
            "n_exp": n_exp,
            "n_comp": n_comp,
            "n_ntcs": n_ntcs,
            "missing": missing,
            "coi_mm": coi_mm,
            "sex_mm": sex_mm,
            "q_counts": q_counts,
        },
        "prov": {
            "sv": provenance.schema_version,
            "mid": provenance.manifest_id,
            "sha": provenance.manifest_sha256[:12],
            "utc": provenance.created_utc,
        },
        "samples": list(sample_records),
        "taxa": list(taxa_records),
        "matrix": list(matrix_cells),
        "events": events,
    }

    css_text = load_template_asset("sample_report.css")
    js_text = load_template_asset("cohort_report.js")
    json_str = safe_json_dumps(payload)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Pathogen-Disco Cohort Dashboard — {_esc(bid)}</title>
  <style>
{css_text}
  </style>
</head>
<body>
  <header class="pd-header">
    <div>
      <h1>Pathogen-Disco Cohort Dashboard: {_esc(bid)}</h1>
      <div class="pd-pills">
        <span class="pd-pill">Mode: {_esc(mode)}</span>
        <span class="pd-pill">Samples: {_esc(n_comp)} / {_esc(n_exp)}</span>
        <span class="pd-pill">NTC Controls: {_esc(n_ntcs)}</span>
        <span class="pd-pill">Manifest: {_esc(provenance.manifest_id or "default")} ({_esc(provenance.manifest_sha256[:12])})</span>
      </div>
    </div>
    <div class="pd-header-actions">
      <button type="button" class="pd-btn" id="pd-btn-print">Print / PDF</button>
    </div>
  </header>

  {banner_html}

  <section class="pd-bento" aria-label="Cohort KPIs">
    <div class="pd-kpi">
      <div class="pd-kpi-title">1. Samples &amp; Controls</div>
      <div class="pd-kpi-val">{_esc(n_comp)} / {_esc(n_exp)}</div>
      <div class="pd-kpi-sub">NTCs: {_esc(n_ntcs)} | Controls incomplete: {_esc(ctrl_inc)}</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">2. Viral Taxa &amp; Tier-1</div>
      <div class="pd-kpi-val">{_esc(total_viruses)}</div>
      <div class="pd-kpi-sub">Distinct viral taxa | Tier-1 alerts: {_esc(total_t1)}</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">3. Actionable Pathogens</div>
      <div class="pd-kpi-val">{_esc(total_path)}</div>
      <div class="pd-kpi-sub">Total actionable pathogen calls across cohort</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">4. COI &amp; Sex Alerts</div>
      <div class="pd-kpi-val">{_esc(len(coi_mm) + len(sex_mm))}</div>
      <div class="pd-kpi-sub">COI mismatches: {_esc(len(coi_mm))} | Sex discordances: {_esc(len(sex_mm))}</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">5. Ribo / Depth QC</div>
      <div class="pd-kpi-val">{_esc(ribo_fails)}</div>
      <div class="pd-kpi-sub">Samples with ribo-depletion FAIL status</div>
    </div>
    <div class="pd-kpi">
      <div class="pd-kpi-title">6. Quarantined Calls</div>
      <div class="pd-kpi-val">{_esc(total_quar)}</div>
      <div class="pd-kpi-sub">Kitome: {_esc(kitome_count)} | Clonal: {_esc(clonal_count)} | Hop: {_esc(hop_count)} | Other: {_esc(other_q_count)}</div>
    </div>
  </section>

  <section>
    <h2>Cohort Sample QC Matrix</h2>
    <div id="pd-cohort-matrix"></div>
  </section>

  <section>
    <h2>Virus &amp; Curated Pathogen Presence-Absence Heatmap</h2>
    <p class="muted">NTC controls are pinned on the left. Cell intensity scales with log10(RPM + 1). Click any detection to deep-link into the sample report.</p>
    <div id="pd-cohort-heatmap"></div>
  </section>

  <section>
    <h2>Cross-Sample Index-Hopping &amp; NTC-Kitome Controls Panel</h2>
    <div id="pd-cohort-controls"></div>
  </section>

  <footer>
    <strong>Provenance:</strong> Schema v{_esc(provenance.schema_version)} |
    Manifest: {_esc(provenance.manifest_id or "default")} ({_esc(provenance.manifest_sha256[:12])}...) |
    Batch Incomplete: {_esc(batch_inc)} |
    Created UTC: {_esc(provenance.created_utc)}
  </footer>

  <script id="pd-cohort-data" type="application/json">{json_str}</script>
  <script>
{js_text}
  </script>
</body>
</html>
"""


__all__ = [
    "load_template_asset",
    "render_cohort_html",
    "render_sample_html",
    "safe_json_dumps",
]
