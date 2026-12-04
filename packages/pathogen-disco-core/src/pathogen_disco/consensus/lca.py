"""Deterministic weighted TaxID-DAG LCA scoring and placement module (M3)."""

from __future__ import annotations

import math
import re
import statistics
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass, field

import polars as pl

from pathogen_disco.consensus.taxdump import (
    TaxDumpIndex,
    ancestor_path,
    canonical_species_taxid,
    classify_kingdom_group,
    is_descendant_or_equal,
    name_of,
    phylum_of,
    rank_of,
    resolve_taxid,
    strict_lca,
)
from pathogen_disco.schemas.config import InputType, RunConfig, RunMode
from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import (
    CompetingTaxon,
    ConfidenceTier,
    ContigDecisionRecord,
    EvidenceBasis,
    KingdomGroup,
    QuarantineStatus,
    TaxIDResolutionStatus,
)

AMBIGUOUS_TITLE_RE = re.compile(
    r"\b(?:uncultured|unclassified|environmental\s+sample|metagenome|hypothetical\s+protein|partial)\b",
    re.IGNORECASE,
)

VECTOR_TITLE_RE = re.compile(
    r"\b(?:cloning|expression|shuttle)\s+(?:vector|plasmid)\b"
    r"|\bsynthetic\s+construct\b"
    r"|\bartificial\s+sequence\b"
    r"|\bexpression\s+vector\b"
    r"|\bcloning\s+vector\b"
    r"|\bpatent\s+vector\b"
    r"|\bpatent(?:\s+[A-Za-z0-9_-]+){1,4}\s+vector\b"
    r"|\bsequence\s+\d+\s+from\s+patent\b.*\bvector\b"
    r"|\bpcdna\d*\b",
    re.IGNORECASE,
)

SPIKEIN_TAXIDS: frozenset[int] = frozenset({10847, 2844188})
SYNTHETIC_TAXIDS: frozenset[int] = frozenset({32630, 81077, 28384})
SPIKEIN_ACC_RE = re.compile(r"(?:^|\|)(?:NC_001422(?:\.\d+)?|ERCC[-_]\d{4,})", re.IGNORECASE)
SPIKEIN_TITLE_RE = re.compile(
    r"\b(?:"
    r"phix\s*174"
    r"|ercc[-_]0*\d{4,}"
    r"|ercc[-_\s]+\d+\s+(?:control|rna|spike-?in)"
    r"|ercc\s+(?:control|rna|spike-?in)"
    r"|(?:rna|external\s+rna|microarray)\s+spike-?in"
    r"|spike-?in\s+(?:control|microarray|rna)"
    r")\b",
    re.IGNORECASE,
)

_ACC_DB_PREFIXES: frozenset[str] = frozenset(
    {"GI", "EMB", "GB", "DBJ", "REF", "TPG", "TPE", "TPD", "PIR", "SP", "TR", "GNL", "LCL", "PRF", "PDB", "BBA"}
)
_ACC_VERSION_RE = re.compile(r"^([A-Z0-9_]{4,})\.\d+$")


def accession_tokens(raw: str) -> set[str]:
    """Extract normalized accession tokens (handling pipe-delimited BLAST sseqids & versionless stems)."""
    cleaned = raw.strip().upper()
    if not cleaned:
        return set()
    tokens: set[str] = {cleaned}
    for part in cleaned.split("|"):
        tok = part.strip()
        if not tok or tok in _ACC_DB_PREFIXES or tok.isdigit():
            continue
        tokens.add(tok)
        ver_match = _ACC_VERSION_RE.match(tok)
        if ver_match is not None:
            tokens.add(ver_match.group(1))
    return tokens


def normalize_blocked_accessions(raw_accessions: Sequence[str] | frozenset[str] | set[str]) -> frozenset[str]:
    """Expand raw blocklist accessions into normalized match tokens."""
    out: set[str] = set()
    for acc in raw_accessions:
        out.update(accession_tokens(str(acc)))
    return frozenset(out)


def hit_matches_blocklist(sseqid: str, blocked_tokens: frozenset[str]) -> bool:
    """Return True if any normalized token of sseqid is present in blocked_tokens."""
    if not blocked_tokens:
        return False
    return bool(accession_tokens(sseqid) & blocked_tokens)


@dataclass(frozen=True, slots=True)
class RawHSP:
    """Normalized alignment HSP before multi-HSP merging."""

    qseqid: str
    contig_id: str
    modality: str  # "nt" | "nr"
    qlen_raw: int
    qlen_nt: int
    sseqid: str
    stitle: str
    pident: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    canonical_staxids: str
    parsed_taxids: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class MergedHit:
    """Non-redundant merged hit per (qseqid, sseqid) pair."""

    qseqid: str
    contig_id: str
    modality: str
    qlen_raw: int
    qlen_nt: int
    sseqid: str
    stitle: str
    pident: float
    aln_len: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    S_nr: float
    qcov_nr: float
    canonical_staxids: str
    parsed_taxids: tuple[int, ...]
    w_hygiene: float
    W_hit: float
    intervals: tuple[tuple[int, int, float], ...]


@dataclass(slots=True)
class ModalityPlacement:
    """Weighted TaxID-DAG placement summary for one modality on a contig or ORF."""

    modality: str
    best_taxid: int | None
    best_name: str
    best_rank: str
    kingdom_group: KingdomGroup
    resolution_status: TaxIDResolutionStatus
    support_fraction: float
    best_bitscore: float
    best_pident: float
    median_pident: float
    median_qcov: float
    best_qcov_nr: float
    bits_per_kbp_nt: float
    hit_count: int
    competing_taxa: list[CompetingTaxon] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    decision_trace: list[str] = field(default_factory=list)
    h_near_hits: list[MergedHit] = field(default_factory=list)
    all_valid_hits: list[MergedHit] = field(default_factory=list)
    top_deleted_taxid: int | None = None
    unresolved_top_weight: float = 0.0
    total_weight: float = 0.0
    species_weights: dict[int, float] = field(default_factory=dict)
    species_best_bitscore: dict[int, float] = field(default_factory=dict)
    h_near_species_phyla: set[int] = field(default_factory=set)
    draft_gca_only: bool = False
    strong_nt: bool = False
    n_distinct_orfs: int = 0
    top_accession: str | None = None
    top_title: str | None = None


def parse_and_canonicalize_staxids(raw: object) -> tuple[str, tuple[int, ...]]:
    """Parse semicolon/comma-separated staxids and canonicalize token order deterministically."""
    if raw is None:
        return ("", ())
    text = str(raw).strip()
    if not text or text.lower() in {"na", "nan", "none", "null", "n/a", "-"}:
        return ("", ())
    parsed: list[int] = []
    for tok in text.replace(",", ";").split(";"):
        cleaned = tok.strip()
        if not cleaned:
            continue
        try:
            val = int(cleaned)
        except ValueError:
            continue
        if val not in parsed:
            parsed.append(val)
    parsed_sorted = sorted(parsed)
    return (";".join(str(v) for v in parsed_sorted), tuple(parsed_sorted))


def infer_parent_contig(qseqid: str, orf_to_contig: dict[str, str] | None = None) -> str:
    """Resolve parent contig ID from orf_map or standard <contig>_<orf_num> suffix."""
    if orf_to_contig is not None and qseqid in orf_to_contig:
        return orf_to_contig[qseqid]
    if "_" in qseqid:
        prefix, suffix = qseqid.rsplit("_", 1)
        if suffix.isdigit():
            return prefix
    return qseqid


def hit_sort_key(hit: MergedHit) -> tuple[object, ...]:
    """Canonical chunk-invariant sort key for merged hits."""
    return (
        -round(hit.S_nr, 6),
        hit.evalue,
        -round(hit.pident, 6),
        -hit.aln_len,
        hit.qstart,
        -hit.qend,
        hit.sstart,
        -hit.send,
        hit.sseqid,
        hit.canonical_staxids,
        hit.qseqid,
    )


def compute_hygiene_weight(stitle: str, config: RunConfig) -> float:
    """Return strictly positive hygiene weight w_hygiene in (0, 1]."""
    if AMBIGUOUS_TITLE_RE.search(stitle):
        return config.w_ambiguous
    return 1.0


def merge_multi_hsp_hits(
    df: pl.DataFrame | None,
    *,
    modality: str,
    config: RunConfig,
    orf_to_contig: dict[str, str] | None = None,
    orf_nt_lengths: dict[str, int] | None = None,
) -> list[MergedHit]:
    """Merge multi-HSP alignments per (qseqid, sseqid) non-redundantly and sort deterministically."""
    if df is None or df.height == 0:
        return []

    qlen_col = "qlen" if modality == "nt" else "qlen_aa"
    grouped: dict[tuple[str, str], list[RawHSP]] = defaultdict(list)

    for row in df.iter_rows(named=True):
        qseqid = str(row["qseqid"])
        contig_id = qseqid if modality == "nt" else infer_parent_contig(qseqid, orf_to_contig)
        raw_qlen = row.get(qlen_col)
        raw_pident = row.get("pident")
        raw_length = row.get("length")
        raw_qstart = row.get("qstart")
        raw_qend = row.get("qend")
        raw_sstart = row.get("sstart")
        raw_send = row.get("send")
        raw_evalue = row.get("evalue")
        raw_bitscore = row.get("bitscore")
        if (
            raw_qlen is None
            or raw_pident is None
            or raw_length is None
            or raw_qstart is None
            or raw_qend is None
            or raw_sstart is None
            or raw_send is None
            or raw_evalue is None
            or raw_bitscore is None
        ):
            raise SchemaValidationError(
                f"Null numeric alignment field in {modality} hit for {qseqid!r}"
            )
        qlen_raw = int(raw_qlen)
        pident_val = float(raw_pident)
        evalue_val = float(raw_evalue)
        bitscore_val = float(raw_bitscore)
        if not (
            math.isfinite(pident_val) and math.isfinite(evalue_val) and math.isfinite(bitscore_val)
        ):
            raise SchemaValidationError(
                f"Non-finite alignment metric in {modality} hit for {qseqid!r}"
            )
        if modality == "nt":
            qlen_nt = qlen_raw
        else:
            qlen_nt = (
                orf_nt_lengths[qseqid]
                if orf_nt_lengths is not None and qseqid in orf_nt_lengths
                else 3 * qlen_raw
            )
        canon_tax, parsed_tax = parse_and_canonicalize_staxids(row.get("staxids"))
        qstart = int(raw_qstart)
        qend = int(raw_qend)
        if qstart > qend:
            qstart, qend = qend, qstart
        grouped[(qseqid, str(row["sseqid"]))].append(
            RawHSP(
                qseqid=qseqid,
                contig_id=contig_id,
                modality=modality,
                qlen_raw=qlen_raw,
                qlen_nt=qlen_nt,
                sseqid=str(row["sseqid"]),
                stitle=str(row.get("stitle") or ""),
                pident=pident_val,
                length=int(raw_length),
                qstart=qstart,
                qend=qend,
                sstart=int(raw_sstart),
                send=int(raw_send),
                evalue=evalue_val,
                bitscore=bitscore_val,
                canonical_staxids=canon_tax,
                parsed_taxids=parsed_tax,
            )
        )

    alpha_m = config.alpha_nt if modality == "nt" else config.alpha_nr
    merged_hits: list[MergedHit] = []

    for (_qseqid, _sseqid), hsps in grouped.items():
        hsps_sorted = sorted(
            hsps,
            key=lambda h: (
                h.qstart,
                h.qend,
                -h.bitscore,
                h.evalue,
                -h.pident,
                h.sstart,
                h.send,
                h.canonical_staxids,
            ),
        )
        clusters: list[list[RawHSP]] = []
        for hsp in hsps_sorted:
            if not clusters:
                clusters.append([hsp])
                continue
            prev_cluster_end = max(x.qend for x in clusters[-1])
            if hsp.qstart <= prev_cluster_end:
                clusters[-1].append(hsp)
            else:
                clusters.append([hsp])

        intervals: list[tuple[int, int, float]] = []
        union_bp = 0
        s_nr = 0.0
        weighted_pident_num = 0.0
        weighted_pident_den = 0.0
        tax_union: list[int] = []

        for cl in clusters:
            c_start = min(x.qstart for x in cl)
            c_end = max(x.qend for x in cl)
            c_len = max(1, c_end - c_start + 1)
            c_best_bits = max(x.bitscore for x in cl)
            best_hsp = max(cl, key=lambda x: (x.bitscore, x.pident, -x.evalue))
            intervals.append((c_start, c_end, c_best_bits))
            union_bp += c_len
            s_nr += c_best_bits
            weighted_pident_num += best_hsp.pident * c_len
            weighted_pident_den += c_len
            for x in cl:
                for tid in x.parsed_taxids:
                    if tid not in tax_union:
                        tax_union.append(tid)

        rep = max(hsps_sorted, key=lambda h: (h.bitscore, h.pident, -h.evalue))
        qlen_raw = rep.qlen_raw
        qcov_nr = min(1.0, union_bp / max(1, qlen_raw))
        pident_nr = weighted_pident_num / max(1.0, weighted_pident_den)
        evalue_nr = min(h.evalue for h in hsps_sorted)
        tax_sorted = tuple(sorted(tax_union))
        canon_tax = ";".join(str(t) for t in tax_sorted)
        w_hygiene = compute_hygiene_weight(rep.stitle, config)
        w_hit = s_nr * qcov_nr * ((pident_nr / 100.0) ** alpha_m) * w_hygiene

        merged_hits.append(
            MergedHit(
                qseqid=rep.qseqid,
                contig_id=rep.contig_id,
                modality=modality,
                qlen_raw=qlen_raw,
                qlen_nt=rep.qlen_nt,
                sseqid=rep.sseqid,
                stitle=rep.stitle,
                pident=pident_nr,
                aln_len=union_bp,
                qstart=min(h.qstart for h in hsps_sorted),
                qend=max(h.qend for h in hsps_sorted),
                sstart=rep.sstart,
                send=rep.send,
                evalue=evalue_nr,
                S_nr=s_nr,
                qcov_nr=qcov_nr,
                canonical_staxids=canon_tax,
                parsed_taxids=tax_sorted,
                w_hygiene=w_hygiene,
                W_hit=w_hit,
                intervals=tuple(intervals),
            )
        )

    merged_hits.sort(key=hit_sort_key)
    return merged_hits


def passes_quality_floor(hit: MergedHit, config: RunConfig) -> bool:
    """Check modality-specific alignment quality floors."""
    if not (
        math.isfinite(hit.evalue)
        and math.isfinite(hit.S_nr)
        and math.isfinite(hit.qcov_nr)
        and math.isfinite(hit.pident)
    ):
        return False
    if hit.modality == "nt":
        return (
            hit.evalue <= config.nt_min_evalue
            and hit.S_nr >= config.nt_min_bitscore
            and hit.aln_len >= config.nt_min_aln_len
            and hit.qcov_nr >= config.nt_min_qcov
        )
    return (
        hit.evalue <= config.nr_min_evalue
        and hit.S_nr >= config.nr_min_bitscore
        and hit.aln_len >= config.nr_min_aln_len
        and hit.qcov_nr >= config.nr_min_qcov
    )


def compute_length_scaled_delta_b(b_max: float, l_nt: int, config: RunConfig) -> float:
    """Track 3 Math Patch 3: Length-scaled bitscore tolerance window Delta_B."""
    if l_nt <= config.long_contig_bp:
        raw = max(config.delta_b_min, (1.0 - config.rho_short) * b_max)
        return min(config.delta_b_short_cap, raw)
    return max(config.delta_b_short_cap, (1.0 - config.rho_long) * b_max)


def _rank_support_threshold(rank: str, mode: RunMode, config: RunConfig) -> float:
    if rank in {"species", "subspecies", "strain", "serotype"}:
        return (
            config.clinical_support_species
            if mode == RunMode.CLINICAL
            else config.wildlife_support_species
        )
    if rank == "genus":
        return config.support_genus
    if rank in {"family", "order"}:
        return config.support_family
    if rank in {"class", "phylum", "kingdom"}:
        return config.support_higher_rank
    return config.support_domain


def _is_natural_bacterial_plasmid(hit: MergedHit, taxdump: TaxDumpIndex) -> bool:
    title_lower = hit.stitle.lower()
    if "plasmid" not in title_lower:
        return False
    if VECTOR_TITLE_RE.search(hit.stitle):
        return False
    resolved_tids: list[int] = []
    for raw_tid in hit.parsed_taxids:
        res_tid, _ = resolve_taxid(raw_tid, taxdump)
        if res_tid is not None:
            resolved_tids.append(res_tid)
    if any(t in SYNTHETIC_TAXIDS or t == 12908 for t in (*hit.parsed_taxids, *resolved_tids)):
        return False
    return any(
        classify_kingdom_group(res_tid, taxdump) == KingdomGroup.BACTERIA
        for res_tid in resolved_tids
    )


def _is_synthetic_or_vector_hit(hit: MergedHit, taxdump: TaxDumpIndex) -> bool:
    resolved_tids: list[int] = []
    for raw_tid in hit.parsed_taxids:
        res_tid, _ = resolve_taxid(raw_tid, taxdump)
        if res_tid is not None:
            resolved_tids.append(res_tid)
    all_tids = (*hit.parsed_taxids, *resolved_tids)
    has_syn_taxid = any(t in SYNTHETIC_TAXIDS for t in all_tids)
    has_unclassified_vector = 12908 in all_tids and VECTOR_TITLE_RE.search(hit.stitle) is not None
    has_vector_title = VECTOR_TITLE_RE.search(
        hit.stitle
    ) is not None and not _is_natural_bacterial_plasmid(hit, taxdump)
    return has_syn_taxid or has_unclassified_vector or has_vector_title


def _resolve_vector_hit_taxid(
    vector_hit: MergedHit | None,
    taxdump: TaxDumpIndex,
) -> tuple[int | None, str]:
    vec_tid: int | None = None
    if vector_hit is not None:
        for t in vector_hit.parsed_taxids:
            if t in SYNTHETIC_TAXIDS:
                vec_tid = t
                break
            res_t, _ = resolve_taxid(t, taxdump)
            if res_t is not None and res_t in SYNTHETIC_TAXIDS:
                vec_tid = res_t
                break
        if vec_tid is None and vector_hit.parsed_taxids:
            vec_tid, _ = resolve_taxid(vector_hit.parsed_taxids[0], taxdump)
    if vec_tid is None and 32630 in taxdump.nodes:
        vec_tid = 32630
    vec_name = name_of(vec_tid, taxdump) if vec_tid is not None else "synthetic construct"
    return (vec_tid, vec_name)


def _is_spikein_hit(hit: MergedHit) -> bool:
    return (
        bool(SPIKEIN_ACC_RE.search(hit.sseqid))
        or any(t in SPIKEIN_TAXIDS for t in hit.parsed_taxids)
        or bool(SPIKEIN_TITLE_RE.search(hit.stitle))
    )


def check_pre_quarantine(
    contig_hits: Sequence[MergedHit],
    *,
    taxdump: TaxDumpIndex,
    config: RunConfig,
    has_univec_hit: bool,
) -> tuple[str | None, int | None, str | None]:
    """Track 3 Math Patch 1: Pre-H_near spike-in and UniVec/synthetic vector quarantine."""
    if not contig_hits and not has_univec_hit:
        return (None, None, None)

    nt_hits = [h for h in contig_hits if h.modality == "nt"]
    nr_hits = [h for h in contig_hits if h.modality == "nr"]
    other_hits = [h for h in contig_hits if h.modality not in {"nt", "nr"}]
    active_hits = nt_hits if nt_hits else (nr_hits if nr_hits else other_hits)

    if active_hits:
        b_max_active = max(h.S_nr for h in active_hits)
        has_natural_protect_spikein = any(
            bool(h.parsed_taxids)
            and not _is_spikein_hit(h)
            and not _is_synthetic_or_vector_hit(h, taxdump)
            and h.S_nr >= config.synthetic_natural_protect_frac * b_max_active
            for h in active_hits
        )
        if not has_natural_protect_spikein:
            for hit in sorted(active_hits, key=hit_sort_key):
                if (
                    _is_spikein_hit(hit)
                    and hit.pident >= config.spikein_min_pident
                    and hit.S_nr >= config.synthetic_top_band_frac * b_max_active
                    and hit.qcov_nr >= 0.50
                ):
                    rep_tid = next((t for t in hit.parsed_taxids if t in SPIKEIN_TAXIDS), None)
                    if rep_tid is None and hit.parsed_taxids:
                        rep_tid, _ = resolve_taxid(hit.parsed_taxids[0], taxdump)
                    rep_name = (
                        name_of(rep_tid, taxdump) if rep_tid is not None else "PhiX174/ERCC spike-in"
                    )
                    return ("spikein", rep_tid, rep_name)

    if has_univec_hit:
        univec_vec_hit: MergedHit | None = None
        if active_hits:
            b_max_active = max(h.S_nr for h in active_hits)
            active_top = sorted(
                (h for h in active_hits if h.S_nr >= config.synthetic_top_band_frac * b_max_active),
                key=hit_sort_key,
            )
            univec_vec_hit = next(
                (h for h in active_top if _is_synthetic_or_vector_hit(h, taxdump)),
                None,
            )
        vec_tid, vec_name = _resolve_vector_hit_taxid(univec_vec_hit, taxdump)
        return ("vector", vec_tid, vec_name)

    if not active_hits:
        return (None, None, None)

    b_max = max(h.S_nr for h in active_hits)
    has_natural_protect = any(
        bool(h.parsed_taxids)
        and not _is_synthetic_or_vector_hit(h, taxdump)
        and h.S_nr >= config.synthetic_natural_protect_frac * b_max
        for h in active_hits
    )
    if has_natural_protect:
        return (None, None, None)

    top_band = sorted(
        (h for h in active_hits if h.S_nr >= config.synthetic_top_band_frac * b_max),
        key=hit_sort_key,
    )
    vector_hit = next(
        (h for h in top_band if _is_synthetic_or_vector_hit(h, taxdump)),
        None,
    )
    if vector_hit is not None:
        vec_tid, vec_name = _resolve_vector_hit_taxid(vector_hit, taxdump)
        return ("vector", vec_tid, vec_name)

    return (None, None, None)


def _is_draft_gca_accession(sseqid: str) -> bool:
    upper = sseqid.upper()
    return upper.startswith("GCA_") or "WGS" in upper


def _is_complete_refseq_accession(sseqid: str) -> bool:
    upper = sseqid.upper()
    return upper.startswith(("NC_", "NZ_CP", "GCF_", "AC_", "CP"))


def place_modality_hits(
    hits: Sequence[MergedHit],
    *,
    modality: str,
    taxdump: TaxDumpIndex,
    mode: RunMode,
    config: RunConfig,
    blocked_accessions: frozenset[str] = frozenset(),
    orf_collapse_mode: bool = False,
    orf_lengths_aa: dict[str, int] | None = None,
) -> ModalityPlacement | None:
    """Score and place hits on the TaxID DAG using Track 3 math patches 1-3."""
    blocked_tokens = (
        normalize_blocked_accessions(blocked_accessions) if blocked_accessions else frozenset()
    )
    valid_hits = [
        h
        for h in hits
        if not hit_matches_blocklist(h.sseqid, blocked_tokens) and passes_quality_floor(h, config)
    ]
    if not valid_hits:
        return None

    valid_hits.sort(key=hit_sort_key)

    if orf_collapse_mode:
        # Group per ORF, pick each ORF's weighted placement or top hits, and scale by log10(aa_len + 10)
        by_orf: dict[str, list[MergedHit]] = defaultdict(list)
        for h in valid_hits:
            by_orf[h.qseqid].append(h)

        orf_weights_by_species: dict[int, float] = defaultdict(float)
        orf_species_best_bits: dict[int, float] = {}
        orf_species_best_pident: dict[int, float] = {}
        orf_species_rep_sseqid: dict[int, str] = {}
        orf_species_phyla: set[int] = set()
        warnings: list[str] = []
        trace: list[str] = []
        top_deleted_tid: int | None = None
        unresolved_weight = 0.0
        h_near_all: list[MergedHit] = []
        orf_placed_taxids: list[int] = []

        for orf_id in sorted(by_orf):
            orf_hits = by_orf[orf_id]
            sub = place_modality_hits(
                orf_hits,
                modality="nr",
                taxdump=taxdump,
                mode=mode,
                config=config,
                blocked_accessions=frozenset(),
                orf_collapse_mode=False,
            )
            if sub is None:
                continue
            h_near_all.extend(sub.h_near_hits)
            orf_species_phyla.update(sub.h_near_species_phyla)
            for w in sub.warnings:
                if w not in warnings:
                    warnings.append(w)
            for tr in sub.decision_trace:
                if tr not in trace:
                    trace.append(tr)
            if top_deleted_tid is None and sub.top_deleted_taxid is not None:
                top_deleted_tid = sub.top_deleted_taxid

            aa_len = (
                orf_lengths_aa[orf_id]
                if orf_lengths_aa is not None and orf_id in orf_lengths_aa
                else orf_hits[0].qlen_raw
            )
            scale = math.log10(max(1, aa_len) + 10.0)

            if sub.species_weights:
                top_sp_w = max(sub.species_weights.values())
                for sp_tid, sp_w in sub.species_weights.items():
                    orf_w = sp_w * scale
                    orf_weights_by_species[sp_tid] += orf_w
                    bits = sub.species_best_bitscore.get(sp_tid, 0.0)
                    if bits > orf_species_best_bits.get(sp_tid, -1.0):
                        orf_species_best_bits[sp_tid] = bits
                for h in sub.h_near_hits:
                    for raw_tid in h.parsed_taxids:
                        res_tid, _ = resolve_taxid(raw_tid, taxdump)
                        if res_tid is None:
                            continue
                        sp = canonical_species_taxid(res_tid, taxdump)
                        if h.pident > orf_species_best_pident.get(sp, -1.0):
                            orf_species_best_pident[sp] = h.pident
                        if sp not in orf_species_rep_sseqid:
                            orf_species_rep_sseqid[sp] = h.sseqid
                if sub.best_taxid is not None:
                    orf_placed_taxids.append(sub.best_taxid)
                _ = top_sp_w
            unresolved_weight += sub.unresolved_top_weight * scale

        b_max = max(h.S_nr for h in valid_hits)
        rep_hit = valid_hits[0]
        bits_per_kbp_nt = round(rep_hit.S_nr / max(0.001, rep_hit.qlen_nt / 1000.0), 2)
        pidents = [h.pident for h in (h_near_all or valid_hits)]
        qcovs = [h.qcov_nr for h in (h_near_all or valid_hits)]
        total_w = sum(orf_weights_by_species.values()) + unresolved_weight

        if total_w <= 0.0 or not orf_weights_by_species:
            return ModalityPlacement(
                modality="nr",
                best_taxid=None,
                best_name=f"Unresolved Taxon ({top_deleted_tid})"
                if top_deleted_tid
                else "Unresolved Taxon",
                best_rank="none",
                kingdom_group=KingdomGroup.UNCLASSIFIED,
                resolution_status=(
                    TaxIDResolutionStatus.DELETED
                    if top_deleted_tid is not None
                    else TaxIDResolutionStatus.MISSING_OR_ZERO
                ),
                support_fraction=0.0,
                best_bitscore=b_max,
                best_pident=rep_hit.pident,
                median_pident=statistics.median(pidents),
                median_qcov=statistics.median(qcovs),
                best_qcov_nr=rep_hit.qcov_nr,
                bits_per_kbp_nt=bits_per_kbp_nt,
                hit_count=len(h_near_all or valid_hits),
                warnings=warnings,
                decision_trace=trace,
                h_near_hits=h_near_all,
                all_valid_hits=valid_hits,
                top_deleted_taxid=top_deleted_tid,
                unresolved_top_weight=unresolved_weight,
                total_weight=total_w,
                n_distinct_orfs=len(by_orf),
                top_accession=rep_hit.sseqid,
                top_title=rep_hit.stitle,
            )

        best_node, best_support, competing = _select_lca_node(
            species_weights=orf_weights_by_species,
            species_best_bits=orf_species_best_bits,
            species_best_pident=orf_species_best_pident,
            species_rep_sseqid=orf_species_rep_sseqid,
            exact_tie_species=set(),
            total_weight=total_w,
            b_max=b_max,
            modality="nr",
            taxdump=taxdump,
            mode=mode,
            config=config,
            orf_thresholds=True,
        )

        if best_node is None:
            return ModalityPlacement(
                modality="nr",
                best_taxid=None,
                best_name=f"Unresolved Taxon ({top_deleted_tid})"
                if top_deleted_tid
                else "Unresolved Taxon",
                best_rank="none",
                kingdom_group=KingdomGroup.UNCLASSIFIED,
                resolution_status=(
                    TaxIDResolutionStatus.DELETED
                    if top_deleted_tid is not None
                    else TaxIDResolutionStatus.MISSING_OR_ZERO
                ),
                support_fraction=0.0,
                best_bitscore=b_max,
                best_pident=rep_hit.pident,
                median_pident=statistics.median(pidents),
                median_qcov=statistics.median(qcovs),
                best_qcov_nr=rep_hit.qcov_nr,
                bits_per_kbp_nt=bits_per_kbp_nt,
                hit_count=len(h_near_all),
                competing_taxa=competing,
                warnings=warnings,
                decision_trace=trace,
                h_near_hits=h_near_all,
                all_valid_hits=valid_hits,
                top_deleted_taxid=top_deleted_tid,
                unresolved_top_weight=unresolved_weight,
                total_weight=total_w,
                species_weights=dict(orf_weights_by_species),
                species_best_bitscore=orf_species_best_bits,
                h_near_species_phyla=orf_species_phyla,
                n_distinct_orfs=len(by_orf),
                top_accession=rep_hit.sseqid,
                top_title=rep_hit.stitle,
            )

        res_status = (
            TaxIDResolutionStatus.MERGED
            if "merged_taxid_resolved" in warnings
            else TaxIDResolutionStatus.ACTIVE
        )
        return ModalityPlacement(
            modality="nr",
            best_taxid=best_node,
            best_name=name_of(best_node, taxdump),
            best_rank=rank_of(best_node, taxdump),
            kingdom_group=classify_kingdom_group(best_node, taxdump),
            resolution_status=res_status,
            support_fraction=best_support,
            best_bitscore=b_max,
            best_pident=rep_hit.pident,
            median_pident=statistics.median(pidents),
            median_qcov=statistics.median(qcovs),
            best_qcov_nr=rep_hit.qcov_nr,
            bits_per_kbp_nt=bits_per_kbp_nt,
            hit_count=len(h_near_all),
            competing_taxa=competing,
            warnings=warnings,
            decision_trace=trace,
            h_near_hits=h_near_all,
            all_valid_hits=valid_hits,
            top_deleted_taxid=top_deleted_tid,
            unresolved_top_weight=unresolved_weight,
            total_weight=total_w,
            species_weights=dict(orf_weights_by_species),
            species_best_bitscore=orf_species_best_bits,
            h_near_species_phyla=orf_species_phyla,
            n_distinct_orfs=len(by_orf),
            top_accession=rep_hit.sseqid,
            top_title=rep_hit.stitle,
        )

    # Single-query / contig-level placement
    b_max = max(h.S_nr for h in valid_hits)
    l_nt = max(h.qlen_nt for h in valid_hits)
    delta_b = compute_length_scaled_delta_b(b_max, l_nt, config)
    h_near = [h for h in valid_hits if h.S_nr >= b_max - delta_b]
    h_near.sort(key=hit_sort_key)

    species_weights: dict[int, float] = {}
    species_best_bits: dict[int, float] = {}
    species_best_pident: dict[int, float] = {}
    species_rep_sseqid: dict[int, str] = {}
    exact_tie_species: set[int] = set()
    h_near_phyla: set[int] = set()
    warnings = []
    trace = []
    unresolved_top_weight = 0.0
    top_deleted_tid = None
    saw_merged = False

    for hit in h_near:
        is_top_band = (
            hit.S_nr >= config.synthetic_top_band_frac * b_max
            or hit.S_nr >= config.exact_tie_rel_bitscore * b_max
        )
        is_exact_tie = hit.S_nr >= config.exact_tie_rel_bitscore * b_max
        tokens = hit.parsed_taxids
        if not tokens:
            unresolved_top_weight += hit.W_hit
            if is_top_band and "deleted_or_missing_taxid_in_top_hit" not in warnings:
                warnings.append("deleted_or_missing_taxid_in_top_hit")
                trace.append("TAXID_MISSING_OR_ZERO")
            continue

        k_raw = len(tokens)
        share = hit.W_hit / float(k_raw)
        for raw_tid in tokens:
            res_tid, res_status = resolve_taxid(raw_tid, taxdump)
            if res_tid is None or res_status in {
                TaxIDResolutionStatus.DELETED,
                TaxIDResolutionStatus.MISSING_OR_ZERO,
            }:
                unresolved_top_weight += share
                if is_top_band:
                    if top_deleted_tid is None and res_status == TaxIDResolutionStatus.DELETED:
                        top_deleted_tid = raw_tid
                    if "deleted_or_missing_taxid_in_top_hit" not in warnings:
                        warnings.append("deleted_or_missing_taxid_in_top_hit")
                    tag = (
                        f"TAXID_DELETED:{raw_tid}"
                        if res_status == TaxIDResolutionStatus.DELETED
                        else f"TAXID_MISSING:{raw_tid}"
                    )
                    if tag not in trace:
                        trace.append(tag)
                    if "STALE_TAXDUMP_WARNING" not in trace:
                        trace.append("STALE_TAXDUMP_WARNING")
                continue

            if res_status == TaxIDResolutionStatus.MERGED:
                saw_merged = True
                redir = f"TAXID_REDIRECTED:{raw_tid}->{res_tid}"
                if redir not in trace:
                    trace.append(redir)
                if "merged_taxid_resolved" not in warnings:
                    warnings.append("merged_taxid_resolved")

            canon_tid = canonical_species_taxid(res_tid, taxdump)
            if share > species_weights.get(canon_tid, 0.0):
                species_weights[canon_tid] = share
            if hit.S_nr > species_best_bits.get(canon_tid, -1.0):
                species_best_bits[canon_tid] = hit.S_nr
                species_rep_sseqid[canon_tid] = hit.sseqid
            if hit.pident > species_best_pident.get(canon_tid, -1.0):
                species_best_pident[canon_tid] = hit.pident
            if is_exact_tie:
                exact_tie_species.add(canon_tid)
            phy = phylum_of(canon_tid, taxdump)
            if phy is not None:
                h_near_phyla.add(phy)

    rep_hit = h_near[0]
    bits_per_kbp_nt = round(rep_hit.S_nr / max(0.001, rep_hit.qlen_nt / 1000.0), 2)
    pidents = [h.pident for h in h_near]
    qcovs = [h.qcov_nr for h in h_near]
    median_pident = statistics.median(pidents)
    median_qcov = statistics.median(qcovs)
    total_weight = sum(species_weights.values()) + unresolved_top_weight

    if total_weight <= 0.0 or not species_weights:
        return ModalityPlacement(
            modality=modality,
            best_taxid=None,
            best_name=f"Unresolved Taxon ({top_deleted_tid})"
            if top_deleted_tid
            else "Unresolved Taxon",
            best_rank="none",
            kingdom_group=KingdomGroup.UNCLASSIFIED,
            resolution_status=(
                TaxIDResolutionStatus.DELETED
                if top_deleted_tid is not None
                else TaxIDResolutionStatus.MISSING_OR_ZERO
            ),
            support_fraction=0.0,
            best_bitscore=b_max,
            best_pident=rep_hit.pident,
            median_pident=median_pident,
            median_qcov=median_qcov,
            best_qcov_nr=rep_hit.qcov_nr,
            bits_per_kbp_nt=bits_per_kbp_nt,
            hit_count=len(h_near),
            warnings=warnings,
            decision_trace=trace,
            h_near_hits=h_near,
            all_valid_hits=valid_hits,
            top_deleted_taxid=top_deleted_tid,
            unresolved_top_weight=unresolved_top_weight,
            total_weight=total_weight,
            n_distinct_orfs=1 if modality == "nr" else 0,
            top_accession=rep_hit.sseqid,
            top_title=rep_hit.stitle,
        )

    best_node, best_support, competing = _select_lca_node(
        species_weights=species_weights,
        species_best_bits=species_best_bits,
        species_best_pident=species_best_pident,
        species_rep_sseqid=species_rep_sseqid,
        exact_tie_species=exact_tie_species,
        total_weight=total_weight,
        b_max=b_max,
        modality=modality,
        taxdump=taxdump,
        mode=mode,
        config=config,
        orf_thresholds=False,
    )

    if best_node is None:
        return ModalityPlacement(
            modality=modality,
            best_taxid=None,
            best_name=f"Unresolved Taxon ({top_deleted_tid})"
            if top_deleted_tid
            else "Unresolved Taxon",
            best_rank="none",
            kingdom_group=KingdomGroup.UNCLASSIFIED,
            resolution_status=(
                TaxIDResolutionStatus.DELETED
                if top_deleted_tid is not None
                else TaxIDResolutionStatus.MISSING_OR_ZERO
            ),
            support_fraction=0.0,
            best_bitscore=b_max,
            best_pident=rep_hit.pident,
            median_pident=median_pident,
            median_qcov=median_qcov,
            best_qcov_nr=rep_hit.qcov_nr,
            bits_per_kbp_nt=bits_per_kbp_nt,
            hit_count=len(h_near),
            competing_taxa=competing,
            warnings=warnings,
            decision_trace=trace,
            h_near_hits=h_near,
            all_valid_hits=valid_hits,
            top_deleted_taxid=top_deleted_tid,
            unresolved_top_weight=unresolved_top_weight,
            total_weight=total_weight,
            species_weights=species_weights,
            species_best_bitscore=species_best_bits,
            h_near_species_phyla=h_near_phyla,
            n_distinct_orfs=1 if modality == "nr" else 0,
            top_accession=rep_hit.sseqid,
            top_title=rep_hit.stitle,
        )

    has_gca = any(_is_draft_gca_accession(h.sseqid) for h in h_near)
    has_refseq = any(_is_complete_refseq_accession(h.sseqid) for h in valid_hits)
    draft_gca_only = has_gca and not has_refseq

    strong_nt = (
        modality == "nt"
        and median_pident >= config.strong_nt_median_pident
        and median_qcov >= config.strong_nt_median_qcov
        and best_support >= config.strong_nt_support
    )
    res_status = TaxIDResolutionStatus.MERGED if saw_merged else TaxIDResolutionStatus.ACTIVE
    return ModalityPlacement(
        modality=modality,
        best_taxid=best_node,
        best_name=name_of(best_node, taxdump),
        best_rank=rank_of(best_node, taxdump),
        kingdom_group=classify_kingdom_group(best_node, taxdump),
        resolution_status=res_status,
        support_fraction=best_support,
        best_bitscore=b_max,
        best_pident=rep_hit.pident,
        median_pident=median_pident,
        median_qcov=median_qcov,
        best_qcov_nr=rep_hit.qcov_nr,
        bits_per_kbp_nt=bits_per_kbp_nt,
        hit_count=len(h_near),
        competing_taxa=competing,
        warnings=warnings,
        decision_trace=trace,
        h_near_hits=h_near,
        all_valid_hits=valid_hits,
        top_deleted_taxid=top_deleted_tid,
        unresolved_top_weight=unresolved_top_weight,
        total_weight=total_weight,
        species_weights=species_weights,
        species_best_bitscore=species_best_bits,
        h_near_species_phyla=h_near_phyla,
        draft_gca_only=draft_gca_only,
        strong_nt=strong_nt,
        n_distinct_orfs=1 if modality == "nr" else 0,
        top_accession=rep_hit.sseqid,
        top_title=rep_hit.stitle,
    )


def _select_lca_node(
    *,
    species_weights: dict[int, float],
    species_best_bits: dict[int, float],
    species_best_pident: dict[int, float],
    species_rep_sseqid: dict[int, str],
    exact_tie_species: set[int],
    total_weight: float,
    b_max: float,
    modality: str,
    taxdump: TaxDumpIndex,
    mode: RunMode,
    config: RunConfig,
    orf_thresholds: bool = False,
) -> tuple[int | None, float, list[CompetingTaxon]]:
    node_support: dict[int, float] = defaultdict(float)
    for sp_tid, weight in species_weights.items():
        for anc in ancestor_path(sp_tid, taxdump):
            node_support[anc] += weight / total_weight

    cap_nodes: list[int] = []
    if len(exact_tie_species) > 1:
        tie_lca = strict_lca(exact_tie_species, taxdump)
        if tie_lca is not None:
            cap_nodes.append(tie_lca)

    min_delta = max(
        config.min_delta_bitscore_runner_up_abs,
        config.min_delta_bitscore_runner_up_frac * b_max,
    )
    close_species = [
        sp
        for sp, bits in species_best_bits.items()
        if (b_max - bits) < min_delta and species_weights.get(sp, 0.0) > 0.0
    ]
    if len(close_species) > 1:
        margin_lca = strict_lca(close_species, taxdump)
        if margin_lca is not None:
            cap_nodes.append(margin_lca)

    candidates: list[tuple[int, float, int]] = []
    for node_id, support in node_support.items():
        node_rank = rank_of(node_id, taxdump)
        if orf_thresholds:
            if node_rank in {"species", "subspecies", "strain", "serotype"}:
                req = (
                    config.clinical_support_species
                    if mode == RunMode.CLINICAL
                    else config.wildlife_support_species
                )
            elif node_rank == "genus":
                req = 0.75
            elif node_rank in {"family", "order"}:
                req = 0.65
            else:
                req = 0.60
        else:
            req = _rank_support_threshold(node_rank, mode, config)

        if support + 1e-12 < req:
            continue

        if any(not is_descendant_or_equal(cap, node_id, taxdump) for cap in cap_nodes):
            continue

        if node_rank in {"species", "subspecies", "strain", "serotype"}:
            pident = species_best_pident.get(node_id, 0.0)
            if modality == "nt":
                min_pid = config.clinical_nt_pident if mode == RunMode.CLINICAL else 80.0
            else:
                min_pid = config.clinical_nr_pident if mode == RunMode.CLINICAL else 70.0
            if pident < min_pid:
                continue

        depth = len(ancestor_path(node_id, taxdump))
        candidates.append((depth, support, node_id))

    if not candidates:
        return (None, 0.0, [])

    candidates.sort(key=lambda item: (-item[0], -round(item[1], 9), item[2]))
    _, best_support, best_node = candidates[0]

    sorted_species = sorted(
        species_weights.keys(),
        key=lambda sp: (
            -round(species_best_bits.get(sp, 0.0), 6),
            -round(species_weights.get(sp, 0.0), 6),
            sp,
        ),
    )
    winner_sp = sorted_species[0] if sorted_species else best_node
    winner_bits = species_best_bits.get(winner_sp, b_max)
    winner_pid = species_best_pident.get(winner_sp, 0.0)

    competing: list[CompetingTaxon] = []
    for sp in sorted_species:
        if sp in (best_node, winner_sp):
            continue
        sp_bits = species_best_bits.get(sp, 0.0)
        sp_pid = species_best_pident.get(sp, 0.0)
        competing.append(
            CompetingTaxon(
                taxid=sp,
                scientific_name=name_of(sp, taxdump),
                rank=rank_of(sp, taxdump),
                support_fraction=round(species_weights[sp] / total_weight, 4),
                best_bitscore=round(sp_bits, 2),
                delta_bitscore_from_winner=round(winner_bits - sp_bits, 2),
                best_pident=round(sp_pid, 2),
                delta_pident_from_winner=round(winner_pid - sp_pid, 2),
                representative_sseqid=species_rep_sseqid.get(sp, ""),
            )
        )
        if len(competing) >= 3:
            break

    return (best_node, min(1.0, best_support), competing)


def score_and_place_hits(
    sample_id: str,
    mode: RunMode,
    input_type: InputType,
    taxdump: TaxDumpIndex,
    blast_df: pl.DataFrame | None = None,
    diamond_df: pl.DataFrame | None = None,
    config: RunConfig | None = None,
) -> list[ContigDecisionRecord]:
    """Score alignments and perform gap-safe weighted TaxID-DAG LCA placement (M3)."""
    cfg = config or RunConfig(mode=mode, input_type=input_type)
    nt_hits = merge_multi_hsp_hits(blast_df, modality="nt", config=cfg)
    nr_hits = merge_multi_hsp_hits(diamond_df, modality="nr", config=cfg)

    nt_by_contig: dict[str, list[MergedHit]] = defaultdict(list)
    nr_by_contig: dict[str, list[MergedHit]] = defaultdict(list)
    for h in nt_hits:
        nt_by_contig[h.contig_id].append(h)
    for h in nr_hits:
        nr_by_contig[h.contig_id].append(h)

    all_contigs = sorted(set(nt_by_contig) | set(nr_by_contig))
    records: list[ContigDecisionRecord] = []

    for cid in all_contigs:
        c_nt = nt_by_contig.get(cid, [])
        c_nr = nr_by_contig.get(cid, [])
        all_c = [*c_nt, *c_nr]
        contig_len = max((h.qlen_nt for h in all_c), default=0)

        pre_kind, pre_tid, pre_name = check_pre_quarantine(
            all_c, taxdump=taxdump, config=cfg, has_univec_hit=False
        )
        if pre_kind == "spikein":
            records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=0,
                    rpm_total_reads=0.0,
                    is_spikein_artifact=True,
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
            records.append(
                ContigDecisionRecord(
                    sample_id=sample_id,
                    contig_id=cid,
                    contig_len_bp=contig_len,
                    mapped_reads=0,
                    rpm_total_reads=0.0,
                    is_univec_vector_artifact=True,
                    amr_suppressed_vector=True,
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

        p_nt = (
            place_modality_hits(c_nt, modality="nt", taxdump=taxdump, mode=mode, config=cfg)
            if c_nt
            else None
        )
        p_nr = (
            place_modality_hits(
                c_nr, modality="nr", taxdump=taxdump, mode=mode, config=cfg, orf_collapse_mode=True
            )
            if c_nr
            else None
        )
        chosen = p_nt if p_nt is not None else p_nr
        if chosen is None:
            continue

        if (
            p_nt is not None
            and p_nr is not None
            and p_nt.best_taxid is not None
            and p_nr.best_taxid is not None
        ):
            if p_nt.strong_nt and is_descendant_or_equal(p_nt.best_taxid, p_nr.best_taxid, taxdump):
                chosen = p_nt
            elif (
                is_descendant_or_equal(p_nr.best_taxid, p_nt.best_taxid, taxdump)
                and not p_nt.strong_nt
            ):
                chosen = p_nr
            elif p_nt.best_taxid != p_nr.best_taxid:
                lca_tid = strict_lca([p_nt.best_taxid, p_nr.best_taxid], taxdump)
                if lca_tid is not None:
                    chosen = ModalityPlacement(
                        modality="multi",
                        best_taxid=lca_tid,
                        best_name=name_of(lca_tid, taxdump),
                        best_rank=rank_of(lca_tid, taxdump),
                        kingdom_group=classify_kingdom_group(lca_tid, taxdump),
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
                        warnings=list(dict.fromkeys([*p_nt.warnings, *p_nr.warnings])),
                        decision_trace=list(
                            dict.fromkeys([*p_nt.decision_trace, *p_nr.decision_trace])
                        ),
                        n_distinct_orfs=p_nr.n_distinct_orfs,
                        top_accession=p_nt.top_accession or p_nr.top_accession,
                        top_title=p_nt.top_title or p_nr.top_title,
                    )

        basis = (
            EvidenceBasis.CONTIG_MULTI_MODALITY
            if (p_nt is not None and p_nr is not None)
            else (
                EvidenceBasis.CONTIG_NT_ONLY if p_nt is not None else EvidenceBasis.CONTIG_NR_ONLY
            )
        )
        conf = (
            ConfidenceTier.LOW_CONFIDENCE_CANDIDATE
            if chosen.best_taxid is None
            else (
                ConfidenceTier.HIGH_CONFIDENCE
                if chosen.best_rank == "species" and chosen.support_fraction >= 0.85
                else ConfidenceTier.MODERATE_CONFIDENCE
            )
        )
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
        records.append(
            ContigDecisionRecord(
                sample_id=sample_id,
                contig_id=cid,
                contig_len_bp=contig_len,
                mapped_reads=0,
                rpm_total_reads=0.0,
                final_taxid=chosen.best_taxid,
                final_name=chosen.best_name,
                final_rank=chosen.best_rank,
                final_kingdom_group=chosen.kingdom_group,
                ictv_binomial=(
                    taxdump.ictv_binomials.get(chosen.best_taxid)
                    if chosen.best_taxid is not None
                    else None
                ),
                taxid_resolution_status=chosen.resolution_status,
                confidence_tier=conf,
                quarantine_status=QuarantineStatus.CLEAN,
                evidence_basis=basis,
                support_fraction=round(chosen.support_fraction, 4),
                nt_support_summary=nt_sum,
                nr_support_summary=nr_sum,
                competing_taxa=chosen.competing_taxa,
                decision_trace=chosen.decision_trace,
                warnings=chosen.warnings,
            )
        )

    return records


__all__ = [
    "AMBIGUOUS_TITLE_RE",
    "SPIKEIN_TAXIDS",
    "SYNTHETIC_TAXIDS",
    "VECTOR_TITLE_RE",
    "MergedHit",
    "ModalityPlacement",
    "accession_tokens",
    "check_pre_quarantine",
    "compute_hygiene_weight",
    "compute_length_scaled_delta_b",
    "hit_matches_blocklist",
    "hit_sort_key",
    "infer_parent_contig",
    "merge_multi_hsp_hits",
    "normalize_blocked_accessions",
    "parse_and_canonicalize_staxids",
    "passes_quality_floor",
    "place_modality_hits",
    "score_and_place_hits",
]
