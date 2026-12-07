"""CDD domain title parsing, per-ORF non-overlapping filtering, and taxon summarization."""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl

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
    r"(?:pfam00680|pf00680|cd01699|pfam00665|pf00665|pfam00336|pf00336|"
    r"pfam03175|pf03175|pfam00519|pf00519|pfam00705|pf00705|pfam06436|pf06436|pneumovirus_m2|"
    r"cd22649|cd21688|cd21732|"
    r"ps-ssrnav|corona_nucleoca|corona_s2|dicistroviridae_rdrp|rhv_like|flavi_e|"
    r"rdrp|rna_dep_rnapol|rna_dep_rnap|rna-dependent\s+rna\s+polymerase|"
    r"rt_rtv|rvt_1|(?<![a-z0-9])rve(?:_hiv(?:_1)?)?(?![a-z0-9])|"
    r"polbc_viral|dna_pol_b_2|large_t_ag|ppv_e1(?:_[nc])?|nph_ii|"
    r"dexsmc(?:_cov)?|dexhc_flavi_ns3|"
    r"(?<![a-z0-9])nsp\d+(?![a-z0-9])|(?<![a-z0-9])plpro(?![a-z0-9])|"
    r"(?<![a-z0-9])viral[-_]*(?:pol|rep)(?![a-z0-9])|"
    r"reverse[-_\s]+transcriptase|"
    r"nucleocapsid|capsid|helicase|polymerase|replicase|"
    r"(?<!p-)glycoprotein|envelope(?!\s+stress)|spike)",
    re.IGNORECASE,
)

NON_VIRAL_CELLULAR_CDD_RE = re.compile(
    r"(?<![a-z0-9])(?:"
    r"(?:non|anti)[-_\s]*vir(?:al|us|uses)|"
    r"dna[-_\s]+directed[-_\s]+rna[-_\s]+polymerases?|"
    r"dna[-_\s]+dependent[-_\s]+rna[-_\s]+polymerases?|"
    r"rna[-_\s]+polymerase[-_\s]+subunits?|"
    r"rna[-_\s]+polymerase[-_\s]+(?:sporulation[-_\s]+)?(?:sigma|factor)|"
    r"dna[-_\s]+polymerases?|"
    r"beta[-_\s]?lactamases?|"
    r"cell[-_\s]+envelopes?|"
    r"outer[-_\s]+membranes?|"
    r"dead(?:/(?:deah|h))?[-_\s]?box|"
    r"atp[-_\s]+dependent[-_\s]+(?:rna[-_\s]+|dna[-_\s]+)?helicases?|"
    r"dna[-_\s]+helicases?|"
    r"(?:dna|rna)(?:[-_\s]+(?:and|or)[-_\s]+|[-_\s]*/[-_\s]*)(?:dna|rna)[-_\s]+helicases?|"
    r"cog0513|srmb|"
    r"transposases?|"
    r"integrases?|"
    r"synaptic[-_\s]+vesicle[-_\s]+glycoproteins?|"
    r"p[-_\s]?glycoproteins?"
    r")(?![a-z0-9])",
    re.IGNORECASE,
)

_EXPLICIT_VIRAL_CONTEXT_RE = re.compile(
    r"(?<![a-z0-9])(?:"
    r"pha\d+|"
    r"(?!(?:anti|non)[-_\s]?vir(?:us|uses|idae|ales|inae|al)(?![a-z0-9]))"
    r"(?<!anti[-_\s])(?<!non[-_\s])(?:[a-z]*vir(?:us|uses|idae|ales|inae|al))|"
    r"(?:bacterio)?phages?|prophages?|"
    r"(?:alpha|beta|gamma|delta)?cov|sars|mers|hiv|"
    r"flavi|rdrp|rt_rtv|rvt_1|rve(?:_hiv(?:_1)?)?|"
    r"polbc_viral|dna_pol_b_2|large_t_ag|ppv_e1(?:_[nc])?|nph_ii|"
    r"cd22649|dexsmc(?:_cov)?|dexhc_flavi_ns3|"
    r"nsp\d+|plpro|ps-ssrnav|rhv_like|corona_nucleoca|"
    r"pfam00680|pf00680|pfam00665|pf00665|pfam00336|pf00336|"
    r"pfam03175|pf03175|pfam00519|pf00519|pfam00705|pf00705"
    r")(?![a-z0-9])",
    re.IGNORECASE,
)

_EXPLICIT_NON_VIRAL_PREFIX_RE = re.compile(
    r"(?<![a-z0-9])non[-_\s]*vir(?:al|us|uses)(?![a-z0-9])",
    re.IGNORECASE,
)

_HOUSEKEEPING_EXCLUSION_RE = re.compile(
    r"(?<![a-z0-9])(?:"
    r"ubiquitin[-_\s]+like|"
    r"cleaving[-_\s]+ubiquitin|"
    r"deubiquitin\w*|"
    r"(?:(?:papain|3c|chymotrypsin)[-_\s]+like|ubiquitin(?:[-_\s]+(?:specific|cleaving))?)[-_\s]+proteases?|"
    r"macro\s*domains?"
    r")(?![a-z0-9])",
    re.IGNORECASE,
)

_COG_CATEGORY_TAG_RE = re.compile(r"\[[^\]]+\]")
_SECONDARY_CLAUSE_SPLIT_RE = re.compile(r"(?<=;)\s+|(?<=[A-Za-z0-9)\]]{2}\.)\s+")

_PF_VERSION_SUFFIX_RE = re.compile(r"\.\d+$")

_PSSM_SSEQID_RE = re.compile(r"^(?:gnl\|CDD\|)?(\d+)$", re.IGNORECASE)
_CDD_ACC_RE = re.compile(
    r"^(?:cd|sd|cl|pfam|pf|smart|cog|kog|prk|tigr|chl|pln|ptz|pha|nf|load)\d+[a-z0-9_.-]*$",
    re.IGNORECASE,
)
_MISSING_TEXT_TOKENS: frozenset[str] = frozenset({"", "na", "n/a", "-", "none", "null"})


@dataclass(frozen=True, slots=True)
class CddIdEntry:
    """Single entry loaded from NCBI CDD cddid_all.tbl[.gz]."""

    pssm_id: int
    accession: str
    short_name: str
    description: str
    pssm_length: int | None = None


@dataclass(frozen=True, slots=True)
class ResolvedCddDomain:
    """Parsed and annotated CDD hit on an ORF."""

    qseqid: str
    qstart: int
    qend: int
    raw_sseqid: str
    pssm_id: int | None
    accession: str
    short_name: str
    description: str
    evalue: float
    bitscore: float
    pident: float
    is_housekeeping: bool = False
    is_viral_hallmark: bool = False

    @property
    def label(self) -> str:
        """Canonical `acc|short_name` label (falls back to `acc` if short_name empty/identical)."""
        if self.short_name and self.short_name.lower() != self.accession.lower():
            return f"{self.accession}|{self.short_name}"
        return self.accession


@dataclass(frozen=True, slots=True)
class TaxonCddSummary:
    """Deduplicated and prioritized CDD domain summary for a taxon."""

    hallmark_domains: list[str]
    total_unique_domains: int
    resolved_domains: list[ResolvedCddDomain]


def _parse_cdd_id_lines(handle: Iterable[str]) -> dict[int, CddIdEntry]:
    table: dict[int, CddIdEntry] = {}
    for raw_line in handle:
        line = raw_line.rstrip("\r\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        raw_pssm = parts[0].strip()
        if not raw_pssm.isdigit():
            continue
        pssm_id = int(raw_pssm)
        accession = parts[1].strip()
        short_name = parts[2].strip()
        description = parts[3].strip() if len(parts) >= 4 else ""
        pssm_length: int | None = None
        if len(parts) >= 5:
            raw_len = parts[4].strip()
            if raw_len.isdigit():
                pssm_length = int(raw_len)
        if not accession:
            continue
        table[pssm_id] = CddIdEntry(
            pssm_id=pssm_id,
            accession=accession,
            short_name=short_name,
            description=description,
            pssm_length=pssm_length,
        )
    return table


def load_cdd_id_table(path: Path) -> dict[int, CddIdEntry]:
    """Load NCBI CDD ``cddid_all.tbl`` or ``cddid_all.tbl.gz`` keyed by integer PSSM ID."""
    if not path.exists():
        raise FileNotFoundError(f"CDD ID table not found: {path}")
    if not path.is_file():
        raise ValueError(f"CDD ID table path is not a regular file: {path}")

    if path.suffix.lower() == ".gz":
        with gzip.open(path, mode="rt", encoding="utf-8", errors="replace") as handle:
            return _parse_cdd_id_lines(handle)
    with path.open(mode="r", encoding="utf-8", errors="replace") as handle:
        return _parse_cdd_id_lines(handle)


def _extract_pssm_id(sseqid: str) -> int | None:
    match = _PSSM_SSEQID_RE.fullmatch(sseqid.strip())
    if match is None:
        return None
    return int(match.group(1))


def parse_cdd_stitle(
    sseqid: str,
    stitle: str | None,
    *,
    cdd_id_map: Mapping[int, CddIdEntry] | None = None,
) -> tuple[int | None, str, str, str]:
    """Parse ``rpsblast`` ``sseqid`` and ``stitle`` into ``(pssm_id, accession, short_name, description)``."""
    raw_sseqid = sseqid.strip()
    pssm_id = _extract_pssm_id(raw_sseqid)
    cleaned_title = (stitle or "").strip()
    if cleaned_title.lower() in _MISSING_TEXT_TOKENS:
        cleaned_title = ""

    table_entry = (
        cdd_id_map.get(pssm_id) if (cdd_id_map is not None and pssm_id is not None) else None
    )

    if cleaned_title:
        parts = [part.strip() for part in cleaned_title.split(",", 2)]
        if len(parts) >= 2 and _CDD_ACC_RE.fullmatch(parts[0]):
            acc = parts[0]
            short_name = parts[1]
            desc = parts[2] if len(parts) == 3 else ""
            if not short_name and table_entry is not None:
                short_name = table_entry.short_name
            if not desc and table_entry is not None:
                desc = table_entry.description
            return (pssm_id, acc, short_name, desc)

        if table_entry is not None:
            acc = table_entry.accession
        elif raw_sseqid and pssm_id is None:
            acc = raw_sseqid
        elif pssm_id is not None:
            acc = f"CDD:{pssm_id}"
        else:
            acc = "UNKNOWN"

        if ":" in cleaned_title:
            prefix, rest = cleaned_title.split(":", 1)
            prefix_stripped = prefix.strip()
            if prefix_stripped and not any(ch.isspace() for ch in prefix_stripped):
                return (pssm_id, acc, prefix_stripped, rest.strip())

        if table_entry is not None:
            return (
                pssm_id,
                acc,
                table_entry.short_name,
                cleaned_title or table_entry.description,
            )

        tokens = cleaned_title.split()
        short_name = tokens[0] if len(tokens) == 1 else ""
        return (pssm_id, acc, short_name, cleaned_title)

    if table_entry is not None:
        return (pssm_id, table_entry.accession, table_entry.short_name, table_entry.description)

    if raw_sseqid and pssm_id is None:
        acc = raw_sseqid
    elif pssm_id is not None:
        acc = f"CDD:{pssm_id}"
    else:
        acc = "UNKNOWN"
    return (pssm_id, acc, "", "")


def _expanded_pfam_tokens(token: str) -> set[str]:
    upper = token.strip().upper()
    if not upper:
        return set()
    base = _PF_VERSION_SUFFIX_RE.sub("", upper)
    candidates = {upper, base}
    for tok in (upper, base):
        if tok.startswith("PF") and tok[2:].isdigit():
            candidates.add(f"PFAM{tok[2:]}")
        elif tok.startswith("PFAM") and tok[4:].isdigit():
            candidates.add(f"PF{tok[4:]}")
    return candidates


def _extract_primary_description(description: str) -> str:
    """Strip COG bracket tags and return the leading title clause before secondary sentences."""
    if not description:
        return ""
    without_tags = _COG_CATEGORY_TAG_RE.sub(" ", description).strip()
    if not without_tags:
        return ""
    return _SECONDARY_CLAUSE_SPLIT_RE.split(without_tags, maxsplit=1)[0].strip()


def is_housekeeping_cdd(
    accession: str,
    short_name: str = "",
    description: str = "",
    raw_sseqid: str = "",
) -> bool:
    """Return True if parsed CDD domain or title matches conserved cellular housekeeping markers."""
    tokens = (
        _expanded_pfam_tokens(accession)
        | _expanded_pfam_tokens(short_name)
        | _expanded_pfam_tokens(raw_sseqid)
    )
    if tokens & CONSERVED_HOUSEKEEPING_DOMAINS:
        return True

    primary_desc = _extract_primary_description(description)
    primary_text = " ".join(
        " ".join(part for part in (accession, short_name, primary_desc, raw_sseqid) if part).split()
    )
    if primary_text and _EXPLICIT_VIRAL_CONTEXT_RE.search(primary_text):
        return False

    title_text = " ".join(part for part in (short_name, primary_desc) if part).strip()
    if not title_text:
        return False
    if _HOUSEKEEPING_EXCLUSION_RE.search(title_text):
        return False
    return bool(HOUSEKEEPING_TITLE_RE.search(title_text))


def is_viral_hallmark_cdd(
    accession: str,
    short_name: str = "",
    description: str = "",
    raw_sseqid: str = "",
) -> bool:
    """Return True if parsed CDD domain or title matches viral hallmark domains."""
    if is_housekeeping_cdd(accession, short_name, description, raw_sseqid):
        return False
    primary_desc = _extract_primary_description(description)
    primary_text = " ".join(
        " ".join(part for part in (accession, short_name, primary_desc, raw_sseqid) if part).split()
    )
    if not primary_text:
        return False
    if _EXPLICIT_NON_VIRAL_PREFIX_RE.search(primary_text):
        return False
    has_explicit_viral = bool(_EXPLICIT_VIRAL_CONTEXT_RE.search(primary_text))
    if not has_explicit_viral and NON_VIRAL_CELLULAR_CDD_RE.search(primary_text):
        return False
    return bool(VIRAL_HALLMARK_CDD_RE.search(primary_text))


def filter_non_overlapping_cdd_per_orf(
    domains: Sequence[ResolvedCddDomain],
    *,
    overlap_threshold: float = 0.50,
) -> list[ResolvedCddDomain]:
    """Greedily retain highest-scoring non-overlapping CDD domains per ORF."""
    if not (0.0 < overlap_threshold <= 1.0):
        raise ValueError(f"overlap_threshold must be in (0.0, 1.0], got {overlap_threshold}")
    if not domains:
        return []

    by_orf: dict[str, list[ResolvedCddDomain]] = defaultdict(list)
    for dom in domains:
        by_orf[dom.qseqid].append(dom)

    kept_all: list[ResolvedCddDomain] = []
    for qseqid in sorted(by_orf):
        candidates = sorted(
            by_orf[qseqid],
            key=lambda d: (
                -d.bitscore,
                d.evalue,
                -d.pident,
                -(d.qend - d.qstart + 1),
                d.qstart,
                d.qend,
                d.accession,
                d.raw_sseqid,
            ),
        )
        kept_orf: list[ResolvedCddDomain] = []
        for cand in candidates:
            cand_len = max(1, cand.qend - cand.qstart + 1)
            overlaps = False
            for prev in kept_orf:
                ov = max(0, min(cand.qend, prev.qend) - max(cand.qstart, prev.qstart) + 1)
                if ov <= 0:
                    continue
                prev_len = max(1, prev.qend - prev.qstart + 1)
                min_len = max(1, min(cand_len, prev_len))
                if (ov / float(min_len)) >= overlap_threshold:
                    overlaps = True
                    break
            if not overlaps:
                kept_orf.append(cand)
        kept_all.extend(kept_orf)

    return kept_all


def resolve_cdd_hits(
    rows: Sequence[Mapping[str, Any]] | pl.DataFrame | None,
    *,
    overlap_threshold: float = 0.50,
    cdd_id_map: Mapping[int, CddIdEntry] | None = None,
) -> list[ResolvedCddDomain]:
    """Parse raw CDD outfmt-6 rows and apply greedy per-ORF non-overlapping filtering."""
    if rows is None:
        return []
    if isinstance(rows, pl.DataFrame):
        if rows.height == 0:
            return []
        row_iter: Sequence[Mapping[str, Any]] = rows.to_dicts()
    else:
        if len(rows) == 0:
            return []
        row_iter = rows

    resolved: list[ResolvedCddDomain] = []
    for row in row_iter:
        qseqid = str(row.get("qseqid") or "").strip()
        raw_qstart = row.get("qstart")
        raw_qend = row.get("qend")
        qstart = int(0 if raw_qstart is None else raw_qstart)
        qend = int(0 if raw_qend is None else raw_qend)
        if qstart > qend:
            qstart, qend = qend, qstart
        raw_sseqid = str(row.get("sseqid") or "").strip()
        raw_stitle = row.get("stitle")
        stitle_str = str(raw_stitle) if raw_stitle is not None else None
        raw_evalue = row.get("evalue")
        raw_bitscore = row.get("bitscore")
        raw_pident = row.get("pident")
        evalue = float(0.0 if raw_evalue is None else raw_evalue)
        bitscore = float(0.0 if raw_bitscore is None else raw_bitscore)
        pident = float(0.0 if raw_pident is None else raw_pident)

        pssm_id, acc, short_name, desc = parse_cdd_stitle(
            raw_sseqid,
            stitle_str,
            cdd_id_map=cdd_id_map,
        )
        resolved.append(
            ResolvedCddDomain(
                qseqid=qseqid,
                qstart=qstart,
                qend=qend,
                raw_sseqid=raw_sseqid,
                pssm_id=pssm_id,
                accession=acc,
                short_name=short_name,
                description=desc,
                evalue=evalue,
                bitscore=bitscore,
                pident=pident,
                is_housekeeping=is_housekeeping_cdd(acc, short_name, desc, raw_sseqid),
                is_viral_hallmark=is_viral_hallmark_cdd(acc, short_name, desc, raw_sseqid),
            )
        )

    return filter_non_overlapping_cdd_per_orf(resolved, overlap_threshold=overlap_threshold)


def summarize_taxon_cdd_domains(
    domains: Sequence[ResolvedCddDomain],
    *,
    is_viral: bool,
    viral_k: int = 15,
    other_k: int = 5,
) -> TaxonCddSummary:
    """Deduplicate domains per taxon and return prioritized top-K labels plus unique count."""
    if not domains:
        return TaxonCddSummary(hallmark_domains=[], total_unique_domains=0, resolved_domains=[])

    best_by_acc: dict[str, ResolvedCddDomain] = {}
    for dom in domains:
        key = dom.accession.upper()
        prev = best_by_acc.get(key)
        if prev is None:
            best_by_acc[key] = dom
            continue
        dom_rank = (0 if dom.is_viral_hallmark else 1, -dom.bitscore, dom.evalue, -dom.pident)
        prev_rank = (0 if prev.is_viral_hallmark else 1, -prev.bitscore, prev.evalue, -prev.pident)
        if dom_rank < prev_rank:
            best_by_acc[key] = dom

    unique_domains = sorted(
        best_by_acc.values(),
        key=lambda d: (
            0 if d.is_viral_hallmark else 1,
            -d.bitscore,
            d.evalue,
            d.accession.lower(),
            d.short_name.lower(),
        ),
    )
    total_unique = len(unique_domains)
    limit = max(0, viral_k if is_viral else other_k)
    hallmark_domains = [d.label for d in unique_domains[:limit]]
    return TaxonCddSummary(
        hallmark_domains=hallmark_domains,
        total_unique_domains=total_unique,
        resolved_domains=unique_domains,
    )


__all__ = [
    "CONSERVED_HOUSEKEEPING_DOMAINS",
    "HOUSEKEEPING_TITLE_RE",
    "NON_VIRAL_CELLULAR_CDD_RE",
    "VIRAL_HALLMARK_CDD_RE",
    "CddIdEntry",
    "ResolvedCddDomain",
    "TaxonCddSummary",
    "filter_non_overlapping_cdd_per_orf",
    "is_housekeeping_cdd",
    "is_viral_hallmark_cdd",
    "load_cdd_id_table",
    "parse_cdd_stitle",
    "resolve_cdd_hits",
    "summarize_taxon_cdd_domains",
]
