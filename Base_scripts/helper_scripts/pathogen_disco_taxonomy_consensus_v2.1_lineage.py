#!/usr/bin/env python3

"""
pathogen_disco_taxonomy_consensus_v2_lineage.py

Lineage-aware lightweight consensus classifier for assembled metagenomic contigs.

Inputs per sample:
  1. BLAST nt outfmt 6 table:
     qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids sskingdoms

  2. DIAMOND nr outfmt 6 table:
     qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids

  3. Clean ORF map TSV:
     orf_id prodigal_id parent_contig orf_number start end strand nt_length aa_length_est retained_for_diamond

  4. Taxonkit-derived taxonomy TSV:
     taxid domain phylum class order family genus species

Outputs:
  <out-prefix>.blastn.nt.contig_taxassign.tsv
  <out-prefix>.diamond.nr.orf_taxassign.tsv
  <out-prefix>.diamond.nr.contig_taxassign.tsv
  <out-prefix>.final.contig_taxassign.tsv

Core logic:
  - BLAST nt hits are resolved per contig using near-best-hit weighted taxonomic support.
  - DIAMOND hits are resolved per ORF using the same logic.
  - ORF-level protein assignments are collapsed to parent contigs using ORF-weighted lineage support.
  - Final contig assignments reconcile nt and protein calls using lineage-aware LCA/nesting logic.

This script deliberately avoids heavyweight taxonomy libraries. It assumes the taxonomy TSV
already provides ranked lineage names from taxonkit.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd


RANKS_BROAD_TO_SPECIFIC = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

RANKS_SPECIFIC_TO_BROAD = list(reversed(RANKS_BROAD_TO_SPECIFIC))

MISSING_TAXA = {"", "NA", "nan", "None", "none", "unclassified", "ambiguous"}

BAD_TITLE_TERMS = [
    "synthetic construct",
    "cloning vector",
    "expression vector",
    "patent",
    "vector",
    "plasmid",
]

AMBIGUOUS_TITLE_TERMS = [
    "uncultured",
    "unclassified",
    "environmental sample",
    "metagenome",
    "hypothetical protein",
    "partial",
]

VIRAL_OR_PHAGE_TERMS = [
    "phage",
    "virus",
    "viridae",
    "virinae",
    "caudoviricetes",
    "siphoviridae",
    "myoviridae",
    "podoviridae",
    "autographiviridae",
    "straboviridae",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Lineage-aware consensus classifier for BLAST nt + DIAMOND nr metagenomic contig outputs."
    )

    p.add_argument("--sample", required=True)
    p.add_argument("--blast", required=True, help="BLAST nt outfmt 6 table")
    p.add_argument("--diamond", required=True, help="DIAMOND nr outfmt 6 table")
    p.add_argument("--orf-map", required=True, help="Clean ORF map TSV")
    p.add_argument("--taxonomy", required=True, help="Taxonkit taxonomy TSV with taxid/domain/phylum/class/order/family/genus/species")
    p.add_argument("--out-prefix", required=True)

    p.add_argument("--abundance", default=None, help="Optional contig abundance TSV")
    p.add_argument("--abundance-contig-col", default="contig")

    p.add_argument("--nt-rel-bitscore", type=float, default=0.90)
    p.add_argument("--nr-rel-bitscore", type=float, default=0.90)

    p.add_argument("--nt-min-bitscore", type=float, default=80)
    p.add_argument("--nt-min-evalue", type=float, default=1e-10)
    p.add_argument("--nt-min-aln-len", type=float, default=80)
    p.add_argument("--nt-min-qcov", type=float, default=0.20)

    p.add_argument("--nr-min-bitscore", type=float, default=50)
    p.add_argument("--nr-min-evalue", type=float, default=1e-5)
    p.add_argument("--nr-min-aln-len", type=float, default=30)
    p.add_argument("--nr-min-qcov", type=float, default=0.20)

    p.add_argument("--species-support-nt", type=float, default=0.85)
    p.add_argument("--genus-support-nt", type=float, default=0.75)
    p.add_argument("--family-support-nt", type=float, default=0.70)

    p.add_argument("--species-support-nr", type=float, default=0.90)
    p.add_argument("--genus-support-nr", type=float, default=0.80)
    p.add_argument("--family-support-nr", type=float, default=0.70)

    p.add_argument("--orf-species-support", type=float, default=0.85)
    p.add_argument("--orf-genus-support", type=float, default=0.75)
    p.add_argument("--orf-family-support", type=float, default=0.65)

    return p.parse_args()


# -------------------------
# Generic helpers
# -------------------------


def clean_taxon_name(x) -> str:
    if pd.isna(x):
        return ""
    x = str(x).strip()
    if x in MISSING_TAXA:
        return ""
    return x


def is_classified_name(x) -> bool:
    return clean_taxon_name(x) != ""


def rank_depth(rank: str) -> int:
    if rank not in RANKS_BROAD_TO_SPECIFIC:
        return -1
    return RANKS_BROAD_TO_SPECIFIC.index(rank)


def deeper_or_equal(rank: str, ref_rank: str) -> bool:
    return rank_depth(rank) >= rank_depth(ref_rank)


def parse_taxids(x) -> List[str]:
    if pd.isna(x):
        return []
    x = str(x)
    if x in ["", "0", "NA", "nan", "None"]:
        return []
    taxids = re.split(r"[;,]", x)
    return [t.strip() for t in taxids if t.strip() and t.strip() != "0"]


def unique_join(items: Iterable[str], sep: str = ";") -> str:
    out = []
    seen = set()
    for x in items:
        x = clean_taxon_name(x)
        if x and x not in seen:
            out.append(x)
            seen.add(x)
    return sep.join(out)


def looks_viral_or_phage(name: str, lineage: Optional[Dict[str, str]] = None) -> bool:
    text = str(name).lower()
    if any(t in text for t in VIRAL_OR_PHAGE_TERMS):
        return True
    if lineage:
        lin_text = " ".join(str(lineage.get(r, "")) for r in RANKS_BROAD_TO_SPECIFIC).lower()
        if any(t in lin_text for t in VIRAL_OR_PHAGE_TERMS):
            return True
        if lineage.get("domain", "") in ["Viruses", "Riboviria", "Duplodnaviria", "Monodnaviria", "Varidnaviria", "Adnaviria"]:
            return True
        if lineage.get("class", "") == "Caudoviricetes":
            return True
    return False


def lineage_from_row(row: pd.Series | Dict, prefix: str = "") -> Dict[str, str]:
    lin = {}
    for r in RANKS_BROAD_TO_SPECIFIC:
        key = f"{prefix}{r}" if prefix else r
        lin[r] = clean_taxon_name(row.get(key, ""))
    return lin


def add_lineage_to_dict(d: Dict, lineage: Dict[str, str], prefix: str = "") -> Dict:
    for r in RANKS_BROAD_TO_SPECIFIC:
        d[f"{prefix}{r}"] = lineage.get(r, "")
    return d


def common_lineage(lin_a: Dict[str, str], lin_b: Dict[str, str]) -> Tuple[str, str, Dict[str, str]]:
    """Return deepest shared rank/name and the shared lineage prefix."""
    last_rank = "none"
    last_name = "unclassified"
    shared = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    for r in RANKS_BROAD_TO_SPECIFIC:
        a = clean_taxon_name(lin_a.get(r, ""))
        b = clean_taxon_name(lin_b.get(r, ""))
        if a and b and a == b:
            shared[r] = a
            last_rank = r
            last_name = a
        else:
            break
    return last_rank, last_name, shared


def assignment_is_on_lineage(assignment: str, rank: str, lineage: Dict[str, str]) -> bool:
    assignment = clean_taxon_name(assignment)
    if not assignment or rank not in RANKS_BROAD_TO_SPECIFIC:
        return False
    return clean_taxon_name(lineage.get(rank, "")) == assignment


def confidence_rank_value(conf: str) -> int:
    return {"none": 0, "low": 1, "medium": 2, "high": 3}.get(str(conf), 0)


def boost_confidence(a: str, b: str) -> str:
    # Conservative boost: exact/nested agreement can become high if either side is high and the other is at least medium.
    av = confidence_rank_value(a)
    bv = confidence_rank_value(b)
    if max(av, bv) >= 3 and min(av, bv) >= 2:
        return "high"
    if max(av, bv) >= 2:
        return "medium"
    if max(av, bv) >= 1:
        return "low"
    return "none"


def conservative_confidence(a: str, b: str) -> str:
    v = min(confidence_rank_value(a), confidence_rank_value(b))
    return {0: "none", 1: "low", 2: "medium", 3: "high"}.get(v, "low")


def clean_taxid_columns(df: pd.DataFrame) -> pd.DataFrame:
    taxid_like_cols = [c for c in df.columns if "taxid" in c.lower() or c.lower().endswith("taxids")]
    for c in taxid_like_cols:
        df[c] = (
            df[c]
            .fillna("")
            .astype(str)
            .str.replace(r"\.0$", "", regex=True)
            .replace("nan", "")
            .replace("NA", "")
        )
    return df


# -------------------------
# Reading inputs
# -------------------------


def read_blast(path: str | Path) -> pd.DataFrame:
    cols = [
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
    ]
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(path, sep="\t", names=cols, dtype=str)
    return coerce_hit_table(df)


def read_diamond(path: str | Path) -> pd.DataFrame:
    cols = [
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
    ]
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(path, sep="\t", names=cols, dtype=str)
    return coerce_hit_table(df)


def coerce_hit_table(df: pd.DataFrame) -> pd.DataFrame:
    numeric_cols = ["qlen", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    for c in numeric_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    if "qlen" in df.columns and "length" in df.columns:
        df["qcov"] = (df["length"] / df["qlen"]).replace([np.inf, -np.inf], np.nan).clip(upper=1.0)
    else:
        df["qcov"] = np.nan
    df["staxids"] = df.get("staxids", "").fillna("").astype(str)
    df["stitle"] = df.get("stitle", "").fillna("").astype(str)
    return df


def read_taxonomy(path: str | Path) -> pd.DataFrame:
    tax = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    rename = {
        "k": "domain",
        "superkingdom": "domain",
        "d": "domain",
        "p": "phylum",
        "c": "class",
        "o": "order",
        "f": "family",
        "g": "genus",
        "s": "species",
    }
    tax = tax.rename(columns={c: rename.get(c, c) for c in tax.columns})
    required = ["taxid"] + RANKS_BROAD_TO_SPECIFIC
    for c in required:
        if c not in tax.columns:
            tax[c] = ""
    tax["taxid"] = tax["taxid"].astype(str).str.replace(r"\.0$", "", regex=True)
    for r in RANKS_BROAD_TO_SPECIFIC:
        tax[r] = tax[r].map(clean_taxon_name)
    tax = tax.drop_duplicates(subset=["taxid"], keep="first").set_index("taxid", drop=False)
    return tax[required]


def read_orf_map(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        cols = [
            "orf_id", "prodigal_id", "parent_contig", "orf_number", "start", "end", "strand",
            "nt_length", "aa_length_est", "retained_for_diamond"
        ]
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    for c in ["start", "end", "nt_length", "aa_length_est"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    if "retained_for_diamond" in df.columns:
        df["retained_for_diamond"] = df["retained_for_diamond"].fillna("no").astype(str)
    return df


# -------------------------
# Hit-level consensus
# -------------------------


def quality_filter_hits(df: pd.DataFrame, mode: str, args: argparse.Namespace) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    if mode == "nt":
        keep = (
            (df["evalue"] <= args.nt_min_evalue)
            & (df["bitscore"] >= args.nt_min_bitscore)
            & (df["length"] >= args.nt_min_aln_len)
            & (df["qcov"] >= args.nt_min_qcov)
        )
    elif mode == "nr":
        keep = (
            (df["evalue"] <= args.nr_min_evalue)
            & (df["bitscore"] >= args.nr_min_bitscore)
            & (df["length"] >= args.nr_min_aln_len)
            & (df["qcov"] >= args.nr_min_qcov)
        )
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return df.loc[keep].copy()


def rank_thresholds(mode: str, args: argparse.Namespace) -> Dict[str, float]:
    if mode == "nt":
        return {
            "species": args.species_support_nt,
            "genus": args.genus_support_nt,
            "family": args.family_support_nt,
            "order": args.family_support_nt,
            "class": 0.65,
            "phylum": 0.65,
            "domain": 0.60,
        }
    return {
        "species": args.species_support_nr,
        "genus": args.genus_support_nr,
        "family": args.family_support_nr,
        "order": args.family_support_nr,
        "class": 0.65,
        "phylum": 0.65,
        "domain": 0.60,
    }


def empty_assignment_result(n_hits_total: int = 0, warning: str = "no_hits") -> Dict:
    res = {
        "assignment": "unclassified",
        "assignment_rank": "none",
        "assignment_taxid": "",
        "confidence": "none",
        "method": "no_hit",
        "support_fraction": 0.0,
        "lca_assignment": "unclassified",
        "lca_rank": "none",
        "lca_taxid": "",
        "top_hit_taxids": "",
        "top_hit_title": "",
        "top_hit_pident": np.nan,
        "top_hit_qcov": np.nan,
        "top_hit_bitscore": np.nan,
        "top_hit_evalue": np.nan,
        "n_hits_total": int(n_hits_total),
        "n_hits_after_filter": 0,
        "n_near_best_hits": 0,
        "warning": warning,
    }
    add_lineage_to_dict(res, {r: "" for r in RANKS_BROAD_TO_SPECIFIC}, prefix="assignment_")
    add_lineage_to_dict(res, {r: "" for r in RANKS_BROAD_TO_SPECIFIC}, prefix="lca_")
    return res


def strict_lca_from_evidence(ev: pd.DataFrame) -> Tuple[str, str, str, Dict[str, str]]:
    last_rank = "none"
    last_name = "unclassified"
    shared = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    candidate_taxid = ""
    for rank in RANKS_BROAD_TO_SPECIFIC:
        values = {clean_taxon_name(x) for x in ev[rank].tolist()}
        values = {v for v in values if v}
        if len(values) == 1:
            name = list(values)[0]
            shared[rank] = name
            last_rank = rank
            last_name = name
            sub = ev.loc[ev[rank].map(clean_taxon_name) == name]
            if not sub.empty:
                # This is often a descendant taxid when rank is not species. Good enough as representative, not true rank taxid.
                candidate_taxid = str(sub.sort_values("support", ascending=False).iloc[0].get("taxid", ""))
        else:
            break
    return last_rank, last_name, candidate_taxid, shared


def choose_representative_taxid(ev: pd.DataFrame, rank: str, taxon_name: str) -> str:
    if rank not in ev.columns or not taxon_name:
        return ""
    sub = ev.loc[ev[rank].map(clean_taxon_name) == taxon_name].copy()
    if sub.empty:
        return ""
    # Prefer exact species taxid for species; otherwise this is a representative descendant taxid.
    sub = sub.sort_values("support", ascending=False)
    return str(sub.iloc[0].get("taxid", ""))


def representative_lineage(ev: pd.DataFrame, rank: str, taxon_name: str) -> Dict[str, str]:
    lin = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    if rank not in ev.columns or not taxon_name:
        return lin
    sub = ev.loc[ev[rank].map(clean_taxon_name) == taxon_name].copy()
    if sub.empty:
        return lin
    row = sub.sort_values("support", ascending=False).iloc[0]
    for r in RANKS_BROAD_TO_SPECIFIC:
        lin[r] = clean_taxon_name(row.get(r, ""))
    # Ensure assigned rank is set to the taxon name.
    lin[rank] = taxon_name
    # Do not imply deeper lineage than the assigned rank.
    assigned_depth = rank_depth(rank)
    for r in RANKS_BROAD_TO_SPECIFIC:
        if rank_depth(r) > assigned_depth:
            lin[r] = ""
    return lin


def confidence_from_hit_assignment(
    mode: str,
    rank: str,
    support_fraction: float,
    near_hits: pd.DataFrame,
    lca_rank: str,
    assignment: str,
    lca_assignment: str,
) -> str:
    if rank in ["none", "", None] or not is_classified_name(assignment):
        return "low"

    median_qcov = float(near_hits["qcov"].median()) if not near_hits.empty else 0.0
    median_pident = float(near_hits["pident"].median()) if not near_hits.empty else 0.0
    lca_agrees = assignment == lca_assignment
    specific = rank in ["species", "genus"]
    mid = rank in ["family", "order"]

    if mode == "nt":
        if specific and support_fraction >= 0.90 and median_qcov >= 0.70 and median_pident >= 90 and lca_agrees:
            return "high"
        if specific and support_fraction >= 0.80 and median_qcov >= 0.40 and median_pident >= 80:
            return "medium"
        if mid and support_fraction >= 0.70:
            return "medium"
        return "low"

    # Protein calls are intentionally more conservative.
    if specific and support_fraction >= 0.95 and median_qcov >= 0.70 and median_pident >= 85 and lca_agrees:
        return "high"
    if specific and support_fraction >= 0.85 and median_qcov >= 0.50 and median_pident >= 60:
        return "medium"
    if mid and support_fraction >= 0.70:
        return "medium"
    return "low"


def make_hit_warning(
    mode: str,
    assignment_rank: str,
    support_fraction: float,
    near_hits: pd.DataFrame,
    top_hit_title: str,
    lca_rank: str,
    lca_assignment: str,
    assignment: str,
    assignment_lineage: Dict[str, str],
) -> str:
    warnings = []
    median_qcov = float(near_hits["qcov"].median()) if not near_hits.empty else 0.0
    median_pident = float(near_hits["pident"].median()) if not near_hits.empty else 0.0

    if median_qcov < 0.30:
        warnings.append("low_query_coverage")
    if mode == "nr" and median_pident < 30:
        warnings.append("low_protein_identity")
    if mode == "nt" and median_pident < 80:
        warnings.append("low_nt_identity")
    if len(near_hits) >= 20 and support_fraction < 0.80:
        warnings.append("many_competing_near_best_hits")
    if assignment_rank in ["domain", "phylum", "class"]:
        warnings.append("high_level_assignment_only")
    if assignment != lca_assignment and lca_rank != "none":
        warnings.append(f"weighted_assignment_deeper_than_lca:{lca_rank}")

    title_lower = str(top_hit_title).lower()
    if any(term in title_lower for term in BAD_TITLE_TERMS):
        warnings.append("bad_or_vector_like_top_title")
    if any(term in title_lower for term in AMBIGUOUS_TITLE_TERMS):
        warnings.append("ambiguous_or_environmental_top_title")
    if looks_viral_or_phage(assignment, assignment_lineage):
        warnings.append("viral_or_phage_like_assignment")

    return ";".join(dict.fromkeys(warnings)) if warnings else "clean"


def weighted_consensus_for_hits(
    hits: pd.DataFrame,
    tax: pd.DataFrame,
    mode: str,
    args: argparse.Namespace,
    rel_bitscore: float,
) -> Dict:
    base = empty_assignment_result(n_hits_total=len(hits))
    if hits.empty:
        return base

    filtered = quality_filter_hits(hits, mode, args)
    base["n_hits_after_filter"] = int(len(filtered))

    if filtered.empty:
        top = hits.sort_values(["bitscore", "pident", "qcov"], ascending=False).iloc[0]
        base.update(
            {
                "method": "no_hit_after_quality_filter",
                "top_hit_taxids": top.get("staxids", ""),
                "top_hit_title": top.get("stitle", ""),
                "top_hit_pident": top.get("pident", np.nan),
                "top_hit_qcov": top.get("qcov", np.nan),
                "top_hit_bitscore": top.get("bitscore", np.nan),
                "top_hit_evalue": top.get("evalue", np.nan),
                "warning": "no_hits_after_quality_filter",
            }
        )
        return base

    filtered = filtered.sort_values(["bitscore", "pident", "qcov"], ascending=False)
    top = filtered.iloc[0]
    best_bitscore = top["bitscore"]
    near = filtered.loc[filtered["bitscore"] >= rel_bitscore * best_bitscore].copy()
    base["n_near_best_hits"] = int(len(near))

    evidence_rows = []
    for _, hit in near.iterrows():
        taxids = parse_taxids(hit.get("staxids", ""))
        if not taxids:
            continue
        support = hit["bitscore"] * hit["qcov"] * (hit["pident"] / 100.0)
        if not np.isfinite(support) or support <= 0:
            continue
        per_taxid_support = support / len(taxids)
        for taxid in taxids:
            taxid = str(taxid).replace(".0", "")
            if taxid not in tax.index:
                continue
            row = tax.loc[taxid].to_dict()
            row["taxid"] = taxid
            row["support"] = per_taxid_support
            evidence_rows.append(row)

    if not evidence_rows:
        base.update(
            {
                "method": "taxonomy_missing",
                "top_hit_taxids": top.get("staxids", ""),
                "top_hit_title": top.get("stitle", ""),
                "top_hit_pident": top.get("pident", np.nan),
                "top_hit_qcov": top.get("qcov", np.nan),
                "top_hit_bitscore": top.get("bitscore", np.nan),
                "top_hit_evalue": top.get("evalue", np.nan),
                "warning": "no_valid_taxids_in_taxonomy_lookup",
            }
        )
        return base

    ev = pd.DataFrame(evidence_rows)
    total_support = float(ev["support"].sum())
    if total_support <= 0:
        base["warning"] = "zero_taxonomic_support"
        return base

    lca_rank, lca_assignment, lca_taxid, lca_lineage = strict_lca_from_evidence(ev)
    thresholds = rank_thresholds(mode, args)

    assignment = "ambiguous"
    assignment_rank = "none"
    assignment_support = 0.0

    for rank in RANKS_SPECIFIC_TO_BROAD:
        tmp = ev.copy()
        tmp[rank] = tmp[rank].map(clean_taxon_name)
        tmp = tmp.loc[tmp[rank] != ""]
        if tmp.empty:
            continue
        rank_support = tmp.groupby(rank, dropna=False)["support"].sum().sort_values(ascending=False)
        top_taxon = rank_support.index[0]
        top_fraction = float(rank_support.iloc[0] / total_support)
        if top_fraction >= thresholds.get(rank, 0.70):
            assignment = top_taxon
            assignment_rank = rank
            assignment_support = top_fraction
            break

    if assignment == "ambiguous":
        assignment_lineage = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
        assignment_taxid = ""
        method = "weighted_consensus_failed"
        confidence = "low"
    else:
        assignment_lineage = representative_lineage(ev, assignment_rank, assignment)
        assignment_taxid = choose_representative_taxid(ev, assignment_rank, assignment)
        method = "weighted_consensus"
        confidence = confidence_from_hit_assignment(
            mode, assignment_rank, assignment_support, near, lca_rank, assignment, lca_assignment
        )

    warning = make_hit_warning(
        mode=mode,
        assignment_rank=assignment_rank,
        support_fraction=assignment_support,
        near_hits=near,
        top_hit_title=top.get("stitle", ""),
        lca_rank=lca_rank,
        lca_assignment=lca_assignment,
        assignment=assignment,
        assignment_lineage=assignment_lineage,
    )

    res = {
        "assignment": assignment,
        "assignment_rank": assignment_rank,
        "assignment_taxid": assignment_taxid,
        "confidence": confidence,
        "method": method,
        "support_fraction": round(float(assignment_support), 4),
        "lca_assignment": lca_assignment,
        "lca_rank": lca_rank,
        "lca_taxid": lca_taxid,
        "top_hit_taxids": top.get("staxids", ""),
        "top_hit_title": top.get("stitle", ""),
        "top_hit_pident": top.get("pident", np.nan),
        "top_hit_qcov": top.get("qcov", np.nan),
        "top_hit_bitscore": top.get("bitscore", np.nan),
        "top_hit_evalue": top.get("evalue", np.nan),
        "n_hits_total": int(len(hits)),
        "n_hits_after_filter": int(len(filtered)),
        "n_near_best_hits": int(len(near)),
        "warning": warning,
    }
    add_lineage_to_dict(res, assignment_lineage, prefix="assignment_")
    add_lineage_to_dict(res, lca_lineage, prefix="lca_")
    return res


def assign_grouped_hits(
    df: pd.DataFrame,
    group_col: str,
    tax: pd.DataFrame,
    mode: str,
    args: argparse.Namespace,
    rel_bitscore: float,
) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame()
    rows = []
    for qid, hits in df.groupby(group_col, sort=False):
        res = weighted_consensus_for_hits(hits=hits, tax=tax, mode=mode, args=args, rel_bitscore=rel_bitscore)
        res[group_col] = qid
        rows.append(res)
    out = pd.DataFrame(rows)
    return out[[group_col] + [c for c in out.columns if c != group_col]]


# -------------------------
# ORF -> contig protein collapse
# -------------------------


def orf_collapse_threshold(rank: str, args: argparse.Namespace) -> float:
    return {
        "species": args.orf_species_support,
        "genus": args.orf_genus_support,
        "family": args.orf_family_support,
        "order": args.orf_family_support,
        "class": 0.60,
        "phylum": 0.60,
        "domain": 0.60,
    }.get(rank, 0.70)


def collapse_orfs_to_contigs(orf_assign: pd.DataFrame, orf_map: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    """Collapse ORF-level DIAMOND assignments to parent contigs using lineage-aware ORF weights."""
    if orf_map.empty:
        return pd.DataFrame()

    all_contigs = orf_map[["parent_contig"]].drop_duplicates().copy()

    if orf_assign.empty:
        rows = []
        counts = orf_map.groupby("parent_contig").agg(
            n_orfs_total=("orf_id", "count"),
            n_orfs_retained_for_diamond=("retained_for_diamond", lambda x: int((x == "yes").sum())),
        ).reset_index()
        for _, r in all_contigs.merge(counts, on="parent_contig", how="left").iterrows():
            rows.append(empty_diamond_contig_row(r["parent_contig"], int(r.get("n_orfs_total", 0)), int(r.get("n_orfs_retained_for_diamond", 0))))
        return pd.DataFrame(rows)

    # Ensure ORF map is merged onto assignment table once. If already present, this is harmless.
    if "parent_contig" not in orf_assign.columns or "aa_length_est" not in orf_assign.columns:
        merged = orf_map.merge(orf_assign, on="orf_id", how="left")
    else:
        merged = orf_assign.copy()

    rows = []
    for contig, sub in merged.groupby("parent_contig", sort=False):
        n_orfs_total = int(len(sub))
        n_retained = int((sub.get("retained_for_diamond", pd.Series([], dtype=str)) == "yes").sum()) if "retained_for_diamond" in sub.columns else 0

        classified = sub.loc[
            sub["assignment"].map(is_classified_name)
            & sub["assignment_rank"].map(lambda x: x in RANKS_BROAD_TO_SPECIFIC)
        ].copy() if "assignment" in sub.columns else pd.DataFrame()

        if classified.empty:
            rows.append(empty_diamond_contig_row(contig, n_orfs_total, n_retained))
            continue

        classified["orf_weight"] = (
            pd.to_numeric(classified["top_hit_bitscore"], errors="coerce").fillna(0)
            * pd.to_numeric(classified["top_hit_qcov"], errors="coerce").fillna(0)
            * (pd.to_numeric(classified["top_hit_pident"], errors="coerce").fillna(0) / 100.0)
            * np.log10(pd.to_numeric(classified.get("aa_length_est", 30), errors="coerce").fillna(30) + 10)
        )
        classified.loc[classified["orf_weight"] <= 0, "orf_weight"] = 1.0
        total_weight = float(classified["orf_weight"].sum())

        chosen_rank = "none"
        chosen_assignment = "ambiguous"
        chosen_support = 0.0

        # Use lineage-aware support. An ORF assigned at species contributes to its genus/family/etc.
        for rank in RANKS_SPECIFIC_TO_BROAD:
            col = f"assignment_{rank}"
            if col not in classified.columns:
                continue
            tmp = classified.copy()
            tmp[col] = tmp[col].map(clean_taxon_name)
            tmp = tmp.loc[tmp[col] != ""]
            if tmp.empty:
                continue
            support = tmp.groupby(col)["orf_weight"].sum().sort_values(ascending=False)
            top_name = support.index[0]
            frac = float(support.iloc[0] / total_weight)
            if frac >= orf_collapse_threshold(rank, args):
                chosen_rank = rank
                chosen_assignment = top_name
                chosen_support = frac
                break

        classified = classified.sort_values("orf_weight", ascending=False)
        top_orf = classified.iloc[0]

        if chosen_assignment == "ambiguous":
            dominance = float(top_orf["orf_weight"] / total_weight)
            if dominance >= 0.70:
                chosen_assignment = clean_taxon_name(top_orf.get("assignment", "ambiguous")) or "ambiguous"
                chosen_rank = top_orf.get("assignment_rank", "none")
                chosen_support = dominance
                method = "single_orf_dominant"
            else:
                chosen_assignment = "ambiguous"
                chosen_rank = "none"
                chosen_support = dominance
                method = "orf_lineage_consensus_failed"
        else:
            method = "orf_lineage_weighted_consensus"

        chosen_lineage = contig_lineage_from_orfs(classified, chosen_rank, chosen_assignment)
        lca_rank, lca_assignment, lca_lineage = lca_from_assignment_lineages(classified)

        confidence = diamond_contig_confidence(chosen_rank, chosen_support, classified)
        warning = diamond_contig_warning(chosen_rank, chosen_support, classified, method, chosen_assignment, chosen_lineage)

        out = {
            "parent_contig": contig,
            "diamond_assignment": chosen_assignment,
            "diamond_rank": chosen_rank,
            "diamond_taxid": choose_representative_taxid_from_orf_assignments(classified, chosen_rank, chosen_assignment),
            "diamond_confidence": confidence,
            "diamond_method": method,
            "diamond_support_fraction": round(float(chosen_support), 4),
            "diamond_lca_assignment": lca_assignment,
            "diamond_lca_rank": lca_rank,
            "diamond_top_orf": top_orf.get("orf_id", top_orf.get("qseqid", "")),
            "diamond_top_orf_assignment": top_orf.get("assignment", ""),
            "n_orfs_total": n_orfs_total,
            "n_orfs_retained_for_diamond": n_retained,
            "n_orfs_classified": int(len(classified)),
            "diamond_warning": warning,
        }
        add_lineage_to_dict(out, chosen_lineage, prefix="diamond_")
        add_lineage_to_dict(out, lca_lineage, prefix="diamond_lca_")
        rows.append(out)

    # Add contigs from ORF map that somehow had no merged group.
    out_df = pd.DataFrame(rows)
    missing = set(all_contigs["parent_contig"]) - set(out_df.get("parent_contig", []))
    for contig in sorted(missing):
        sub = orf_map.loc[orf_map["parent_contig"] == contig]
        out_df = pd.concat(
            [out_df, pd.DataFrame([empty_diamond_contig_row(contig, len(sub), int((sub.get("retained_for_diamond", "") == "yes").sum()))])],
            ignore_index=True,
        )
    return out_df


def empty_diamond_contig_row(contig: str, n_total: int = 0, n_retained: int = 0) -> Dict:
    out = {
        "parent_contig": contig,
        "diamond_assignment": "unclassified",
        "diamond_rank": "none",
        "diamond_taxid": "",
        "diamond_confidence": "none",
        "diamond_method": "no_classified_orfs",
        "diamond_support_fraction": 0.0,
        "diamond_lca_assignment": "unclassified",
        "diamond_lca_rank": "none",
        "diamond_top_orf": "",
        "diamond_top_orf_assignment": "",
        "n_orfs_total": int(n_total),
        "n_orfs_retained_for_diamond": int(n_retained),
        "n_orfs_classified": 0,
        "diamond_warning": "no_orf_predicted_or_no_orf_hit_or_all_filtered",
    }
    add_lineage_to_dict(out, {r: "" for r in RANKS_BROAD_TO_SPECIFIC}, prefix="diamond_")
    add_lineage_to_dict(out, {r: "" for r in RANKS_BROAD_TO_SPECIFIC}, prefix="diamond_lca_")
    return out


def contig_lineage_from_orfs(classified: pd.DataFrame, rank: str, assignment: str) -> Dict[str, str]:
    lin = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    if rank not in RANKS_BROAD_TO_SPECIFIC or not is_classified_name(assignment):
        return lin
    col = f"assignment_{rank}"
    if col not in classified.columns:
        return lin
    sub = classified.loc[classified[col].map(clean_taxon_name) == assignment].copy()
    if sub.empty:
        return lin
    sub = sub.sort_values("orf_weight", ascending=False)
    row = sub.iloc[0]
    for r in RANKS_BROAD_TO_SPECIFIC:
        lin[r] = clean_taxon_name(row.get(f"assignment_{r}", ""))
    lin[rank] = assignment
    assigned_depth = rank_depth(rank)
    for r in RANKS_BROAD_TO_SPECIFIC:
        if rank_depth(r) > assigned_depth:
            lin[r] = ""
    return lin


def lca_from_assignment_lineages(classified: pd.DataFrame) -> Tuple[str, str, Dict[str, str]]:
    last_rank = "none"
    last_name = "unclassified"
    shared = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    for r in RANKS_BROAD_TO_SPECIFIC:
        col = f"assignment_{r}"
        if col not in classified.columns:
            break
        vals = {clean_taxon_name(x) for x in classified[col].tolist()}
        vals = {v for v in vals if v}
        if len(vals) == 1:
            name = list(vals)[0]
            shared[r] = name
            last_rank = r
            last_name = name
        else:
            break
    return last_rank, last_name, shared


def choose_representative_taxid_from_orf_assignments(classified: pd.DataFrame, rank: str, assignment: str) -> str:
    if not is_classified_name(assignment):
        return ""
    col = f"assignment_{rank}"
    if col not in classified.columns:
        return ""
    sub = classified.loc[classified[col].map(clean_taxon_name) == assignment].copy()
    if sub.empty:
        return ""
    sub = sub.sort_values("orf_weight", ascending=False)
    return str(sub.iloc[0].get("assignment_taxid", ""))


def diamond_contig_confidence(rank: str, support_fraction: float, classified: pd.DataFrame) -> str:
    if rank in ["none", "", None]:
        return "low"
    n_classified = len(classified)
    if rank in ["species", "genus"] and support_fraction >= 0.90 and n_classified >= 2:
        return "high"
    if rank in ["species", "genus", "family"] and support_fraction >= 0.75:
        return "medium"
    if rank in ["family", "order"] and support_fraction >= 0.65:
        return "medium"
    return "low"


def diamond_contig_warning(
    rank: str,
    support_fraction: float,
    classified: pd.DataFrame,
    method: str,
    assignment: str,
    lineage: Dict[str, str],
) -> str:
    warnings = []
    if method == "single_orf_dominant":
        warnings.append("single_orf_dominant")
    if method == "orf_lineage_consensus_failed":
        warnings.append("orf_taxonomic_disagreement")
    if len(classified) == 1:
        warnings.append("single_classified_orf")
    if rank in ["domain", "phylum", "class"]:
        warnings.append("high_level_protein_assignment_only")
    if support_fraction < 0.75:
        warnings.append("weak_orf_level_consensus")
    if looks_viral_or_phage(assignment, lineage):
        warnings.append("viral_or_phage_like_assignment")

    if "warning" in classified.columns:
        for w in classified["warning"].dropna().astype(str):
            if w and w != "clean":
                for part in w.split(";"):
                    if part and part != "clean":
                        warnings.append("orf_" + part)
    return ";".join(dict.fromkeys(warnings)) if warnings else "clean"


# -------------------------
# Final nt/protein reconciliation
# -------------------------


def safe_float(x, default: float = 0.0) -> float:
    try:
        if pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def truncate_lineage(lineage: Dict[str, str], rank: str) -> Dict[str, str]:
    """Return lineage only up to the reported assignment rank."""
    out = {r: "" for r in RANKS_BROAD_TO_SPECIFIC}
    if rank not in RANKS_BROAD_TO_SPECIFIC:
        return out
    max_depth = rank_depth(rank)
    for r in RANKS_BROAD_TO_SPECIFIC:
        if rank_depth(r) <= max_depth:
            out[r] = lineage.get(r, "")
    return out


def nt_specific_evidence_strength(row: pd.Series) -> str:
    """
    Classify how strongly BLAST nt supports a specific genus/species call.

    This is deliberately stricter for species than genus. The goal is to prevent
    broad, compatible DIAMOND evidence from erasing a genuinely strong nucleotide
    assignment, while still collapsing weaker species calls to safer ranks.
    """
    nt_rank = row.get("nt_rank", "none")
    nt_conf = row.get("nt_confidence", "none")
    nt_support = safe_float(row.get("nt_support_fraction", 0.0))
    nt_pident = safe_float(row.get("nt_top_hit_pident", 0.0))
    nt_qcov = safe_float(row.get("nt_top_hit_qcov", 0.0))

    if nt_rank == "species":
        if nt_conf == "high" and nt_support >= 0.90 and nt_pident >= 95 and nt_qcov >= 0.70:
            return "strong"
        if confidence_rank_value(nt_conf) >= 2 and nt_support >= 0.80 and nt_pident >= 90 and nt_qcov >= 0.50:
            return "moderate"

    if nt_rank == "genus":
        if nt_conf == "high" and nt_support >= 0.85 and nt_pident >= 90 and nt_qcov >= 0.50:
            return "strong"
        if confidence_rank_value(nt_conf) >= 2 and nt_support >= 0.75 and nt_pident >= 85 and nt_qcov >= 0.40:
            return "moderate"

    return "weak"


def diamond_is_broad_ancestor_of_nt(nt_rank: str, diamond_rank: str) -> bool:
    """True when DIAMOND is compatible but only resolves to a broad ancestor."""
    return diamond_rank in ["family", "order", "class", "phylum", "domain"] and rank_depth(nt_rank) > rank_depth(diamond_rank)


def reconcile_one(row: pd.Series) -> Dict:
    nt_assignment = clean_taxon_name(row.get("nt_assignment", "")) or "unclassified"
    nt_rank = row.get("nt_rank", "none")
    nt_conf = row.get("nt_confidence", "none")
    nt_lineage = lineage_from_row(row, prefix="nt_assignment_")

    nr_assignment = clean_taxon_name(row.get("diamond_assignment", "")) or "unclassified"
    nr_rank = row.get("diamond_rank", "none")
    nr_conf = row.get("diamond_confidence", "none")
    nr_lineage = lineage_from_row(row, prefix="diamond_")

    nt_classified = is_classified_name(nt_assignment)
    nr_classified = is_classified_name(nr_assignment)

    nt_viral = looks_viral_or_phage(nt_assignment, nt_lineage)
    nr_viral = looks_viral_or_phage(nr_assignment, nr_lineage)

    # Exact same assignment.
    if nt_classified and nr_classified and nt_assignment == nr_assignment and nt_rank == nr_rank:
        out = final_from_lineage(
            assignment=nt_assignment,
            rank=nt_rank,
            confidence=boost_confidence(nt_conf, nr_conf),
            method="nt_nr_same_assignment",
            agreement=f"same_{nt_rank}",
            warning="clean",
            lineage=nt_lineage,
            source_taxid=row.get("nt_assignment_taxid", ""),
        )
        return out

    # Both classified: use lineage-aware shared rank/LCA.
    if nt_classified and nr_classified:
        shared_rank, shared_name, shared_lineage = common_lineage(nt_lineage, nr_lineage)

        if shared_rank != "none" and is_classified_name(shared_name):
            # One assignment is an ancestor/same-lineage broader call of the other.
            nt_on_nr_lineage = assignment_is_on_lineage(nt_assignment, nt_rank, nr_lineage)
            nr_on_nt_lineage = assignment_is_on_lineage(nr_assignment, nr_rank, nt_lineage)

            if nt_on_nr_lineage or nr_on_nt_lineage:
                # Compatible nested lineage. Do not automatically let a broad DIAMOND
                # ancestor erase a strong nucleotide genus/species call. DIAMOND
                # family/order/class evidence is often compatible but lower-resolution,
                # not contradictory.

                nt_strength = nt_specific_evidence_strength(row)

                # Case 1: nt is a specific descendant and DIAMOND is only a broad
                # compatible ancestor, e.g. nt=Serratia marcescens/species and
                # diamond=Yersiniaceae/family. Preserve strong nt specificity.
                if nr_on_nt_lineage and diamond_is_broad_ancestor_of_nt(nt_rank, nr_rank):
                    if nt_strength == "strong":
                        return final_from_lineage(
                            assignment=nt_assignment,
                            rank=nt_rank,
                            confidence=nt_conf,
                            method="nt_strong_specific_retained_with_broad_diamond_ancestor",
                            agreement=f"diamond_broad_{nr_rank}_ancestor",
                            warning=f"diamond_supports_broad_{nr_rank}_ancestor_only",
                            lineage=truncate_lineage(nt_lineage, nt_rank),
                            source_taxid=row.get("nt_assignment_taxid", ""),
                        )

                    # If nt species is only moderate but its genus is compatible with
                    # the broad DIAMOND ancestor, collapse to nt genus rather than all
                    # the way up to family/order. This preserves useful signal without
                    # overclaiming species.
                    if nt_rank == "species" and nt_strength == "moderate" and clean_taxon_name(nt_lineage.get("genus", "")):
                        genus = clean_taxon_name(nt_lineage.get("genus", ""))
                        return final_from_lineage(
                            assignment=genus,
                            rank="genus",
                            confidence="medium",
                            method="nt_species_collapsed_to_genus_with_broad_diamond_ancestor",
                            agreement=f"diamond_broad_{nr_rank}_ancestor",
                            warning=f"species_nt_call_collapsed_to_genus;diamond_supports_broad_{nr_rank}_ancestor_only",
                            lineage=truncate_lineage(nt_lineage, "genus"),
                            source_taxid="",
                        )

                    # If nt is already a moderate genus call and DIAMOND only gives
                    # family/order/class, keep genus with a warning.
                    if nt_rank == "genus" and nt_strength in ["strong", "moderate"]:
                        return final_from_lineage(
                            assignment=nt_assignment,
                            rank=nt_rank,
                            confidence=nt_conf if nt_conf in ["medium", "high"] else "medium",
                            method="nt_genus_retained_with_broad_diamond_ancestor",
                            agreement=f"diamond_broad_{nr_rank}_ancestor",
                            warning=f"diamond_supports_broad_{nr_rank}_ancestor_only",
                            lineage=truncate_lineage(nt_lineage, nt_rank),
                            source_taxid=row.get("nt_assignment_taxid", ""),
                        )

                # Case 2: close compatible difference, especially nt species vs
                # DIAMOND genus. Collapse species to genus unless nt evidence is very
                # strong and you deliberately want species-level reporting. For an
                # automated summary, genus is the safer consensus.
                if nr_on_nt_lineage and nt_rank == "species" and nr_rank == "genus":
                    return final_from_lineage(
                        assignment=nr_assignment,
                        rank=nr_rank,
                        confidence=boost_confidence(nt_conf, nr_conf),
                        method="nt_species_collapsed_to_diamond_genus",
                        agreement="same_genus_nested",
                        warning="nt_species_level_collapsed_to_genus_supported_by_diamond",
                        lineage=truncate_lineage(nt_lineage, "genus"),
                        source_taxid=row.get("diamond_taxid", ""),
                    )

                # Case 3: DIAMOND is the specific descendant and nt is a broad
                # compatible ancestor. Keep strong protein specificity only when nt is
                # weak/broad; otherwise use the broader nt ancestor as conservative
                # consensus.
                if nt_on_nr_lineage and diamond_is_broad_ancestor_of_nt(nr_rank, nt_rank):
                    if nr_conf == "high" and nt_conf in ["none", "low"]:
                        return final_from_lineage(
                            assignment=nr_assignment,
                            rank=nr_rank,
                            confidence=nr_conf,
                            method="diamond_specific_retained_with_weak_broad_nt_ancestor",
                            agreement=f"nt_broad_{nt_rank}_ancestor",
                            warning=f"nt_supports_broad_{nt_rank}_ancestor_only",
                            lineage=truncate_lineage(nr_lineage, nr_rank),
                            source_taxid=row.get("diamond_taxid", ""),
                        )

                # Default nested reconciliation: choose the broader of the two
                # compatible calls. This remains appropriate for weak/moderate
                # specific calls or close species/genus differences already handled
                # above.
                if rank_depth(nt_rank) < rank_depth(nr_rank):
                    chosen_assignment, chosen_rank, chosen_lineage, source_taxid = nt_assignment, nt_rank, truncate_lineage(nt_lineage, nt_rank), row.get("nt_assignment_taxid", "")
                    method = "diamond_descendant_collapsed_to_nt_ancestor"
                elif rank_depth(nr_rank) < rank_depth(nt_rank):
                    chosen_assignment, chosen_rank, chosen_lineage, source_taxid = nr_assignment, nr_rank, truncate_lineage(nr_lineage, nr_rank), row.get("diamond_taxid", "")
                    method = "nt_descendant_collapsed_to_diamond_ancestor"
                else:
                    chosen_assignment, chosen_rank, chosen_lineage, source_taxid = shared_name, shared_rank, truncate_lineage(shared_lineage, shared_rank), ""
                    method = "same_lineage_same_depth_collapsed_to_shared_rank"

                return final_from_lineage(
                    assignment=chosen_assignment,
                    rank=chosen_rank,
                    confidence=boost_confidence(nt_conf, nr_conf),
                    method=method,
                    agreement=f"same_{chosen_rank}_nested",
                    warning="nested_lineage_reconciliation",
                    lineage=chosen_lineage,
                    source_taxid=source_taxid,
                )

            # Different assignments but same lineage up to some rank: choose shared LCA.
            if rank_depth(shared_rank) >= rank_depth("family"):
                conf = conservative_confidence(nt_conf, nr_conf)
                if conf == "none":
                    conf = "low"
                return final_from_lineage(
                    assignment=shared_name,
                    rank=shared_rank,
                    confidence=conf,
                    method="nt_diamond_disagree_collapsed_to_lineage_lca",
                    agreement=f"same_{shared_rank}",
                    warning="nt_diamond_different_assignments_collapsed_to_shared_lineage",
                    lineage=shared_lineage,
                    source_taxid="",
                )

            # Same domain/phylum/class/order only. Keep high-confidence nt if strong, otherwise LCA if useful.
            if nt_conf == "high" and rank_depth(nt_rank) >= rank_depth("genus"):
                return final_from_lineage(
                    assignment=nt_assignment,
                    rank=nt_rank,
                    confidence="high",
                    method="nt_high_confidence_preferred_despite_broad_lineage_disagreement",
                    agreement=f"shared_only_{shared_rank}",
                    warning=lineage_disagreement_warning(nt_assignment, nt_lineage, nr_assignment, nr_lineage),
                    lineage=nt_lineage,
                    source_taxid=row.get("nt_assignment_taxid", ""),
                )

            if shared_rank not in ["none", "domain"]:
                return final_from_lineage(
                    assignment=shared_name,
                    rank=shared_rank,
                    confidence="low",
                    method="broad_lineage_lca_low_confidence",
                    agreement=f"shared_only_{shared_rank}",
                    warning=lineage_disagreement_warning(nt_assignment, nt_lineage, nr_assignment, nr_lineage),
                    lineage=shared_lineage,
                    source_taxid="",
                )

        # No meaningful shared lineage.
        if nt_viral != nr_viral:
            # phage/prophage-like context: usually keep nt if nt is viral and protein is bacterial host context.
            if nt_viral and nt_conf in ["medium", "high"]:
                return final_from_lineage(
                    assignment=nt_assignment,
                    rank=nt_rank,
                    confidence=nt_conf,
                    method="nt_viral_or_phage_preferred_over_bacterial_protein_context",
                    agreement="virus_bacteria_context_disagreement",
                    warning="possible_phage_or_prophage_nt_with_bacterial_protein_hits",
                    lineage=nt_lineage,
                    source_taxid=row.get("nt_assignment_taxid", ""),
                )
            if nr_viral and nr_conf in ["medium", "high"] and nt_conf in ["none", "low"]:
                return final_from_lineage(
                    assignment=nr_assignment,
                    rank=nr_rank,
                    confidence=nr_conf,
                    method="diamond_viral_or_phage_preferred_over_weak_nt_context",
                    agreement="virus_bacteria_context_disagreement",
                    warning="possible_phage_or_prophage_protein_signal",
                    lineage=nr_lineage,
                    source_taxid=row.get("diamond_taxid", ""),
                )

        if nt_conf == "high":
            return final_from_lineage(
                assignment=nt_assignment,
                rank=nt_rank,
                confidence="high",
                method="nt_high_confidence_preferred",
                agreement="nt_preferred_conflict",
                warning=lineage_disagreement_warning(nt_assignment, nt_lineage, nr_assignment, nr_lineage),
                lineage=nt_lineage,
                source_taxid=row.get("nt_assignment_taxid", ""),
            )

        if nr_conf in ["medium", "high"] and nt_conf in ["none", "low"]:
            return final_from_lineage(
                assignment=nr_assignment,
                rank=nr_rank,
                confidence=nr_conf,
                method="diamond_preferred_no_good_nt",
                agreement="diamond_preferred_conflict",
                warning=lineage_disagreement_warning(nt_assignment, nt_lineage, nr_assignment, nr_lineage),
                lineage=nr_lineage,
                source_taxid=row.get("diamond_taxid", ""),
            )

        return final_from_lineage(
            assignment="ambiguous",
            rank="none",
            confidence="low",
            method="unable_to_reconcile_lineage_conflict",
            agreement="conflict",
            warning=lineage_disagreement_warning(nt_assignment, nt_lineage, nr_assignment, nr_lineage),
            lineage={r: "" for r in RANKS_BROAD_TO_SPECIFIC},
            source_taxid="",
        )

    # nt-only.
    if nt_classified and not nr_classified:
        return final_from_lineage(
            assignment=nt_assignment,
            rank=nt_rank,
            confidence=nt_conf if nt_conf != "none" else "low",
            method="nt_only",
            agreement="nt_only",
            warning="no_classified_diamond_evidence",
            lineage=nt_lineage,
            source_taxid=row.get("nt_assignment_taxid", ""),
        )

    # diamond-only.
    if nr_classified and not nt_classified:
        return final_from_lineage(
            assignment=nr_assignment,
            rank=nr_rank,
            confidence=nr_conf if nr_conf != "none" else "low",
            method="diamond_only",
            agreement="diamond_only",
            warning="no_classified_nt_evidence",
            lineage=nr_lineage,
            source_taxid=row.get("diamond_taxid", ""),
        )

    return final_from_lineage(
        assignment="unclassified",
        rank="none",
        confidence="none",
        method="no_classified_evidence",
        agreement="no_evidence",
        warning="no_classified_nt_or_diamond_evidence",
        lineage={r: "" for r in RANKS_BROAD_TO_SPECIFIC},
        source_taxid="",
    )


def final_from_lineage(
    assignment: str,
    rank: str,
    confidence: str,
    method: str,
    agreement: str,
    warning: str,
    lineage: Dict[str, str],
    source_taxid: str = "",
) -> Dict:
    out = {
        "final_assignment": assignment,
        "final_rank": rank,
        "final_taxid": source_taxid,
        "final_confidence": confidence,
        "final_method": method,
        "agreement_level": agreement,
        "final_warning": warning,
    }
    add_lineage_to_dict(out, lineage, prefix="final_")
    return out


def lineage_disagreement_warning(nt_assignment: str, nt_lineage: Dict[str, str], nr_assignment: str, nr_lineage: Dict[str, str]) -> str:
    warnings = ["nt_diamond_assignment_difference"]
    nt_viral = looks_viral_or_phage(nt_assignment, nt_lineage)
    nr_viral = looks_viral_or_phage(nr_assignment, nr_lineage)
    if nt_viral != nr_viral:
        warnings.append("possible_phage_or_prophage_nt_diamond_context_difference")
    nt_domain = clean_taxon_name(nt_lineage.get("domain", ""))
    nr_domain = clean_taxon_name(nr_lineage.get("domain", ""))
    if nt_domain and nr_domain and nt_domain != nr_domain:
        warnings.append("cross_domain_conflict")
    return ";".join(dict.fromkeys(warnings))


def reconcile_final(nt_assign: pd.DataFrame, diamond_contig: pd.DataFrame, abundance: Optional[pd.DataFrame] = None, abundance_contig_col: str = "contig") -> pd.DataFrame:
    nt = nt_assign.copy()
    if nt.empty:
        nt = pd.DataFrame(columns=["qseqid"])

    nt_rename = {
        "qseqid": "contig",
        "assignment": "nt_assignment",
        "assignment_rank": "nt_rank",
        "assignment_taxid": "nt_assignment_taxid",
        "confidence": "nt_confidence",
        "method": "nt_method",
        "support_fraction": "nt_support_fraction",
        "lca_assignment": "nt_lca_assignment",
        "lca_rank": "nt_lca_rank",
        "lca_taxid": "nt_lca_taxid",
        "top_hit_taxids": "nt_top_hit_taxids",
        "top_hit_title": "nt_top_hit_title",
        "top_hit_pident": "nt_top_hit_pident",
        "top_hit_qcov": "nt_top_hit_qcov",
        "top_hit_bitscore": "nt_top_hit_bitscore",
        "top_hit_evalue": "nt_top_hit_evalue",
        "n_hits_total": "nt_n_hits_total",
        "n_hits_after_filter": "nt_n_hits_after_filter",
        "n_near_best_hits": "nt_n_near_best_hits",
        "warning": "nt_warning",
    }
    for r in RANKS_BROAD_TO_SPECIFIC:
        nt_rename[f"assignment_{r}"] = f"nt_assignment_{r}"
        nt_rename[f"lca_{r}"] = f"nt_lca_{r}"
    nt = nt.rename(columns=nt_rename)

    dia = diamond_contig.copy()
    if dia.empty:
        dia = pd.DataFrame(columns=["parent_contig"])
    dia = dia.rename(columns={"parent_contig": "contig"})

    contig_sources = []
    if "contig" in nt.columns:
        contig_sources.append(nt[["contig"]])
    if "contig" in dia.columns:
        contig_sources.append(dia[["contig"]])
    if abundance is not None and abundance_contig_col in abundance.columns:
        ab_tmp = abundance[[abundance_contig_col]].rename(columns={abundance_contig_col: "contig"})
        contig_sources.append(ab_tmp)

    contigs = pd.concat(contig_sources, ignore_index=True).drop_duplicates() if contig_sources else pd.DataFrame(columns=["contig"])
    final = contigs.merge(nt, on="contig", how="left").merge(dia, on="contig", how="left")

    # Fill nt side.
    nt_fill = {
        "nt_assignment": "unclassified",
        "nt_rank": "none",
        "nt_assignment_taxid": "",
        "nt_confidence": "none",
        "nt_method": "no_nt_assignment",
        "nt_support_fraction": 0.0,
        "nt_lca_assignment": "unclassified",
        "nt_lca_rank": "none",
        "nt_lca_taxid": "",
        "nt_warning": "no_nt_assignment",
    }
    for r in RANKS_BROAD_TO_SPECIFIC:
        nt_fill[f"nt_assignment_{r}"] = ""
        nt_fill[f"nt_lca_{r}"] = ""
    for c, v in nt_fill.items():
        if c not in final.columns:
            final[c] = v
        final[c] = final[c].fillna(v)

    # Fill diamond side.
    dia_fill = empty_diamond_contig_row("", 0, 0)
    dia_fill.pop("parent_contig", None)
    for c, v in dia_fill.items():
        if c not in final.columns:
            final[c] = v
        final[c] = final[c].fillna(v)

    # Count columns explicit ints.
    for c in ["n_orfs_total", "n_orfs_retained_for_diamond", "n_orfs_classified"]:
        if c not in final.columns:
            final[c] = 0
        final[c] = pd.to_numeric(final[c], errors="coerce").fillna(0).astype(int)

    # If no ORF metadata, make it explicit.
    no_orf_meta = final["n_orfs_total"].eq(0)
    final.loc[no_orf_meta, "diamond_method"] = "no_orf_metadata_or_no_orf_predicted"
    final.loc[no_orf_meta, "diamond_warning"] = "no_orf_metadata_or_no_orf_predicted"
    final.loc[no_orf_meta, "diamond_assignment"] = "unclassified"
    final.loc[no_orf_meta, "diamond_rank"] = "none"
    final.loc[no_orf_meta, "diamond_confidence"] = "none"
    final.loc[no_orf_meta, "diamond_support_fraction"] = 0.0

    rec = pd.DataFrame([reconcile_one(row) for _, row in final.iterrows()])
    final = pd.concat([final.reset_index(drop=True), rec], axis=1)

    if abundance is not None:
        abundance = abundance.copy()
        if abundance_contig_col != "contig":
            abundance = abundance.rename(columns={abundance_contig_col: "contig"})
        final = final.merge(abundance, on="contig", how="left")

    return final


# -------------------------
# Main
# -------------------------


def main() -> None:
    args = parse_args()
    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    tax = read_taxonomy(args.taxonomy)
    blast = read_blast(args.blast)
    diamond = read_diamond(args.diamond)
    orf_map = read_orf_map(args.orf_map)

    abundance = None
    if args.abundance:
        abundance = pd.read_csv(args.abundance, sep="\t", dtype=str)

    # BLAST nt contig-level assignments.
    nt_assign = assign_grouped_hits(
        df=blast,
        group_col="qseqid",
        tax=tax,
        mode="nt",
        args=args,
        rel_bitscore=args.nt_rel_bitscore,
    )
    if nt_assign.empty:
        nt_assign = pd.DataFrame(columns=["qseqid"])
    nt_assign.insert(0, "sample", args.sample)

    # DIAMOND ORF-level assignments.
    nr_orf_assign = assign_grouped_hits(
        df=diamond,
        group_col="qseqid",
        tax=tax,
        mode="nr",
        args=args,
        rel_bitscore=args.nr_rel_bitscore,
    )

    if not nr_orf_assign.empty:
        nr_orf_assign = nr_orf_assign.rename(columns={"qseqid": "orf_id"})
    else:
        nr_orf_assign = pd.DataFrame(columns=["orf_id"])

    # Add ORF map columns to ORF-level DIAMOND assignment; keep all ORFs from ORF map.
    if "orf_id" in orf_map.columns:
        nr_orf_assign = orf_map.merge(nr_orf_assign, on="orf_id", how="left")

    # Fill unclassified ORFs created by map merge.
    if "assignment" not in nr_orf_assign.columns:
        nr_orf_assign["assignment"] = "unclassified"
    for c, v in empty_assignment_result().items():
        if c not in nr_orf_assign.columns:
            nr_orf_assign[c] = v
        nr_orf_assign[c] = nr_orf_assign[c].fillna(v)

    if "sample" in nr_orf_assign.columns:
        nr_orf_assign["sample"] = args.sample
    else:
        nr_orf_assign.insert(0, "sample", args.sample)

    # Protein ORF -> contig collapse.
    collapse_input = nr_orf_assign.drop(columns=["sample"], errors="ignore").copy()
    diamond_contig = collapse_orfs_to_contigs(collapse_input, orf_map, args)
    if diamond_contig.empty:
        diamond_contig = pd.DataFrame(columns=["parent_contig"])
    diamond_contig.insert(0, "sample", args.sample)

    # Final lineage-aware reconciliation.
    final = reconcile_final(
        nt_assign=nt_assign.drop(columns=["sample"], errors="ignore"),
        diamond_contig=diamond_contig.drop(columns=["sample"], errors="ignore"),
        abundance=abundance,
        abundance_contig_col=args.abundance_contig_col,
    )
    final.insert(0, "sample", args.sample)

    # Clean taxid columns before writing.
    nt_assign = clean_taxid_columns(nt_assign)
    nr_orf_assign = clean_taxid_columns(nr_orf_assign)
    diamond_contig = clean_taxid_columns(diamond_contig)
    final = clean_taxid_columns(final)

    nt_assign.to_csv(f"{out_prefix}.blastn.nt.contig_taxassign.tsv", sep="\t", index=False)
    nr_orf_assign.to_csv(f"{out_prefix}.diamond.nr.orf_taxassign.tsv", sep="\t", index=False)
    diamond_contig.to_csv(f"{out_prefix}.diamond.nr.contig_taxassign.tsv", sep="\t", index=False)
    final.to_csv(f"{out_prefix}.final.contig_taxassign.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
