#!/usr/bin/env python3

import argparse
import math
import re
from pathlib import Path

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


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Lightweight taxonomy-aware consensus classifier for assembled "
            "metagenomic contigs using BLAST nt and DIAMOND nr outputs."
        )
    )

    p.add_argument("--sample", required=True)
    p.add_argument("--blast", required=True, help="BLAST nt outfmt 6 table")
    p.add_argument("--diamond", required=True, help="DIAMOND nr outfmt 6 table")
    p.add_argument("--orf-map", required=True, help="Clean ORF map TSV")
    p.add_argument("--taxonomy", required=True, help="Taxonkit taxonomy TSV with taxid/domain/phylum/class/order/family/genus/species")
    p.add_argument("--out-prefix", required=True)

    p.add_argument("--abundance", default=None, help="Optional contig abundance TSV to merge by contig/qseqid")
    p.add_argument("--abundance-contig-col", default="contig", help="Column name in abundance table containing contig IDs")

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

    return p.parse_args()


def read_blast(path):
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
    if path.stat().st_size == 0:
        return pd.DataFrame(columns=cols)

    df = pd.read_csv(path, sep="\t", names=cols, dtype=str)
    return coerce_hit_table(df)


def read_diamond(path):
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
    if path.stat().st_size == 0:
        return pd.DataFrame(columns=cols)

    df = pd.read_csv(path, sep="\t", names=cols, dtype=str)
    return coerce_hit_table(df)


def coerce_hit_table(df):
    numeric_cols = [
        "qlen",
        "pident",
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
    ]

    for c in numeric_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    if "qlen" in df.columns and "length" in df.columns:
        df["qcov"] = (df["length"] / df["qlen"]).replace([np.inf, -np.inf], np.nan)
        df["qcov"] = df["qcov"].clip(upper=1.0)
    else:
        df["qcov"] = np.nan

    df["staxids"] = df["staxids"].fillna("").astype(str)
    df["stitle"] = df["stitle"].fillna("").astype(str)

    return df


def read_taxonomy(path):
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

    tax["taxid"] = tax["taxid"].astype(str)
    tax = tax.drop_duplicates(subset=["taxid"], keep="first")
    tax = tax.set_index("taxid", drop=False)

    return tax[required]


def parse_taxids(x):
    if pd.isna(x):
        return []
    x = str(x)
    if x in ["", "0", "NA", "nan"]:
        return []
    taxids = re.split(r"[;,]", x)
    taxids = [t.strip() for t in taxids if t.strip() and t.strip() != "0"]
    return taxids


def quality_filter_hits(df, mode, args):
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


def rank_thresholds(mode, args):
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


def clean_taxon_name(x):
    if pd.isna(x):
        return ""
    x = str(x).strip()
    if x in ["", "NA", "nan", "None"]:
        return ""
    return x


def weighted_consensus_for_hits(hits, tax, mode, args, rel_bitscore):
    """
    Resolve one query/ORF/contig from its hit table.

    Uses:
    - quality-filtered hits
    - near-best bitscore window
    - support = bitscore * qcov * pident/100
    - deepest rank with sufficient weighted support
    """

    result_base = {
        "assignment": "unclassified",
        "rank": "none",
        "confidence": "none",
        "method": "no_hit",
        "support_fraction": 0.0,
        "lca_assignment": "unclassified",
        "lca_rank": "none",
        "top_hit_taxids": "",
        "top_hit_title": "",
        "top_hit_pident": np.nan,
        "top_hit_qcov": np.nan,
        "top_hit_bitscore": np.nan,
        "top_hit_evalue": np.nan,
        "n_hits_total": int(len(hits)),
        "n_hits_after_filter": 0,
        "n_near_best_hits": 0,
        "warning": "no_hits",
    }

    if hits.empty:
        return result_base

    filtered = quality_filter_hits(hits, mode, args)

    result_base["n_hits_after_filter"] = int(len(filtered))

    if filtered.empty:
        top = hits.sort_values(["bitscore", "pident", "qcov"], ascending=False).iloc[0]
        result_base.update(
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
        return result_base

    filtered = filtered.sort_values(["bitscore", "pident", "qcov"], ascending=False)
    top = filtered.iloc[0]
    best_bitscore = top["bitscore"]

    near = filtered.loc[filtered["bitscore"] >= rel_bitscore * best_bitscore].copy()
    result_base["n_near_best_hits"] = int(len(near))

    evidence_rows = []

    for _, hit in near.iterrows():
        taxids = parse_taxids(hit["staxids"])
        if not taxids:
            continue

        support = hit["bitscore"] * hit["qcov"] * (hit["pident"] / 100.0)

        if not np.isfinite(support) or support <= 0:
            continue

        # Distribute row support across all taxids listed for that hit.
        per_taxid_support = support / len(taxids)

        for taxid in taxids:
            if taxid not in tax.index:
                continue

            row = tax.loc[taxid].to_dict()
            row["taxid"] = taxid
            row["support"] = per_taxid_support
            evidence_rows.append(row)

    if not evidence_rows:
        result_base.update(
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
        return result_base

    ev = pd.DataFrame(evidence_rows)
    total_support = ev["support"].sum()

    if total_support <= 0:
        result_base["warning"] = "zero_taxonomic_support"
        return result_base

    lca_rank, lca_assignment = strict_lca_from_evidence(ev)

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

        rank_support = (
            tmp.groupby(rank, dropna=False)["support"]
            .sum()
            .sort_values(ascending=False)
        )

        top_taxon = rank_support.index[0]
        top_fraction = float(rank_support.iloc[0] / total_support)

        if top_fraction >= thresholds.get(rank, 0.70):
            assignment = top_taxon
            assignment_rank = rank
            assignment_support = top_fraction
            break

    confidence = confidence_from_assignment(
        mode=mode,
        rank=assignment_rank,
        support_fraction=assignment_support,
        near_hits=near,
        lca_rank=lca_rank,
        assignment=assignment,
        lca_assignment=lca_assignment,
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
    )

    if assignment == "ambiguous":
        method = "weighted_consensus_failed"
        confidence = "low"
    else:
        method = "weighted_consensus"

    return {
        "assignment": assignment,
        "rank": assignment_rank,
        "confidence": confidence,
        "method": method,
        "support_fraction": round(assignment_support, 4),
        "lca_assignment": lca_assignment,
        "lca_rank": lca_rank,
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


def strict_lca_from_evidence(ev):
    """
    Strict LCA using ranked names, not taxids.

    This intentionally returns rank/name rather than trying to infer an LCA taxid.
    """

    last_rank = "none"
    last_value = "unclassified"

    for rank in RANKS_BROAD_TO_SPECIFIC:
        values = set(clean_taxon_name(x) for x in ev[rank].tolist())
        values = {v for v in values if v}

        if len(values) == 1:
            last_rank = rank
            last_value = list(values)[0]
        else:
            break

    return last_rank, last_value


def rank_depth(rank):
    if rank not in RANKS_BROAD_TO_SPECIFIC:
        return -1
    return RANKS_BROAD_TO_SPECIFIC.index(rank)


def confidence_from_assignment(mode, rank, support_fraction, near_hits, lca_rank, assignment, lca_assignment):
    if rank in ["none", ""]:
        return "low"

    median_qcov = float(near_hits["qcov"].median()) if not near_hits.empty else 0
    median_pident = float(near_hits["pident"].median()) if not near_hits.empty else 0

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

    # DIAMOND/protein is more conservative.
    if specific and support_fraction >= 0.95 and median_qcov >= 0.70 and median_pident >= 85 and lca_agrees:
        return "high"
    if specific and support_fraction >= 0.85 and median_qcov >= 0.50 and median_pident >= 60:
        return "medium"
    if mid and support_fraction >= 0.70:
        return "medium"
    return "low"


def make_hit_warning(mode, assignment_rank, support_fraction, near_hits, top_hit_title, lca_rank, lca_assignment, assignment):
    warnings = []

    median_qcov = float(near_hits["qcov"].median()) if not near_hits.empty else 0
    median_pident = float(near_hits["pident"].median()) if not near_hits.empty else 0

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

    return ";".join(warnings) if warnings else "clean"


def assign_grouped_hits(df, group_col, tax, mode, args, rel_bitscore):
    rows = []

    if df.empty:
        return pd.DataFrame()

    for qid, hits in df.groupby(group_col, sort=False):
        res = weighted_consensus_for_hits(
            hits=hits,
            tax=tax,
            mode=mode,
            args=args,
            rel_bitscore=rel_bitscore,
        )
        res[group_col] = qid
        rows.append(res)

    out = pd.DataFrame(rows)

    first_cols = [group_col]
    other_cols = [c for c in out.columns if c not in first_cols]
    return out[first_cols + other_cols]


def collapse_orfs_to_contigs(orf_assign, orf_map):
    """
    Collapse ORF-level DIAMOND assignments to parent contigs.

    Uses classified ORFs only. Keeps low-confidence ORFs, but assigns lower confidence
    if only low evidence exists.
    """

    if orf_map.empty:
        return pd.DataFrame()

    all_contigs = orf_map[["parent_contig"]].drop_duplicates().copy()

    if orf_assign.empty:
        all_contigs["diamond_assignment"] = "unclassified"
        all_contigs["diamond_rank"] = "none"
        all_contigs["diamond_confidence"] = "none"
        all_contigs["diamond_method"] = "no_orf_hits"
        all_contigs["diamond_support_fraction"] = 0.0
        all_contigs["diamond_lca_assignment"] = "unclassified"
        all_contigs["diamond_lca_rank"] = "none"
        all_contigs["n_orfs_total"] = orf_map.groupby("parent_contig").size().reindex(all_contigs["parent_contig"]).values
        all_contigs["n_orfs_retained_for_diamond"] = 0
        all_contigs["n_orfs_classified"] = 0
        all_contigs["diamond_warning"] = "no_diamond_orf_assignments"
        return all_contigs

    merged = orf_map.merge(
        orf_assign,
        left_on="orf_id",
        right_on="qseqid",
        how="left",
        suffixes=("", "_orf"),
    )

    rows = []

    for contig, sub in merged.groupby("parent_contig", sort=False):
        n_orfs_total = len(sub)
        n_retained = int((sub["retained_for_diamond"] == "yes").sum()) if "retained_for_diamond" in sub.columns else np.nan

        classified = sub.loc[
            sub["assignment"].notna()
            & ~sub["assignment"].isin(["", "unclassified", "ambiguous"])
            & sub["rank"].notna()
            & ~sub["rank"].isin(["", "none"])
        ].copy()

        if classified.empty:
            rows.append(
                {
                    "parent_contig": contig,
                    "diamond_assignment": "unclassified",
                    "diamond_rank": "none",
                    "diamond_confidence": "none",
                    "diamond_method": "no_classified_orfs",
                    "diamond_support_fraction": 0.0,
                    "diamond_lca_assignment": "unclassified",
                    "diamond_lca_rank": "none",
                    "diamond_top_orf": "",
                    "diamond_top_orf_assignment": "",
                    "n_orfs_total": n_orfs_total,
                    "n_orfs_retained_for_diamond": n_retained,
                    "n_orfs_classified": 0,
                    "diamond_warning": "no_orf_predicted_or_no_orf_hit_or_all_filtered",
                }
            )
            continue

        # ORF support uses top-hit bitscore weighted by qcov/pident and ORF size.
        classified["orf_weight"] = (
            pd.to_numeric(classified["top_hit_bitscore"], errors="coerce").fillna(0)
            * pd.to_numeric(classified["top_hit_qcov"], errors="coerce").fillna(0)
            * (pd.to_numeric(classified["top_hit_pident"], errors="coerce").fillna(0) / 100.0)
            * np.log10(pd.to_numeric(classified["aa_length_est"], errors="coerce").fillna(30) + 10)
        )

        classified.loc[classified["orf_weight"] <= 0, "orf_weight"] = 1.0

        total_weight = classified["orf_weight"].sum()

        chosen_assignment = "ambiguous"
        chosen_rank = "none"
        chosen_support = 0.0

        for rank in RANKS_SPECIFIC_TO_BROAD:
            tmp = classified.loc[classified["rank"].map(rank_depth) >= rank_depth(rank)].copy()

            if tmp.empty:
                continue

            # Need taxonomy path columns? ORF assignment table only has final rank/name.
            # For contig collapse, use assignment at its assigned rank.
            rank_specific = tmp.loc[tmp["rank"] == rank]

            if rank_specific.empty:
                continue

            support = (
                rank_specific.groupby("assignment")["orf_weight"]
                .sum()
                .sort_values(ascending=False)
            )

            if support.empty:
                continue

            frac = float(support.iloc[0] / total_weight)

            threshold = {
                "species": 0.85,
                "genus": 0.75,
                "family": 0.65,
                "order": 0.65,
                "class": 0.60,
                "phylum": 0.60,
                "domain": 0.60,
            }.get(rank, 0.70)

            if frac >= threshold:
                chosen_assignment = support.index[0]
                chosen_rank = rank
                chosen_support = frac
                break

        if chosen_assignment == "ambiguous":
            # Fallback: if one ORF dominates, use it but flag.
            classified = classified.sort_values("orf_weight", ascending=False)
            top_orf = classified.iloc[0]
            dominance = float(top_orf["orf_weight"] / total_weight)

            if dominance >= 0.70:
                chosen_assignment = top_orf["assignment"]
                chosen_rank = top_orf["rank"]
                chosen_support = dominance
                method = "single_orf_dominant"
            else:
                chosen_assignment = "ambiguous"
                chosen_rank = "none"
                chosen_support = dominance
                method = "orf_consensus_failed"
        else:
            classified = classified.sort_values("orf_weight", ascending=False)
            top_orf = classified.iloc[0]
            method = "orf_weighted_consensus"

        confidence = diamond_contig_confidence(chosen_rank, chosen_support, classified)
        warning = diamond_contig_warning(chosen_rank, chosen_support, classified, method)

        rows.append(
            {
                "parent_contig": contig,
                "diamond_assignment": chosen_assignment,
                "diamond_rank": chosen_rank,
                "diamond_confidence": confidence,
                "diamond_method": method,
                "diamond_support_fraction": round(float(chosen_support), 4),
                "diamond_lca_assignment": "not_calculated_at_contig_orf_level",
                "diamond_lca_rank": "not_calculated_at_contig_orf_level",
                "diamond_top_orf": top_orf.get("orf_id", top_orf.get("qseqid", "")),
                "diamond_top_orf_assignment": top_orf.get("assignment", ""),
                "n_orfs_total": n_orfs_total,
                "n_orfs_retained_for_diamond": n_retained,
                "n_orfs_classified": int(len(classified)),
                "diamond_warning": warning,
            }
        )

    return pd.DataFrame(rows)


def diamond_contig_confidence(rank, support_fraction, classified):
    if rank in ["none", ""]:
        return "low"

    n_classified = len(classified)

    if rank in ["species", "genus"] and support_fraction >= 0.90 and n_classified >= 2:
        return "high"

    if rank in ["species", "genus", "family"] and support_fraction >= 0.75:
        return "medium"

    if rank in ["family", "order"] and support_fraction >= 0.65:
        return "medium"

    return "low"


def diamond_contig_warning(rank, support_fraction, classified, method):
    warnings = []

    if method == "single_orf_dominant":
        warnings.append("single_orf_dominant")

    if method == "orf_consensus_failed":
        warnings.append("orf_taxonomic_disagreement")

    if len(classified) == 1:
        warnings.append("single_classified_orf")

    if rank in ["domain", "phylum", "class"]:
        warnings.append("high_level_protein_assignment_only")

    if support_fraction < 0.75:
        warnings.append("weak_orf_level_consensus")

    all_warnings = []
    if "warning" in classified.columns:
        for w in classified["warning"].dropna().astype(str):
            if w and w != "clean":
                all_warnings.extend(w.split(";"))

    for w in sorted(set(all_warnings)):
        if w and w != "clean":
            warnings.append("orf_" + w)

    return ";".join(dict.fromkeys(warnings)) if warnings else "clean"


def shared_assignment(nt_row, nr_row):
    """
    Reconcile at the level of available assignment strings/ranks.

    Because final assignment rows do not carry full lineage columns, this uses
    direct assignment/rank agreement plus conservative confidence logic.
    The rank-aware lineage reconciliation happens earlier in the hit-level consensus.
    """

    nt_assignment = nt_row.get("nt_assignment", "unclassified")
    nt_rank = nt_row.get("nt_rank", "none")
    nt_conf = nt_row.get("nt_confidence", "none")

    nr_assignment = nr_row.get("diamond_assignment", "unclassified")
    nr_rank = nr_row.get("diamond_rank", "none")
    nr_conf = nr_row.get("diamond_confidence", "none")

    if nt_assignment == nr_assignment and nt_rank == nr_rank and nt_assignment not in ["", "unclassified", "ambiguous"]:
        return {
            "final_assignment": nt_assignment,
            "final_rank": nt_rank,
            "final_confidence": boost_confidence(nt_conf, nr_conf),
            "final_method": "nt_nr_same_assignment",
            "agreement_level": f"same_{nt_rank}",
            "final_warning": "clean",
        }

    # Nested taxonomy rescue:
    # e.g. nt = Streptococcus pneumoniae species, diamond = Streptococcus genus.
    # This should conservatively resolve to the broader supported rank, not ambiguous.
    if (
        nt_assignment not in ["", "unclassified", "ambiguous"]
        and nr_assignment not in ["", "unclassified", "ambiguous"]
    ):
        nt_words = str(nt_assignment).split()
        nr_words = str(nr_assignment).split()

        # species/genus nesting: "Streptococcus pneumoniae" contains genus "Streptococcus"
        if nt_rank == "species" and nr_rank == "genus":
            nt_genus = nt_words[0] if nt_words else ""
            if nt_genus == nr_assignment:
                return {
                    "final_assignment": nr_assignment,
                    "final_rank": "genus",
                    "final_confidence": boost_confidence(nt_conf, nr_conf),
                    "final_method": "nt_species_diamond_genus_nested_conservative",
                    "agreement_level": "same_genus_nested",
                    "final_warning": "species_level_nt_collapsed_to_genus_supported_by_diamond",
                }

        # reverse case: diamond species, nt genus
        if nr_rank == "species" and nt_rank == "genus":
            nr_genus = nr_words[0] if nr_words else ""
            if nr_genus == nt_assignment:
                return {
                    "final_assignment": nt_assignment,
                    "final_rank": "genus",
                    "final_confidence": boost_confidence(nt_conf, nr_conf),
                    "final_method": "diamond_species_nt_genus_nested_conservative",
                    "agreement_level": "same_genus_nested",
                    "final_warning": "species_level_diamond_collapsed_to_genus_supported_by_nt",
                }

    # If nt is high confidence, prefer nt but retain disagreement flag.
    if nt_conf == "high":
        return {
            "final_assignment": nt_assignment,
            "final_rank": nt_rank,
            "final_confidence": "high",
            "final_method": "nt_high_confidence_preferred",
            "agreement_level": "nt_preferred",
            "final_warning": disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank),
        }

    # If nt medium and diamond agrees only broadly or is weak, prefer nt.
    if nt_conf == "medium" and nr_conf in ["none", "low"]:
        return {
            "final_assignment": nt_assignment,
            "final_rank": nt_rank,
            "final_confidence": "medium",
            "final_method": "nt_medium_preferred_over_weak_diamond",
            "agreement_level": "nt_preferred",
            "final_warning": disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank),
        }

    # If diamond strong and nt absent/weak, use diamond.
    if nr_conf in ["high", "medium"] and nt_conf in ["none", "low"]:
        return {
            "final_assignment": nr_assignment,
            "final_rank": nr_rank,
            "final_confidence": nr_conf,
            "final_method": "diamond_preferred_no_good_nt",
            "agreement_level": "diamond_preferred",
            "final_warning": disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank),
        }

    # Both medium but different: choose more conservative/broader one if possible.
    if nt_conf == "medium" and nr_conf == "medium":
        nt_depth = rank_depth(nt_rank)
        nr_depth = rank_depth(nr_rank)

        if nt_depth < nr_depth:
            chosen_assignment, chosen_rank = nt_assignment, nt_rank
        elif nr_depth < nt_depth:
            chosen_assignment, chosen_rank = nr_assignment, nr_rank
        else:
            chosen_assignment, chosen_rank = nt_assignment, nt_rank

        return {
            "final_assignment": chosen_assignment,
            "final_rank": chosen_rank,
            "final_confidence": "medium",
            "final_method": "medium_nt_nr_disagreement_conservative_choice",
            "agreement_level": "partial_or_uncertain",
            "final_warning": disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank),
        }

    # nt-only.
    if nt_assignment not in ["", "unclassified", "ambiguous"] and nr_assignment in ["", "unclassified", "ambiguous"]:
        return {
            "final_assignment": nt_assignment,
            "final_rank": nt_rank,
            "final_confidence": nt_conf if nt_conf != "none" else "low",
            "final_method": "nt_only",
            "agreement_level": "nt_only",
            "final_warning": "no_classified_diamond_evidence",
        }

    # diamond-only.
    if nr_assignment not in ["", "unclassified", "ambiguous"] and nt_assignment in ["", "unclassified", "ambiguous"]:
        return {
            "final_assignment": nr_assignment,
            "final_rank": nr_rank,
            "final_confidence": nr_conf if nr_conf != "none" else "low",
            "final_method": "diamond_only",
            "agreement_level": "diamond_only",
            "final_warning": "no_classified_nt_evidence",
        }

    return {
        "final_assignment": "ambiguous",
        "final_rank": "none",
        "final_confidence": "low",
        "final_method": "unable_to_reconcile",
        "agreement_level": "conflict_or_no_evidence",
        "final_warning": disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank),
    }


def boost_confidence(a, b):
    vals = {a, b}
    if "high" in vals and ("medium" in vals or "high" in vals):
        return "high"
    if "medium" in vals:
        return "medium"
    if "low" in vals:
        return "low"
    return "none"


def disagreement_warning(nt_assignment, nt_rank, nr_assignment, nr_rank):
    warnings = []

    if nt_assignment in ["", "unclassified", "ambiguous"]:
        warnings.append("nt_unclassified_or_ambiguous")

    if nr_assignment in ["", "unclassified", "ambiguous"]:
        warnings.append("diamond_unclassified_or_ambiguous")

    if nt_assignment not in ["", "unclassified", "ambiguous"] and nr_assignment not in ["", "unclassified", "ambiguous"]:
        warnings.append("nt_diamond_assignment_difference")

        # Useful crude flag.
        nt_low = str(nt_assignment).lower()
        nr_low = str(nr_assignment).lower()

        if any(x in nt_low for x in ["phage", "siphoviridae", "myoviridae", "podoviridae", "caudoviricetes"]) and not any(
            x in nr_low for x in ["phage", "virus", "viridae", "caudoviricetes"]
        ):
            warnings.append("possible_phage_or_prophage_nt_with_bacterial_protein_hits")

    return ";".join(warnings) if warnings else "clean"


def reconcile_final(nt_assign, diamond_contig, abundance=None, abundance_contig_col="contig"):
    nt = nt_assign.copy()

    if nt.empty:
        nt = pd.DataFrame(columns=["qseqid"])

    nt = nt.rename(
        columns={
            "qseqid": "contig",
            "assignment": "nt_assignment",
            "rank": "nt_rank",
            "confidence": "nt_confidence",
            "method": "nt_method",
            "support_fraction": "nt_support_fraction",
            "lca_assignment": "nt_lca_assignment",
            "lca_rank": "nt_lca_rank",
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
    )

    dia = diamond_contig.copy()
    if dia.empty:
        dia = pd.DataFrame(columns=["parent_contig"])

    dia = dia.rename(columns={"parent_contig": "contig"})

    contigs = pd.concat(
        [
            nt[["contig"]] if "contig" in nt.columns else pd.DataFrame(columns=["contig"]),
            dia[["contig"]] if "contig" in dia.columns else pd.DataFrame(columns=["contig"]),
        ],
        ignore_index=True,
    ).drop_duplicates()

    final = contigs.merge(nt, on="contig", how="left").merge(dia, on="contig", how="left")

    fill_cols = {
        "nt_assignment": "unclassified",
        "nt_rank": "none",
        "nt_confidence": "none",
        "nt_method": "no_nt_assignment",
        "nt_warning": "no_nt_assignment",
        "diamond_assignment": "unclassified",
        "diamond_rank": "none",
        "diamond_confidence": "none",
        "diamond_method": "no_diamond_assignment",
        "diamond_warning": "no_diamond_assignment",
    }

    for c, v in fill_cols.items():
        if c not in final.columns:
            final[c] = v
        final[c] = final[c].fillna(v)

    # Clean missing ORF/DIAMOND metadata for contigs present only on the BLAST nt side.
    # This avoids NaN values in the final table and makes downstream filtering explicit.
    orf_count_cols = [
        "n_orfs_total",
        "n_orfs_retained_for_diamond",
        "n_orfs_classified",
    ]

    for c in orf_count_cols:
        if c not in final.columns:
            final[c] = 0
        final[c] = pd.to_numeric(final[c], errors="coerce").fillna(0).astype(int)

    diamond_fill_cols = {
        "diamond_assignment": "unclassified",
        "diamond_rank": "none",
        "diamond_confidence": "none",
        "diamond_method": "no_orf_metadata_or_no_orf_predicted",
        "diamond_support_fraction": 0.0,
        "diamond_lca_assignment": "unclassified",
        "diamond_lca_rank": "none",
        "diamond_top_orf": "",
        "diamond_top_orf_assignment": "",
        "diamond_warning": "no_orf_metadata_or_no_orf_predicted",
    }

    for c, v in diamond_fill_cols.items():
        if c not in final.columns:
            final[c] = v
        final[c] = final[c].fillna(v)

    # For contigs with no ORF metadata, make the DIAMOND status explicit.
    no_orf_meta = final["n_orfs_total"].eq(0)

    final.loc[no_orf_meta, "diamond_method"] = "no_orf_metadata_or_no_orf_predicted"
    final.loc[no_orf_meta, "diamond_warning"] = "no_orf_metadata_or_no_orf_predicted"
    final.loc[no_orf_meta, "diamond_assignment"] = "unclassified"
    final.loc[no_orf_meta, "diamond_rank"] = "none"
    final.loc[no_orf_meta, "diamond_confidence"] = "none"
    final.loc[no_orf_meta, "diamond_support_fraction"] = 0.0
    
    rec_rows = []
    for _, row in final.iterrows():
        rec = shared_assignment(row, row)
        rec_rows.append(rec)

    rec_df = pd.DataFrame(rec_rows)
    final = pd.concat([final.reset_index(drop=True), rec_df], axis=1)

    if abundance is not None:
        abundance = abundance.copy()
        if abundance_contig_col != "contig":
            abundance = abundance.rename(columns={abundance_contig_col: "contig"})
        final = final.merge(abundance, on="contig", how="left")

    return final


def main():
    args = parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    tax = read_taxonomy(args.taxonomy)

    blast = read_blast(args.blast)
    diamond = read_diamond(args.diamond)

    orf_map = pd.read_csv(args.orf_map, sep="\t", dtype=str).fillna("")
    for c in ["start", "end", "nt_length", "aa_length_est"]:
        if c in orf_map.columns:
            orf_map[c] = pd.to_numeric(orf_map[c], errors="coerce")

    abundance = None
    if args.abundance:
        abundance = pd.read_csv(args.abundance, sep="\t", dtype=str)

    # BLAST nt contig-level assignment.
    nt_assign = assign_grouped_hits(
        df=blast,
        group_col="qseqid",
        tax=tax,
        mode="nt",
        args=args,
        rel_bitscore=args.nt_rel_bitscore,
    )

    nt_assign.insert(0, "sample", args.sample)

    # DIAMOND ORF-level assignment.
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

    # Add ORF map columns to ORF-level DIAMOND assignment.
    if not nr_orf_assign.empty and "orf_id" in orf_map.columns:
        nr_orf_assign = orf_map.merge(nr_orf_assign, on="orf_id", how="left")

    # Add sample column once.
    if "sample" in nr_orf_assign.columns:
        nr_orf_assign["sample"] = args.sample
    else:
        nr_orf_assign.insert(0, "sample", args.sample)

    # For collapse, need assignment table with qseqid or orf_id.
    collapse_input = nr_orf_assign.copy()
    if "qseqid" not in collapse_input.columns and "orf_id" in collapse_input.columns:
        collapse_input["qseqid"] = collapse_input["orf_id"]

    diamond_contig = collapse_orfs_to_contigs(collapse_input, orf_map)
    if not diamond_contig.empty:
        diamond_contig.insert(0, "sample", args.sample)

    final = reconcile_final(
        nt_assign=nt_assign.drop(columns=["sample"], errors="ignore"),
        diamond_contig=diamond_contig.drop(columns=["sample"], errors="ignore"),
        abundance=abundance,
        abundance_contig_col=args.abundance_contig_col,
    )

    final.insert(0, "sample", args.sample)

    # Clean taxid-like columns that may have been converted to float-looking strings
    # during pandas merges, e.g. 365659.0 -> 365659.
    taxid_like_cols = [
        "top_hit_taxids",
        "nt_top_hit_taxids",
        "diamond_top_hit_taxids",
        "top_hit_taxid",
        "nt_top_hit_taxid",
        "diamond_top_hit_taxid",
    ]

    for df in [nt_assign, nr_orf_assign, diamond_contig, final]:
        for c in taxid_like_cols:
            if c in df.columns:
                df[c] = (
                    df[c]
                    .fillna("")
                    .astype(str)
                    .str.replace(r"\.0$", "", regex=True)
                    .replace("nan", "")
                    .replace("NA", "")
                )

    nt_assign.to_csv(f"{out_prefix}.blastn.nt.contig_taxassign.tsv", sep="\t", index=False)
    nr_orf_assign.to_csv(f"{out_prefix}.diamond.nr.orf_taxassign.tsv", sep="\t", index=False)
    diamond_contig.to_csv(f"{out_prefix}.diamond.nr.contig_taxassign.tsv", sep="\t", index=False)
    final.to_csv(f"{out_prefix}.final.contig_taxassign.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
