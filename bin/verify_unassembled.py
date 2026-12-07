#!/usr/bin/env python3
"""Targeted multi-stage alignment verification for unassembled Kraken2 candidate reads."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

_VIRAL_REALM_OR_ROOT_TAXIDS: frozenset[int] = frozenset(
    {
        10239,  # Viruses
        2559587,  # Riboviria
        2731341,  # Duplodnaviria
        2731342,  # Monodnaviria
        2732007,  # Varidnaviria
        2840029,  # Adnaviria
        2842242,  # Ribozyviria
        3044472,  # Singelaviria
    }
)

_VIRAL_REALM_NAMES: frozenset[str] = frozenset(
    {
        "viruses",
        "riboviria",
        "duplodnaviria",
        "monodnaviria",
        "varidnaviria",
        "adnaviria",
        "ribozyviria",
        "singelaviria",
    }
)

_SYNTHETIC_OR_ARTIFICIAL_TAXIDS: frozenset[int] = frozenset(
    {
        28384,  # other sequences
        32630,  # synthetic construct
        81077,  # artificial sequences
    }
)

_DEFAULT_TIER1_WATCHLIST_TAXIDS: frozenset[int] = frozenset(
    {
        # Viral high-consequence families/genera/species (canonical manifest watchlist + legacy TaxIDs)
        10242,  # Orthopoxvirus
        11019,  # Alphavirus
        11072,  # Japanese encephalitis virus (legacy/species)
        11118,  # Coronaviridae
        11158,  # Paramyxoviridae
        11266,  # Filoviridae
        11286,  # Lyssavirus
        11308,  # Orthomyxoviridae
        11584,  # Phlebovirus
        11589,  # Uukuvirus
        11617,  # Arenaviridae
        121791,  # Nipah virus (legacy)
        178830,  # Bornaviridae
        186538,  # Zaire ebolavirus (legacy)
        260964,  # Henipavirus
        694009,  # SARS-related coronavirus (legacy)
        928303,  # Hendra henipavirus (legacy)
        1335626,  # MERS-CoV
        1980413,  # Hantaviridae
        1980415,  # Nairoviridae
        1980416,  # Peribunyaviridae
        2697049,  # SARS-CoV-2
        2733256,  # Bandavirus
        3044782,  # Orthoflavivirus
        3052223,  # Henipavirus hendraense
        3052225,  # Henipavirus nipahense
        3418604,  # Betacoronavirus pandemicum
        # Bacterial, parasitic, and fungal Tier-1 pathogens
        173,
        235,
        236,
        263,
        487,
        632,
        666,
        777,
        782,
        784,
        1392,
        1491,
        1639,
        1773,
        5207,
        5501,
        5658,
        5661,
        5691,
        5693,
        5763,
        5811,
        5833,
        5850,
        5855,
        5858,
        13373,
        28450,
        29459,
        29461,
        36330,
        36855,
        66527,
        83554,
        120576,
        120577,
        199306,
        498019,
        1218315,
    }
)

_EVIDENCE_HEADER = (
    "sample_id\ttaxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\t"
    "read_dispersion_kmer_bins\tverified_by_alignment\tbest_hit_taxid\tbest_pident\t"
    "rpm_total_reads\treads_sampled_for_verify\treads_aligned\treads_taxon_confirmed\t"
    "verified_fraction\tbest_hit_evalue\tis_tier1_alert\n"
)

_K2_TAXID_RE = re.compile(r"\|k2_taxid=(\d+)")


def _parse_dmp_fields(line: str) -> list[str]:
    stripped = line.rstrip("\r\n")
    if stripped.endswith("\t|"):
        stripped = stripped[:-2]
    elif stripped.endswith("|"):
        stripped = stripped[:-1]
    return [part.strip() for part in stripped.split("\t|\t")]


class _MiniTaxDump:
    def __init__(self, taxdump_dir: Path | None) -> None:
        self.nodes: dict[int, tuple[int, str]] = {}
        self.names: dict[int, str] = {}
        self.merged: dict[int, int] = {}
        if taxdump_dir is None or not taxdump_dir.is_dir():
            return

        nodes_path = taxdump_dir / "nodes.dmp"
        if nodes_path.is_file():
            with nodes_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if len(fields) >= 3:
                        try:
                            tid = int(fields[0])
                            parent = int(fields[1])
                        except ValueError:
                            continue
                        self.nodes[tid] = (parent, fields[2].strip().lower())

        names_path = taxdump_dir / "names.dmp"
        if names_path.is_file():
            with names_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if len(fields) >= 4 and fields[3] == "scientific name":
                        try:
                            tid = int(fields[0])
                        except ValueError:
                            continue
                        self.names[tid] = fields[1]

        merged_path = taxdump_dir / "merged.dmp"
        if merged_path.is_file():
            with merged_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
                for raw in fh:
                    if not raw.strip():
                        continue
                    fields = _parse_dmp_fields(raw)
                    if len(fields) >= 2:
                        try:
                            old_tid = int(fields[0])
                            new_tid = int(fields[1])
                        except ValueError:
                            continue
                        self.merged[old_tid] = new_tid

    @property
    def is_loaded(self) -> bool:
        return bool(self.nodes or self.merged)

    @lru_cache(maxsize=65536)  # noqa: B019
    def resolve(self, taxid: int) -> int:
        if taxid <= 0 or not self.is_loaded:
            return taxid
        if taxid in self.nodes:
            return taxid
        cur = taxid
        visited: set[int] = set()
        while cur in self.merged and cur not in visited and len(visited) < 128:
            visited.add(cur)
            nxt = self.merged[cur]
            if nxt in self.nodes:
                return nxt
            cur = nxt
        return cur

    @lru_cache(maxsize=65536)  # noqa: B019
    def ancestors(self, taxid: int) -> tuple[int, ...]:
        resolved = self.resolve(taxid)
        if resolved not in self.nodes:
            return (resolved,) if resolved > 0 else ()
        chain: list[int] = []
        visited: set[int] = set()
        cur = resolved
        while cur in self.nodes and cur not in visited and len(visited) < 128:
            visited.add(cur)
            chain.append(cur)
            parent_id, _ = self.nodes[cur]
            if parent_id == cur:
                break
            cur = parent_id
        return tuple(chain)

    @lru_cache(maxsize=65536)  # noqa: B019
    def species_of(self, taxid: int) -> int | None:
        for anc in self.ancestors(taxid):
            node = self.nodes.get(anc)
            if node is not None and node[1] == "species":
                return anc
        return None

    def is_descendant(self, hit_tid: int, cand_tid: int) -> bool:
        res_hit = self.resolve(hit_tid)
        res_cand = self.resolve(cand_tid)
        if res_hit == res_cand:
            return True
        return res_cand in self.ancestors(res_hit)


def _load_taxid_file(raw_path: str) -> set[int]:
    if not raw_path or not raw_path.strip():
        return set()
    path = Path(raw_path.strip())
    if not path.is_file():
        return set()
    out: set[int] = set()
    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            first_tok = re.split(r"[\t,\s]+", line)[0]
            try:
                tid = int(first_tok)
            except ValueError:
                continue
            if tid > 0:
                out.add(tid)
    return out


def _parse_bool(raw: str | bool) -> bool:
    if isinstance(raw, bool):
        return raw
    return raw.strip().lower() in {"1", "true", "yes", "y", "on"}


def _is_watchlist_tier1(
    taxid: int,
    taxdump: _MiniTaxDump,
    watchlist: set[int],
) -> bool:
    """Return True strictly when taxid (or an ancestor) is in the Tier-1 watchlist."""
    res_tid = taxdump.resolve(taxid)
    ancs = taxdump.ancestors(res_tid)
    if not ancs:
        ancs = (res_tid,)
    return any(anc in watchlist for anc in ancs)


def _is_viral_taxid(taxid: int, taxdump: _MiniTaxDump) -> bool:
    """Return True when taxid belongs to Viruses/viral realms."""
    res_tid = taxdump.resolve(taxid)
    ancs = taxdump.ancestors(res_tid)
    if not ancs:
        ancs = (res_tid,)
    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in _VIRAL_REALM_OR_ROOT_TAXIDS or anc_name in _VIRAL_REALM_NAMES:
            return True
    return False


def _is_synthetic_or_artificial_taxid(taxid: int, taxdump: _MiniTaxDump) -> bool:
    """Return True when taxid is synthetic/artificial (32630, 81077, 28384) or a descendant."""
    res_tid = taxdump.resolve(taxid)
    if taxid in _SYNTHETIC_OR_ARTIFICIAL_TAXIDS or res_tid in _SYNTHETIC_OR_ARTIFICIAL_TAXIDS:
        return True
    ancs = taxdump.ancestors(res_tid)
    return any(anc in _SYNTHETIC_OR_ARTIFICIAL_TAXIDS for anc in ancs)


def _is_stage2_eligible(
    taxid: int,
    taxdump: _MiniTaxDump,
    watchlist: set[int],
    tsv_is_tier1: bool = False,
) -> bool:
    """Return True when taxid is eligible for Stage-2/3 sensitive fallback (watchlist or viral)."""
    if tsv_is_tier1:
        return True
    res_tid = taxdump.resolve(taxid)
    ancs = taxdump.ancestors(res_tid)
    if not ancs:
        ancs = (res_tid,)
    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in watchlist or anc in _VIRAL_REALM_OR_ROOT_TAXIDS or anc_name in _VIRAL_REALM_NAMES:
            return True
    return False


def _nt_prefix_exists(nt_prefix: str) -> bool:
    cleaned = nt_prefix.strip()
    if not cleaned:
        return False
    for suffix in (".nal", ".nhr", ".00.nhr", ".nin", ".00.nin"):
        if Path(f"{cleaned}{suffix}").exists():
            return True
    return False


def _read_candidates_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    rows: list[dict[str, str]] = []
    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        header: list[str] | None = None
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if header is None:
                header = [col.strip() for col in parts]
                continue
            if len(parts) < 6:
                continue
            row: dict[str, str] = {}
            for idx, col in enumerate(header):
                row[col] = parts[idx].strip() if idx < len(parts) else ""
            if not row.get("taxid"):
                continue
            rows.append(row)
    return rows


def _read_candidates_fasta(path: Path) -> list[tuple[str, int | None, list[str]]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    records: list[tuple[str, int | None, list[str]]] = []
    qseqid: str | None = None
    k2_tid: int | None = None
    seq_lines: list[str] = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(">"):
                if qseqid is not None:
                    records.append((qseqid, k2_tid, seq_lines))
                hdr_body = line[1:].strip()
                qseqid = hdr_body.split()[0] if hdr_body else ""
                match = _K2_TAXID_RE.search(hdr_body)
                k2_tid = int(match.group(1)) if match else None
                seq_lines = []
            elif qseqid is not None:
                seq_lines.append(line.strip())
        if qseqid is not None:
            records.append((qseqid, k2_tid, seq_lines))

    return records


def _run_aligner(cmd: list[str]) -> str:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    except subprocess.CalledProcessError as exc:
        if exc.stderr:
            sys.stderr.write(exc.stderr)
        sys.exit(exc.returncode if exc.returncode != 0 else 1)
    return proc.stdout


def _parse_hits(
    stdout_text: str,
) -> list[tuple[str, list[int], float, float, float, str]]:
    hits: list[tuple[str, list[int], float, float, float, str]] = []
    for raw_line in stdout_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        qseqid = parts[0].strip()
        raw_staxids = parts[1].strip()
        try:
            pident = float(parts[2])
            evalue_str = parts[3].strip()
            evalue = float(evalue_str)
            bitscore = float(parts[4])
        except ValueError:
            continue
        if not (math.isfinite(pident) and math.isfinite(evalue) and math.isfinite(bitscore)):
            continue
        if evalue < 0.0:
            evalue = 0.0
            evalue_str = "0.0"
        staxid_list: list[int] = []
        for tok in raw_staxids.split(";"):
            tok_clean = tok.strip()
            if not tok_clean:
                continue
            try:
                tid = int(tok_clean)
            except ValueError:
                continue
            if tid > 0:
                staxid_list.append(tid)
        hits.append((qseqid, staxid_list, pident, evalue, bitscore, evalue_str))
    return hits


def _confirm_hit_taxid(
    hit_staxids: list[int],
    cand_tid: int,
    taxdump: _MiniTaxDump,
) -> int | None:
    res_cand = taxdump.resolve(cand_tid)
    cand_species = taxdump.species_of(res_cand) if taxdump.is_loaded else None
    confirming: list[int] = []

    for raw_h in hit_staxids:
        res_h = taxdump.resolve(raw_h)
        if res_h == res_cand or raw_h == cand_tid:
            return res_h
        if taxdump.is_loaded:
            if taxdump.is_descendant(res_h, res_cand):
                confirming.append(res_h)
                continue
            hit_species = taxdump.species_of(res_h)
            if cand_species is not None and hit_species is not None and hit_species == cand_species:
                confirming.append(res_h)

    return confirming[0] if confirming else None


def _has_competing_cellular_taxon(
    hit_staxids: list[int],
    cand_tid: int,
    taxdump: _MiniTaxDump,
) -> bool:
    """Return True when hit_staxids includes a species-distinct cellular taxon."""
    res_cand = taxdump.resolve(cand_tid)
    cand_species = taxdump.species_of(res_cand) if taxdump.is_loaded else None
    for raw_h in hit_staxids:
        res_h = taxdump.resolve(raw_h)
        if res_h == res_cand or raw_h == cand_tid:
            continue
        if _is_synthetic_or_artificial_taxid(res_h, taxdump):
            continue
        if taxdump.is_loaded:
            if taxdump.is_descendant(res_h, res_cand):
                continue
            hit_species = taxdump.species_of(res_h)
            if cand_species is not None and hit_species is not None and hit_species == cand_species:
                continue
        if not _is_viral_taxid(res_h, taxdump):
            return True
    return False


def _select_confirmed_query_hits(
    hits: list[tuple[str, list[int], float, float, float, str]],
    read_to_cand: dict[str, int],
    base_id_to_cand: dict[str, int],
    taxdump: _MiniTaxDump,
    top_band_frac: float,
    competitor_tie_frac: float,
) -> tuple[
    dict[int, set[str]],
    dict[int, set[str]],
    dict[int, tuple[tuple[float, float, float], int, float, str]],
]:
    """Evaluate hits per read with top-band species confirmation and tie rejection."""
    reads_aligned: dict[int, set[str]] = defaultdict(set)
    reads_confirmed: dict[int, set[str]] = defaultdict(set)
    best_hit: dict[int, tuple[tuple[float, float, float], int, float, str]] = {}
    grouped: dict[tuple[int, str], list[tuple[list[int], float, float, float, str]]] = defaultdict(
        list
    )

    for qseqid, staxid_list, pident, evalue, bitscore, evalue_str in hits:
        hit_cand_tid = read_to_cand.get(qseqid)
        if hit_cand_tid is None:
            hit_cand_tid = base_id_to_cand.get(qseqid.split("|k2_taxid=")[0])
        if hit_cand_tid is None:
            continue
        reads_aligned[hit_cand_tid].add(qseqid)
        grouped[(hit_cand_tid, qseqid)].append(
            (staxid_list, pident, evalue, bitscore, evalue_str)
        )

    for (hit_cand_tid, qseqid), q_hits in grouped.items():
        b_max_q = max(item[3] for item in q_hits)
        top_thresh = top_band_frac * b_max_q
        comp_thresh = competitor_tie_frac * b_max_q
        cand_is_viral = _is_viral_taxid(hit_cand_tid, taxdump)

        # If the strictly-best bitscore is achieved exclusively by synthetic/artificial
        # constructs (e.g., cloning vector / plasmid backbone beating any natural hit),
        # never promote the read even when a target hit falls inside top_band_frac.
        max_hits = [item for item in q_hits if item[3] >= b_max_q]
        if max_hits and all(
            bool(staxid_list)
            and all(_is_synthetic_or_artificial_taxid(raw_h, taxdump) for raw_h in staxid_list)
            for staxid_list, _pident, _evalue, _bitscore, _evalue_str in max_hits
        ):
            continue

        competing_tie = False
        for staxid_list, _pident, _evalue, bitscore, _evalue_str in q_hits:
            if bitscore < comp_thresh:
                continue
            if cand_is_viral:
                if _confirm_hit_taxid(staxid_list, hit_cand_tid, taxdump) is None and any(
                    not _is_viral_taxid(raw_h, taxdump)
                    and not _is_synthetic_or_artificial_taxid(raw_h, taxdump)
                    for raw_h in staxid_list
                ):
                    competing_tie = True
                    break
            else:
                if _has_competing_cellular_taxon(staxid_list, hit_cand_tid, taxdump):
                    competing_tie = True
                    break
        if competing_tie:
            continue

        best_q_confirm: tuple[tuple[float, float, float], int, float, str] | None = None
        for staxid_list, pident, evalue, bitscore, evalue_str in q_hits:
            if bitscore < top_thresh:
                continue
            confirmed_h_tid = _confirm_hit_taxid(staxid_list, hit_cand_tid, taxdump)
            if confirmed_h_tid is None:
                continue
            score_key = (bitscore, -evalue, pident)
            if best_q_confirm is None or score_key > best_q_confirm[0]:
                best_q_confirm = (score_key, confirmed_h_tid, pident, evalue_str)

        if best_q_confirm is None:
            continue
        reads_confirmed[hit_cand_tid].add(qseqid)
        prev = best_hit.get(hit_cand_tid)
        if prev is None or best_q_confirm[0] > prev[0]:
            best_hit[hit_cand_tid] = best_q_confirm

    return reads_aligned, reads_confirmed, best_hit


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Verify unassembled Kraken2 candidate reads via multi-stage alignment."
    )
    parser.add_argument("--sample-id", required=True, help="Sample identifier")
    parser.add_argument(
        "--candidates-tsv", required=True, help="Candidates TSV from UNASSEMBLED_KMER"
    )
    parser.add_argument(
        "--candidates-fa", required=True, help="Candidates FASTA from UNASSEMBLED_KMER"
    )
    parser.add_argument("--out", required=True, help="Output 16-col unassembled_evidence.tsv path")
    parser.add_argument("--taxdump-dir", default="", help="Optional NCBI TaxDump directory")
    parser.add_argument("--nt-prefix", default="", help="Optional BLAST core_nt prefix")
    parser.add_argument(
        "--viral-nt-prefix",
        default="",
        help="Optional compact viral/Tier-1 BLAST DB prefix for fast Stage 2 dc-megablast",
    )
    parser.add_argument(
        "--unasm_verify_dc_megablast",
        "--unasm-verify-dc-megablast",
        dest="unasm_verify_dc_megablast",
        nargs="?",
        const="true",
        default="false",
        help="Enable Stage 2 dc-megablast fallback against full core_nt (default: false; gated on 0 megablast hits & >=3 pairs across >=2 bins)",
    )
    parser.add_argument("--dmnd-db", default="", help="Optional DIAMOND NR database path")
    parser.add_argument(
        "--unasm_verify_dmnd_fallback",
        "--unasm-verify-dmnd-fallback",
        dest="unasm_verify_dmnd_fallback",
        nargs="?",
        const="true",
        default="false",
        help="Enable DIAMOND blastx fallback for unhit Tier-1 reads (default: false)",
    )
    parser.add_argument(
        "--tier1-watchlist", default="", help="Optional Tier-1 TaxID watchlist file"
    )
    parser.add_argument(
        "--min-tier1-confirmed",
        type=int,
        default=3,
        help="Minimum aligned taxon-confirmed reads required to emit is_tier1_alert=true",
    )
    parser.add_argument(
        "--min-tier1-verified-fraction",
        type=float,
        default=0.50,
        help="Minimum verified_fraction required to emit is_tier1_alert=true",
    )
    parser.add_argument(
        "--min-tier1-kmer-bins",
        type=int,
        default=3,
        help="Minimum read_dispersion_kmer_bins required to emit is_tier1_alert=true",
    )
    parser.add_argument(
        "--top-band-frac",
        type=float,
        default=0.99,
        help="Minimum bitscore fraction of per-read b_max to consider a hit in top band",
    )
    parser.add_argument(
        "--competitor-tie-frac",
        type=float,
        default=0.98,
        help="Minimum bitscore fraction of per-read b_max for a competing taxon tie to reject confirmation",
    )
    parser.add_argument("--threads", type=int, default=4, help="CPU threads")
    parser.add_argument(
        "--max-target-seqs",
        type=int,
        default=100,
        help="Maximum target sequences per query read for BLAST/DIAMOND verification (default: 100)",
    )
    parser.add_argument("--evalue", default="1e-5", help="Alignment E-value threshold")
    parser.add_argument("--stub", action="store_true", help="Run in stub mode")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    candidates_tsv = Path(args.candidates_tsv)
    candidates_fa = Path(args.candidates_fa)
    candidate_rows = _read_candidates_tsv(candidates_tsv)

    if not candidate_rows:
        out_path.write_text(_EVIDENCE_HEADER, encoding="utf-8")
        return 0

    taxdump_dir = Path(args.taxdump_dir) if args.taxdump_dir.strip() else None
    taxdump = _MiniTaxDump(taxdump_dir)
    watchlist: set[int] = set(_DEFAULT_TIER1_WATCHLIST_TAXIDS)
    watchlist.update(_load_taxid_file(args.tier1_watchlist))

    # Map candidate taxids (both raw TSV taxid and TaxDump-resolved taxid -> canonical row taxid).
    cand_taxids: set[int] = set()
    resolved_to_cand: dict[int, int] = {}
    cand_tier1_flag: dict[int, bool] = {}
    cand_stage2_flag: dict[int, bool] = {}
    cand_read_pairs: dict[int, int] = {}
    cand_kmer_bins: dict[int, int] = {}

    parsed_rows: list[tuple[int, dict[str, str]]] = []
    for row in candidate_rows:
        try:
            cand_tid = int(row["taxid"])
        except ValueError:
            continue
        cand_taxids.add(cand_tid)
        resolved_to_cand[taxdump.resolve(cand_tid)] = cand_tid
        tsv_t1 = _parse_bool(row.get("is_tier1_candidate", "false"))
        cand_tier1_flag[cand_tid] = _is_watchlist_tier1(cand_tid, taxdump, watchlist)
        cand_stage2_flag[cand_tid] = _is_stage2_eligible(cand_tid, taxdump, watchlist, tsv_t1)
        try:
            cand_read_pairs[cand_tid] = int(row.get("read_pairs", "0"))
        except ValueError:
            cand_read_pairs[cand_tid] = 0
        try:
            cand_kmer_bins[cand_tid] = int(row.get("read_dispersion_kmer_bins", "0"))
        except ValueError:
            cand_kmer_bins[cand_tid] = 0
        parsed_rows.append((cand_tid, row))

    if not parsed_rows:
        out_path.write_text(_EVIDENCE_HEADER, encoding="utf-8")
        return 0

    fa_records = _read_candidates_fasta(candidates_fa)

    # Link FASTA reads to candidate taxids.
    read_to_cand: dict[str, int] = {}
    base_id_to_cand: dict[str, int] = {}
    sampled_counts: dict[int, int] = defaultdict(int)

    for qseqid, k2_tid, _seq_lines in fa_records:
        matched_cand: int | None = None
        if k2_tid is not None:
            if k2_tid in cand_taxids:
                matched_cand = k2_tid
            else:
                res_k2 = taxdump.resolve(k2_tid)
                if res_k2 in resolved_to_cand:
                    matched_cand = resolved_to_cand[res_k2]
                elif taxdump.is_loaded:
                    for anc in taxdump.ancestors(res_k2):
                        if anc in cand_taxids:
                            matched_cand = anc
                            break
                        if anc in resolved_to_cand:
                            matched_cand = resolved_to_cand[anc]
                            break
        if matched_cand is not None:
            read_to_cand[qseqid] = matched_cand
            base_id = qseqid.split("|k2_taxid=")[0]
            base_id_to_cand[base_id] = matched_cand
            sampled_counts[matched_cand] += 1

    if args.stub:
        with out_path.open("w", encoding="utf-8", newline="\n") as out_fh:
            out_fh.write(_EVIDENCE_HEADER)
            for cand_tid, row in parsed_rows:
                n_sampled = sampled_counts.get(cand_tid, 0)
                if n_sampled == 0 and row.get("reads_sampled_for_verify", "").strip():
                    try:
                        n_sampled = max(0, int(row["reads_sampled_for_verify"]))
                    except ValueError:
                        n_sampled = 0
                v_frac = "1.0" if n_sampled > 0 else "0.0"
                is_t1_alert = "true" if cand_tier1_flag.get(cand_tid, False) else "false"
                out_fh.write(
                    "\t".join(
                        [
                            args.sample_id,
                            str(cand_tid),
                            row.get("scientific_name", ""),
                            row.get("read_pairs", "0"),
                            row.get("distinct_kmer_positions", "0"),
                            row.get("read_dispersion_kmer_bins", "0"),
                            "true",
                            str(cand_tid),
                            "98.5",
                            row.get("rpm_total_reads", "0.0"),
                            str(n_sampled),
                            str(n_sampled),
                            str(n_sampled),
                            v_frac,
                            "1e-25",
                            is_t1_alert,
                        ]
                    )
                    + "\n"
                )
        return 0

    # Alignment stages.
    all_hits: list[tuple[str, list[int], float, float, float, str]] = []
    blast_ran = False
    stage1_hit_qseqids: set[str] = set()
    stage2_hit_qseqids: set[str] = set()

    has_nt = bool(fa_records) and _nt_prefix_exists(args.nt_prefix)
    has_viral_nt = bool(fa_records) and _nt_prefix_exists(args.viral_nt_prefix)
    dc_megablast_enabled = _parse_bool(args.unasm_verify_dc_megablast)
    dmnd_enabled = _parse_bool(args.unasm_verify_dmnd_fallback)
    dmnd_path = Path(args.dmnd_db.strip()) if args.dmnd_db.strip() else None
    has_dmnd = dmnd_enabled and dmnd_path is not None and dmnd_path.is_file()

    max_target_seqs_str = str(max(1, args.max_target_seqs))
    stage1_confirmed_taxa: set[int] = set()
    if has_nt:
        blast_ran = True
        stage1_out = _run_aligner(
            [
                "blastn",
                "-task",
                "megablast",
                "-db",
                args.nt_prefix.strip(),
                "-query",
                str(candidates_fa),
                "-max_hsps",
                "1",
                "-max_target_seqs",
                max_target_seqs_str,
                "-evalue",
                str(args.evalue),
                "-num_threads",
                str(args.threads),
                "-outfmt",
                "6 qseqid staxids pident evalue bitscore",
            ]
        )
        stage1_hits = _parse_hits(stage1_out)
        all_hits.extend(stage1_hits)
        stage1_hit_qseqids = {h[0] for h in stage1_hits}
        _, stage1_reads_confirmed, _ = _select_confirmed_query_hits(
            stage1_hits,
            read_to_cand,
            base_id_to_cand,
            taxdump,
            args.top_band_frac,
            args.competitor_tie_frac,
        )
        stage1_confirmed_taxa.update(
            tid for tid, qset in stage1_reads_confirmed.items() if qset
        )

    # Stage 2: dc-megablast fallback.
    # - Disabled by default against full 2.3 TB core_nt (prevents >1h walltime timeouts).
    # - Auto-runs against a compact --viral-nt-prefix DB when configured.
    # - When explicitly opted in on full core_nt (--unasm_verify_dc_megablast true), gated
    #   strictly on taxa with 0 megablast-confirmed reads AND >=3 pairs across >=2 k-mer bins.
    stage2_db = ""
    stage2_strict_gate = False
    if has_viral_nt:
        stage2_db = args.viral_nt_prefix.strip()
        stage2_strict_gate = False
    elif has_nt and dc_megablast_enabled:
        stage2_db = args.nt_prefix.strip()
        stage2_strict_gate = True

    if stage2_db and fa_records:
        blast_ran = True
        stage2_unhit: list[tuple[str, list[str]]] = []
        for qseqid, _k2_tid, seq_lines in fa_records:
            if qseqid in stage1_hit_qseqids or not seq_lines:
                continue
            cand_tid_for_read = read_to_cand.get(qseqid)
            if cand_tid_for_read is None or not cand_stage2_flag.get(cand_tid_for_read, False):
                continue
            if stage2_strict_gate:
                if cand_tid_for_read in stage1_confirmed_taxa:
                    continue
                if cand_read_pairs.get(cand_tid_for_read, 0) < 3:
                    continue
                if cand_kmer_bins.get(cand_tid_for_read, 0) < 2:
                    continue
            stage2_unhit.append((qseqid, seq_lines))
        if stage2_unhit:
            with tempfile.TemporaryDirectory() as tmp_dir:
                dc_fa = Path(tmp_dir) / "tier1_unhit_dc.fa"
                with dc_fa.open("w", encoding="utf-8", newline="\n") as fh:
                    for qseqid, seq_lines in stage2_unhit:
                        fh.write(f">{qseqid}\n")
                        for sl in seq_lines:
                            fh.write(f"{sl}\n")
                stage2_out = _run_aligner(
                    [
                        "blastn",
                        "-task",
                        "dc-megablast",
                        "-db",
                        stage2_db,
                        "-query",
                        str(dc_fa),
                        "-max_hsps",
                        "1",
                        "-max_target_seqs",
                        max_target_seqs_str,
                        "-evalue",
                        str(args.evalue),
                        "-num_threads",
                        str(args.threads),
                        "-outfmt",
                        "6 qseqid staxids pident evalue bitscore",
                    ]
                )
                stage2_hits = _parse_hits(stage2_out)
                all_hits.extend(stage2_hits)
                stage2_hit_qseqids = {h[0] for h in stage2_hits}

    # Stage 3: gated diamond blastx fallback.
    if has_dmnd and fa_records:
        assert dmnd_path is not None
        if blast_ran:
            hit_so_far = stage1_hit_qseqids | stage2_hit_qseqids
            dmnd_records = [
                (qseqid, seq_lines)
                for qseqid, _k2_tid, seq_lines in fa_records
                if qseqid not in hit_so_far
                and qseqid in read_to_cand
                and cand_stage2_flag.get(read_to_cand[qseqid], False)
                and seq_lines
            ]
        else:
            dmnd_records = [
                (qseqid, seq_lines) for qseqid, _k2_tid, seq_lines in fa_records if seq_lines
            ]

        if dmnd_records:
            with tempfile.TemporaryDirectory() as tmp_dir:
                dmnd_fa = Path(tmp_dir) / "dmnd_fallback.fa"
                with dmnd_fa.open("w", encoding="utf-8", newline="\n") as fh:
                    for qseqid, seq_lines in dmnd_records:
                        fh.write(f">{qseqid}\n")
                        for sl in seq_lines:
                            fh.write(f"{sl}\n")
                stage3_out = _run_aligner(
                    [
                        "diamond",
                        "blastx",
                        "--db",
                        str(dmnd_path),
                        "--query",
                        str(dmnd_fa),
                        "--max-target-seqs",
                        max_target_seqs_str,
                        "--evalue",
                        str(args.evalue),
                        "--threads",
                        str(args.threads),
                        "--outfmt",
                        "6",
                        "qseqid",
                        "staxids",
                        "pident",
                        "evalue",
                        "bitscore",
                    ]
                )
                all_hits.extend(_parse_hits(stage3_out))

    # Aggregate aligned / confirmed counts and best confirmed hit per candidate taxon.
    reads_aligned, reads_confirmed, best_hit = _select_confirmed_query_hits(
        all_hits,
        read_to_cand,
        base_id_to_cand,
        taxdump,
        args.top_band_frac,
        args.competitor_tie_frac,
    )

    with out_path.open("w", encoding="utf-8", newline="\n") as out_fh:
        out_fh.write(_EVIDENCE_HEADER)
        for cand_tid, row in parsed_rows:
            n_sampled = sampled_counts.get(cand_tid, 0)
            n_aligned = len(reads_aligned.get(cand_tid, set()))
            n_confirmed = len(reads_confirmed.get(cand_tid, set()))
            verified = n_confirmed > 0
            verified_str = "true" if verified else "false"
            v_frac_val = min(1.0, round(n_confirmed / n_sampled, 4)) if n_sampled > 0 else 0.0

            if verified and cand_tid in best_hit:
                _score, best_tid, best_pid, best_eval = best_hit[cand_tid]
                best_tid_str = str(best_tid)
                best_pid_str = f"{best_pid:g}"
                best_eval_str = best_eval
            else:
                best_tid_str = "0"
                best_pid_str = "0.0"
                best_eval_str = ""

            is_t1_alert = (
                "true"
                if (
                    verified
                    and cand_tier1_flag.get(cand_tid, False)
                    and n_confirmed >= max(1, args.min_tier1_confirmed)
                    and v_frac_val >= args.min_tier1_verified_fraction
                    and cand_kmer_bins.get(cand_tid, 0) >= max(1, args.min_tier1_kmer_bins)
                )
                else "false"
            )

            out_fh.write(
                "\t".join(
                    [
                        args.sample_id,
                        str(cand_tid),
                        row.get("scientific_name", ""),
                        row.get("read_pairs", "0"),
                        row.get("distinct_kmer_positions", "0"),
                        row.get("read_dispersion_kmer_bins", "0"),
                        verified_str,
                        best_tid_str,
                        best_pid_str,
                        row.get("rpm_total_reads", "0.0"),
                        str(n_sampled),
                        str(n_aligned),
                        str(n_confirmed),
                        f"{v_frac_val:.4f}",
                        best_eval_str,
                        is_t1_alert,
                    ]
                )
                + "\n"
            )

    return 0


if __name__ == "__main__":
    sys.exit(main())
