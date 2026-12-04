#!/usr/bin/env python3
"""Select stratified, deduplicated unassembled Kraken2 candidate reads with real k-mer dispersion."""

from __future__ import annotations

import argparse
import contextlib
import gzip
import hashlib
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from collections.abc import Iterator
from functools import lru_cache
from pathlib import Path
from typing import IO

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

_EUK_PARASITE_CLADE_TAXIDS: frozenset[int] = frozenset(
    {
        5794,  # Apicomplexa
        33682,  # Euglenozoa
        2611341,  # Metamonada
        554915,  # Amoebozoa
        6231,  # Nematoda
        6157,  # Platyhelminthes
        6029,  # Microsporidia
        5653,  # Kinetoplastea
        5719,  # Parabasalia
        207245,  # Fornicata
        5752,  # Percolozoa
    }
)

_EUK_PARASITE_CLADE_NAMES: frozenset[str] = frozenset(
    {
        "apicomplexa",
        "euglenozoa",
        "metamonada",
        "amoebozoa",
        "nematoda",
        "platyhelminthes",
        "microsporidia",
        "kinetoplastea",
        "parabasalia",
        "fornicata",
        "percolozoa",
    }
)

_SYNTHETIC_ROOT_TAXIDS: frozenset[int] = frozenset({28384, 32630, 81077})
_SYNTHETIC_NAMES: frozenset[str] = frozenset(
    {"other sequences", "synthetic construct", "artificial sequences"}
)

# Curated high-consequence pathogens (aligned with db_manifest.yaml) prioritized into Tier 1 alongside viruses.
_DEFAULT_TIER1_WATCHLIST_TAXIDS: frozenset[int] = frozenset(
    {
        # Viral Tier-1 watchlist families/genera/species
        10242,  # Orthopoxvirus
        11019,  # Alphavirus
        11118,  # Coronaviridae
        11158,  # Paramyxoviridae
        11266,  # Filoviridae
        11286,  # Lyssavirus
        11308,  # Orthomyxoviridae
        11584,  # Phlebovirus
        11589,  # Uukuvirus
        11617,  # Arenaviridae
        178830,  # Bornaviridae
        260964,  # Henipavirus
        1335626,  # MERS-CoV
        1980413,  # Hantaviridae
        1980415,  # Nairoviridae
        1980416,  # Peribunyaviridae
        2733256,  # Bandavirus
        3044782,  # Orthoflavivirus
        3052223,  # Henipavirus hendraense
        3052225,  # Henipavirus nipahense
        3418604,  # Betacoronavirus pandemicum
        # Bacterial, parasitic, and fungal Tier-1 pathogens
        173,  # Leptospira interrogans
        235,  # Brucella abortus
        236,  # Brucella ovis
        263,  # Francisella tularensis
        487,  # Neisseria meningitidis
        632,  # Yersinia pestis
        666,  # Vibrio cholerae
        777,  # Coxiella burnetii
        782,  # Rickettsia prowazekii
        784,  # Orientia tsutsugamushi
        1392,  # Bacillus anthracis
        1491,  # Clostridium botulinum
        1639,  # Listeria monocytogenes
        1773,  # Mycobacterium tuberculosis
        5207,  # Cryptococcus neoformans
        5501,  # Coccidioides immitis
        5658,  # Leishmania
        5661,  # Leishmania donovani
        5691,  # Trypanosoma brucei
        5693,  # Trypanosoma cruzi
        5763,  # Naegleria fowleri
        5811,  # Toxoplasma gondii
        5833,  # Plasmodium falciparum
        5850,  # Plasmodium knowlesi
        5855,  # Plasmodium vivax
        5858,  # Plasmodium malariae
        13373,  # Burkholderia mallei
        28450,  # Burkholderia pseudomallei
        29459,  # Brucella melitensis
        29461,  # Brucella suis
        36330,  # Plasmodium ovale
        36855,  # Brucella canis
        66527,  # Balamuthia mandrillaris
        83554,  # Chlamydia psittaci
        120576,  # Brucella pinnipedialis
        120577,  # Brucella ceti
        199306,  # Coccidioides posadasii
        498019,  # Candida auris
        1218315,  # Brucella inopinata
    }
)

_TAXID_PAREN_RE = re.compile(r"\(taxid\s+(\d+)\)\s*$")
_TSV_HEADER = (
    "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\t"
    "read_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\t"
    "mean_k2_conf\tpriority_tier\tis_tier1_candidate\n"
)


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

    @lru_cache(maxsize=65536)  # noqa: B019
    def resolve(self, taxid: int) -> int:
        if taxid <= 0:
            return taxid
        if not self.nodes and not self.merged:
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

    def name_of(self, taxid: int, fallback: str = "") -> str:
        resolved = self.resolve(taxid)
        if resolved in self.names:
            return self.names[resolved]
        if taxid in self.names:
            return self.names[taxid]
        return fallback or f"Taxon_{taxid}"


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


def _is_viral_taxid(taxid: int, taxdump: _MiniTaxDump) -> bool:
    ancs = taxdump.ancestors(taxid)
    if not ancs:
        ancs = (taxid,)
    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in _VIRAL_REALM_OR_ROOT_TAXIDS or anc_name in _VIRAL_REALM_NAMES:
            return True
    return False


def _is_watchlist_candidate(
    taxid: int,
    taxdump: _MiniTaxDump,
    watchlist: set[int],
) -> bool:
    ancs = taxdump.ancestors(taxid)
    if not ancs:
        ancs = (taxid,)
    return any(anc in watchlist for anc in ancs)


def _classify_tier(
    taxid: int,
    taxdump: _MiniTaxDump,
    watchlist: set[int],
    demoted_taxids: set[int],
) -> int:
    ancs = taxdump.ancestors(taxid)
    if not ancs:
        ancs = (taxid,)

    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in watchlist or anc in _VIRAL_REALM_OR_ROOT_TAXIDS or anc_name in _VIRAL_REALM_NAMES:
            return 1

    for anc in ancs:
        if anc in demoted_taxids:
            return 3

    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in _SYNTHETIC_ROOT_TAXIDS or anc_name in _SYNTHETIC_NAMES:
            return 3

    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc in _EUK_PARASITE_CLADE_TAXIDS or anc_name in _EUK_PARASITE_CLADE_NAMES:
            return 2

    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc == 4751 or anc_name == "fungi":
            return 2
        if anc in {2, 2157} or anc_name in {"bacteria", "archaea"}:
            return 2
        if anc in {33208, 7711, 40674, 8782} or anc_name in {
            "metazoa",
            "chordata",
            "mammalia",
            "aves",
            "vertebrata",
        }:
            return 3

    for anc in ancs:
        anc_name = taxdump.names.get(anc, "").strip().lower()
        if anc == 2759 or anc_name in {"eukaryota", "viridiplantae"}:
            return 3

    return 2


def _normalize_read_id(raw_id: str) -> str:
    tok = raw_id.strip()
    if tok.startswith(("@", ">")):
        tok = tok[1:]
    tok = tok.split()[0] if tok else ""
    if tok.endswith(("/1", "/2")):
        tok = tok[:-2]
    return tok


def _parse_k2_taxid_token(token: str) -> int | None:
    cleaned = token.strip()
    if not cleaned:
        return None
    try:
        return int(cleaned)
    except ValueError:
        match = _TAXID_PAREN_RE.search(cleaned)
        if match:
            return int(match.group(1))
        return None


def _is_gzip_file(path: Path) -> bool:
    if path.suffix.lower() == ".gz":
        return True
    try:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False


@contextlib.contextmanager
def _open_fastq_stream(path: Path) -> Iterator[IO[str]]:
    if _is_gzip_file(path):
        pigz_bin = shutil.which("pigz")
        if pigz_bin is not None:
            proc = subprocess.Popen(
                [pigz_bin, "-dc", str(path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            assert proc.stdout is not None
            try:
                yield proc.stdout
            finally:
                proc.stdout.close()
                stderr_text = proc.stderr.read() if proc.stderr is not None else ""
                if proc.stderr is not None:
                    proc.stderr.close()
                rc = proc.wait()
                if rc != 0:
                    raise subprocess.CalledProcessError(rc, proc.args, stderr=stderr_text)
            return
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as gz_fh:
            yield gz_fh
        return
    with path.open("r", encoding="utf-8", errors="replace") as plain_fh:
        yield plain_fh


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Select stratified unassembled Kraken2 candidate reads with real k-mer dispersion."
    )
    parser.add_argument("--k2-out", required=True, help="Kraken2 --output TSV path")
    parser.add_argument("--k2-report", required=True, help="Kraken2 --report TSV path")
    parser.add_argument("--r1", required=True, help="Unassembled R1 FASTQ(.gz) path")
    parser.add_argument("--taxdump-dir", default="", help="Optional NCBI TaxDump directory")
    parser.add_argument("--total-read-pairs", type=int, default=0, help="Total input read pairs")
    parser.add_argument("--min-read-pairs", type=int, default=3, help="Min pairs for Tier 2/3")
    parser.add_argument("--min-tier1-read-pairs", type=int, default=1, help="Min pairs for Tier 1")
    parser.add_argument("--tier1-cap", type=int, default=100, help="Per-taxon cap for Tier 1")
    parser.add_argument(
        "--min-tier1-floor",
        type=int,
        default=25,
        help="Reserved read floor per watchlist Tier-1 taxon before water-filling remaining budget",
    )
    parser.add_argument("--tier2-cap", type=int, default=50, help="Per-taxon cap for Tier 2")
    parser.add_argument("--tier3-cap", type=int, default=25, help="Per-taxon cap for Tier 3")
    parser.add_argument("--max-reads", type=int, default=5000, help="Global FASTA read cap")
    parser.add_argument(
        "--tier1-watchlist", default="", help="Optional Tier-1 TaxID watchlist file"
    )
    parser.add_argument("--assembled-taxids", default="", help="Optional assembled TaxIDs file")
    parser.add_argument("--commensal-taxids", default="", help="Optional commensal TaxIDs file")
    parser.add_argument("--out-tsv", required=True, help="Output candidates TSV path")
    parser.add_argument("--out-fa", required=True, help="Output candidates FASTA path")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    k2_out_path = Path(args.k2_out)
    k2_report_path = Path(args.k2_report)
    r1_path = Path(args.r1)
    out_tsv_path = Path(args.out_tsv)
    out_fa_path = Path(args.out_fa)
    out_tsv_path.parent.mkdir(parents=True, exist_ok=True)
    out_fa_path.parent.mkdir(parents=True, exist_ok=True)

    taxdump_dir = Path(args.taxdump_dir) if args.taxdump_dir.strip() else None
    taxdump = _MiniTaxDump(taxdump_dir)

    watchlist: set[int] = set(_DEFAULT_TIER1_WATCHLIST_TAXIDS)
    watchlist.update(_load_taxid_file(args.tier1_watchlist))
    demoted_taxids: set[int] = _load_taxid_file(args.assembled_taxids)
    demoted_taxids.update(_load_taxid_file(args.commensal_taxids))

    # 1. Parse k2_report.tsv to select candidate species and assign priority tiers.
    candidates: dict[int, tuple[str, int, int]] = {}  # taxid -> (sci_name, clade_reads, tier)
    if k2_report_path.is_file() and k2_report_path.stat().st_size > 0:
        with k2_report_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\r\n")
                if not line.strip():
                    continue
                parts = line.split("\t")
                if len(parts) < 6:
                    continue
                rank_code = parts[3].strip()
                if rank_code != "S":
                    continue
                try:
                    clade_reads = int(parts[1].strip())
                    raw_tid = int(parts[4].strip())
                except ValueError:
                    continue
                if raw_tid <= 2:
                    continue
                cand_tid = taxdump.resolve(raw_tid)
                if cand_tid <= 2:
                    continue
                tier = _classify_tier(cand_tid, taxdump, watchlist, demoted_taxids)
                min_req = args.min_tier1_read_pairs if tier == 1 else args.min_read_pairs
                if clade_reads < min_req:
                    continue
                sci_name = taxdump.name_of(cand_tid, parts[5].strip())
                if cand_tid in candidates:
                    prev_name, prev_reads, prev_tier = candidates[cand_tid]
                    candidates[cand_tid] = (
                        prev_name or sci_name,
                        prev_reads + clade_reads,
                        min(prev_tier, tier),
                    )
                else:
                    candidates[cand_tid] = (sci_name, clade_reads, tier)

    if not candidates:
        out_tsv_path.write_text(_TSV_HEADER, encoding="utf-8")
        out_fa_path.write_bytes(b"")
        return 0

    tier_caps = {1: max(0, args.tier1_cap), 2: max(0, args.tier2_cap), 3: max(0, args.tier3_cap)}

    # 2. Stream k2_out.tsv for classified reads matching candidate species and col-5 confidence.
    read_map: dict[str, tuple[int, float, int]] = {}
    k2_out_lines = 0
    k2_conf_sum: dict[int, float] = defaultdict(float)
    k2_conf_cnt: dict[int, int] = defaultdict(int)

    if k2_out_path.is_file() and k2_out_path.stat().st_size > 0:
        with k2_out_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\r\n")
                if not line.strip():
                    continue
                k2_out_lines += 1
                parts = line.split("\t")
                if len(parts) < 5 or parts[0].strip() != "C":
                    continue
                assigned_raw = _parse_k2_taxid_token(parts[2])
                if assigned_raw is None or assigned_raw <= 0:
                    continue
                assigned_tid = taxdump.resolve(assigned_raw)

                matched_tid: int | None = None
                for anc in taxdump.ancestors(assigned_tid):
                    if anc in candidates:
                        matched_tid = anc
                        break
                if matched_tid is None and assigned_tid in candidates:
                    matched_tid = assigned_tid
                if matched_tid is None:
                    continue

                total_kmers = 0
                taxon_kmers = 0
                for tok in parts[4].strip().split():
                    if tok == "|:|" or ":" not in tok:
                        continue
                    tid_tok, cnt_tok = tok.rsplit(":", 1)
                    try:
                        cnt = int(cnt_tok)
                    except ValueError:
                        continue
                    if cnt <= 0:
                        continue
                    if tid_tok == "A":
                        continue
                    total_kmers += cnt
                    try:
                        kmer_tid = int(tid_tok)
                    except ValueError:
                        continue
                    if kmer_tid in (matched_tid, assigned_tid, assigned_raw):
                        taxon_kmers += cnt
                    elif kmer_tid > 0:
                        res_kmer_tid = taxdump.resolve(kmer_tid)
                        if res_kmer_tid == matched_tid or matched_tid in taxdump.ancestors(
                            res_kmer_tid
                        ):
                            taxon_kmers += cnt

                k2_conf = min(1.0, taxon_kmers / total_kmers) if total_kmers > 0 else 0.0
                norm_id = _normalize_read_id(parts[1])
                if not norm_id:
                    continue
                read_map[norm_id] = (matched_tid, k2_conf, taxon_kmers)
                k2_conf_sum[matched_tid] += k2_conf
                k2_conf_cnt[matched_tid] += 1

    # 3. Stream R1 FASTQ: deduplicate per taxon, compute real 21-mer dispersion, keep bounded top reads.
    seen_seq_hashes: dict[int, set[bytes]] = defaultdict(set)
    seen_kmers: dict[int, set[str]] = defaultdict(set)
    dispersion_bins: dict[int, int] = defaultdict(int)
    distinct_kmer_positions: dict[int, int] = defaultdict(int)
    r1_conf_sum: dict[int, float] = defaultdict(float)
    r1_conf_cnt: dict[int, int] = defaultdict(int)

    # kept_reads[cand_tid][seq_hash8] = (sort_key, norm_id, cand_tid, k2_conf, seq_upper)
    SortKey = tuple[float, int, str, str]
    KeptRecord = tuple[SortKey, str, int, float, str]
    kept_reads: dict[int, dict[bytes, KeptRecord]] = defaultdict(dict)

    total_r1_reads = 0
    if r1_path.is_file() and r1_path.stat().st_size > 0:
        try:
            with _open_fastq_stream(r1_path) as stream:
                while True:
                    hdr = stream.readline()
                    if not hdr:
                        break
                    if not hdr.strip():
                        continue
                    seq_line = stream.readline()
                    plus_line = stream.readline()
                    qual_line = stream.readline()
                    if not qual_line and not plus_line:
                        break
                    total_r1_reads += 1
                    norm_id = _normalize_read_id(hdr)
                    match = read_map.pop(norm_id, None)
                    if match is None:
                        continue

                    cand_tid, k2_conf, taxon_kmers = match
                    r1_conf_sum[cand_tid] += k2_conf
                    r1_conf_cnt[cand_tid] += 1

                    seq_upper = seq_line.strip().upper()
                    if not seq_upper:
                        continue
                    seq_bytes = seq_upper.encode("ascii", errors="replace")
                    seq_hash8 = hashlib.blake2b(seq_bytes, digest_size=8).digest()
                    seq_sha256 = hashlib.sha256(seq_bytes).hexdigest()
                    sort_key: SortKey = (-k2_conf, -len(seq_upper), seq_sha256, norm_id)

                    taxon_hashes = seen_seq_hashes[cand_tid]
                    if seq_hash8 not in taxon_hashes:
                        if len(taxon_hashes) < 200_000:
                            taxon_hashes.add(seq_hash8)

                        if len(seq_upper) >= 21:
                            kmers = [
                                seq_upper[i : i + 21] for i in range(0, len(seq_upper) - 20, 5)
                            ]
                        else:
                            kmers = [seq_upper]
                        seen_k = seen_kmers[cand_tid]
                        new_kmers = [k for k in kmers if k not in seen_k]
                        new_frac = (len(new_kmers) / len(kmers)) if kmers else 0.0
                        if new_frac >= 0.5:
                            dispersion_bins[cand_tid] += 1
                            distinct_kmer_positions[cand_tid] += max(1, taxon_kmers)
                        elif new_frac > 0.0:
                            distinct_kmer_positions[cand_tid] += round(taxon_kmers * new_frac)

                        if len(seen_k) < 200_000:
                            for kmer in new_kmers:
                                if len(seen_k) >= 200_000:
                                    break
                                seen_k.add(kmer)

                        kept_reads[cand_tid][seq_hash8] = (
                            sort_key,
                            norm_id,
                            cand_tid,
                            k2_conf,
                            seq_upper,
                        )
                    else:
                        existing_rec = kept_reads[cand_tid].get(seq_hash8)
                        if existing_rec is not None and sort_key < existing_rec[0]:
                            kept_reads[cand_tid][seq_hash8] = (
                                sort_key,
                                norm_id,
                                cand_tid,
                                k2_conf,
                                seq_upper,
                            )

                    cap = tier_caps[candidates[cand_tid][2]]
                    prune_target = max(1, 2 * cap) if cap > 0 else 0
                    if cap == 0:
                        kept_reads[cand_tid].clear()
                    elif len(kept_reads[cand_tid]) > max(64, 2 * prune_target):
                        top_items = sorted(kept_reads[cand_tid].items(), key=lambda kv: kv[1][0])[
                            :prune_target
                        ]
                        kept_reads[cand_tid] = dict(top_items)
        except subprocess.CalledProcessError as exc:
            sys.stderr.write(f"pigz failed with exit code {exc.returncode}: {exc.stderr or ''}\n")
            return exc.returncode

    # 4. Apply per-taxon stratified caps and global --max-reads ceiling (Tier 1 first, round-robin).
    per_taxon_sorted: dict[int, list[KeptRecord]] = {}
    for cand_tid, (_sci_name, _clade_reads, tier) in candidates.items():
        cap = tier_caps[tier]
        recs = sorted(kept_reads.get(cand_tid, {}).values(), key=lambda r: r[0])
        per_taxon_sorted[cand_tid] = recs[:cap] if cap > 0 else []

    remaining_budget = max(0, args.max_reads)
    selected_by_taxon: dict[int, list[KeptRecord]] = defaultdict(list)
    offsets: dict[int, int] = {tid: 0 for tid in candidates}
    floor_cap = max(0, args.min_tier1_floor)

    if floor_cap > 0 and remaining_budget > 0:
        watchlist_tier1_taxa = sorted(
            [
                tid
                for tid, (_, _, t) in candidates.items()
                if t == 1
                and per_taxon_sorted[tid]
                and _is_watchlist_candidate(tid, taxdump, watchlist)
            ],
            key=lambda tid: (
                1 if _is_viral_taxid(tid, taxdump) else 0,
                -candidates[tid][1],
                tid,
            ),
        )
        if watchlist_tier1_taxa:
            active_floor = list(watchlist_tier1_taxa)
            while active_floor and remaining_budget > 0:
                next_floor: list[int] = []
                for tid in active_floor:
                    if remaining_budget <= 0:
                        break
                    idx = offsets[tid]
                    recs = per_taxon_sorted[tid]
                    if idx < len(recs) and idx < floor_cap:
                        selected_by_taxon[tid].append(recs[idx])
                        offsets[tid] = idx + 1
                        remaining_budget -= 1
                        if idx + 1 < len(recs) and idx + 1 < floor_cap:
                            next_floor.append(tid)
                active_floor = next_floor

    for tier_num in (1, 2, 3):
        if remaining_budget <= 0:
            break
        if tier_num == 1:
            tier_taxa = sorted(
                [
                    tid
                    for tid, (_, _, t) in candidates.items()
                    if t == tier_num and offsets[tid] < len(per_taxon_sorted[tid])
                ],
                key=lambda tid: (
                    1 if _is_viral_taxid(tid, taxdump) else 0,
                    -candidates[tid][1],
                    tid,
                ),
            )
        else:
            tier_taxa = sorted(
                [
                    tid
                    for tid, (_, _, t) in candidates.items()
                    if t == tier_num and offsets[tid] < len(per_taxon_sorted[tid])
                ],
                key=lambda tid: (-candidates[tid][1], tid),
            )
        if not tier_taxa:
            continue
        active = list(tier_taxa)
        while active and remaining_budget > 0:
            next_active: list[int] = []
            for tid in active:
                if remaining_budget <= 0:
                    break
                idx = offsets[tid]
                recs = per_taxon_sorted[tid]
                if idx < len(recs):
                    selected_by_taxon[tid].append(recs[idx])
                    offsets[tid] = idx + 1
                    remaining_budget -= 1
                    if idx + 1 < len(recs):
                        next_active.append(tid)
            active = next_active

    # 5. Emit deterministic FASTA and 10-column candidates TSV.
    ordered_taxa = sorted(
        candidates.keys(),
        key=lambda tid: (candidates[tid][2], -candidates[tid][1], tid),
    )

    with out_fa_path.open("w", encoding="utf-8", newline="\n") as fa_fh:
        for cand_tid in ordered_taxa:
            for _sort_key, read_id, tid, k2_conf, seq_upper in selected_by_taxon.get(cand_tid, []):
                fa_fh.write(f">{read_id}|k2_taxid={tid}|k2_conf={k2_conf:.2f}\n{seq_upper}\n")

    denom_pairs = args.total_read_pairs
    if denom_pairs <= 0:
        denom_pairs = total_r1_reads if total_r1_reads > 0 else k2_out_lines

    with out_tsv_path.open("w", encoding="utf-8", newline="\n") as tsv_fh:
        tsv_fh.write(_TSV_HEADER)
        for cand_tid in ordered_taxa:
            sci_name, clade_reads, tier = candidates[cand_tid]
            clean_name = sci_name.replace("\t", " ").replace("\r", " ").replace("\n", " ")
            kpos = distinct_kmer_positions.get(cand_tid, 0)
            bins = dispersion_bins.get(cand_tid, 0)
            rpm = (clade_reads / denom_pairs) * 1_000_000.0 if denom_pairs > 0 else 0.0
            sampled_cnt = len(selected_by_taxon.get(cand_tid, []))
            if r1_conf_cnt.get(cand_tid, 0) > 0:
                mean_conf = r1_conf_sum[cand_tid] / r1_conf_cnt[cand_tid]
            elif k2_conf_cnt.get(cand_tid, 0) > 0:
                mean_conf = k2_conf_sum[cand_tid] / k2_conf_cnt[cand_tid]
            else:
                mean_conf = 0.0
            is_t1 = "true" if tier == 1 else "false"
            tsv_fh.write(
                f"{cand_tid}\t{clean_name}\t{clade_reads}\t{kpos}\t{bins}\t"
                f"{rpm:.4f}\t{sampled_cnt}\t{mean_conf:.4f}\t{tier}\t{is_t1}\n"
            )

    return 0


if __name__ == "__main__":
    sys.exit(main())
