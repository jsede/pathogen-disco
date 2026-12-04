"""NCBI TaxDump + ICTV VMR gap-safe taxonomy DAG loader and resolver (M3)."""

from __future__ import annotations

import csv
import hashlib
import logging
import re
import sys
from collections import OrderedDict, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from pathogen_disco.schemas.evidence import SchemaValidationError
from pathogen_disco.schemas.reports import KingdomGroup, TaxIDResolutionStatus

logger = logging.getLogger(__name__)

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

# Curated human-infecting eukaryotic parasite genera/species used ONLY in --mode clinical
# (never alters classify_kingdom_group or --mode wildlife discovery).
CLINICAL_HUMAN_PARASITE_TAXIDS: frozenset[int] = frozenset(
    {
        # Apicomplexa
        5820,  # Plasmodium
        5810,  # Toxoplasma
        5811,  # Toxoplasma gondii
        5806,  # Cryptosporidium
        5864,  # Babesia
        5884,  # Cyclospora
        5815,  # Cystoisospora
        5889,  # Sarcocystis
        # Kinetoplastea / Metamonada / Blastocystis
        5658,  # Leishmania
        5691,  # Trypanosoma brucei
        5693,  # Trypanosoma cruzi
        5740,  # Giardia
        5721,  # Trichomonas
        61795,  # Pentatrichomonas hominis
        67031,  # Dientamoeba fragilis
        10910,  # Blastocystis
        12968,  # Blastocystis hominis
        # Amoebae (strictly species 5763 Naegleria fowleri, NOT genus 5761)
        5758,  # Entamoeba
        5759,  # Entamoeba histolytica
        5763,  # Naegleria fowleri
        5754,  # Acanthamoeba
        66527,  # Balamuthia mandrillaris
        689763,  # Sappinia pedata
        # Microsporidia
        6035,  # Encephalitozoon
        6032,  # Enterocytozoon
        6040,  # Vittaforma
        103448,  # Trachipleistophora
        59008,  # Anncaliia
        # Platyhelminthes (excludes Trichobilharzia 100600/100601)
        6181,  # Schistosoma
        79923,  # Clonorchis
        6197,  # Opisthorchis
        6191,  # Fasciola
        34505,  # Paragonimus
        6202,  # Taenia
        6209,  # Echinococcus
        85432,  # Hymenolepis
        6214,  # Diphyllobothrium
        2058756,  # Dibothriocephalus
        6217,  # Spirometra
        # Nematoda
        6247,  # Strongyloides
        6251,  # Ascaris
        51021,  # Ancylostoma
        51030,  # Necator
        6278,  # Brugia
        6292,  # Wuchereria
        7209,  # Loa
        6281,  # Onchocerca
        6283,  # Enterobius
        36086,  # Trichuris
        6333,  # Trichinella
        6264,  # Toxocara
        6268,  # Anisakis
        6296,  # Angiostrongylus
        6322,  # Gnathostoma
        6272,  # Dracunculus
    }
)

CLINICAL_CURATED_VIRAL_TAXIDS: frozenset[int] = frozenset(
    {
        11244,  # Pneumoviridae
        1868215,  # Orthopneumovirus
        3049954,  # Orthopneumovirus hominis (RSV)
        11250,  # Human orthopneumovirus (legacy)
        162387,  # Metapneumovirus
        3049952,  # Metapneumovirus hominis (HMPV)
        162145,  # Human metapneumovirus (legacy)
        10292,  # Orthoherpesviridae
        10358,  # Cytomegalovirus
        3050295,  # Cytomegalovirus humanbeta5 (HCMV)
        10359,  # Human betaherpesvirus 5
        3050292,  # Simplexvirus humanalpha1
        10298,  # HSV-1
        10310,  # HSV-2
        10335,  # VZV
        10376,  # EBV
        32603,  # HHV-6A
        32604,  # HHV-6B
        3050298,  # HHV-7
        37296,  # HHV-8 / KSHV
        1891765,  # WUPyV
        1891762,  # KIPyV
        10632,  # JCPyV
        10629,  # BKPyV
        10509,  # Mastadenovirus
        1979160,  # Respirovirus
        2560065,  # Orthorubulavirus
        11229,  # Morbillivirus
        12059,  # Enterovirus
        1803956,  # Parechovirus
        12092,  # Hepatovirus
        142786,  # Norovirus
        10912,  # Rotavirus
        39733,  # Astroviridae
        1511884,  # Bocaparvovirus
        329641,  # Primate bocaparvovirus
        40120,  # Erythroparvovirus
        10798,  # Parvovirus B19
        11646,  # Lentivirus
        11676,  # HIV-1
        10405,  # Orthohepadnavirus
        10407,  # HBV
        11102,  # Hepacivirus
        11103,  # HCV
        12096,  # Paslahepevirus
        11118,  # Coronaviridae
        11308,  # Orthomyxoviridae
        11158,  # Paramyxoviridae
    }
)

CLINICAL_BACTERIOPHAGE_CLADE_TAXIDS: frozenset[int] = frozenset(
    {
        2731619,  # Caudoviricetes
        2732419,  # Tubulavirales
        10860,  # Inoviridae
        2732418,  # Petitvirales
        10841,  # Microviridae
        2732406,  # Levivirales
        2732544,  # Mindivirales
        10877,  # Cystoviridae
        10656,  # Tectiviridae
        10659,  # Corticoviridae
        10474,  # Corticoviridae (legacy)
        10472,  # Plasmaviridae
        12333,  # unclassified bacterial viruses
        10847,  # Escherichia virus phiX174
        2844188,  # Escherichia virus phiX174 (ICTV)
    }
)

CLINICAL_BACTERIOPHAGE_CLADE_NAMES: frozenset[str] = frozenset(
    {
        "caudoviricetes",
        "tubulavirales",
        "inoviridae",
        "petitvirales",
        "microviridae",
        "levivirales",
        "mindivirales",
        "cystoviridae",
        "tectiviridae",
        "corticoviridae",
        "plasmaviridae",
        "unclassified bacterial viruses",
    }
)

CLINICAL_BACTERIOPHAGE_TITLE_RE = re.compile(r"\b(?:bacterio)?phages?\b", re.IGNORECASE)

_RANK_NORMALIZATION_MAP: dict[str, str] = {
    "superkingdom": "domain",
    "domain": "domain",
    "realm": "realm",
    "acellular root": "acellular root",
    "cellular root": "cellular root",
    "kingdom": "kingdom",
    "phylum": "phylum",
    "class": "class",
    "order": "order",
    "family": "family",
    "genus": "genus",
    "subgenus": "subgenus",
    "species": "species",
    "subspecies": "subspecies",
    "strain": "strain",
    "serotype": "serotype",
    "no rank": "none",
    "": "none",
}

_TAXDUMP_CACHE_MAX_SIZE = 16
_TAXDUMP_CACHE: OrderedDict[str, TaxDumpIndex] = OrderedDict()


@dataclass(slots=True)
class TaxDumpIndex:
    """In-memory taxonomy DAG index built from NCBI TaxDump and optional ICTV VMR."""

    nodes: dict[int, tuple[int, str]] = field(default_factory=dict)
    names: dict[int, str] = field(default_factory=dict)
    merged: dict[int, int] = field(default_factory=dict)
    deleted: set[int] = field(default_factory=set)
    ictv_binomials: dict[int, str] = field(default_factory=dict)
    ictv_subgenera: dict[int, str] = field(default_factory=dict)
    snapshot_sha256: str = ""
    ancestor_paths: dict[int, tuple[int, ...]] = field(default_factory=dict)


def normalize_rank(rank: str) -> str:
    """Normalize post-2024 and legacy NCBI taxonomic rank strings."""
    cleaned = rank.strip().lower()
    return _RANK_NORMALIZATION_MAP.get(cleaned, cleaned)


def _compute_snapshot_sha256(files: Sequence[tuple[str, Path]]) -> str:
    digest = hashlib.sha256()
    for label, file_path in sorted(files, key=lambda item: item[0]):
        digest.update(label.encode("utf-8"))
        digest.update(b"\x00")
        with file_path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(65536), b""):
                digest.update(chunk)
        digest.update(b"\x00")
    return digest.hexdigest()


def _parse_dmp_fields(line: str) -> list[str]:
    stripped = line.rstrip("\r\n")
    if stripped.endswith("\t|"):
        stripped = stripped[:-2]
    elif stripped.endswith("|"):
        stripped = stripped[:-1]
    return [part.strip() for part in stripped.split("\t|\t")]


def _precompute_ancestor_paths(nodes: dict[int, tuple[int, str]]) -> dict[int, tuple[int, ...]]:
    paths: dict[int, tuple[int, ...]] = {}
    for taxid in nodes:
        paths[taxid] = _compute_path_uncached(taxid, nodes)
    return paths


def _compute_path_uncached(taxid: int, nodes: dict[int, tuple[int, str]]) -> tuple[int, ...]:
    if taxid not in nodes:
        return ()
    chain: list[int] = []
    visited: set[int] = set()
    cur = taxid
    while cur in nodes:
        if cur in visited:
            raise SchemaValidationError(
                f"Cycle detected in TaxDump nodes.dmp involving taxid {cur}"
            )
        visited.add(cur)
        chain.append(cur)
        parent_id, _ = nodes[cur]
        if parent_id == cur:
            break
        cur = parent_id
    chain.reverse()
    return tuple(chain)


def _synthetic_clade_taxid(key: str, existing: set[int]) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).digest()
    base = 900_000_000 + (int.from_bytes(digest[:4], "big") % 90_000_000)
    candidate = base
    while candidate in existing:
        candidate += 1
    existing.add(candidate)
    return candidate


def _safe_anc_path(node_id: int, nodes: dict[int, tuple[int, str]]) -> list[int]:
    chain: list[int] = []
    visited: set[int] = set()
    cur = node_id
    while cur in nodes and cur not in visited:
        visited.add(cur)
        chain.append(cur)
        parent_id, _ = nodes[cur]
        if parent_id == cur:
            break
        cur = parent_id
    chain.reverse()
    return chain


def _is_lineage_compatible(
    cand_path: Sequence[int],
    expected_prefix: Sequence[tuple[str, str]],
    nodes: dict[int, tuple[int, str]],
    names: dict[int, str],
) -> bool:
    expected_by_rank = {rank: label.strip().lower() for rank, label in expected_prefix}
    for anc_id in cand_path[:-1]:
        if anc_id == 1 or anc_id not in nodes:
            continue
        anc_rank = normalize_rank(nodes[anc_id][1])
        if anc_rank in expected_by_rank:
            anc_name = names.get(anc_id, "").strip().lower()
            if anc_name and anc_name != expected_by_rank[anc_rank]:
                return False
    return True


def _load_taxonomy_tsv_into(
    path: Path,
    nodes: dict[int, tuple[int, str]],
    names: dict[int, str],
) -> None:
    if not path.exists():
        raise FileNotFoundError(f"Taxonomy TSV not found: {path}")
    if not path.is_file():
        raise SchemaValidationError(f"Taxonomy TSV path is not a regular file: {path}")

    csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if reader.fieldnames is None:
            raise SchemaValidationError(f"Taxonomy TSV {path} missing required 'taxid' column")
        reader.fieldnames = [f.strip() if f is not None else "" for f in reader.fieldnames]
        if "taxid" not in reader.fieldnames:
            raise SchemaValidationError(f"Taxonomy TSV {path} missing required 'taxid' column")

        rank_aliases: list[tuple[str, tuple[str, ...]]] = [
            ("domain", ("domain", "superkingdom", "realm", "k", "d")),
            ("phylum", ("phylum", "p")),
            ("class", ("class", "c")),
            ("order", ("order", "o")),
            ("family", ("family", "f")),
            ("genus", ("genus", "g")),
            ("subgenus", ("subgenus", "sg")),
            ("species", ("species", "s")),
        ]
        rank_order: dict[str, int] = {rank: idx for idx, (rank, _) in enumerate(rank_aliases)}

        seen_taxids: set[int] = set()
        if 1 not in nodes:
            nodes[1] = (1, "none")
            names[1] = "root"

        preexisting_taxids: set[int] = set(nodes.keys())
        existing_ids: set[int] = set(nodes.keys())
        node_by_rank_name: dict[tuple[str, str], list[int]] = defaultdict(list)
        for existing_tid, (_p, raw_rank) in nodes.items():
            if existing_tid == 1:
                continue
            existing_name = names.get(existing_tid, "").strip().lower()
            if existing_name:
                node_by_rank_name[(normalize_rank(raw_rank), existing_name)].append(existing_tid)

        rows_parsed: list[tuple[int, list[tuple[str, str]]]] = []
        for row_num, row in enumerate(reader, start=2):
            raw_tid = (row.get("taxid") or "").strip()
            if not raw_tid:
                raise SchemaValidationError(f"Empty taxid in {path} at line {row_num}")
            try:
                tid = int(raw_tid)
            except ValueError as exc:
                raise SchemaValidationError(
                    f"Non-integer taxid {raw_tid!r} in {path} at line {row_num}"
                ) from exc
            if tid <= 0:
                raise SchemaValidationError(
                    f"Non-positive taxid {tid} in {path} at line {row_num} (must be > 0)"
                )
            if tid in seen_taxids:
                raise SchemaValidationError(f"Duplicate taxid {tid} in {path} at line {row_num}")
            seen_taxids.add(tid)
            existing_ids.add(tid)

            lineage: list[tuple[str, str]] = []
            for canonical_rank, candidates in rank_aliases:
                val = ""
                for col in candidates:
                    if col in row and (row[col] or "").strip():
                        val = (row[col] or "").strip()
                        break
                if val and val.lower() not in {"na", "none", "null", "unclassified"}:
                    lineage.append((canonical_rank, val))
            rows_parsed.append((tid, lineage))

        rows_parsed.sort(
            key=lambda item: (
                rank_order.get(item[1][-1][0], -1) if item[1] else -1,
                len(item[1]),
                item[0],
            )
        )
        for tid, lineage in rows_parsed:
            if not lineage:
                if tid not in preexisting_taxids:
                    nodes.setdefault(tid, (1, "none"))
                    names.setdefault(tid, f"Taxon_{tid}")
                continue
            parent_id = 1
            for idx, (rank_name, taxon_label) in enumerate(lineage):
                is_leaf = idx == len(lineage) - 1
                rk = (rank_name, taxon_label.strip().lower())
                parent_path = _safe_anc_path(parent_id, nodes)

                matched_tid: int | None = None
                candidates_for_rk = node_by_rank_name.get(rk, [])
                for cand_tid in candidates_for_rk:
                    cand_path = _safe_anc_path(cand_tid, nodes)
                    if parent_id in cand_path and _is_lineage_compatible(
                        cand_path, lineage[:idx], nodes, names
                    ):
                        matched_tid = cand_tid
                        break
                if matched_tid is None:
                    for cand_tid in candidates_for_rk:
                        cand_path = _safe_anc_path(cand_tid, nodes)
                        cand_parent = nodes[cand_tid][0]
                        if (
                            cand_tid not in parent_path
                            and cand_parent in parent_path
                            and _is_lineage_compatible(cand_path, lineage[:idx], nodes, names)
                        ):
                            if cand_tid not in preexisting_taxids:
                                nodes[cand_tid] = (parent_id, rank_name)
                            matched_tid = cand_tid
                            break

                if is_leaf:
                    if tid in preexisting_taxids:
                        names.setdefault(tid, taxon_label)
                    else:
                        nodes[tid] = (parent_id, rank_name)
                        names[tid] = taxon_label
                        if tid not in node_by_rank_name[rk]:
                            node_by_rank_name[rk].append(tid)
                    parent_id = tid
                else:
                    if matched_tid is not None:
                        parent_id = matched_tid
                    else:
                        clade_tid = _synthetic_clade_taxid(
                            f"{parent_id}:{rank_name}:{taxon_label}",
                            existing_ids,
                        )
                        nodes[clade_tid] = (parent_id, rank_name)
                        names[clade_tid] = taxon_label
                        node_by_rank_name[rk].append(clade_tid)
                        parent_id = clade_tid


def _norm_ictv_header(name: str) -> str:
    return " ".join(name.strip().lower().replace("_", " ").replace("-", " ").split())


def _load_ictv_vmr_into(
    path: Path,
    ictv_binomials: dict[int, str],
    ictv_subgenera: dict[int, str] | None = None,
) -> None:
    if not path.exists():
        raise FileNotFoundError(f"ICTV VMR file not found: {path}")
    if not path.is_file():
        raise SchemaValidationError(f"ICTV VMR path is not a regular file: {path}")
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    csv.field_size_limit(max(csv.field_size_limit(), min(sys.maxsize, 2_147_483_647)))
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = (
            csv.DictReader(handle, delimiter=delimiter, quoting=csv.QUOTE_NONE)
            if delimiter == "\t"
            else csv.DictReader(handle, delimiter=delimiter)
        )
        if reader.fieldnames is None:
            logger.warning("Empty ICTV VMR file (no header): %s", path)
            return
        norm_to_raw: dict[str, str] = {}
        for raw_col in reader.fieldnames:
            if raw_col is None:
                continue
            norm = _norm_ictv_header(raw_col)
            if norm and norm not in norm_to_raw:
                norm_to_raw[norm] = raw_col

        taxid_col = next(
            (
                norm_to_raw[cand]
                for cand in (
                    "ncbi taxid",
                    "virus ncbi taxid",
                    "taxid",
                    "virus taxid",
                    "ncbi taxon id",
                    "species taxid",
                )
                if cand in norm_to_raw
            ),
            None,
        )
        species_col = next(
            (
                norm_to_raw[cand]
                for cand in (
                    "species",
                    "ictv species",
                    "species name",
                    "virus species",
                )
                if cand in norm_to_raw
            ),
            None,
        )
        subgenus_col = next(
            (
                norm_to_raw[cand]
                for cand in (
                    "subgenus",
                    "ictv subgenus",
                    "virus subgenus",
                )
                if cand in norm_to_raw
            ),
            None,
        )
        if taxid_col is None or species_col is None:
            raise SchemaValidationError(
                f"ICTV VMR file {path} missing required TaxID or Species columns; "
                f"found headers: {reader.fieldnames}"
            )
        rows_seen = 0
        mapped_count = 0
        for row in reader:
            rows_seen += 1
            raw_tids = (row.get(taxid_col) or "").strip()
            binomial = (row.get(species_col) or "").strip()
            subgenus_val = (row.get(subgenus_col) or "").strip() if subgenus_col else ""
            if subgenus_val.lower() in {"na", "none", "null", "-", ""}:
                subgenus_val = ""
            if not raw_tids or not binomial:
                continue
            for token in raw_tids.replace(",", ";").split(";"):
                cleaned = token.strip()
                if not cleaned or not cleaned.lstrip("+-").isdigit():
                    continue
                tid = int(cleaned)
                if tid > 0:
                    ictv_binomials[tid] = binomial
                    if ictv_subgenera is not None and subgenus_val:
                        ictv_subgenera[tid] = subgenus_val
                    mapped_count += 1
        if rows_seen > 0 and mapped_count == 0:
            logger.warning(
                "ICTV VMR file %s had %d row(s) but 0 valid TaxID->Species mappings",
                path,
                rows_seen,
            )


def load_taxdump(
    taxdump_dir: Path | None = None,
    taxonomy_tsv: Path | None = None,
    ictv_vmr: Path | None = None,
) -> TaxDumpIndex:
    """Load NCBI TaxDump / taxonomy TSV / ICTV VMR index with SHA-256 content-hashed caching."""
    files_to_hash: list[tuple[str, Path]] = []
    if taxdump_dir is not None:
        if not taxdump_dir.exists():
            raise FileNotFoundError(f"TaxDump directory not found: {taxdump_dir}")
        if not taxdump_dir.is_dir():
            raise SchemaValidationError(f"TaxDump path is not a directory: {taxdump_dir}")
        for fname in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
            fpath = taxdump_dir / fname
            if fpath.exists():
                if not fpath.is_file():
                    raise SchemaValidationError(f"TaxDump file path is not a regular file: {fpath}")
                files_to_hash.append((f"taxdump/{fname}", fpath))
    if taxonomy_tsv is not None:
        if not taxonomy_tsv.exists():
            raise FileNotFoundError(f"Taxonomy TSV not found: {taxonomy_tsv}")
        if not taxonomy_tsv.is_file():
            raise SchemaValidationError(f"Taxonomy TSV path is not a regular file: {taxonomy_tsv}")
        files_to_hash.append(("taxonomy_tsv", taxonomy_tsv))
    if ictv_vmr is not None:
        if not ictv_vmr.exists():
            raise FileNotFoundError(f"ICTV VMR file not found: {ictv_vmr}")
        if not ictv_vmr.is_file():
            raise SchemaValidationError(f"ICTV VMR path is not a regular file: {ictv_vmr}")
        files_to_hash.append(("ictv_vmr", ictv_vmr))

    snapshot_sha = _compute_snapshot_sha256(files_to_hash) if files_to_hash else "EMPTY"
    if snapshot_sha in _TAXDUMP_CACHE:
        _TAXDUMP_CACHE.move_to_end(snapshot_sha)
        return _TAXDUMP_CACHE[snapshot_sha]

    nodes: dict[int, tuple[int, str]] = {}
    names: dict[int, str] = {}
    merged: dict[int, int] = {}
    deleted: set[int] = set()
    ictv_binomials: dict[int, str] = {}
    ictv_subgenera: dict[int, str] = {}

    if taxdump_dir is not None:
        nodes_path = taxdump_dir / "nodes.dmp"
        if not nodes_path.exists():
            raise FileNotFoundError(f"Required TaxDump file missing: {nodes_path}")
        with nodes_path.open("r", encoding="utf-8", errors="replace") as handle:
            for line_no, raw_line in enumerate(handle, start=1):
                if not raw_line.strip():
                    continue
                fields = _parse_dmp_fields(raw_line)
                if len(fields) < 3:
                    raise SchemaValidationError(
                        f"Malformed nodes.dmp line {line_no} in {nodes_path}: {raw_line!r}"
                    )
                try:
                    tid = int(fields[0])
                    parent_tid = int(fields[1])
                except ValueError as exc:
                    raise SchemaValidationError(
                        f"Non-integer TaxID in {nodes_path} at line {line_no}: {raw_line!r}"
                    ) from exc
                rank = normalize_rank(fields[2])
                if tid in nodes:
                    raise SchemaValidationError(
                        f"Duplicate taxid {tid} in {nodes_path} at line {line_no}"
                    )
                nodes[tid] = (parent_tid, rank)

        names_path = taxdump_dir / "names.dmp"
        if names_path.exists():
            with names_path.open("r", encoding="utf-8", errors="replace") as handle:
                for line_no, raw_line in enumerate(handle, start=1):
                    if not raw_line.strip():
                        continue
                    fields = _parse_dmp_fields(raw_line)
                    if len(fields) < 4:
                        continue
                    try:
                        tid = int(fields[0])
                    except ValueError as exc:
                        raise SchemaValidationError(
                            f"Non-integer TaxID in {names_path} at line {line_no}: {raw_line!r}"
                        ) from exc
                    name_txt = fields[1]
                    name_class = fields[3].lower()
                    if name_class == "scientific name" or tid not in names:
                        names[tid] = name_txt

        merged_path = taxdump_dir / "merged.dmp"
        if merged_path.exists():
            with merged_path.open("r", encoding="utf-8", errors="replace") as handle:
                for line_no, raw_line in enumerate(handle, start=1):
                    if not raw_line.strip():
                        continue
                    fields = _parse_dmp_fields(raw_line)
                    if len(fields) >= 2:
                        try:
                            old_id = int(fields[0])
                            new_id = int(fields[1])
                        except ValueError as exc:
                            raise SchemaValidationError(
                                f"Non-integer TaxID in {merged_path} at line {line_no}: {raw_line!r}"
                            ) from exc
                        merged[old_id] = new_id

        delnodes_path = taxdump_dir / "delnodes.dmp"
        if delnodes_path.exists():
            with delnodes_path.open("r", encoding="utf-8", errors="replace") as handle:
                for line_no, raw_line in enumerate(handle, start=1):
                    if not raw_line.strip():
                        continue
                    fields = _parse_dmp_fields(raw_line)
                    if fields and fields[0]:
                        try:
                            deleted.add(int(fields[0]))
                        except ValueError as exc:
                            raise SchemaValidationError(
                                f"Non-integer TaxID in {delnodes_path} at line {line_no}: {raw_line!r}"
                            ) from exc

    if taxonomy_tsv is not None:
        _load_taxonomy_tsv_into(taxonomy_tsv, nodes, names)

    if ictv_vmr is not None:
        _load_ictv_vmr_into(ictv_vmr, ictv_binomials, ictv_subgenera)

    ancestor_paths = _precompute_ancestor_paths(nodes)
    index = TaxDumpIndex(
        nodes=nodes,
        names=names,
        merged=merged,
        deleted=deleted,
        ictv_binomials=ictv_binomials,
        ictv_subgenera=ictv_subgenera,
        snapshot_sha256=snapshot_sha,
        ancestor_paths=ancestor_paths,
    )
    _TAXDUMP_CACHE[snapshot_sha] = index
    if len(_TAXDUMP_CACHE) > _TAXDUMP_CACHE_MAX_SIZE:
        _TAXDUMP_CACHE.popitem(last=False)
    return index


def resolve_taxid(
    taxid: int | None,
    index: TaxDumpIndex,
) -> tuple[int | None, TaxIDResolutionStatus]:
    """Resolve active, merged, or deleted TaxIDs via TaxDumpIndex with cycle protection."""
    if taxid is None or taxid <= 0:
        return (None, TaxIDResolutionStatus.MISSING_OR_ZERO)

    if taxid in index.nodes:
        return (taxid, TaxIDResolutionStatus.ACTIVE)

    if taxid in index.merged:
        cur = taxid
        visited: set[int] = set()
        max_hops = 128
        while cur in index.merged and cur not in visited and len(visited) < max_hops:
            visited.add(cur)
            nxt = index.merged[cur]
            if nxt in index.nodes:
                return (nxt, TaxIDResolutionStatus.MERGED)
            if nxt in index.deleted:
                return (None, TaxIDResolutionStatus.DELETED)
            cur = nxt
        if cur in index.nodes:
            return (cur, TaxIDResolutionStatus.MERGED)
        return (None, TaxIDResolutionStatus.DELETED)

    if taxid in index.deleted:
        return (None, TaxIDResolutionStatus.DELETED)

    return (None, TaxIDResolutionStatus.MISSING_OR_ZERO)


def ancestor_path(taxid: int, index: TaxDumpIndex) -> tuple[int, ...]:
    """Return root-to-tip TaxID path [1, ..., taxid] using precomputed DAG paths."""
    cached = index.ancestor_paths.get(taxid)
    if cached is not None:
        return cached
    computed = _compute_path_uncached(taxid, index.nodes)
    if computed:
        index.ancestor_paths[taxid] = computed
    return computed


def rank_of(taxid: int, index: TaxDumpIndex) -> str:
    """Return normalized rank for an active TaxID."""
    node = index.nodes.get(taxid)
    if node is None:
        return "none"
    return normalize_rank(node[1])


def name_of(taxid: int, index: TaxDumpIndex) -> str:
    """Return scientific name for a TaxID (falling back to Taxon_<id>)."""
    return index.names.get(taxid, f"Taxon_{taxid}")


def canonical_species_taxid(taxid: int, index: TaxDumpIndex) -> int:
    """Map sub-species TaxIDs up to canonical 'species' node, preserving genus/higher ranks."""
    path = ancestor_path(taxid, index)
    for anc in reversed(path):
        if rank_of(anc, index) == "species":
            return anc
    return taxid


def strict_lca(taxids: Iterable[int], index: TaxDumpIndex) -> int | None:
    """Compute gap-safe tree LCA (deepest common node on root-to-tip paths)."""
    paths = [ancestor_path(tid, index) for tid in taxids]
    non_empty = [p for p in paths if p]
    if not non_empty:
        return None
    lca_tid: int | None = None
    for level_nodes in zip(*non_empty, strict=False):
        first = level_nodes[0]
        if all(node == first for node in level_nodes[1:]):
            lca_tid = first
        else:
            break
    return lca_tid


def is_descendant_or_equal(node_a: int, node_b: int, index: TaxDumpIndex) -> bool:
    """Return True if node_a == node_b or node_a is a descendant of node_b."""
    if node_a == node_b:
        return True
    return node_b in ancestor_path(node_a, index)


def classify_kingdom_group(taxid: int | None, index: TaxDumpIndex) -> KingdomGroup:
    """Classify a TaxID into canonical KingdomGroup using ancestor paths and post-2024 ranks."""
    if taxid is None or taxid <= 0 or taxid in _SYNTHETIC_ROOT_TAXIDS:
        return KingdomGroup.UNCLASSIFIED
    path = ancestor_path(taxid, index)
    if not path:
        return KingdomGroup.UNCLASSIFIED

    # Check viral realms / Viruses first (post-2024 acellular root -> realm -> ...)
    for anc in path:
        anc_name = name_of(anc, index).strip().lower()
        if anc in _VIRAL_REALM_OR_ROOT_TAXIDS or anc_name in _VIRAL_REALM_NAMES:
            return KingdomGroup.VIRUSES

    # Check synthetic sequences before cellular groups
    for anc in path:
        if anc in _SYNTHETIC_ROOT_TAXIDS or name_of(anc, index).strip().lower() in {
            "other sequences",
            "synthetic construct",
            "artificial sequences",
        }:
            return KingdomGroup.UNCLASSIFIED

    # Check parasite phyla BEFORE Metazoa so Nematoda/Platyhelminthes map to EUK_PARASITE
    for anc in path:
        anc_name = name_of(anc, index).strip().lower()
        if anc in _EUK_PARASITE_CLADE_TAXIDS or anc_name in _EUK_PARASITE_CLADE_NAMES:
            return KingdomGroup.EUK_PARASITE

    for anc in path:
        anc_name = name_of(anc, index).strip().lower()
        if anc == 4751 or anc_name == "fungi":
            return KingdomGroup.FUNGI
        if anc == 2 or anc_name == "bacteria":
            return KingdomGroup.BACTERIA
        if anc == 2157 or anc_name == "archaea":
            return KingdomGroup.ARCHAEA
        if anc in {33208, 7711, 40674, 8782} or anc_name in {
            "metazoa",
            "chordata",
            "mammalia",
            "aves",
            "vertebrata",
        }:
            return KingdomGroup.HOST_METAZOA

    for anc in path:
        anc_name = name_of(anc, index).strip().lower()
        if anc == 2759 or anc_name == "eukaryota":
            return KingdomGroup.OTHER_EUK

    return KingdomGroup.UNCLASSIFIED


def lineage_has_name_or_taxid(
    taxid: int | None,
    index: TaxDumpIndex,
    *,
    target_taxids: Iterable[int] = (),
    target_names_lower: Iterable[str] = (),
) -> bool:
    """Return True if any node on taxid's root-to-tip path matches target TaxIDs or names."""
    if taxid is None or taxid <= 0:
        return False
    tids = set(target_taxids)
    tnames = {n.strip().lower() for n in target_names_lower}
    for anc in ancestor_path(taxid, index):
        if anc in tids or name_of(anc, index).strip().lower() in tnames:
            return True
    return False


def phylum_of(taxid: int, index: TaxDumpIndex) -> int | None:
    """Return the phylum (or kingdom if phylum absent) TaxID on the path for cross-phylum checks."""
    path = ancestor_path(taxid, index)
    for anc in reversed(path):
        if rank_of(anc, index) == "phylum":
            return anc
    for anc in reversed(path):
        if rank_of(anc, index) in {"kingdom", "realm"}:
            return anc
    return None


def subgenus_of(taxid: int | None, index: TaxDumpIndex) -> str | None:
    """Return subgenus name for a TaxID from TaxDump lineage or ICTV VMR."""
    if taxid is None or taxid <= 0:
        return None
    for anc in reversed(ancestor_path(taxid, index)):
        if rank_of(anc, index) == "subgenus":
            return name_of(anc, index)
    if taxid in index.ictv_subgenera:
        return index.ictv_subgenera[taxid]
    sp_tid = canonical_species_taxid(taxid, index)
    return index.ictv_subgenera.get(sp_tid)


def compile_watchlist_taxids(
    watchlist_taxids: Iterable[int],
    index: TaxDumpIndex,
) -> dict[int, int]:
    """Resolve watchlist TaxIDs via merged.dmp/nodes.dmp -> {resolved_active_tid: watchlist_tid}."""
    compiled: dict[int, int] = {}
    for raw_tid in watchlist_taxids:
        if raw_tid <= 0:
            continue
        res_tid, _ = resolve_taxid(raw_tid, index)
        if res_tid is None:
            continue
        if res_tid not in compiled or res_tid == raw_tid:
            compiled[res_tid] = raw_tid
    return compiled


def match_taxid_against_watchlist(
    taxid: int | None,
    index: TaxDumpIndex,
    watchlist_taxids: Iterable[int] | Mapping[int, int],
    *,
    match_descendants: bool = True,
) -> int | None:
    """Fail-closed TaxDump lineage match against a curated Tier-1 watchlist.

    Returns the most-specific matched watchlist TaxID if ``taxid`` resolves to an active
    node matching (or descending from, when ``match_descendants=True``) any watchlist entry;
    otherwise returns ``None``. Deleted, zero, negative, or unresolvable TaxIDs always
    return ``None`` (fail-closed).
    """
    if taxid is None or taxid <= 0:
        return None
    res_tid, _ = resolve_taxid(taxid, index)
    if res_tid is None:
        return None
    compiled: Mapping[int, int] = (
        watchlist_taxids
        if isinstance(watchlist_taxids, Mapping)
        else compile_watchlist_taxids(watchlist_taxids, index)
    )
    if not compiled:
        return None
    if not match_descendants:
        return compiled.get(res_tid)
    for anc in reversed(ancestor_path(res_tid, index)):
        if anc in compiled:
            return compiled[anc]
    return None


def is_clinical_human_parasite(taxid: int | None, index: TaxDumpIndex) -> bool:
    """Return True if taxid (resolved) belongs to the curated clinical human-parasite allowlist."""
    if taxid is None or taxid <= 0:
        return False
    res_tid, _ = resolve_taxid(taxid, index)
    if res_tid is None:
        return False
    return any(anc in CLINICAL_HUMAN_PARASITE_TAXIDS for anc in ancestor_path(res_tid, index))


def is_clinical_curated_virus(taxid: int | None, index: TaxDumpIndex) -> bool:
    """Return True if taxid (resolved) belongs to the curated clinical human-virus panel."""
    if taxid is None or taxid <= 0:
        return False
    res_tid, _ = resolve_taxid(taxid, index)
    if res_tid is None:
        return False
    return any(anc in CLINICAL_CURATED_VIRAL_TAXIDS for anc in ancestor_path(res_tid, index))


def is_clinical_bacteriophage(
    taxid: int | None,
    index: TaxDumpIndex,
    *,
    name_or_title: str | None = None,
) -> bool:
    """Return True if taxid or name/title indicates a bacteriophage lineage."""
    if taxid is not None and taxid > 0:
        res_tid, _ = resolve_taxid(taxid, index)
        if res_tid is not None:
            for anc in ancestor_path(res_tid, index):
                if anc in CLINICAL_BACTERIOPHAGE_CLADE_TAXIDS:
                    return True
                if name_of(anc, index).strip().lower() in CLINICAL_BACTERIOPHAGE_CLADE_NAMES:
                    return True
            if CLINICAL_BACTERIOPHAGE_TITLE_RE.search(name_of(res_tid, index)):
                return True
    return bool(name_or_title and CLINICAL_BACTERIOPHAGE_TITLE_RE.search(name_or_title))


__all__ = [
    "CLINICAL_BACTERIOPHAGE_CLADE_NAMES",
    "CLINICAL_BACTERIOPHAGE_CLADE_TAXIDS",
    "CLINICAL_BACTERIOPHAGE_TITLE_RE",
    "CLINICAL_CURATED_VIRAL_TAXIDS",
    "CLINICAL_HUMAN_PARASITE_TAXIDS",
    "TaxDumpIndex",
    "ancestor_path",
    "canonical_species_taxid",
    "classify_kingdom_group",
    "compile_watchlist_taxids",
    "is_clinical_bacteriophage",
    "is_clinical_curated_virus",
    "is_clinical_human_parasite",
    "is_descendant_or_equal",
    "lineage_has_name_or_taxid",
    "load_taxdump",
    "match_taxid_against_watchlist",
    "name_of",
    "normalize_rank",
    "phylum_of",
    "rank_of",
    "resolve_taxid",
    "strict_lca",
    "subgenus_of",
]
