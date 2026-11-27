#!/usr/bin/env python3
import argparse, sys
from pathlib import Path
import pandas as pd

# ---------- Helpers ----------

def read_tsv(p: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(p, sep="\t", dtype=str)
    except Exception as e:
        sys.exit(f"[error] failed to read {p}: {e}")

def ensure_contig_id(df: pd.DataFrame, name: str) -> pd.DataFrame:
    if "contig_id" in df.columns:
        return df
    for cand in ("qseqid","contig","id","name","target_id","transcript"):
        if cand in df.columns:
            return df.rename(columns={cand:"contig_id"})
    # Fallback to first column
    return df.rename(columns={df.columns[0]:"contig_id"})

def prefix_cols(df: pd.DataFrame, prefix: str, keep=("contig_id",)) -> pd.DataFrame:
    return df.rename(columns={c: (c if c in keep else f"{prefix}{c}") for c in df.columns})

def compute_bits_per_bp(df: pd.DataFrame, bits_col: str, qlen_col: str, out_col: str) -> pd.DataFrame:
    if out_col in df.columns:
        return df
    if bits_col in df.columns and qlen_col in df.columns:
        bits = pd.to_numeric(df[bits_col], errors="coerce")
        qlen = pd.to_numeric(df[qlen_col], errors="coerce")
        df[out_col] = (bits / qlen).where((bits.notna()) & (qlen.notna()) & (qlen > 0), other=pd.NA)
    return df

def _s(v):
    return "" if pd.isna(v) else (v if isinstance(v, str) else str(v))

def consolidate_lineage(row: pd.Series, prefer_prefix: str) -> str:
    other = "nr_" if prefer_prefix == "nt_" else "nt_"
    parts = []
    for r in ["k","p","c","o","f","g","s"]:
        x = row.get(f"{prefer_prefix}{r}")
        y = row.get(f"{other}{r}")
        x = _s(x); y = _s(y)
        parts.append(x if x else y)
    return ";".join(parts).rstrip(";")

def build_paths_from_prefix(d: Path, prefix: str):
    paths = {
        "stats":   d / f"{prefix}_nonhost.contigs.stats.txt",
        "reads":   d / f"{prefix}_nonhost.contigs.abundance_reads.txt",
        "tpm":     d / f"{prefix}_nonhost.contigs.abundance_tpm.txt",
        "nt":      d / f"{prefix}_nonhost.contigs.blastn.nt_tax.final.tsv",
        "nt_tax":  d / f"{prefix}_nonhost.contigs.blastn.nt_tax.final.taxonomy.tsv",
        "nr":      d / f"{prefix}_nonhost.contigs.diamond.nr_tax.final.tsv",
        "nr_tax":  d / f"{prefix}_nonhost.contigs.diamond.nr_tax.final.taxonomy.tsv",
    }
    for k,p in paths.items():
        if not p.exists():
            sys.exit(f"[error] expected {k} at {p} (from --dir/--prefix) but it doesn't exist")
    return paths

def standardize_hit_df(df: pd.DataFrame, src: str) -> pd.DataFrame:
    """
    Map BLAST/DIAMOND final tables to a stable schema regardless of minor header differences.
    Expected base columns in input (headers may vary by user choice):
      qseqid, qlen or qlen_nt, sseqid, stitle, pident, length or aln_len/aln_len_aa, evalue, bitscore, staxid, [optional bits_per_bp/bits_per_kbp]
    Output columns (all strings except bits_per* which may be float):
      {src}_qlen, {src}_sseqid, {src}_stitle, {src}_pident, {src}_aln_len or {src}_aln_len_aa, {src}_evalue, {src}_bitscore, {src}_staxid, {src}_bits_per_bp
    """
    # First, ensure contig_id
    df = ensure_contig_id(df, f"{src}")

    # Normalize key column names
    colmap = {}

    # qlen variants
    if "qlen" in df.columns:
        colmap["qlen"] = f"{src}_qlen"
    elif "qlen_nt" in df.columns:
        colmap["qlen_nt"] = f"{src}_qlen"

    # subject accession
    if "sseqid" in df.columns:
        colmap["sseqid"] = f"{src}_sseqid"

    # titles / names: user removed ssciname; we keep stitle if present
    if "stitle" in df.columns:
        colmap["stitle"] = f"{src}_stitle"
    # (we ignore ssciname/sskingdoms if present)

    # identity
    if "pident" in df.columns:
        colmap["pident"] = f"{src}_pident"

    # alignment length variants
    if "aln_len" in df.columns:
        colmap["aln_len"] = f"{src}_aln_len"
    if "aln_len_aa" in df.columns:
        colmap["aln_len_aa"] = f"{src}_aln_len_aa"
    if "length" in df.columns and f"{src}_aln_len" not in colmap.values() and f"{src}_aln_len_aa" not in colmap.values():
        # fallback to generic 'length'
        colmap["length"] = f"{src}_aln_len"

    # evalue/bitscore
    if "evalue" in df.columns:
        colmap["evalue"] = f"{src}_evalue"
    if "bitscore" in df.columns:
        colmap["bitscore"] = f"{src}_bitscore"

    # taxid (first of any semicolon list)
    if "staxid" in df.columns:
        colmap["staxid"] = f"{src}_staxid"
    elif "staxids" in df.columns:
        colmap["staxids"] = f"{src}_staxid"

    # optional precomputed bits per bp/kbp
    if "bits_per_bp" in df.columns:
        colmap["bits_per_bp"] = f"{src}_bits_per_bp"
    if "bits_per_kbp" in df.columns and f"{src}_bits_per_bp" not in df.columns:
        # We'll convert later
        colmap["bits_per_kbp"] = f"{src}_bits_per_kbp"

    df = df.rename(columns=colmap)

    # Normalise staxid to first value if semicolon list
    if f"{src}_staxid" in df.columns:
        df[f"{src}_staxid"] = df[f"{src}_staxid"].astype("string").str.split(";").str[0]

    # Compute bits_per_bp if absent but we have bitscore and qlen
    has_bits_per_bp = f"{src}_bits_per_bp" in df.columns
    if not has_bits_per_bp and f"{src}_bitscore" in df.columns and f"{src}_qlen" in df.columns:
        df = compute_bits_per_bp(df, f"{src}_bitscore", f"{src}_qlen", f"{src}_bits_per_bp")

    # If only bits_per_kbp exists, convert to per-bp
    if f"{src}_bits_per_bp" not in df.columns and f"{src}_bits_per_kbp" in df.columns:
        v = pd.to_numeric(df[f"{src}_bits_per_kbp"], errors="coerce")
        df[f"{src}_bits_per_bp"] = (v / 1000.0).where(v.notna(), other=pd.NA)

    return df

def pick_best(nt_rec, nr_rec, prefer):
    """
    Compare two dict-like records on:
      1) bitscore (desc), 2) evalue (asc), 3) pident (desc), then tie-break by `prefer` ('nt' or 'nr').
    """
    def keyify(rec, src):
        if rec is None:
            return (None, None, None, src)
        bits = pd.to_numeric(rec.get(f"{src}_bitscore"), errors="coerce")
        eva  = pd.to_numeric(rec.get(f"{src}_evalue"),  errors="coerce")
        pid  = pd.to_numeric(rec.get(f"{src}_pident"),  errors="coerce")
        return (bits, eva, pid, src)

    if nt_rec is None and nr_rec is None:
        return None, None
    if nt_rec is None:
        return nr_rec, "nr"
    if nr_rec is None:
        return nt_rec, "nt"

    nb, ne, np, _ = keyify(nt_rec, "nt")
    rb, re, rp, _ = keyify(nr_rec, "nr")

    # Presence
    n_valid = pd.notna(nb) or pd.notna(ne) or pd.notna(np)
    r_valid = pd.notna(rb) or pd.notna(re) or pd.notna(rp)
    if n_valid and not r_valid: return nt_rec, "nt"
    if r_valid and not n_valid: return nr_rec, "nr"

    # bitscore desc
    if pd.notna(nb) and pd.notna(rb):
        if nb > rb: return nt_rec, "nt"
        if rb > nb: return nr_rec, "nr"
    elif pd.notna(nb): return nt_rec, "nt"
    elif pd.notna(rb): return nr_rec, "nr"

    # evalue asc
    if pd.notna(ne) and pd.notna(re):
        if ne < re: return nt_rec, "nt"
        if re < ne: return nr_rec, "nr"
    elif pd.notna(ne): return nt_rec, "nt"
    elif pd.notna(re): return nr_rec, "nr"

    # pident desc
    if pd.notna(np) and pd.notna(rp):
        if np > rp: return nt_rec, "nt"
        if rp > np: return nr_rec, "nr"
    elif pd.notna(np): return nt_rec, "nt"
    elif pd.notna(rp): return nr_rec, "nr"

    # tie → prefer
    return (nt_rec, "nt") if prefer == "nt" else (nr_rec, "nr")

def main():
    ap = argparse.ArgumentParser(description="Merge contig stats, abundance, BLAST/DIAMOND hits, and taxonomy into one TSV.")
    mx = ap.add_mutually_exclusive_group(required=True)
    mx.add_argument("--dir", help="Directory containing the standard files")
    ap.add_argument("--prefix", help="Sample prefix when using --dir")
    mx.add_argument("--explicit", action="store_true", help="Provide explicit file paths below")

    ap.add_argument("--stats"); ap.add_argument("--reads"); ap.add_argument("--tpm")
    ap.add_argument("--nt"); ap.add_argument("--nt-tax")
    ap.add_argument("--nr"); ap.add_argument("--nr-tax")

    ap.add_argument("-o","--out", required=True, help="Output TSV path")
    ap.add_argument("--consolidated-lineage", choices=["nt","nr"], default=None,
                    help="Add lineage_consolidated preferring NT or NR, falling back to the other.")
    ap.add_argument("--consolidated-hit", choices=["nt","nr"], default=None,
                    help="Also create a single best hit across NT & NR; choose tie-break preference (nt/nr).")

    args = ap.parse_args()
    if args.dir and not args.prefix:
        ap.error("--dir needs --prefix")

    if args.dir:
        paths = build_paths_from_prefix(Path(args.dir), args.prefix)
    else:
        need = ["stats","reads","tpm","nt","nt_tax","nr","nr_tax"]
        vals = {"stats":args.stats,"reads":args.reads,"tpm":args.tpm,
                "nt":args.nt,"nt_tax":args.nt_tax,"nr":args.nr,"nr_tax":args.nr_tax}
        miss = [k for k in need if not vals[k]]
        if miss: ap.error(f"--explicit mode requires all files: missing {miss}")
        paths = {k: Path(v) for k,v in vals.items()}

    # Load basics
    stats  = ensure_contig_id(read_tsv(paths["stats"]),  "stats")
    reads  = ensure_contig_id(read_tsv(paths["reads"]),  "reads")
    tpm    = ensure_contig_id(read_tsv(paths["tpm"]),    "tpm")
    nt_raw = read_tsv(paths["nt"])
    nr_raw = read_tsv(paths["nr"])
    nt_tax = read_tsv(paths["nt_tax"])
    nr_tax = read_tsv(paths["nr_tax"])

    # Standardize hit tables
    nt = standardize_hit_df(nt_raw, "nt")
    nr = standardize_hit_df(nr_raw, "nr")

    # Prefix abundance tables
    reads = prefix_cols(reads, "reads_")
    tpm   = prefix_cols(tpm,   "tpm_")

    # Merge base frames
    df = stats.merge(reads, on="contig_id", how="left") \
              .merge(tpm,   on="contig_id", how="left") \
              .merge(nt,    on="contig_id", how="left") \
              .merge(nr,    on="contig_id", how="left")

    # Taxonomy sanity
    for c in ["taxid","k","p","c","o","f","g","s"]:
        if c not in nt_tax.columns: sys.exit(f"[error] nt taxonomy missing `{c}`")
        if c not in nr_tax.columns: sys.exit(f"[error] nr taxonomy missing `{c}`")

    # Taxonomy merges (prefix rank columns, keep taxid separately)
    nt_tax_pref = nt_tax.rename(columns={c: f"nt_{c}" for c in nt_tax.columns if c != "taxid"})
    nr_tax_pref = nr_tax.rename(columns={c: f"nr_{c}" for c in nr_tax.columns if c != "taxid"})

    df = df.merge(nt_tax_pref, left_on="nt_staxid", right_on="taxid", how="left") \
           .merge(nr_tax_pref, left_on="nr_staxid", right_on="taxid", how="left")

    if "taxid_x" in df.columns: df = df.rename(columns={"taxid_x":"nt_taxid"})
    if "taxid_y" in df.columns: df = df.rename(columns={"taxid_y":"nr_taxid"})

    # Sanitize rank columns (keep as pandas string dtype)
    rank_cols = [f"{p}_{r}" for p in ("nt","nr") for r in ("k","p","c","o","f","g","s")]
    for c in rank_cols:
        if c in df.columns:
            df[c] = df[c].astype("string")

    # Optional consolidated lineage
    if args.consolidated_lineage:
        pref = "nt_" if args.consolidated_lineage == "nt" else "nr_"
        df["lineage_consolidated"] = df.apply(lambda r: consolidate_lineage(r, pref), axis=1)

    # Optional unified “best hit” block
    if args.consolidated_hit:
        prefer = args.consolidated_hit  # 'nt' or 'nr'

        # Build row-wise candidate dicts (only cols we need for output)
        want = {"sseqid","stitle","staxid","bitscore","evalue","pident","qlen","bits_per_bp"}
        nt_cols = {f"nt_{c}" for c in want}
        nr_cols = {f"nr_{c}" for c in want}

        # Ensure numeric columns exist
        for col in ["nt_bitscore","nt_evalue","nt_pident","nt_qlen","nr_bitscore","nr_evalue","nr_pident","nr_qlen"]:
            if col not in df.columns: df[col] = pd.NA

        def best_hit_row(r):
            nt_rec = {c: r.get(c) for c in nt_cols} if pd.notna(r.get("nt_sseqid")) or pd.notna(r.get("nt_bitscore")) else None
            nr_rec = {c: r.get(c) for c in nr_cols} if pd.notna(r.get("nr_sseqid")) or pd.notna(r.get("nr_bitscore")) else None
            rec, src = pick_best(nt_rec, nr_rec, prefer)
            if rec is None:
                return pd.Series({
                    "hit_source": pd.NA, "hit_sseqid": pd.NA, "hit_stitle": pd.NA, "hit_staxid": pd.NA,
                    "hit_bitscore": pd.NA, "hit_evalue": pd.NA, "hit_pident": pd.NA, "hit_qlen": pd.NA, "hit_bits_per_bp": pd.NA,
                    "hit_k": pd.NA, "hit_p": pd.NA, "hit_c": pd.NA, "hit_o": pd.NA, "hit_f": pd.NA, "hit_g": pd.NA, "hit_s": pd.NA,
                    "hit_name": pd.NA, "lineage_consolidated_hit": pd.NA
                })
            out = {
                "hit_source": src,
                "hit_sseqid": rec.get(f"{src}_sseqid"),
                "hit_stitle": rec.get(f"{src}_stitle"),
                "hit_staxid": rec.get(f"{src}_staxid"),
                "hit_bitscore": rec.get(f"{src}_bitscore"),
                "hit_evalue": rec.get(f"{src}_evalue"),
                "hit_pident": rec.get(f"{src}_pident"),
                "hit_qlen": rec.get(f"{src}_qlen"),
                "hit_bits_per_bp": rec.get(f"{src}_bits_per_bp"),
            }
            for rk in ["k","p","c","o","f","g","s"]:
                out[f"hit_{rk}"] = r.get(f"{src}_{rk}")
            # Name preference: species → genus → stitle
            species = _s(out.get("hit_s"))
            genus   = _s(out.get("hit_g"))
            out["hit_name"] = species if species else (genus if genus else _s(out.get("hit_stitle")))
            out["lineage_consolidated_hit"] = ";".join([_s(out.get(f"hit_{rk}")) for rk in ["k","p","c","o","f","g","s"]]).rstrip(";")
            return pd.Series(out)

        df = pd.concat([df, df.apply(best_hit_row, axis=1)], axis=1)

    # Write
    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(outp, sep="\t", index=False)
    print(f"[ok] wrote {outp} with {len(df):,} rows and {len(df.columns):,} columns")

if __name__ == "__main__":
    main()
