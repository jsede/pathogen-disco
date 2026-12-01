process BATCH_QC {
    tag "${params.batch_id}"
    label 'process_batch_qc'
    label 'container_core'

    publishDir "${params.outdir}/batch_qc", mode: 'copy', saveAs: { fn -> fn.tokenize('/').last() == 'batch_qc_summary.json' ? 'batch_qc_summary.json' : null }

    input:
    path taxon_summaries
    path qc_statuses
    path sample_contexts
    path batch_manifest_opt
    val effective_mode
    val effective_allow_partial_batch

    output:
    path "batch_qc_out/batch_qc_summary.json" , emit: summary
    path "batch_qc_out/*.taxon_summary.json" , emit: adjusted_taxons
    path "batch_qc_out/*.host_qc.json"       , emit: adjusted_qcs

    script:
    def tax_list = (taxon_summaries instanceof List ? taxon_summaries : [taxon_summaries]).collect { it.name }.sort().join(',')
    def qc_list = (qc_statuses instanceof List ? qc_statuses : [qc_statuses]).collect { it.name }.sort().join(',')
    def ctx_list = (sample_contexts instanceof List ? sample_contexts : [sample_contexts]).collect { it.name }.sort().join(',')
    def bm_name = (batch_manifest_opt instanceof List ? (batch_manifest_opt ? batch_manifest_opt[0].name : '') : (batch_manifest_opt ? batch_manifest_opt.name : ''))
    def partial_flag = effective_allow_partial_batch ? '--allow-partial-batch' : ''
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    python3 -c '
import csv, json, shlex, sys
from pathlib import Path

tax_files = [x for x in "${tax_list}".split(",") if x]
qc_files = [x for x in "${qc_list}".split(",") if x]
ctx_files = [x for x in "${ctx_list}".split(",") if x]
bm_path = "${bm_name}"
effective_batch_id = "${params.batch_id}".strip()

ctx_batch_ids = set()
for cf in sorted(ctx_files):
    c = json.loads(Path(cf).read_text(encoding="utf-8"))
    bid = str(c.get("batch_id") or "").strip()
    if bid:
        ctx_batch_ids.add(bid)

if bm_path:
    bm_file = Path(bm_path)
    if bm_file.suffix.lower() == ".json":
        loaded = json.loads(bm_file.read_text(encoding="utf-8"))
        rows_raw = [dict(r) for r in loaded] if isinstance(loaded, list) else []
        has_batch_col = any("batch_id" in r for r in rows_raw)
    else:
        delim = "\\t" if bm_file.suffix.lower() in {".tsv", ".txt"} else ","
        with bm_file.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            fnames = [f.strip() for f in (reader.fieldnames or []) if f is not None]
            has_batch_col = "batch_id" in fnames
            rows_raw = [
                {k.strip(): (v.strip() if v is not None else "") for k, v in r.items() if k is not None}
                for r in reader
            ]

    if rows_raw and has_batch_col:
        manifest_batch_ids = {str(r.get("batch_id") or "").strip() for r in rows_raw} - {""}
        if effective_batch_id == "batch_001" and len(ctx_batch_ids) == 1:
            single_ctx_bid = next(iter(ctx_batch_ids))
            if single_ctx_bid in manifest_batch_ids:
                effective_batch_id = single_ctx_bid
        matched_rows = [r for r in rows_raw if str(r.get("batch_id") or "").strip() == effective_batch_id]
        if not matched_rows:
            print(
                f"ERROR: batch_manifest '\''{bm_path}'\'' contains {len(rows_raw)} row(s) "
                f"(batch_ids={sorted(manifest_batch_ids)}), but 0 rows match batch_id='\''{effective_batch_id}'\''.",
                file=sys.stderr,
            )
            sys.exit(1)
else:
    if effective_batch_id == "batch_001" and len(ctx_batch_ids) == 1:
        effective_batch_id = next(iter(ctx_batch_ids))
    bm_path = "synth_batch_manifest.tsv"
    rows = []
    for cf in sorted(ctx_files):
        c = json.loads(Path(cf).read_text(encoding="utf-8"))
        rows.append({
            "sample_id": c["sample_id"],
            "batch_id": c.get("batch_id") or effective_batch_id,
            "is_negative_control": "true" if c.get("is_negative_control") else "false",
            "status": "COMPLETED",
            "flowcell_lane": c.get("flowcell_lane") or "",
            "i7_index": c.get("i7_index") or "",
            "i5_index": c.get("i5_index") or "",
        })
    with Path(bm_path).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample_id", "batch_id", "is_negative_control", "status", "flowcell_lane", "i7_index", "i5_index"], delimiter="\\t", lineterminator="\\n")
        w.writeheader()
        w.writerows(rows)

args = ["--batch-id", effective_batch_id, "--mode", "${effective_mode}", "--batch-manifest", bm_path, "--out-dir", "batch_qc_out"]
for f in sorted(tax_files):
    args.extend(["--taxon-summaries", f])
for f in sorted(qc_files):
    args.extend(["--qc-statuses", f])
for f in sorted(ctx_files):
    args.extend(["--sample-contexts", f])
if "${partial_flag}":
    args.append("${partial_flag}")

Path("batch_qc_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco batch-qc \$(cat batch_qc_args.txt)"
    """

    stub:
    def tax_list = (taxon_summaries instanceof List ? taxon_summaries : [taxon_summaries]).collect { it.name }.sort().join(',')
    def qc_list = (qc_statuses instanceof List ? qc_statuses : [qc_statuses]).collect { it.name }.sort().join(',')
    def ctx_list = (sample_contexts instanceof List ? sample_contexts : [sample_contexts]).collect { it.name }.sort().join(',')
    def bm_name = (batch_manifest_opt instanceof List ? (batch_manifest_opt ? batch_manifest_opt[0].name : '') : (batch_manifest_opt ? batch_manifest_opt.name : ''))
    def partial_flag = effective_allow_partial_batch ? '--allow-partial-batch' : ''
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    python3 -c '
import csv, json, shlex, sys
from pathlib import Path

tax_files = [x for x in "${tax_list}".split(",") if x]
qc_files = [x for x in "${qc_list}".split(",") if x]
ctx_files = [x for x in "${ctx_list}".split(",") if x]
bm_path = "${bm_name}"
effective_batch_id = "${params.batch_id}".strip()

ctx_batch_ids = set()
for cf in sorted(ctx_files):
    c = json.loads(Path(cf).read_text(encoding="utf-8"))
    bid = str(c.get("batch_id") or "").strip()
    if bid:
        ctx_batch_ids.add(bid)

if bm_path:
    bm_file = Path(bm_path)
    if bm_file.suffix.lower() == ".json":
        loaded = json.loads(bm_file.read_text(encoding="utf-8"))
        rows_raw = [dict(r) for r in loaded] if isinstance(loaded, list) else []
        has_batch_col = any("batch_id" in r for r in rows_raw)
    else:
        delim = "\\t" if bm_file.suffix.lower() in {".tsv", ".txt"} else ","
        with bm_file.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            fnames = [f.strip() for f in (reader.fieldnames or []) if f is not None]
            has_batch_col = "batch_id" in fnames
            rows_raw = [
                {k.strip(): (v.strip() if v is not None else "") for k, v in r.items() if k is not None}
                for r in reader
            ]

    if rows_raw and has_batch_col:
        manifest_batch_ids = {str(r.get("batch_id") or "").strip() for r in rows_raw} - {""}
        if effective_batch_id == "batch_001" and len(ctx_batch_ids) == 1:
            single_ctx_bid = next(iter(ctx_batch_ids))
            if single_ctx_bid in manifest_batch_ids:
                effective_batch_id = single_ctx_bid
        matched_rows = [r for r in rows_raw if str(r.get("batch_id") or "").strip() == effective_batch_id]
        if not matched_rows:
            print(
                f"ERROR: batch_manifest '\''{bm_path}'\'' contains {len(rows_raw)} row(s) "
                f"(batch_ids={sorted(manifest_batch_ids)}), but 0 rows match batch_id='\''{effective_batch_id}'\''.",
                file=sys.stderr,
            )
            sys.exit(1)
else:
    if effective_batch_id == "batch_001" and len(ctx_batch_ids) == 1:
        effective_batch_id = next(iter(ctx_batch_ids))
    bm_path = "synth_batch_manifest.tsv"
    rows = []
    for cf in sorted(ctx_files):
        c = json.loads(Path(cf).read_text(encoding="utf-8"))
        rows.append({
            "sample_id": c["sample_id"],
            "batch_id": c.get("batch_id") or effective_batch_id,
            "is_negative_control": "true" if c.get("is_negative_control") else "false",
            "status": "COMPLETED",
            "flowcell_lane": c.get("flowcell_lane") or "",
            "i7_index": c.get("i7_index") or "",
            "i5_index": c.get("i5_index") or "",
        })
    with Path(bm_path).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample_id", "batch_id", "is_negative_control", "status", "flowcell_lane", "i7_index", "i5_index"], delimiter="\\t", lineterminator="\\n")
        w.writeheader()
        w.writerows(rows)

args = ["--batch-id", effective_batch_id, "--mode", "${effective_mode}", "--batch-manifest", bm_path, "--out-dir", "batch_qc_out"]
for f in sorted(tax_files):
    args.extend(["--taxon-summaries", f])
for f in sorted(qc_files):
    args.extend(["--qc-statuses", f])
for f in sorted(ctx_files):
    args.extend(["--sample-contexts", f])
if "${partial_flag}":
    args.append("${partial_flag}")

Path("batch_qc_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco batch-qc \$(cat batch_qc_args.txt)"
    """
}
