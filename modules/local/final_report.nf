process FINAL_REPORT {
    tag "${params.batch_id}"
    label 'process_batch_qc'
    label 'container_core'

    publishDir "${params.outdir}/report", mode: 'copy', saveAs: { fn -> fn.tokenize('/').last() }

    input:
    path adjusted_taxons
    path contig_parquets
    path adjusted_qcs
    path sample_contexts
    path batch_qc_summary
    path provenance_json

    output:
    path "report_out/*.sample_report.json", emit: sample_reports_json
    path "report_out/*.sample_report.html", emit: sample_reports_html
    path "report_out/cohort_report.html"  , emit: cohort_report
    path "report_out/cohort_summary.tsv"  , emit: cohort_summary
    path "report_out/organism_summary.tsv", emit: organism_summary

    script:
    def tax_list = (adjusted_taxons instanceof List ? adjusted_taxons : [adjusted_taxons]).collect { it.name }.sort().join(',')
    def ctg_list = (contig_parquets instanceof List ? contig_parquets : [contig_parquets]).collect { it.name }.sort().join(',')
    def qc_list = (adjusted_qcs instanceof List ? adjusted_qcs : [adjusted_qcs]).collect { it.name }.sort().join(',')
    def ctx_list = (sample_contexts instanceof List ? sample_contexts : [sample_contexts]).collect { it.name }.sort().join(',')
    def bqc_name = (batch_qc_summary instanceof List ? (batch_qc_summary ? batch_qc_summary[0].name : '') : (batch_qc_summary ? batch_qc_summary.name : ''))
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
import shlex
from pathlib import Path

args = ["--provenance", "${provenance_json}", "--out-dir", "report_out"]
bqc_file = "${bqc_name}"
if bqc_file and Path(bqc_file).is_file():
    args.extend(["--batch-qc", bqc_file])
for f in sorted([x for x in "${tax_list}".split(",") if x]):
    args.extend(["--taxon-summaries", f])
for f in sorted([x for x in "${ctg_list}".split(",") if x]):
    args.extend(["--contig-decisions", f])
for f in sorted([x for x in "${qc_list}".split(",") if x]):
    args.extend(["--qc-statuses", f])
for f in sorted([x for x in "${ctx_list}".split(",") if x]):
    args.extend(["--sample-contexts", f])

Path("report_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco report \$(cat report_args.txt)"
    """

    stub:
    def tax_list = (adjusted_taxons instanceof List ? adjusted_taxons : [adjusted_taxons]).collect { it.name }.sort().join(',')
    def ctg_list = (contig_parquets instanceof List ? contig_parquets : [contig_parquets]).collect { it.name }.sort().join(',')
    def qc_list = (adjusted_qcs instanceof List ? adjusted_qcs : [adjusted_qcs]).collect { it.name }.sort().join(',')
    def ctx_list = (sample_contexts instanceof List ? sample_contexts : [sample_contexts]).collect { it.name }.sort().join(',')
    def bqc_name = (batch_qc_summary instanceof List ? (batch_qc_summary ? batch_qc_summary[0].name : '') : (batch_qc_summary ? batch_qc_summary.name : ''))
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
import shlex
from pathlib import Path

args = ["--provenance", "${provenance_json}", "--out-dir", "report_out"]
bqc_file = "${bqc_name}"
if bqc_file and Path(bqc_file).is_file():
    args.extend(["--batch-qc", bqc_file])
for f in sorted([x for x in "${tax_list}".split(",") if x]):
    args.extend(["--taxon-summaries", f])
for f in sorted([x for x in "${ctg_list}".split(",") if x]):
    args.extend(["--contig-decisions", f])
for f in sorted([x for x in "${qc_list}".split(",") if x]):
    args.extend(["--qc-statuses", f])
for f in sorted([x for x in "${ctx_list}".split(",") if x]):
    args.extend(["--sample-contexts", f])

Path("report_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco report \$(cat report_args.txt)"
    """
}
