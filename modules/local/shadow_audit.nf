process SHADOW_AUDIT {
    tag "${sample_id_str ?: 'cohort'}"
    label 'process_tiny'
    label 'container_core'

    publishDir "${params.outdir}/shadow_audit", mode: 'copy', saveAs: { fn -> fn.tokenize('/').last() }

    input:
    path v1_summaries
    path v2_reports
    val sample_id_str

    output:
    path "shadow_audit_out/shadow_delta_report.json", emit: json
    path "shadow_audit_out/shadow_delta_report.tsv" , emit: tsv

    script:
    def v1_list = (v1_summaries instanceof List ? v1_summaries : (v1_summaries ? [v1_summaries] : [])).collect { it.name }.sort().join(',')
    def v2_list = (v2_reports instanceof List ? v2_reports : (v2_reports ? [v2_reports] : [])).collect { it.name }.sort().join(',')
    def sid_arg = sample_id_str ?: ''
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

args = ["--out-dir", "shadow_audit_out"]
for p in sorted([x for x in "${v1_list}".split(",") if x]):
    args.extend(["--v1-summary", p])
for p in sorted([x for x in "${v2_list}".split(",") if x]):
    args.extend(["--v2-report", p])
if "${sid_arg}":
    args.extend(["--sample-id", "${sid_arg}"])
Path("sa_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco shadow-audit \$(cat sa_args.txt)"
    """

    stub:
    def v1_list = (v1_summaries instanceof List ? v1_summaries : (v1_summaries ? [v1_summaries] : [])).collect { it.name }.sort().join(',')
    def v2_list = (v2_reports instanceof List ? v2_reports : (v2_reports ? [v2_reports] : [])).collect { it.name }.sort().join(',')
    def sid_arg = sample_id_str ?: ''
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

args = ["--out-dir", "shadow_audit_out"]
for p in sorted([x for x in "${v1_list}".split(",") if x]):
    args.extend(["--v1-summary", p])
for p in sorted([x for x in "${v2_list}".split(",") if x]):
    args.extend(["--v2-report", p])
if "${sid_arg}":
    args.extend(["--sample-id", "${sid_arg}"])
Path("sa_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco shadow-audit \$(cat sa_args.txt)"
    """
}
