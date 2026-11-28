process ACCOUNTING {
    tag "accounting"
    label 'process_tiny'
    label 'container_core'

    publishDir "${params.outdir}/accounting", mode: 'copy', saveAs: { fn -> fn.tokenize('/').last() }

    input:
    path trace_file
    path qstat_files
    path nci_before_files
    path nci_after_files
    val gadi_project_str

    output:
    path "accounting_out/su_accounting_report.json", emit: json
    path "accounting_out/su_accounting_report.tsv" , emit: tsv

    script:
    def qstat_list = (qstat_files instanceof List ? qstat_files : (qstat_files ? [qstat_files] : [])).collect { it.name }.sort().join(',')
    def before_name = (nci_before_files instanceof List ? (nci_before_files ? nci_before_files[0].name : '') : (nci_before_files ? nci_before_files.name : ''))
    def after_name = (nci_after_files instanceof List ? (nci_after_files ? nci_after_files[0].name : '') : (nci_after_files ? nci_after_files.name : ''))
    def proj_arg = gadi_project_str ?: ''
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

args = ["--trace", "${trace_file}", "--out-dir", "accounting_out"]
for q in sorted([x for x in "${qstat_list}".split(",") if x]):
    args.extend(["--qstat-json", q])
if "${before_name}":
    args.extend(["--nci-account-before", "${before_name}"])
if "${after_name}":
    args.extend(["--nci-account-after", "${after_name}"])
if "${proj_arg}":
    args.extend(["--gadi-project", "${proj_arg}"])
Path("acc_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco accounting \$(cat acc_args.txt)"
    """

    stub:
    def qstat_list = (qstat_files instanceof List ? qstat_files : (qstat_files ? [qstat_files] : [])).collect { it.name }.sort().join(',')
    def before_name = (nci_before_files instanceof List ? (nci_before_files ? nci_before_files[0].name : '') : (nci_before_files ? nci_before_files.name : ''))
    def after_name = (nci_after_files instanceof List ? (nci_after_files ? nci_after_files[0].name : '') : (nci_after_files ? nci_after_files.name : ''))
    def proj_arg = gadi_project_str ?: ''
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

args = ["--trace", "${trace_file}", "--out-dir", "accounting_out"]
for q in sorted([x for x in "${qstat_list}".split(",") if x]):
    args.extend(["--qstat-json", q])
if "${before_name}":
    args.extend(["--nci-account-before", "${before_name}"])
if "${after_name}":
    args.extend(["--nci-account-after", "${after_name}"])
if "${proj_arg}":
    args.extend(["--gadi-project", "${proj_arg}"])
Path("acc_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco accounting \$(cat acc_args.txt)"
    """
}
