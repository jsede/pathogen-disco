nextflow.enable.dsl = 2

include { ACCOUNTING as ACCOUNTING_PROC     } from '../modules/local/accounting'
include { SHADOW_AUDIT as SHADOW_AUDIT_PROC } from '../modules/local/shadow_audit'

workflow RUN_ACCOUNTING {
    def trace_param = (params.containsKey('trace_file') && params.trace_file) ? params.trace_file : (
        (params.containsKey('trace') && params.trace) ? params.trace : null
    )
    if (!trace_param) {
        error "Missing required --trace_file (or --trace) parameter for accounting workflow. Also pass a separate --outdir (e.g. --outdir ./accounting_results) so Nextflow trace output does not overwrite your run's pipeline_info/trace.txt."
    }

    def trace_file = file(trace_param, checkIfExists: true)
    def nf_trace_file = file("${params.outdir}/pipeline_info/trace.txt")
    def input_norm = trace_file.toAbsolutePath().normalize()
    def nf_norm = nf_trace_file.toAbsolutePath().normalize()
    def same_real = false
    if (nf_trace_file.exists()) {
        try {
            same_real = (trace_file.toRealPath() == nf_trace_file.toRealPath())
        } catch (Exception ignored) {
            same_real = false
        }
    }
    if (input_norm == nf_norm || same_real) {
        error "Input --trace_file (${input_norm}) collides with Nextflow's trace output path (${nf_norm}). Pass a separate --outdir for accounting output (e.g. --outdir ./accounting_results) because nextflow.config enables trace.overwrite = true."
    }

    def qstat_opt = (params.containsKey('qstat_json') && params.qstat_json) ?
        params.qstat_json.toString().split(',').collect { file(it.trim(), checkIfExists: true) } : []
    def nci_before_opt = (params.containsKey('nci_account_before') && params.nci_account_before) ?
        file(params.nci_account_before, checkIfExists: true) : []
    def nci_after_opt = (params.containsKey('nci_account_after') && params.nci_account_after) ?
        file(params.nci_account_after, checkIfExists: true) : []
    def gadi_proj_str = (params.containsKey('gadi_project') && params.gadi_project) ? params.gadi_project.toString() : ''

    ACCOUNTING_PROC(
        trace_file,
        qstat_opt,
        nci_before_opt,
        nci_after_opt,
        gadi_proj_str
    )
}

workflow RUN_SHADOW_AUDIT {
    if (!params.containsKey('v1_summary') || !params.v1_summary) {
        error "Missing required --v1_summary parameter for shadow_audit workflow."
    }
    if (!params.containsKey('v2_report') || !params.v2_report) {
        error "Missing required --v2_report parameter for shadow_audit workflow."
    }

    def v1_files = params.v1_summary.toString().split(',').collect { file(it.trim(), checkIfExists: true) }
    def v2_files = params.v2_report.toString().split(',').collect { file(it.trim(), checkIfExists: true) }
    def sid_str = (params.containsKey('sample_id') && params.sample_id) ? params.sample_id.toString() : ''

    SHADOW_AUDIT_PROC(
        v1_files,
        v2_files,
        sid_str
    )
}
