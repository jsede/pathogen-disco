nextflow.enable.dsl = 2

include { PATHOGEN_DISCO   } from './workflows/pathogen_disco'
include { RUN_ACCOUNTING   } from './workflows/audit_accounting'
include { RUN_SHADOW_AUDIT } from './workflows/audit_accounting'

workflow {
    def wf_mode = (params.containsKey('workflow') && params.workflow) ? params.workflow.toString().toLowerCase() : 'main'
    if (wf_mode == 'main') {
        PATHOGEN_DISCO()
    } else if (wf_mode == 'accounting') {
        RUN_ACCOUNTING()
    } else if (wf_mode == 'shadow_audit') {
        RUN_SHADOW_AUDIT()
    } else {
        error "Invalid --workflow '${wf_mode}'. Allowed values: main, accounting, shadow_audit."
    }
}
