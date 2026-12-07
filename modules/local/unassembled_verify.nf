process UNASSEMBLED_VERIFY {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_align'

    publishDir "${params.outdir}/evidence",
        pattern: "*.unassembled_evidence.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(candidates_tsv), path(candidates_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.unassembled_evidence.tsv"), emit: evidence

    script:
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def nt_prefix = manifest_map?.databases?.blast_core_nt?.db_prefix ?: ''
    def viral_nt_prefix = manifest_map?.databases?.blast_viral_nt?.db_prefix ?: ''
    def dmnd_db = manifest_map?.databases?.diamond_nr?.path ?: ''
    def dc_megablast_flag = params.containsKey('unasm_verify_dc_megablast') ? params.unasm_verify_dc_megablast : false
    def dmnd_fallback_flag = params.containsKey('unasm_verify_dmnd_fallback') ? params.unasm_verify_dmnd_fallback : false
    """
    set -euo pipefail
    TAXDUMP_ARGS=()
    if [ -n "${taxdump_dir}" ] && [ -d "${taxdump_dir}" ]; then
        TAXDUMP_ARGS=(--taxdump-dir "${taxdump_dir}")
    fi

    verify_unassembled.py \\
        --sample-id "${meta.id}" \\
        --candidates-tsv "${candidates_tsv}" \\
        --candidates-fa "${candidates_fa}" \\
        \${TAXDUMP_ARGS[@]+"\${TAXDUMP_ARGS[@]}"} \\
        --nt-prefix "${nt_prefix}" \\
        --viral-nt-prefix "${viral_nt_prefix}" \\
        --unasm_verify_dc_megablast "${dc_megablast_flag}" \\
        --dmnd-db "${dmnd_db}" \\
        --unasm_verify_dmnd_fallback "${dmnd_fallback_flag}" \\
        --max-target-seqs 100 \\
        --threads ${task.cpus} \\
        --evalue ${params.blast_evalue} \\
        --out "${meta.id}.unassembled_evidence.tsv"
    """

    stub:
    """
    set -euo pipefail
    verify_unassembled.py \\
        --sample-id "${meta.id}" \\
        --candidates-tsv "${candidates_tsv}" \\
        --candidates-fa "${candidates_fa}" \\
        --out "${meta.id}.unassembled_evidence.tsv" \\
        --stub
    """
}
