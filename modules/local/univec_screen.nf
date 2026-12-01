process UNIVEC_SCREEN {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    publishDir "${params.outdir}/evidence",
        pattern: "*.univec.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.univec.tsv"), emit: tsv

    script:
    def udb = manifest_map?.databases?.univec
    def univec_prefix = udb?.fasta_prefix ?: udb?.bowtie2_prefix ?: udb?.db_prefix ?: udb?.path ?: ''
    """
    set -euo pipefail
    run_univec_screen.sh \\
        --contigs "${contigs_fa}" \\
        --univec-prefix "${univec_prefix}" \\
        --threads ${task.cpus} \\
        --out "${meta.id}.univec.tsv"
    """

    stub:
    """
    set -euo pipefail
    run_univec_screen.sh \\
        --contigs "${contigs_fa}" \\
        --out "${meta.id}.univec.tsv" \\
        --stub
    """
}
