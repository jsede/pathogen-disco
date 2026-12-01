process REPEAT_SCREEN {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    publishDir "${params.outdir}/evidence",
        pattern: "*.repeat_screen.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.repeat_screen.tsv"), emit: tsv

    script:
    def rdb = manifest_map?.databases?.dfam_repeats ?: manifest_map?.databases?.repeat_screen
    def repeat_fasta = rdb?.dfam_host_repeats_fasta ?: rdb?.path ?: ''
    """
    set -euo pipefail
    run_repeat_screen.sh \\
        --contigs "${contigs_fa}" \\
        --repeat-fasta "${repeat_fasta}" \\
        --threads ${task.cpus} \\
        --out "${meta.id}.repeat_screen.tsv"
    """

    stub:
    """
    set -euo pipefail
    run_repeat_screen.sh \\
        --contigs "${contigs_fa}" \\
        --out "${meta.id}.repeat_screen.tsv" \\
        --stub
    """
}
