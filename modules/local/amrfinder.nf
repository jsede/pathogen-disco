process AMRFINDER {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    publishDir "${params.outdir}/evidence",
        pattern: "*.amrfinder.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.amrfinder.tsv"), emit: tsv

    script:
    def amr_db = manifest_map?.databases?.amrfinder?.path ?: ''
    """
    set -euo pipefail
    OUT="${meta.id}.amrfinder.tsv"
    printf "Contig id\\tGene symbol\\tSequence name\\tClass\\tSubclass\\t%% Coverage of reference sequence\\t%% Identity to reference sequence\\n" > "\${OUT}"

    if [ -s "${contigs_fa}" ] && [ -n "${amr_db}" ] && [ -d "${amr_db}" ]; then
        amrfinder \\
            -n "${contigs_fa}" \\
            -d "${amr_db}" \\
            --threads ${task.cpus} \\
            -o amr_raw.tsv
        if [ -s amr_raw.tsv ]; then
            cp amr_raw.tsv "\${OUT}"
        fi
    fi
    """

    stub:
    """
    set -euo pipefail
    printf "Contig id\\tGene symbol\\tSequence name\\tClass\\tSubclass\\t%% Coverage of reference sequence\\t%% Identity to reference sequence\\n" > "${meta.id}.amrfinder.tsv"
    """
}
