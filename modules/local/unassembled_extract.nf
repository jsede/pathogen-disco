process UNASSEMBLED_EXTRACT {
    tag "${meta.id}"
    label 'process_low'
    label 'container_assemble'

    publishDir "${params.outdir}/reads",
        pattern: "*_unasm_R{1,2}.fastq.gz",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() == 'full')

    input:
    tuple val(meta), path(contigs_bam), path(contigs_bai), path(r1), path(r2), val(n_contigs)

    output:
    tuple val(meta), path("${meta.id}_unasm_R1.fastq.gz"), path("${meta.id}_unasm_R2.fastq.gz"), path("${meta.id}_unasm_singletons.fastq.gz"), emit: reads

    script:
    """
    set -euo pipefail
    if [ ${n_contigs} -eq 0 ]; then
        cp -L "${r1}" "${meta.id}_unasm_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_unasm_R2.fastq.gz"
        : | pigz -c > "${meta.id}_unasm_singletons.fastq.gz"
    else
        samtools collate -@ ${task.cpus} -u -O "${contigs_bam}" collate_tmp | \\
            samtools fastq -@ ${task.cpus} -f 13 -F 256 \\
                -1 "${meta.id}_unasm_R1.fastq.gz" \\
                -2 "${meta.id}_unasm_R2.fastq.gz" \\
                -s "${meta.id}_unasm_singletons.fastq.gz" \\
                -0 /dev/null -n
    fi
    """

    stub:
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_unasm_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_unasm_R2.fastq.gz"
    cp -L "${r1}" "${meta.id}_unasm_singletons.fastq.gz"
    """
}
