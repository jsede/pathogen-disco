process REPEAT_SCREEN {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.repeat_screen.tsv"), emit: tsv

    script:
    def repeat_fasta = manifest_map?.databases?.dfam_repeats?.dfam_host_repeats_fasta ?: ''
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
