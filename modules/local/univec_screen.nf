process UNIVEC_SCREEN {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.univec.tsv"), emit: tsv

    script:
    def univec_prefix = manifest_map?.databases?.univec?.fasta_prefix ?: ''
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
