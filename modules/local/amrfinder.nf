process AMRFINDER {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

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
            -o amr_raw.tsv || true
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
