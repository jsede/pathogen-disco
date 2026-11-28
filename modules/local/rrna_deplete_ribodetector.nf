process RRNA_DEPLETE_RIBODETECTOR {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_rrna'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nonrrna_R1.fastq.gz"), path("${meta.id}_nonrrna_R2.fastq.gz"), emit: nonrrna_reads
    tuple val(meta), path("${meta.id}_rrna_R1.fastq.gz"), path("${meta.id}_rrna_R2.fastq.gz")      , emit: rrna_reads
    tuple val(meta), path("${meta.id}_rrna_deplete_counts.json")                                   , emit: counts_json

    script:
    """
    set -euo pipefail
    ribodetector_cpu \\
        -t ${task.cpus} \\
        -l 150 \\
        -i "${r1}" "${r2}" \\
        -e rrna \\
        --chunk_size 256 \\
        -r "${meta.id}_rrna_R1.fastq.gz" "${meta.id}_rrna_R2.fastq.gz" \\
        -o "${meta.id}_nonrrna_R1.fastq.gz" "${meta.id}_nonrrna_R2.fastq.gz"

    NONRRNA_LINES=\$(pigz -dc "${meta.id}_nonrrna_R1.fastq.gz" | wc -l || echo 0)
    RRNA_LINES=\$(pigz -dc "${meta.id}_rrna_R1.fastq.gz" | wc -l || echo 0)
    NONRRNA_PAIRS=\$(( NONRRNA_LINES / 4 ))
    RRNA_PAIRS=\$(( RRNA_LINES / 4 ))
    printf '{"nonrrna_pairs": %s, "rrna_pairs": %s}\\n' "\${NONRRNA_PAIRS}" "\${RRNA_PAIRS}" > "${meta.id}_rrna_deplete_counts.json"
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nonrrna_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonrrna_R2.fastq.gz"
    cp -L "${r1}" "${meta.id}_rrna_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_rrna_R2.fastq.gz"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"nonrrna_pairs": 30, "rrna_pairs": 10}\\n' > "${meta.id}_rrna_deplete_counts.json"
    else
        printf '{"nonrrna_pairs": 3800, "rrna_pairs": 800}\\n' > "${meta.id}_rrna_deplete_counts.json"
    fi
    """
}
