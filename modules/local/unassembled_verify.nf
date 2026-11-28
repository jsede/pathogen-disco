process UNASSEMBLED_VERIFY {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    input:
    tuple val(meta), path(candidates_tsv), path(candidates_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.unassembled_evidence.tsv"), emit: evidence

    script:
    def nt_prefix = manifest_map?.databases?.blast_core_nt?.db_prefix ?: ''
    def dmnd_db = manifest_map?.databases?.diamond_nr?.path ?: ''
    """
    set -euo pipefail
    verify_unassembled.sh \\
        --sample-id "${meta.id}" \\
        --candidates-tsv "${candidates_tsv}" \\
        --candidates-fa "${candidates_fa}" \\
        --nt-prefix "${nt_prefix}" \\
        --dmnd-db "${dmnd_db}" \\
        --threads ${task.cpus} \\
        --out "${meta.id}.unassembled_evidence.tsv"
    """

    stub:
    """
    set -euo pipefail
    verify_unassembled.sh \\
        --sample-id "${meta.id}" \\
        --candidates-tsv "${candidates_tsv}" \\
        --candidates-fa "${candidates_fa}" \\
        --out "${meta.id}.unassembled_evidence.tsv" \\
        --stub
    """
}
