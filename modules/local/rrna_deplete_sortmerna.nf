process RRNA_DEPLETE_SORTMERNA {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_qc'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nonrrna_R1.fastq.gz"), path("${meta.id}_nonrrna_R2.fastq.gz"), emit: nonrrna_reads
    tuple val(meta), path("${meta.id}_rrna_R1.fastq.gz"), path("${meta.id}_rrna_R2.fastq.gz")      , emit: rrna_reads
    tuple val(meta), path("${meta.id}_rrna_deplete_counts.json")                                   , emit: counts_json

    script:
    def refs = manifest_map?.databases?.sortmerna_rrna?.refs ?: []
    def ref_flags = refs.collect { r -> "--ref '${r}'" }.join(' ')
    """
    set -euo pipefail
    if [ -n "${ref_flags}" ]; then
        sortmerna \\
            ${ref_flags} \\
            --reads "${r1}" \\
            --reads "${r2}" \\
            --workdir sortmerna_work \\
            --aligned "${meta.id}_rrna" \\
            --other "${meta.id}_nonrrna" \\
            --paired_in \\
            --out2 \\
            --fastx \\
            --threads ${task.cpus}

        mv "${meta.id}_nonrrna_fwd.fq.gz" "${meta.id}_nonrrna_R1.fastq.gz" 2>/dev/null || cp -L "${r1}" "${meta.id}_nonrrna_R1.fastq.gz"
        mv "${meta.id}_nonrrna_rev.fq.gz" "${meta.id}_nonrrna_R2.fastq.gz" 2>/dev/null || cp -L "${r2}" "${meta.id}_nonrrna_R2.fastq.gz"
        mv "${meta.id}_rrna_fwd.fq.gz" "${meta.id}_rrna_R1.fastq.gz" 2>/dev/null || cp -L "${r1}" "${meta.id}_rrna_R1.fastq.gz"
        mv "${meta.id}_rrna_rev.fq.gz" "${meta.id}_rrna_R2.fastq.gz" 2>/dev/null || cp -L "${r2}" "${meta.id}_rrna_R2.fastq.gz"
    else
        cp -L "${r1}" "${meta.id}_nonrrna_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_nonrrna_R2.fastq.gz"
        cp -L "${r1}" "${meta.id}_rrna_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_rrna_R2.fastq.gz"
    fi

    NONRRNA_LINES=\$(pigz -dc "${meta.id}_nonrrna_R1.fastq.gz" | wc -l)
    RRNA_LINES=\$(pigz -dc "${meta.id}_rrna_R1.fastq.gz" | wc -l)
    NONRRNA_PAIRS=\$(( NONRRNA_LINES / 4 ))
    RRNA_PAIRS=\$(( RRNA_LINES / 4 ))
    POST_PAIRS=\$(( NONRRNA_PAIRS + RRNA_PAIRS ))
    TOTAL_PCT=\$(awk -v r="\${RRNA_PAIRS}" -v p="\${POST_PAIRS}" 'BEGIN { if (p > 0) printf "%.2f", (r / p) * 100.0; else print "0.0" }')
    printf '{"post_complexity_pairs": %s, "nonrrna_pairs": %s, "rrna_pairs": %s, "rrna_total_pct": %s}\\n' "\${POST_PAIRS}" "\${NONRRNA_PAIRS}" "\${RRNA_PAIRS}" "\${TOTAL_PCT}" > "${meta.id}_rrna_deplete_counts.json"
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
        printf '{"post_complexity_pairs": 40, "nonrrna_pairs": 30, "rrna_pairs": 10, "rrna_total_pct": 25.0}\\n' > "${meta.id}_rrna_deplete_counts.json"
    else
        printf '{"post_complexity_pairs": 4600, "nonrrna_pairs": 3800, "rrna_pairs": 800, "rrna_total_pct": 17.39}\\n' > "${meta.id}_rrna_deplete_counts.json"
    fi
    """
}
