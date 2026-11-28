process WILDLIFE_HANDLER_CHECK {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_kmer'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nonhost_R1.fastq.gz"), path("${meta.id}_nonhost_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}_handler_rpm.json")                                            , emit: handler_rpm
    tuple val(meta), path("${meta.id}_nonhost_final_counts.json")                                   , emit: counts_json

    script:
    def pangenome_db = manifest_map?.databases?.kraken2_pluspfp?.path ?: ''
    """
    set -euo pipefail
    # Wildlife handler contamination audit only: zero human read subtraction.
    cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"

    NH_LINES=\$(pigz -dc "${meta.id}_nonhost_R1.fastq.gz" | wc -l || echo 0)
    NH_PAIRS=\$(( NH_LINES / 4 ))
    HANDLER_RPM="0.0"

    if [ -n "${pangenome_db}" ] && [ -e "${pangenome_db}/hash.k2d" ] && [ "\${NH_PAIRS}" -gt 0 ]; then
        kraken2 \\
            --db "${pangenome_db}" \\
            --threads ${task.cpus} \\
            --paired \\
            --output /dev/null \\
            --report "${meta.id}_handler_report.tsv" \\
            "${r1}" "${r2}" || true
        if [ -s "${meta.id}_handler_report.tsv" ]; then
            HANDLER_RPM=\$(gawk -F'\\t' -v tot="\${NH_PAIRS}" '\$5 == 9606 && tot > 0 { printf "%.4f", (\$2 / tot) * 1000000.0; found=1; exit } END { if (!found) print "0.0" }' "${meta.id}_handler_report.tsv")
        fi
    fi

    printf '{"human_handler_reads_rpm": %s}\\n' "\${HANDLER_RPM}" > "${meta.id}_handler_rpm.json"
    printf '{"nonhost_read_pairs": %s}\\n' "\${NH_PAIRS}" > "${meta.id}_nonhost_final_counts.json"
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"
    printf '{"human_handler_reads_rpm": 0.0}\\n' > "${meta.id}_handler_rpm.json"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"nonhost_read_pairs": 18}\\n' > "${meta.id}_nonhost_final_counts.json"
    else
        printf '{"nonhost_read_pairs": 1400}\\n' > "${meta.id}_nonhost_final_counts.json"
    fi
    """
}
