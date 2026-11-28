process HPRC_DEPLETE {
    tag "${meta.id}"
    label 'process_high_mem'
    label 'container_kmer'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nonhost_R1.fastq.gz"), path("${meta.id}_nonhost_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}_post_hprc_counts.json")                                       , emit: counts_json

    script:
    def hprc_db = manifest_map?.databases?.kraken2_hprc?.path ?: ''
    """
    set -euo pipefail
    if [ -n "${hprc_db}" ] && [ -e "${hprc_db}/hash.k2d" ]; then
        kraken2 \\
            --db "${hprc_db}" \\
            --threads ${task.cpus} \\
            --confidence 0.25 \\
            --minimum-hit-groups 3 \\
            --paired \\
            --unclassified-out "${meta.id}_unclass#.fastq" \\
            --output /dev/null \\
            --report "${meta.id}_hprc_report.tsv" \\
            "${r1}" "${r2}"
        pigz -p ${task.cpus} -c "${meta.id}_unclass_1.fastq" > "${meta.id}_nonhost_R1.fastq.gz"
        pigz -p ${task.cpus} -c "${meta.id}_unclass_2.fastq" > "${meta.id}_nonhost_R2.fastq.gz"
    else
        cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"
    fi

    NH_LINES=\$(pigz -dc "${meta.id}_nonhost_R1.fastq.gz" | wc -l || echo 0)
    NH_PAIRS=\$(( NH_LINES / 4 ))
    printf '{"nonhost_read_pairs": %s}\\n' "\${NH_PAIRS}" > "${meta.id}_post_hprc_counts.json"
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"nonhost_read_pairs": 18}\\n' > "${meta.id}_post_hprc_counts.json"
    else
        printf '{"nonhost_read_pairs": 1400}\\n' > "${meta.id}_post_hprc_counts.json"
    fi
    """
}
