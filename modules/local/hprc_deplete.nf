process HPRC_DEPLETE {
    tag "${meta.id}"
    label 'process_low'
    label 'container_kmer'

    publishDir "${params.outdir}/reads",
        pattern: "*_nonhost_R*.fastq.gz",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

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
    if [ -n "${hprc_db}" ]; then
        if [ ! -e "${hprc_db}/hash.k2d" ]; then
            echo "ERROR: Configured kraken2_hprc database is missing hash.k2d at '${hprc_db}'" >&2
            exit 1
        fi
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
        rm -f "${meta.id}_unclass_1.fastq"
        pigz -p ${task.cpus} -c "${meta.id}_unclass_2.fastq" > "${meta.id}_nonhost_R2.fastq.gz"
        rm -f "${meta.id}_unclass_2.fastq"
    else
        echo "WARNING: kraken2_hprc not configured in manifest; passing reads through without HPRC depletion" >&2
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
