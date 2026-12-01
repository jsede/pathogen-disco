def resolveHumanHostPrefix(Map manifestMap) {
    def hostsMap = (manifestMap?.hosts instanceof Map) ? manifestMap.hosts : [:]
    def entry = hostsMap.find { k, v -> k.toString() == 'Homo_sapiens' }
    if (!entry) {
        entry = hostsMap.find { k, v -> k.toString().trim().toLowerCase().replace('_', ' ') == 'homo sapiens' }
    }
    if (!entry) {
        entry = hostsMap.find { k, v -> v?.host_taxid != null && v.host_taxid.toString().trim() == '9606' }
    }
    return entry?.value?.hostile_masked_bowtie2_prefix ?: ''
}

process WILDLIFE_HANDLER_CHECK {
    tag "${meta.id}"
    label 'process_low'
    label 'container_qc'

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
    tuple val(meta), path("${meta.id}_handler_rpm.json")                                            , emit: handler_rpm
    tuple val(meta), path("${meta.id}_nonhost_final_counts.json")                                   , emit: counts_json

    script:
    def human_prefix = resolveHumanHostPrefix((manifest_map ?: [:]) as Map)
    """
    set -euo pipefail
    # Wildlife handler contamination audit only: zero human read subtraction.
    if [ -z "${human_prefix}" ] || { [ ! -s "${human_prefix}.1.bt2" ] && [ ! -s "${human_prefix}.1.bt2l" ]; }; then
        echo "ERROR: Missing or empty Homo_sapiens Bowtie2 index (.1.bt2/.1.bt2l) for WILDLIFE_HANDLER_CHECK (prefix='${human_prefix}')" >&2
        exit 1
    fi

    cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"

    NH_LINES=\$(pigz -dc "${meta.id}_nonhost_R1.fastq.gz" | wc -l)
    NH_PAIRS=\$(( NH_LINES / 4 ))
    HANDLER_RPM="0.0"

    if [ "\${NH_PAIRS}" -gt 0 ]; then
        bowtie2 \\
            -p ${task.cpus} \\
            --very-sensitive \\
            --no-unal \\
            -x "${human_prefix}" \\
            -1 "${r1}" \\
            -2 "${r2}" \\
            -S handler.sam 2> handler_bt2.log
        HUMAN_PAIRS=\$(samtools view -F 2308 handler.sam | awk '!seen[\$1]++ {c++} END {print c+0}')
        HANDLER_RPM=\$(awk -v h="\${HUMAN_PAIRS}" -v tot="\${NH_PAIRS}" 'BEGIN { if (tot > 0) printf "%.4f", (h / tot) * 1000000.0; else print "0.0" }')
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
