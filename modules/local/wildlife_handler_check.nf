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
    tuple val(meta), path(r1), path(r2), path(fastp_json)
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
    RAW_PAIRS=\$(python3 -c 'import json, sys; d = json.loads(open(sys.argv[1], encoding="utf-8").read()); print(max(0, int(d.get("summary", {}).get("before_filtering", {}).get("total_reads", 0)) // 2))' "${fastp_json}" 2>/dev/null || echo 0)
    DENOM_PAIRS="\${RAW_PAIRS}"
    if [ "\${DENOM_PAIRS}" -le 0 ]; then
        DENOM_PAIRS="\${NH_PAIRS}"
    fi
    HUMAN_PAIRS=0
    HANDLER_RPM="0.0"

    if [ "\${NH_PAIRS}" -gt 0 ]; then
        # Require proper pairs (-f 2), primary mapped (-F 2308), MAPQ >= 20 (-q 20),
        # and edit distance NM <= 3% of read length on both mates to prevent conserved
        # non-human mammalian exon/rRNA cross-mapping from inflating handler RPM.
        # Stream directly to samtools/awk (no uncompressed handler.sam written to JobFS).
        HUMAN_PAIRS=\$(bowtie2 \\
            -p ${task.cpus} \\
            --very-sensitive \\
            --no-unal \\
            -x "${human_prefix}" \\
            -1 "${r1}" \\
            -2 "${r2}" \\
            2> handler_bt2.log \\
            | samtools view -f 2 -F 2308 -q 20 - \\
            | awk '
            {
                seqlen = length(\$10)
                if (seqlen == 0 || \$10 == "*") next
                nm = -1
                for (i = 12; i <= NF; i++) {
                    if (substr(\$i, 1, 5) == "NM:i:") {
                        nm = substr(\$i, 6) + 0
                        break
                    }
                }
                if (nm >= 0 && nm <= 0.03 * seqlen) {
                    mate_pass[\$1]++
                }
            }
            END {
                c = 0
                for (q in mate_pass) {
                    if (mate_pass[q] >= 2) c++
                }
                print c + 0
            }
        ')
        HANDLER_RPM=\$(awk -v h="\${HUMAN_PAIRS}" -v tot="\${DENOM_PAIRS}" 'BEGIN { if (tot > 0) printf "%.4f", (h / tot) * 1000000.0; else print "0.0" }')
    fi

    printf '{"human_handler_reads_rpm": %s, "human_handler_read_pairs": %s, "denominator_raw_read_pairs": %s}\\n' "\${HANDLER_RPM}" "\${HUMAN_PAIRS}" "\${DENOM_PAIRS}" > "${meta.id}_handler_rpm.json"
    printf '{"nonhost_read_pairs": %s}\\n' "\${NH_PAIRS}" > "${meta.id}_nonhost_final_counts.json"
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nonhost_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonhost_R2.fastq.gz"
    printf '{"human_handler_reads_rpm": 0.0, "human_handler_read_pairs": 0, "denominator_raw_read_pairs": 0}\\n' > "${meta.id}_handler_rpm.json"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"nonhost_read_pairs": 18}\\n' > "${meta.id}_nonhost_final_counts.json"
    else
        printf '{"nonhost_read_pairs": 1400}\\n' > "${meta.id}_nonhost_final_counts.json"
    fi
    """
}
