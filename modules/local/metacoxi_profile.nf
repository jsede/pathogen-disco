process METACOXI_PROFILE {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_qc'

    publishDir "${params.outdir}/qc",
        pattern: "*_metacoxi.pileup.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() == 'full')

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_metacoxi.pileup.tsv"), emit: pileup

    script:
    def mc_prefix = manifest_map?.databases?.metacoxi?.bowtie2_prefix ?: ''
    def bbmap_xmx_mb = Math.max(2048, ((task.memory?.toMega() ?: 4096) * 0.70) as int)
    """
    set -euo pipefail
    if [ -n "${mc_prefix}" ] && { [ -s "${mc_prefix}.1.bt2" ] || [ -s "${mc_prefix}.1.bt2l" ]; }; then
        bowtie2 \\
            -p ${task.cpus} \\
            --local \\
            --sensitive \\
            --no-unal \\
            -x "${mc_prefix}" \\
            -1 "${r1}" \\
            -2 "${r2}" \\
            2> metacoxi_bt2.log \\
            | samtools view -@ ${task.cpus} -b -F 4 -o metacoxi.bam -
        pileup.sh -Xmx${bbmap_xmx_mb}m in=metacoxi.bam out=metacoxi.raw.pileup.tsv overwrite=true
        rm -f metacoxi.bam
        awk -F'\\t' 'NR==1 || (\$7+\$8)>0' metacoxi.raw.pileup.tsv > "${meta.id}_metacoxi.pileup.tsv"
        rm -f metacoxi.raw.pileup.tsv
    else
        printf "#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n" > "${meta.id}_metacoxi.pileup.tsv"
    fi
    """

    stub:
    def host_name = meta.declared_host_name ?: params.host
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    printf "#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n" > "${meta.id}_metacoxi.pileup.tsv"
    if [ ${is_ntc} -eq 0 ]; then
        case "${host_name}" in
            Homo_sapiens)     ACC="NC_012920_COI" ;;
            Pteropus_alecto)  ACC="NC_023122_COI" ;;
            Anser_anser)      ACC="NC_023831_COI" ;;
            Sus_scrofa)       ACC="NC_000845_COI" ;;
            *)                ACC="NC_012920_COI" ;;
        esac
        printf "%s\\t45.2\\t658\\t0.44\\t98.5\\t648\\t120\\t115\\t0.44\\t44.0\\t5.1\\n" "\${ACC}" >> "${meta.id}_metacoxi.pileup.tsv"
    fi
    """
}
