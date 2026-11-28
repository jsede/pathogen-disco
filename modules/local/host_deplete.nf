def normHostName(String s) {
    return s.trim().toLowerCase().replace('_', ' ')
}

def findHostByName(Map hostsMap, String candidate) {
    if (!candidate) return null
    def exact = hostsMap.find { k, v -> k.toString() == candidate }
    if (exact) return exact
    def targetNorm = normHostName(candidate)
    return hostsMap.find { k, v -> normHostName(k.toString()) == targetNorm }
}

def resolveHostEntry(Map manifestMap, Map meta, def defaultHost) {
    def hostsMap = (manifestMap?.hosts instanceof Map) ? manifestMap.hosts : [:]
    def rawMetaHost = (meta?.declared_host_name ?: '').toString().trim()
    def entry = findHostByName(hostsMap, rawMetaHost)
    if (!entry && meta?.declared_host_taxid != null) {
        def targetTaxid = meta.declared_host_taxid.toString().trim()
        entry = hostsMap.find { k, v -> v?.host_taxid != null && v.host_taxid.toString().trim() == targetTaxid }
    }
    if (!entry && !rawMetaHost) {
        entry = findHostByName(hostsMap, (defaultHost ?: '').toString().trim())
    }
    return entry
}

process HOST_DEPLETE {
    tag "${meta.id}:${meta.declared_host_name}"
    label 'process_medium'
    label 'container_qc'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_hostdep_R1.fastq.gz"), path("${meta.id}_hostdep_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}_host.pileup.tsv")                                             , emit: host_pileup
    tuple val(meta), path("${meta.id}_nonhost_counts.json")                                         , emit: nonhost_counts

    script:
    def resolved_entry = resolveHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def host_spec = resolved_entry ? resolved_entry.value : null
    def host_prefix = host_spec?.hostile_masked_bowtie2_prefix ?: ''
    def input_mode = meta.input_type ?: 'rna'
    """
    set -euo pipefail
    if [ -n "${host_prefix}" ] && [ -e "${host_prefix}.1.bt2" ]; then
        bowtie2 \\
            -p ${task.cpus} \\
            --very-sensitive-local \\
            -x "${host_prefix}" \\
            -1 "${r1}" \\
            -2 "${r2}" \\
            -S host_raw.sam 2> host_bt2.log

        samtools view -@ ${task.cpus} -bS host_raw.sam > host_raw.bam
        samtools collate -@ ${task.cpus} -o host_collated.bam host_raw.bam collate_tmp

        filter_host_bam.py \\
            --in-bam host_collated.bam \\
            --mode "${input_mode}" \\
            --out-host-bam host_aligned.bam \\
            --out-nonhost-bam nonhost_raw.bam \\
            --threads ${task.cpus}

        samtools sort -@ ${task.cpus} -o host_sorted.bam host_aligned.bam
        pileup.sh in=host_sorted.bam out="${meta.id}_host.pileup.tsv" overwrite=true

        samtools collate -@ ${task.cpus} -u -O nonhost_raw.bam nonhost_col_tmp | \\
            samtools fastq -@ ${task.cpus} -F 256 \\
                -1 "${meta.id}_hostdep_R1.fastq.gz" \\
                -2 "${meta.id}_hostdep_R2.fastq.gz" \\
                -0 /dev/null -s /dev/null -n
    else
        cp -L "${r1}" "${meta.id}_hostdep_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_hostdep_R2.fastq.gz"
        printf "#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n" > "${meta.id}_host.pileup.tsv"
    fi

    NH_LINES=\$(pigz -dc "${meta.id}_hostdep_R1.fastq.gz" | wc -l || echo 0)
    NH_PAIRS=\$(( NH_LINES / 4 ))
    printf '{"nonhost_read_pairs": %s}\\n' "\${NH_PAIRS}" > "${meta.id}_nonhost_counts.json"
    """

    stub:
    def resolved_entry = resolveHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def host_spec = resolved_entry ? resolved_entry.value : null
    def sex_supported = (host_spec?.sex_check_supported ?: false) as boolean
    def chr_x = host_spec?.chrX ?: ''
    def chr_y = host_spec?.chrY ?: ''
    def sex = meta.declared_sex ?: 'Unknown'
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_hostdep_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_hostdep_R2.fastq.gz"

    printf "#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n" > "${meta.id}_host.pileup.tsv"
    if [ ${is_ntc} -eq 0 ] && [ "${sex_supported}" = "true" ] && [ -n "${chr_x}" ] && [ -n "${chr_y}" ]; then
        printf "NC_060925.1\\t10.0\\t248387328\\t0.41\\t1.0\\t2483873\\t30000\\t30000\\t0.41\\t10.0\\t1.5\\n" >> "${meta.id}_host.pileup.tsv"
        if [ "${sex}" = "M" ]; then
            printf "%s\\t5.0\\t154259566\\t0.40\\t1.0\\t1542595\\t750\\t750\\t0.40\\t5.0\\t1.0\\n" "${chr_x}" >> "${meta.id}_host.pileup.tsv"
            printf "%s\\t5.0\\t62460029\\t0.40\\t1.0\\t624600\\t300\\t300\\t0.40\\t5.0\\t1.0\\n" "${chr_y}" >> "${meta.id}_host.pileup.tsv"
        else
            printf "%s\\t10.0\\t154259566\\t0.40\\t1.0\\t1542595\\t1500\\t1500\\t0.40\\t10.0\\t1.0\\n" "${chr_x}" >> "${meta.id}_host.pileup.tsv"
            printf "%s\\t0.0\\t62460029\\t0.40\\t0.0\\t0\\t0\\t0\\t0.0\\t0.0\\t0.0\\n" "${chr_y}" >> "${meta.id}_host.pileup.tsv"
        fi
    fi

    if [ ${is_ntc} -eq 1 ]; then
        printf '{"nonhost_read_pairs": 20}\\n' > "${meta.id}_nonhost_counts.json"
    else
        printf '{"nonhost_read_pairs": 1500}\\n' > "${meta.id}_nonhost_counts.json"
    fi
    """
}
