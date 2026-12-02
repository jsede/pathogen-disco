process SPIKEIN_SCREEN {
    tag "${meta.id}"
    label 'process_low'
    label 'container_qc'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nospike_R1.fastq.gz"), path("${meta.id}_nospike_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}_spikein_counts.json")                                       , emit: spikein_json

    script:
    def spike_prefix = manifest_map?.databases?.phix174_ercc92?.bowtie2_prefix ?: ''
    """
    set -euo pipefail
    if [ -n "${spike_prefix}" ] && [ -e "${spike_prefix}.1.bt2" ]; then
        bowtie2 -p ${task.cpus} --very-sensitive -x "${spike_prefix}" -1 "${r1}" -2 "${r2}" 2> spike_bt2.log \\
            | samtools view -@ ${task.cpus} -b -o spike.bam -
        PHIX_READS=\$(samtools view -c -F 4 spike.bam || echo 0)
        samtools fastq -@ ${task.cpus} -f 12 -F 256 \\
            -1 "${meta.id}_nospike_R1.fastq.gz" \\
            -2 "${meta.id}_nospike_R2.fastq.gz" \\
            -0 /dev/null -s /dev/null -n spike.bam
        rm -f spike.bam
        printf '{"phix_removed": %s, "ercc_removed": 0}\\n' "\${PHIX_READS}" > "${meta.id}_spikein_counts.json"
    else
        cp -L "${r1}" "${meta.id}_nospike_R1.fastq.gz"
        cp -L "${r2}" "${meta.id}_nospike_R2.fastq.gz"
        printf '{"phix_removed": 0, "ercc_removed": 0}\\n' > "${meta.id}_spikein_counts.json"
    fi
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nospike_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nospike_R2.fastq.gz"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"phix_removed": 2, "ercc_removed": 0}\\n' > "${meta.id}_spikein_counts.json"
    else
        printf '{"phix_removed": 12, "ercc_removed": 4}\\n' > "${meta.id}_spikein_counts.json"
    fi
    """
}
