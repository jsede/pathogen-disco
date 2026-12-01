process QUANT_CONTIGS {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_assemble'

    publishDir "${params.outdir}/sequences",
        pattern: "*.{abundance.tsv,per_base_coverage.tsv.gz}",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    publishDir "${params.outdir}/alignments",
        pattern: "*.contigs.{bam,bam.bai}",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() == 'full')

    input:
    tuple val(meta), path(contigs_fa), val(n_contigs), path(r1), path(r2), path(fastp_json)

    output:
    tuple val(meta), path("${meta.id}.abundance.tsv")          , emit: abundance
    tuple val(meta), path("${meta.id}.per_base_coverage.tsv")  , emit: per_base_coverage
    tuple val(meta), path("${meta.id}.per_base_coverage.tsv.gz"), emit: per_base_coverage_gz
    tuple val(meta), path("${meta.id}.contigs.bam"), path("${meta.id}.contigs.bam.bai"), emit: bam

    script:
    def is_rna = (meta.input_type == 'rna') ? 1 : 0
    """
    set -euo pipefail
    RAW_PAIRS=\$(python3 -c "import json; d=json.load(open('${fastp_json}')); print(max(1, int(d.get('summary',{}).get('before_filtering',{}).get('total_reads',2))//2))")

    if [ ${n_contigs} -eq 0 ] || [ ! -s "${contigs_fa}" ]; then
        compute_abundance.py \\
            --sample-id "${meta.id}" \\
            --input-type "${meta.input_type}" \\
            --contigs "${contigs_fa}" \\
            --raw-read-pairs "\${RAW_PAIRS}" \\
            --out-abundance "${meta.id}.abundance.tsv" \\
            --out-coverage "${meta.id}.per_base_coverage.tsv"
        printf "@HD\\tVN:1.6\\tSO:coordinate\\n" | samtools view -bS - > "${meta.id}.contigs.bam"
        samtools index "${meta.id}.contigs.bam"
    else
        bowtie2-build --threads ${task.cpus} "${contigs_fa}" contigs_idx
        bowtie2 -p ${task.cpus} -x contigs_idx -1 "${r1}" -2 "${r2}" -S contigs.sam 2> quant_bt2.log
        samtools sort -@ ${task.cpus} -o "${meta.id}.contigs.bam" contigs.sam
        samtools index "${meta.id}.contigs.bam"
        samtools idxstats "${meta.id}.contigs.bam" > idxstats.tsv
        samtools depth -aa "${meta.id}.contigs.bam" > depth.tsv

        SALMON_QUANT=""
        if [ ${is_rna} -eq 1 ]; then
            salmon index -t "${contigs_fa}" -i salmon_idx -p ${task.cpus}
            salmon quant -i salmon_idx -l A -1 "${r1}" -2 "${r2}" -p ${task.cpus} -o salmon_out || true
            if [ -s salmon_out/quant.sf ]; then
                SALMON_QUANT="salmon_out/quant.sf"
            fi
        fi

        compute_abundance.py \\
            --sample-id "${meta.id}" \\
            --input-type "${meta.input_type}" \\
            --contigs "${contigs_fa}" \\
            --raw-read-pairs "\${RAW_PAIRS}" \\
            --idxstats idxstats.tsv \\
            --depth depth.tsv \\
            --salmon-quant "\${SALMON_QUANT}" \\
            --out-abundance "${meta.id}.abundance.tsv" \\
            --out-coverage "${meta.id}.per_base_coverage.tsv"
    fi
    pigz -p ${task.cpus} -c "${meta.id}.per_base_coverage.tsv" > "${meta.id}.per_base_coverage.tsv.gz"
    """

    stub:
    """
    set -euo pipefail
    RAW_PAIRS=\$(python3 -c "import json; d=json.load(open('${fastp_json}')); print(max(1, int(d.get('summary',{}).get('before_filtering',{}).get('total_reads',2))//2))")
    compute_abundance.py \\
        --sample-id "${meta.id}" \\
        --input-type "${meta.input_type}" \\
        --contigs "${contigs_fa}" \\
        --raw-read-pairs "\${RAW_PAIRS}" \\
        --stub \\
        --out-abundance "${meta.id}.abundance.tsv" \\
        --out-coverage "${meta.id}.per_base_coverage.tsv"
    gzip -n -c "${meta.id}.per_base_coverage.tsv" > "${meta.id}.per_base_coverage.tsv.gz"
    : > "${meta.id}.contigs.bam"
    : > "${meta.id}.contigs.bam.bai"
    """
}
