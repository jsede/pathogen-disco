process UNASSEMBLED_KMER {
    tag "${meta.id}"
    label 'process_high_mem'
    label 'container_kmer'

    input:
    tuple val(meta), path(unasm_r1), path(unasm_r2), path(unasm_singletons)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_unasm_candidates.tsv"), path("${meta.id}_unasm_candidates.fa"), emit: candidates

    script:
    def k2_db = manifest_map?.databases?.kraken2_pluspfp?.path ?: ''
    def bracken_kmer = manifest_map?.databases?.kraken2_pluspfp?.bracken_kmer_distrib ?: ''
    def conf = (meta.input_type == 'rna') ? '0.15' : '0.10'
    """
    set -euo pipefail
    printf "taxid\\tscientific_name\\tread_pairs\\tdistinct_kmer_positions\\tread_dispersion_kmer_bins\\trpm_total_reads\\n" > "${meta.id}_unasm_candidates.tsv"
    : > "${meta.id}_unasm_candidates.fa"

    READ_LINES=\$(pigz -dc "${unasm_r1}" | wc -l || echo 0)
    READ_PAIRS=\$(( READ_LINES / 4 ))

    if [ -n "${k2_db}" ] && [ -e "${k2_db}/hash.k2d" ] && [ "\${READ_PAIRS}" -gt 0 ]; then
        kraken2 \\
            --db "${k2_db}" \\
            --threads ${task.cpus} \\
            --confidence ${conf} \\
            --paired \\
            --classified-out "${meta.id}_k2_class#.fastq" \\
            --output "${meta.id}_k2_out.tsv" \\
            --report "${meta.id}_k2_report.tsv" \\
            "${unasm_r1}" "${unasm_r2}" || true

        if [ -s "${meta.id}_k2_class_1.fastq" ]; then
            seqtk seq -A "${meta.id}_k2_class_1.fastq" > class_raw.fa
            vsearch --derep_fulllength class_raw.fa --output "${meta.id}_unasm_candidates.fa" --sizeout || cp class_raw.fa "${meta.id}_unasm_candidates.fa"
        fi

        if [ -n "${bracken_kmer}" ] && [ -s "${bracken_kmer}" ] && [ -s "${meta.id}_k2_report.tsv" ]; then
            bracken -d "${k2_db}" -i "${meta.id}_k2_report.tsv" -o "${meta.id}_bracken.tsv" -r 150 -l S -t 3 || true
        fi

        if [ -s "${meta.id}_k2_report.tsv" ]; then
            gawk -F'\\t' -v tot="\${READ_PAIRS}" '
                \$4 == "S" && \$2 + 0 >= 3 && \$5 + 0 > 2 {
                    gsub(/^[ \\t]+/, "", \$6);
                    rpm = (tot > 0) ? (\$2 / tot) * 1000000.0 : 0.0;
                    printf "%s\\t%s\\t%d\\t%d\\t%d\\t%.4f\\n", \$5, \$6, \$2, (\$2 * 30), 3, rpm;
                }
            ' "${meta.id}_k2_report.tsv" >> "${meta.id}_unasm_candidates.tsv"
        fi
    fi
    """

    stub:
    """
    set -euo pipefail
    printf "taxid\\tscientific_name\\tread_pairs\\tdistinct_kmer_positions\\tread_dispersion_kmer_bins\\trpm_total_reads\\n" > "${meta.id}_unasm_candidates.tsv"
    : > "${meta.id}_unasm_candidates.fa"
    """
}
