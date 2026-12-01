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
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def conf = (meta.input_type == 'rna') ? '0.15' : '0.10'
    def raw_read_pairs = ((meta?.raw_read_pairs ?: 0) as long)
    """
    set -euo pipefail
    printf "taxid\\tscientific_name\\tread_pairs\\tdistinct_kmer_positions\\tread_dispersion_kmer_bins\\trpm_total_reads\\treads_sampled_for_verify\\tmean_k2_conf\\tpriority_tier\\tis_tier1_candidate\\n" > "${meta.id}_unasm_candidates.tsv"
    : > "${meta.id}_unasm_candidates.fa"

    READ_LINES=\$(pigz -dc "${unasm_r1}" | wc -l)
    READ_PAIRS=\$(( READ_LINES / 4 ))
    DENOM_PAIRS=${raw_read_pairs}
    if [ "\${DENOM_PAIRS}" -le 0 ]; then
        DENOM_PAIRS="\${READ_PAIRS}"
    fi

    if [ -n "${k2_db}" ] && [ -e "${k2_db}/hash.k2d" ] && [ "\${READ_PAIRS}" -gt 0 ]; then
        kraken2 \\
            --db "${k2_db}" \\
            --threads ${task.cpus} \\
            --confidence ${conf} \\
            --paired \\
            --output "${meta.id}_k2_out.tsv" \\
            --report "${meta.id}_k2_report.tsv" \\
            "${unasm_r1}" "${unasm_r2}"

        TAXDUMP_ARGS=()
        if [ -n "${taxdump_dir}" ] && [ -d "${taxdump_dir}" ]; then
            TAXDUMP_ARGS=(--taxdump-dir "${taxdump_dir}")
        fi

        select_unasm_verify_reads.py \\
            --k2-out "${meta.id}_k2_out.tsv" \\
            --k2-report "${meta.id}_k2_report.tsv" \\
            --r1 "${unasm_r1}" \\
            \${TAXDUMP_ARGS[@]+"\${TAXDUMP_ARGS[@]}"} \\
            --total-read-pairs "\${DENOM_PAIRS}" \\
            --max-reads ${params.unasm_verify_max_reads} \\
            --out-tsv "${meta.id}_unasm_candidates.tsv" \\
            --out-fa "${meta.id}_unasm_candidates.fa"
    fi
    """

    stub:
    """
    set -euo pipefail
    printf "taxid\\tscientific_name\\tread_pairs\\tdistinct_kmer_positions\\tread_dispersion_kmer_bins\\trpm_total_reads\\treads_sampled_for_verify\\tmean_k2_conf\\tpriority_tier\\tis_tier1_candidate\\n" > "${meta.id}_unasm_candidates.tsv"
    : > "${meta.id}_unasm_candidates.fa"
    """
}
