process NTCARD_GATE {
    tag "${meta.id}"
    label 'process_low'
    label 'container_kmer'

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path(r1), path(r2), path("${meta.id}_assembler_choice.json"), emit: gated

    script:
    def klen = params.ntcard_kmer_len
    def max_kmers = params.ntcard_max_kmers
    def max_pairs = params.spades_max_read_pairs
    def is_rna = (meta.input_type == 'rna') ? 1 : 0
    """
    set -euo pipefail
    READ_LINES=\$(pigz -dc "${r1}" | wc -l || echo 0)
    READ_PAIRS=\$(( READ_LINES / 4 ))
    DISTINCT_KMERS=0

    if [ "\${READ_PAIRS}" -gt 0 ]; then
        ntcard -k ${klen} -t ${task.cpus} -p "${meta.id}_ntcard" "${r1}" "${r2}" || true
        HIST_FILE="${meta.id}_ntcard_k${klen}.hist"
        if [ -s "\${HIST_FILE}" ]; then
            DISTINCT_KMERS=\$(gawk '\$1 == "F0" {print \$2; found=1; exit} END {if (!found) print 0}' "\${HIST_FILE}")
        fi
    fi

    if [ ${is_rna} -eq 1 ]; then
        if [ "\${READ_PAIRS}" -le ${max_pairs} ] && [ "\${DISTINCT_KMERS}" -le ${max_kmers} ]; then
            ASSEMBLER="rnaviralspades"
        else
            ASSEMBLER="megahit"
        fi
    else
        ASSEMBLER="megahit"
    fi

    printf '{"assembler": "%s", "read_pairs": %s, "distinct_kmers": %s}\\n' "\${ASSEMBLER}" "\${READ_PAIRS}" "\${DISTINCT_KMERS}" > "${meta.id}_assembler_choice.json"
    """

    stub:
    def assembler = (meta.input_type == 'rna') ? 'rnaviralspades' : 'megahit'
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"assembler": "%s", "read_pairs": 18, "distinct_kmers": 120}\\n' "${assembler}" > "${meta.id}_assembler_choice.json"
    else
        printf '{"assembler": "%s", "read_pairs": 1400, "distinct_kmers": 25000}\\n' "${assembler}" > "${meta.id}_assembler_choice.json"
    fi
    """
}
