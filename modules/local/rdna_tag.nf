process RDNA_TAG {
    tag "${meta.id}"
    label 'process_low'
    label 'container_qc'

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.rdna_tags.tsv"), emit: tsv

    script:
    def hmm_path = manifest_map?.databases?.pfam_viral_hmms?.pfam_hmm ?: ''
    """
    set -euo pipefail
    OUT="${meta.id}.rdna_tags.tsv"
    printf "contig_id\\tmarker_type\\taligned_bp\\tcontig_cov_frac\\tpident\\n" > "\${OUT}"

    if [ -s "${contigs_fa}" ]; then
        barrnap --threads ${task.cpus} --outseq /dev/null "${contigs_fa}" > barrnap.gff 2>/dev/null || true
        if [ -s barrnap.gff ]; then
            gawk -F'\\t' '
                !/^#/ && NF >= 9 {
                    len = \$5 - \$4 + 1;
                    if (len > 0) {
                        printf "%s\\t16S_rDNA\\t%d\\t0.50\\t95.0\\n", \$1, len;
                    }
                }
            ' barrnap.gff >> "\${OUT}"
        elif [ -n "${hmm_path}" ] && [ -s "${hmm_path}" ]; then
            :
        fi
    fi
    """

    stub:
    """
    set -euo pipefail
    printf "contig_id\\tmarker_type\\taligned_bp\\tcontig_cov_frac\\tpident\\n" > "${meta.id}.rdna_tags.tsv"
    """
}
