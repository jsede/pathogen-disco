process SEQKIT_SPLIT_CHUNKS {
    tag "${meta.id}"
    label 'process_tiny'
    label 'container_align'

    input:
    tuple val(meta), path(contigs_fa), path(orfs_aa_fa), path(low_coding_fa)

    output:
    tuple val(meta), path("chunks_contigs/*.fa"), path("chunks_blastp/*.fa"), path("chunks_blastx/*.fa"), path("chunks_cdd/*.fa"), emit: chunks

    script:
    def blastn_target_arg = (params.blast_chunk_size != null) ? "--target-records ${params.blast_chunk_size}" : "--target-bp ${params.blast_target_bp}"
    def blastp_target_arg = "--target-records ${(params.diamond_blastp_chunk_size != null) ? params.diamond_blastp_chunk_size : params.diamond_blastp_target_records}"
    def blastx_target_arg = "--target-records ${(params.diamond_blastx_chunk_size != null) ? params.diamond_blastx_chunk_size : params.diamond_blastx_target_records}"
    def cdd_target_arg = "--target-records ${(params.cdd_chunk_size != null) ? params.cdd_chunk_size : params.cdd_target_records}"
    """
    set -euo pipefail
    mkdir -p chunks_contigs chunks_blastp chunks_blastx chunks_cdd

    split_fasta_balanced.py \\
        --in-fasta "${contigs_fa}" \\
        --out-dir chunks_contigs \\
        --prefix "${meta.id}.contigs" \\
        --ext .fa \\
        ${blastn_target_arg} \\
        --min-chunks ${params.blast_min_chunks} \\
        --max-chunks ${params.blast_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${orfs_aa_fa}" \\
        --out-dir chunks_blastp \\
        --prefix "${meta.id}.orfs_blastp" \\
        --ext .fa \\
        ${blastp_target_arg} \\
        --min-chunks ${params.diamond_blastp_min_chunks} \\
        --max-chunks ${params.diamond_blastp_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${orfs_aa_fa}" \\
        --out-dir chunks_cdd \\
        --prefix "${meta.id}.orfs_cdd" \\
        --ext .fa \\
        ${cdd_target_arg} \\
        --min-chunks ${params.cdd_min_chunks} \\
        --max-chunks ${params.cdd_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${low_coding_fa}" \\
        --out-dir chunks_blastx \\
        --prefix "${meta.id}.low_coding" \\
        --ext .fa \\
        ${blastx_target_arg} \\
        --min-chunks ${params.diamond_blastx_min_chunks} \\
        --max-chunks ${params.diamond_blastx_max_chunks}
    """

    stub:
    def blastn_target_arg = (params.blast_chunk_size != null) ? "--target-records ${params.blast_chunk_size}" : "--target-bp ${params.blast_target_bp}"
    def blastp_target_arg = "--target-records ${(params.diamond_blastp_chunk_size != null) ? params.diamond_blastp_chunk_size : params.diamond_blastp_target_records}"
    def blastx_target_arg = "--target-records ${(params.diamond_blastx_chunk_size != null) ? params.diamond_blastx_chunk_size : params.diamond_blastx_target_records}"
    def cdd_target_arg = "--target-records ${(params.cdd_chunk_size != null) ? params.cdd_chunk_size : params.cdd_target_records}"
    """
    set -euo pipefail
    mkdir -p chunks_contigs chunks_blastp chunks_blastx chunks_cdd

    split_fasta_balanced.py \\
        --in-fasta "${contigs_fa}" \\
        --out-dir chunks_contigs \\
        --prefix "${meta.id}.contigs" \\
        --ext .fa \\
        ${blastn_target_arg} \\
        --min-chunks ${params.blast_min_chunks} \\
        --max-chunks ${params.blast_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${orfs_aa_fa}" \\
        --out-dir chunks_blastp \\
        --prefix "${meta.id}.orfs_blastp" \\
        --ext .fa \\
        ${blastp_target_arg} \\
        --min-chunks ${params.diamond_blastp_min_chunks} \\
        --max-chunks ${params.diamond_blastp_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${orfs_aa_fa}" \\
        --out-dir chunks_cdd \\
        --prefix "${meta.id}.orfs_cdd" \\
        --ext .fa \\
        ${cdd_target_arg} \\
        --min-chunks ${params.cdd_min_chunks} \\
        --max-chunks ${params.cdd_max_chunks}

    split_fasta_balanced.py \\
        --in-fasta "${low_coding_fa}" \\
        --out-dir chunks_blastx \\
        --prefix "${meta.id}.low_coding" \\
        --ext .fa \\
        ${blastx_target_arg} \\
        --min-chunks ${params.diamond_blastx_min_chunks} \\
        --max-chunks ${params.diamond_blastx_max_chunks}
    """
}
