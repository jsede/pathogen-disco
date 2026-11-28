process BUILD_ORF_MAP {
    tag "${meta.id}"
    label 'process_low'
    label 'container_core'

    input:
    tuple val(meta), path(contigs_fa), path(pyrodigal_gff), path(pyrodigal_faa)

    output:
    tuple val(meta), path("${meta.id}.orf_map.parquet")        , emit: orf_map
    tuple val(meta), path("${meta.id}.orf_map.tsv")            , emit: orf_map_tsv
    tuple val(meta), path("${meta.id}.orfs_aa.fa")             , emit: orfs_aa
    tuple val(meta), path("${meta.id}.low_coding_contigs.fa")  , emit: low_coding_contigs

    script:
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    pathogen-disco build-orf-map \\
        --sample-id "${meta.id}" \\
        --contigs "${contigs_fa}" \\
        --pyrodigal-gff "${pyrodigal_gff}" \\
        --prodigal-faa "${pyrodigal_faa}" \\
        --min-aa-len ${params.orf_min_aa_len} \\
        --overlap-dedup-frac ${params.orf_overlap_dedup_frac} \\
        --out "${meta.id}.orf_map.parquet" \\
        --out-tsv "${meta.id}.orf_map.tsv"

    extract_low_coding.py \\
        --contigs "${contigs_fa}" \\
        --orf-map "${meta.id}.orf_map.tsv" \\
        --faa "${pyrodigal_faa}" \\
        --out-orfs-aa "${meta.id}.orfs_aa.fa" \\
        --out-low-coding "${meta.id}.low_coding_contigs.fa"
    """

    stub:
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    pathogen-disco build-orf-map \\
        --sample-id "${meta.id}" \\
        --contigs "${contigs_fa}" \\
        --pyrodigal-gff "${pyrodigal_gff}" \\
        --prodigal-faa "${pyrodigal_faa}" \\
        --min-aa-len ${params.orf_min_aa_len} \\
        --overlap-dedup-frac ${params.orf_overlap_dedup_frac} \\
        --out "${meta.id}.orf_map.parquet" \\
        --out-tsv "${meta.id}.orf_map.tsv"

    extract_low_coding.py \\
        --contigs "${contigs_fa}" \\
        --orf-map "${meta.id}.orf_map.tsv" \\
        --faa "${pyrodigal_faa}" \\
        --out-orfs-aa "${meta.id}.orfs_aa.fa" \\
        --out-low-coding "${meta.id}.low_coding_contigs.fa"
    """
}
