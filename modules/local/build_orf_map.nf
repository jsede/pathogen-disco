process BUILD_ORF_MAP {
    tag "${meta.id}"
    label 'process_low'
    label 'container_core'

    publishDir "${params.outdir}/sequences",
        pattern: "*.{orf_map.parquet,orf_map.tsv.gz,orfs_aa.faa.gz,orfs_nt.fna.gz}",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    publishDir "${params.outdir}/sequences",
        pattern: "*.low_coding_contigs.fa.gz",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() == 'full')

    input:
    tuple val(meta), path(contigs_fa), path(pyrodigal_gff), path(pyrodigal_faa), path(pyrodigal_fna)

    output:
    tuple val(meta), path("${meta.id}.orf_map.parquet")        , emit: orf_map
    tuple val(meta), path("${meta.id}.orf_map.tsv")            , emit: orf_map_tsv
    tuple val(meta), path("${meta.id}.orf_map.tsv.gz")         , emit: orf_map_tsv_gz
    tuple val(meta), path("${meta.id}.orfs_aa.fa")             , emit: orfs_aa
    tuple val(meta), path("${meta.id}.orfs_aa.faa.gz")         , emit: orfs_aa_gz
    tuple val(meta), path("${meta.id}.orfs_nt.fna.gz")         , emit: orfs_nt_gz
    tuple val(meta), path("${meta.id}.low_coding_contigs.fa")  , emit: low_coding_contigs
    tuple val(meta), path("${meta.id}.low_coding_contigs.fa.gz"), emit: low_coding_contigs_gz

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
        --fna "${pyrodigal_fna}" \\
        --out-orfs-aa "${meta.id}.orfs_aa.fa" \\
        --out-orfs-nt "${meta.id}.orfs_nt.fna.gz" \\
        --out-low-coding "${meta.id}.low_coding_contigs.fa"

    gzip -n -c "${meta.id}.orf_map.tsv" > "${meta.id}.orf_map.tsv.gz"
    gzip -n -c "${meta.id}.orfs_aa.fa" > "${meta.id}.orfs_aa.faa.gz"
    gzip -n -c "${meta.id}.low_coding_contigs.fa" > "${meta.id}.low_coding_contigs.fa.gz"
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
        --fna "${pyrodigal_fna}" \\
        --out-orfs-aa "${meta.id}.orfs_aa.fa" \\
        --out-orfs-nt "${meta.id}.orfs_nt.fna.gz" \\
        --out-low-coding "${meta.id}.low_coding_contigs.fa"

    gzip -n -c "${meta.id}.orf_map.tsv" > "${meta.id}.orf_map.tsv.gz"
    gzip -n -c "${meta.id}.orfs_aa.fa" > "${meta.id}.orfs_aa.faa.gz"
    gzip -n -c "${meta.id}.low_coding_contigs.fa" > "${meta.id}.low_coding_contigs.fa.gz"
    """
}
