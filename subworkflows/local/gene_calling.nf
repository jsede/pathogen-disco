nextflow.enable.dsl = 2

include { PYRODIGAL_ORFS } from '../../modules/local/pyrodigal_orfs'
include { BUILD_ORF_MAP  } from '../../modules/local/build_orf_map'

workflow GENE_CALLING {
    take:
    ch_has_contigs // tuple(val(meta), path(contigs_fa), val(n_contigs))

    main:
    PYRODIGAL_ORFS(ch_has_contigs.map { meta, fa, nc -> tuple(meta, fa) })
    BUILD_ORF_MAP(PYRODIGAL_ORFS.out.orfs)

    emit:
    orf_map            = BUILD_ORF_MAP.out.orf_map
    orfs_aa            = BUILD_ORF_MAP.out.orfs_aa
    low_coding_contigs = BUILD_ORF_MAP.out.low_coding_contigs
}
