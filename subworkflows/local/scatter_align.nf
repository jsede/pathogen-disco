nextflow.enable.dsl = 2

include { SEQKIT_SPLIT_CHUNKS } from '../../modules/local/seqkit_split_chunks'
include { BLASTN_CORE_NT      } from '../../modules/local/blastn_core_nt'
include { DIAMOND_BLASTP_NR   } from '../../modules/local/diamond_blastp_nr'
include { DIAMOND_BLASTX_NR   } from '../../modules/local/diamond_blastx_nr'
include { RPSBLAST_CDD        } from '../../modules/local/rpsblast_cdd'
include { AMRFINDER           } from '../../modules/local/amrfinder'
include { UNIVEC_SCREEN       } from '../../modules/local/univec_screen'
include { REPEAT_SCREEN       } from '../../modules/local/repeat_screen'
include { RDNA_TAG            } from '../../modules/local/rdna_tag'

def hasOptionalDbScatter(Map mmap, List<String> dbKeys, List<String> locFields) {
    def dbs = (mmap?.databases instanceof Map) ? mmap.databases : [:]
    return dbKeys.any { k ->
        def entry = dbs[k]
        (entry instanceof Map) && (
            locFields.any { f -> entry[f] != null && entry[f].toString().trim() != '' } ||
            (entry.refs instanceof Collection && entry.refs.any { r -> r != null && r.toString().trim() != '' })
        )
    }
}

workflow SCATTER_ALIGN {
    take:
    ch_has_contigs        // tuple(val(meta), path(contigs_fa), val(n_contigs))
    ch_orfs_aa            // tuple(val(meta), path(orfs_aa_fa))
    ch_low_coding         // tuple(val(meta), path(low_coding_fa))
    ch_manifest_sha       // val(manifest_sha256)
    ch_manifest_map       // val(manifest_map)
    stage_core_nt_to_jobfs // val(stage_core_nt_to_jobfs)

    main:
    def ch_contigs_only = ch_has_contigs.map { meta, fa, nc -> tuple(meta, fa) }
    def ch_split_in = ch_contigs_only
        .join(ch_orfs_aa, by: 0)
        .join(ch_low_coding, by: 0)

    SEQKIT_SPLIT_CHUNKS(ch_split_in)

    def ch_scatter_routes = SEQKIT_SPLIT_CHUNKS.out.chunks
        .multiMap { meta, c_files, p_files, x_files, d_files ->
            def c_list = (c_files instanceof List ? c_files : [c_files])
            def p_list = (p_files instanceof List ? p_files : [p_files])
            def x_list = (x_files instanceof List ? x_files : [x_files])
            def d_list = (d_files instanceof List ? d_files : [d_files])
            def n_total = c_list.size() + p_list.size() + x_list.size() + d_list.size()
            def gkey = groupKey(meta.id, n_total)
            blastn : c_list.collect { f -> tuple(gkey, meta, f) }
            blastp : p_list.collect { f -> tuple(gkey, meta, f) }
            blastx : x_list.collect { f -> tuple(gkey, meta, f) }
            cdd    : d_list.collect { f -> tuple(gkey, meta, f) }
        }

    BLASTN_CORE_NT(ch_scatter_routes.blastn.flatMap { it }, ch_manifest_sha, ch_manifest_map, stage_core_nt_to_jobfs)
    DIAMOND_BLASTP_NR(ch_scatter_routes.blastp.flatMap { it }, ch_manifest_sha, ch_manifest_map)
    DIAMOND_BLASTX_NR(ch_scatter_routes.blastx.flatMap { it }, ch_manifest_sha, ch_manifest_map)
    RPSBLAST_CDD(ch_scatter_routes.cdd.flatMap { it }, ch_manifest_sha, ch_manifest_map)

    def ch_gathered = BLASTN_CORE_NT.out.hits
        .mix(DIAMOND_BLASTP_NR.out.hits, DIAMOND_BLASTX_NR.out.hits, RPSBLAST_CDD.out.hits)
        .groupTuple()
        .map { gkey, tools, metas, files ->
            def sample_meta = metas[0]
            def blastn_list = []
            def diamond_blastp_list = []
            def diamond_blastx_list = []
            def cdd_list = []
            [tools, files].transpose().each { tool, f ->
                if (tool == 'blastn') {
                    blastn_list << f
                } else if (tool == 'diamond_blastp') {
                    diamond_blastp_list << f
                } else if (tool == 'diamond_blastx') {
                    diamond_blastx_list << f
                } else if (tool == 'cdd') {
                    cdd_list << f
                }
            }
            tuple(sample_meta, blastn_list, diamond_blastp_list, diamond_blastx_list, cdd_list)
        }

    def ch_amr_branched = ch_contigs_only
        .combine(ch_manifest_map)
        .branch { meta, fa, mmap ->
            run : hasOptionalDbScatter((mmap ?: [:]) as Map, ['amrfinder'], ['path'])
            skip: true
        }
    AMRFINDER(ch_amr_branched.run.map { meta, fa, mmap -> tuple(meta, fa) }, ch_manifest_sha, ch_manifest_map)
    def ch_amr_all = AMRFINDER.out.tsv
        .mix(ch_amr_branched.skip.map { meta, fa, mmap -> tuple(meta, []) })

    def ch_univec_branched = ch_contigs_only
        .combine(ch_manifest_map)
        .branch { meta, fa, mmap ->
            run : hasOptionalDbScatter((mmap ?: [:]) as Map, ['univec'], ['fasta_prefix', 'bowtie2_prefix', 'path', 'db_prefix'])
            skip: true
        }
    UNIVEC_SCREEN(ch_univec_branched.run.map { meta, fa, mmap -> tuple(meta, fa) }, ch_manifest_sha, ch_manifest_map)
    def ch_univec_all = UNIVEC_SCREEN.out.tsv
        .mix(ch_univec_branched.skip.map { meta, fa, mmap -> tuple(meta, []) })

    def ch_repeat_branched = ch_contigs_only
        .combine(ch_manifest_map)
        .branch { meta, fa, mmap ->
            run : hasOptionalDbScatter((mmap ?: [:]) as Map, ['dfam_repeats', 'repeat_screen'], ['dfam_host_repeats_fasta', 'host_class_proteins_dmnd', 'path'])
            skip: true
        }
    REPEAT_SCREEN(ch_repeat_branched.run.map { meta, fa, mmap -> tuple(meta, fa) }, ch_manifest_sha, ch_manifest_map)
    def ch_repeat_all = REPEAT_SCREEN.out.tsv
        .mix(ch_repeat_branched.skip.map { meta, fa, mmap -> tuple(meta, []) })

    RDNA_TAG(ch_contigs_only, ch_manifest_sha, ch_manifest_map)
    def ch_rdna_all = RDNA_TAG.out.tsv

    def ch_aligned_bundle = ch_gathered
        .join(ch_amr_all, by: 0)
        .join(ch_univec_all, by: 0)
        .join(ch_repeat_all, by: 0)
        .join(ch_rdna_all, by: 0)

    emit:
    aligned_bundle = ch_aligned_bundle
}
