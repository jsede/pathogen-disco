nextflow.enable.dsl = 2

include { FASTP_AND_COMPLEXITY      } from '../../modules/local/fastp_complexity'
include { SPIKEIN_SCREEN            } from '../../modules/local/spikein_screen'
include { RRNA_DEPLETE_RIBODETECTOR } from '../../modules/local/rrna_deplete_ribodetector'
include { RRNA_DEPLETE_SORTMERNA    } from '../../modules/local/rrna_deplete_sortmerna'
include { KRAKEN2_RRNA              } from '../../modules/local/kraken2_rrna'
include { METACOXI_PROFILE          } from '../../modules/local/metacoxi_profile'
include { HOST_DEPLETE              } from '../../modules/local/host_deplete'
include { HPRC_DEPLETE              } from '../../modules/local/hprc_deplete'
include { WILDLIFE_HANDLER_CHECK    } from '../../modules/local/wildlife_handler_check'

def hasOptionalDbQc(Map mmap, List<String> dbKeys, List<String> locFields) {
    def dbs = (mmap?.databases instanceof Map) ? mmap.databases : [:]
    return dbKeys.any { k ->
        def entry = dbs[k]
        (entry instanceof Map) && (
            locFields.any { f -> entry[f] != null && entry[f].toString().trim() != '' } ||
            (entry.refs instanceof Collection && entry.refs.any { r -> r != null && r.toString().trim() != '' })
        )
    }
}

workflow QC_HOST {
    take:
    ch_samples      // tuple(val(meta), path(r1), path(r2))
    ch_manifest_sha // val(manifest_sha256)
    ch_manifest_map // val(manifest_map)
    rrna_engine     // val(rrna_engine)

    main:
    FASTP_AND_COMPLEXITY(ch_samples)

    def ch_spikein_branched = FASTP_AND_COMPLEXITY.out.reads
        .combine(ch_manifest_map)
        .branch { meta, r1, r2, mmap ->
            run : hasOptionalDbQc((mmap ?: [:]) as Map, ['phix174_ercc92', 'spikein'], ['bowtie2_prefix', 'path', 'db_prefix'])
            skip: true
        }
    SPIKEIN_SCREEN(
        ch_spikein_branched.run.map { meta, r1, r2, mmap -> tuple(meta, r1, r2) },
        ch_manifest_sha,
        ch_manifest_map
    )
    def ch_post_spike_reads = SPIKEIN_SCREEN.out.reads
        .mix(ch_spikein_branched.skip.map { meta, r1, r2, mmap -> tuple(meta, r1, r2) })
    def ch_spikein_json_all = SPIKEIN_SCREEN.out.spikein_json
        .mix(ch_spikein_branched.skip.map { meta, r1, r2, mmap -> tuple(meta, []) })

    def ch_post_spike = ch_post_spike_reads
        .branch { meta, r1, r2 ->
            rna: meta.input_type == 'rna'
            dna: true
        }

    def ch_rna_nonrrna
    def ch_rna_for_silva
    if ((rrna_engine ?: 'ribodetector').toString().toLowerCase() == 'sortmerna') {
        RRNA_DEPLETE_SORTMERNA(ch_post_spike.rna, ch_manifest_sha, ch_manifest_map)
        ch_rna_nonrrna = RRNA_DEPLETE_SORTMERNA.out.nonrrna_reads
        ch_rna_for_silva = RRNA_DEPLETE_SORTMERNA.out.rrna_reads.join(RRNA_DEPLETE_SORTMERNA.out.counts_json, by: 0)
    } else {
        RRNA_DEPLETE_RIBODETECTOR(ch_post_spike.rna, ch_manifest_sha, ch_manifest_map)
        ch_rna_nonrrna = RRNA_DEPLETE_RIBODETECTOR.out.nonrrna_reads
        ch_rna_for_silva = RRNA_DEPLETE_RIBODETECTOR.out.rrna_reads.join(RRNA_DEPLETE_RIBODETECTOR.out.counts_json, by: 0)
    }

    def ch_silva_branched = ch_rna_for_silva
        .combine(ch_manifest_map)
        .branch { meta, rr1, rr2, cjson, mmap ->
            run : hasOptionalDbQc((mmap ?: [:]) as Map, ['kraken2_silva', 'kraken2_rrna'], ['path'])
            skip: true
        }
    KRAKEN2_RRNA(
        ch_silva_branched.run.map { meta, rr1, rr2, cjson, mmap -> tuple(meta, rr1, rr2, cjson) },
        ch_manifest_sha,
        ch_manifest_map
    )

    def ch_dna_rrna_empty = ch_post_spike.dna.map { meta, r1, r2 -> tuple(meta, []) }
    def ch_rrna_stats_all = KRAKEN2_RRNA.out.rrna_stats
        .mix(ch_silva_branched.skip.map { meta, rr1, rr2, cjson, mmap -> tuple(meta, cjson) })
        .mix(ch_dna_rrna_empty)
    def ch_for_metacoxi = ch_rna_nonrrna.mix(ch_post_spike.dna)

    METACOXI_PROFILE(ch_for_metacoxi, ch_manifest_sha, ch_manifest_map)
    HOST_DEPLETE(ch_for_metacoxi, ch_manifest_sha, ch_manifest_map)

    def ch_host_dep_branched = HOST_DEPLETE.out.reads
        .branch { meta, r1, r2 ->
            clinical: meta.mode == 'clinical'
            wildlife: true
        }

    HPRC_DEPLETE(ch_host_dep_branched.clinical, ch_manifest_sha, ch_manifest_map)
    def ch_wildlife_handler_in = ch_host_dep_branched.wildlife
        .join(FASTP_AND_COMPLEXITY.out.fastp_json, by: 0)
    WILDLIFE_HANDLER_CHECK(ch_wildlife_handler_in, ch_manifest_sha, ch_manifest_map)

    def ch_nonhost_reads = HPRC_DEPLETE.out.reads.mix(WILDLIFE_HANDLER_CHECK.out.reads)
    def ch_final_counts = HPRC_DEPLETE.out.counts_json.mix(WILDLIFE_HANDLER_CHECK.out.counts_json)
    def ch_handler_rpm_opt = HPRC_DEPLETE.out.reads
        .map { meta, r1, r2 -> tuple(meta, []) }
        .mix(WILDLIFE_HANDLER_CHECK.out.handler_rpm)

    def ch_qc_bundle = FASTP_AND_COMPLEXITY.out.fastp_json
        .join(ch_rrna_stats_all, by: 0)
        .join(ch_spikein_json_all, by: 0)
        .join(METACOXI_PROFILE.out.pileup, by: 0)
        .join(HOST_DEPLETE.out.host_pileup, by: 0)
        .join(ch_final_counts, by: 0)
        .join(ch_handler_rpm_opt, by: 0)

    emit:
    nonhost_reads = ch_nonhost_reads
    fastp_json    = FASTP_AND_COMPLEXITY.out.fastp_json
    qc_bundle     = ch_qc_bundle
}
