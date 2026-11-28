nextflow.enable.dsl = 2

include { QUANT_CONTIGS       } from '../../modules/local/quant_contigs'
include { UNASSEMBLED_EXTRACT } from '../../modules/local/unassembled_extract'
include { UNASSEMBLED_KMER    } from '../../modules/local/unassembled_kmer'
include { UNASSEMBLED_VERIFY  } from '../../modules/local/unassembled_verify'

workflow QUANT_AND_UNASSEMBLED {
    take:
    ch_contigs_with_reads // tuple(val(meta), path(contigs_fa), val(n_contigs), path(r1), path(r2), path(fastp_json))
    ch_manifest_sha       // val(manifest_sha256)
    ch_manifest_map       // val(manifest_map)

    main:
    QUANT_CONTIGS(ch_contigs_with_reads)

    def ch_extract_in = QUANT_CONTIGS.out.bam
        .join(
            ch_contigs_with_reads.map { meta, fa, n_contigs, r1, r2, fastp_json ->
                tuple(meta, r1, r2, n_contigs)
            },
            by: 0
        )

    UNASSEMBLED_EXTRACT(ch_extract_in)
    UNASSEMBLED_KMER(UNASSEMBLED_EXTRACT.out.reads, ch_manifest_sha, ch_manifest_map)
    UNASSEMBLED_VERIFY(UNASSEMBLED_KMER.out.candidates, ch_manifest_sha, ch_manifest_map)

    emit:
    abundance         = QUANT_CONTIGS.out.abundance
    per_base_coverage = QUANT_CONTIGS.out.per_base_coverage
    unassembled       = UNASSEMBLED_VERIFY.out.evidence
}
