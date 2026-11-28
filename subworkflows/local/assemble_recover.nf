nextflow.enable.dsl = 2

include { NTCARD_GATE } from '../../modules/local/ntcard_gate'
include { ASSEMBLE    } from '../../modules/local/assemble'

workflow ASSEMBLE_RECOVER {
    take:
    ch_nonhost_reads // tuple(val(meta), path(r1), path(r2))

    main:
    NTCARD_GATE(ch_nonhost_reads)
    ASSEMBLE(NTCARD_GATE.out.gated)

    def ch_contigs = ASSEMBLE.out.contigs
        .map { meta, fa, cnt_file ->
            tuple(meta, fa, cnt_file.text.trim().toInteger())
        }

    emit:
    contigs = ch_contigs
}
