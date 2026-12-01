process ASSEMBLE {
    tag "${meta.id}"
    label 'process_high_mem'
    label 'container_assemble'

    publishDir "${params.outdir}/sequences",
        pattern: "*.contigs.fa",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(r1), path(r2), path(assembler_choice_json)

    output:
    tuple val(meta), path("${meta.id}.contigs.fa"), path("${meta.id}.contig_count.txt"), emit: contigs

    script:
    def min_len = (meta.input_type == 'rna') ? params.rna_min_contig_len : params.dna_min_contig_len
    def mem_gb = Math.max(4, (task.memory?.toGiga() ?: 32) as int)
    def megahit_mem_bytes = Math.max(2L * 1024L * 1024L * 1024L, (((mem_gb * 0.90) as long) * 1024L * 1024L * 1024L))
    """
    set -euo pipefail
    ASSEMBLER=\$(python3 -c "import json; print(json.load(open('${assembler_choice_json}')).get('assembler', 'megahit'))")
    READ_PAIRS=\$(python3 -c "import json; print(int(json.load(open('${assembler_choice_json}')).get('read_pairs', 0)))")
    RAW_FA="raw_contigs.fa"
    : > "\${RAW_FA}"

    if [ "\${READ_PAIRS}" -gt 0 ]; then
        if [ "\${ASSEMBLER}" = "rnaviralspades" ]; then
            if rnaviralspades.py \\
                --pe1-1 "${r1}" \\
                --pe1-2 "${r2}" \\
                -t ${task.cpus} \\
                -m ${mem_gb} \\
                -o spades_out; then
                if [ -s spades_out/scaffolds.fasta ]; then
                    cp spades_out/scaffolds.fasta "\${RAW_FA}"
                elif [ -s spades_out/contigs.fasta ]; then
                    cp spades_out/contigs.fasta "\${RAW_FA}"
                fi
            else
                echo "WARN: rnaviralSPAdes produced no assembly for ${meta.id}; trying MEGAHIT fallback" >&2
                megahit -1 "${r1}" -2 "${r2}" -t ${task.cpus} -m ${megahit_mem_bytes} --min-contig-len ${min_len} -o megahit_out
                if [ -s megahit_out/final.contigs.fa ]; then
                    cp megahit_out/final.contigs.fa "\${RAW_FA}"
                fi
            fi
        else
            megahit -1 "${r1}" -2 "${r2}" -t ${task.cpus} -m ${megahit_mem_bytes} --min-contig-len ${min_len} -o megahit_out
            if [ -s megahit_out/final.contigs.fa ]; then
                cp megahit_out/final.contigs.fa "\${RAW_FA}"
            fi
        fi
    fi

    canonicalize_contigs.py \\
        --sample-id "${meta.id}" \\
        --min-len ${min_len} \\
        --in-fasta "\${RAW_FA}" \\
        --out-fasta "${meta.id}.contigs.fa" \\
        --out-count "${meta.id}.contig_count.txt"
    """

    stub:
    def min_len = (meta.input_type == 'rna') ? params.rna_min_contig_len : params.dna_min_contig_len
    def n_stub = (meta.stub_contig_count != null ? meta.stub_contig_count as int : 3)
    """
    set -euo pipefail
    python3 -c '
from pathlib import Path

n = ${n_stub}
out = []
if n > 0:
    motifs = ["ATGGCTAGCGATCGATGCTAGCTAGCATCGATCGTACGATCG", "ATGCGATCGATCGTTAGCTAGCATCGATGCGATCGATCGTAA", "ATGCCCTAGATGCTAGCGATCGATCGATAGCATCGATCGTTA"]
    lengths = [1200, 840, 510]
    for i in range(n):
        m = motifs[i % len(motifs)]
        target_len = lengths[i] if i < len(lengths) else 420
        seq = (m * ((target_len // len(m)) + 1))[:target_len]
        out.append(f">NODE_{i+1}_length_{target_len}\\n{seq}\\n")
Path("raw_contigs.fa").write_text("".join(out), encoding="utf-8")
'
    canonicalize_contigs.py \\
        --sample-id "${meta.id}" \\
        --min-len ${min_len} \\
        --in-fasta raw_contigs.fa \\
        --out-fasta "${meta.id}.contigs.fa" \\
        --out-count "${meta.id}.contig_count.txt"
    """
}
