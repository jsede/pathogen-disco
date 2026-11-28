process DIAMOND_BLASTP_NR {
    tag "${meta.id}:${chunk_fa.baseName}"
    label 'process_diamond_chunk'
    label 'container_align'

    input:
    tuple val(gkey), val(meta), path(chunk_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(gkey), val('diamond_blastp'), val(meta), path("${meta.id}.${chunk_fa.baseName}.blastp.tsv"), emit: hits

    script:
    def db_entry = manifest_map?.databases?.diamond_nr
    def dmnd_path = db_entry?.path ?: ''
    def stage_policy = db_entry?.stage_to_jobfs_policy ?: 'always'
    def do_stage = (stage_policy == 'always') ? 1 : 0
    """
    set -euo pipefail
    OUT="${meta.id}.${chunk_fa.baseName}.blastp.tsv"
    printf "qseqid\\tqlen\\tsseqid\\tstitle\\tpident\\tlength\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tstaxids\\n" > "\${OUT}"

    if [ ! -s "${chunk_fa}" ] || [ -z "${dmnd_path}" ] || [ ! -s "${dmnd_path}" ]; then
        exit 0
    fi

    DB_TO_USE="${dmnd_path}"
    if [ ${do_stage} -eq 1 ] && [ -n "\${PBS_JOBFS:-}" ] && [ -d "\${PBS_JOBFS}" ]; then
        check_jobfs_headroom.sh "\${PBS_JOBFS}" "${dmnd_path}" 20
        cp -f "${dmnd_path}" "\${PBS_JOBFS}/clustered_nr.dmnd"
        DB_TO_USE="\${PBS_JOBFS}/clustered_nr.dmnd"
    fi

    diamond blastp \\
        --db "\${DB_TO_USE}" \\
        --query "${chunk_fa}" \\
        --evalue ${params.diamond_evalue} \\
        --max-target-seqs 25 \\
        --threads ${task.cpus} \\
        --outfmt 6 qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids >> "\${OUT}"
    """

    stub:
    def out_name = "${meta.id}.${chunk_fa.baseName}.blastp.tsv"
    """
    set -euo pipefail
    python3 -c '
from pathlib import Path

cols = "qseqid\\tqlen\\tsseqid\\tstitle\\tpident\\tlength\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tstaxids"
lines = [cols]
src = Path("${chunk_fa}")
if src.exists() and src.stat().st_size > 0:
    qid = None
    qlen = 0
    for raw in src.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if qid is not None:
                break
            qid = s[1:].split()[0]
        else:
            qlen += len(s)
    if qid is not None and qlen > 0:
        aln = max(30, qlen - 5)
        lines.append(f"{qid}\\t{qlen}\\tYP_009724389.1\\tORF1ab polyprotein [SARS-CoV-2]\\t99.2\\t{aln}\\t1\\t{aln}\\t10\\t{9 + aln}\\t1e-120\\t520.0\\t2697049")
Path("${out_name}").write_text("\\n".join(lines) + "\\n", encoding="utf-8")
'
    """
}
