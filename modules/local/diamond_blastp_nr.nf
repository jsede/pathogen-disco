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
    def stage_policy = db_entry?.stage_to_jobfs_policy ?: 'direct_gdata'
    def do_stage = (stage_policy == 'always') ? 1 : 0
    """
    set -euo pipefail
    export TMPDIR="\${NXF_TASK_WORKDIR:-\${PBS_JOBFS:-/tmp}}"
    [ -d "\${TMPDIR}" ] || mkdir -p "\${TMPDIR}"
    JOBFS_ROOT="\${PBS_JOBFS:-\${NXF_TASK_WORKDIR:-}}"

    OUT="${meta.id}.${chunk_fa.baseName}.blastp.tsv"
    printf "qseqid\\tqlen\\tsseqid\\tstitle\\tpident\\tlength\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tstaxids\\n" > "\${OUT}"

    if [ ! -s "${chunk_fa}" ] || [ -z "${dmnd_path}" ] || [ ! -s "${dmnd_path}" ]; then
        exit 0
    fi

    DB_TO_USE="${dmnd_path}"
    if [ ${do_stage} -eq 1 ] && [ -n "\${JOBFS_ROOT}" ] && [ -d "\${JOBFS_ROOT}" ]; then
        check_jobfs_headroom.sh "\${JOBFS_ROOT}" "${dmnd_path}" 20
        cp -f "${dmnd_path}" "\${JOBFS_ROOT}/clustered_nr.dmnd"
        DB_TO_USE="\${JOBFS_ROOT}/clustered_nr.dmnd"
    fi

    DMND_TMP="\${JOBFS_ROOT:-\${TMPDIR}}/diamond_tmp_${meta.id}"
    mkdir -p "\${DMND_TMP}"
    trap 'rm -rf "\${DMND_TMP}"' EXIT

    diamond blastp \\
        --db "\${DB_TO_USE}" \\
        --query "${chunk_fa}" \\
        --evalue ${params.diamond_evalue} \\
        --max-target-seqs 25 \\
        --block-size 8 \\
        -c 1 \\
        --tmpdir "\${DMND_TMP}" \\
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
