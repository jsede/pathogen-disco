process BLASTN_CORE_NT {
    tag "${meta.id}:${chunk_fa.baseName}"
    label 'process_blast_chunk'
    label 'container_align'

    input:
    tuple val(gkey), val(meta), path(chunk_fa)
    val manifest_sha256
    val manifest_map
    val stage_core_nt_to_jobfs

    output:
    tuple val(gkey), val('blastn'), val(meta), path("${meta.id}.${chunk_fa.baseName}.blastn.tsv"), emit: hits

    script:
    def db_entry = manifest_map?.databases?.blast_core_nt
    def db_prefix = db_entry?.db_prefix ?: ''
    def db_dir = db_entry?.path ?: ''
    def stage_policy = db_entry?.stage_to_jobfs_policy ?: 'direct_gdata'
    def do_stage = (stage_core_nt_to_jobfs || stage_policy == 'always') ? 1 : 0
    """
    set -euo pipefail
    OUT="${meta.id}.${chunk_fa.baseName}.blastn.tsv"
    printf "qseqid\\tqlen\\tsseqid\\tstitle\\tpident\\tlength\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tstaxids\\tsskingdoms\\n" > "\${OUT}"

    if [ ! -s "${chunk_fa}" ] || [ -z "${db_prefix}" ]; then
        exit 0
    fi

    DB_TO_USE="${db_prefix}"
    if [ ${do_stage} -eq 1 ] && [ -n "\${PBS_JOBFS:-}" ] && [ -d "\${PBS_JOBFS}" ] && [ -n "${db_dir}" ] && [ -d "${db_dir}" ]; then
        check_jobfs_headroom.sh "\${PBS_JOBFS}" "${db_dir}" 20
        mkdir -p "\${PBS_JOBFS}/core_nt"
        cp -a "${db_dir}/." "\${PBS_JOBFS}/core_nt/"
        DB_TO_USE="\${PBS_JOBFS}/core_nt/\$(basename "${db_prefix}")"
    fi

    blastn -task megablast \\
        -db "\${DB_TO_USE}" \\
        -query "${chunk_fa}" \\
        -max_hsps ${params.blast_max_hsps} \\
        -max_target_seqs ${params.blast_max_target_seqs} \\
        -evalue ${params.blast_evalue} \\
        -num_threads ${task.cpus} \\
        -outfmt "6 qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids sskingdoms" >> "\${OUT}"
    """

    stub:
    def out_name = "${meta.id}.${chunk_fa.baseName}.blastn.tsv"
    """
    set -euo pipefail
    python3 -c '
from pathlib import Path

cols = "qseqid\\tqlen\\tsseqid\\tstitle\\tpident\\tlength\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tstaxids\\tsskingdoms"
lines = [cols]
src = Path("${chunk_fa}")
if src.exists() and src.stat().st_size > 0:
    cid = None
    clen = 0
    for raw in src.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cid is not None:
                break
            cid = s[1:].split()[0]
        else:
            clen += len(s)
    if cid is not None and clen > 0:
        aln = max(50, min(clen, clen - 10))
        lines.append(f"{cid}\\t{clen}\\tNC_045512.2\\tSevere acute respiratory syndrome coronavirus 2 isolate Wuhan-Hu-1\\t99.5\\t{aln}\\t1\\t{aln}\\t100\\t{99 + aln}\\t0.0\\t2150.0\\t2697049\\tViruses")
Path("${out_name}").write_text("\\n".join(lines) + "\\n", encoding="utf-8")
'
    """
}
