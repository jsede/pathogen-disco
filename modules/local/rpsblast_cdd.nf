process RPSBLAST_CDD {
    tag "${meta.id}:${chunk_fa.baseName}"
    label 'process_blast_chunk'
    label 'container_align'

    input:
    tuple val(gkey), val(meta), path(chunk_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(gkey), val('cdd'), val(meta), path("${meta.id}.${chunk_fa.baseName}.cdd.tsv"), emit: hits

    script:
    def db_entry = manifest_map?.databases?.cdd_rpsblast
    def db_prefix = db_entry?.db_prefix ?: ''
    def db_dir = db_entry?.path ?: ''
    def stage_policy = db_entry?.stage_to_jobfs_policy ?: 'always'
    def do_stage = (stage_policy == 'always') ? 1 : 0
    """
    set -euo pipefail
    OUT="${meta.id}.${chunk_fa.baseName}.cdd.tsv"
    printf "qseqid\\tqstart\\tqend\\tsseqid\\tstitle\\tevalue\\tbitscore\\tpident\\n" > "\${OUT}"

    if [ ! -s "${chunk_fa}" ] || [ -z "${db_prefix}" ]; then
        exit 0
    fi

    DB_TO_USE="${db_prefix}"
    if [ ${do_stage} -eq 1 ] && [ -n "\${PBS_JOBFS:-}" ] && [ -d "\${PBS_JOBFS}" ] && [ -n "${db_dir}" ] && [ -d "${db_dir}" ]; then
        check_jobfs_headroom.sh "\${PBS_JOBFS}" "${db_dir}" 5
        mkdir -p "\${PBS_JOBFS}/cdd"
        cp -a "${db_dir}/." "\${PBS_JOBFS}/cdd/"
        DB_TO_USE="\${PBS_JOBFS}/cdd/\$(basename "${db_prefix}")"
    fi

    rpsblast \\
        -db "\${DB_TO_USE}" \\
        -query "${chunk_fa}" \\
        -evalue ${params.cdd_evalue} \\
        -comp_based_stats 1 \\
        -num_threads ${task.cpus} \\
        -outfmt "6 qseqid qstart qend sseqid stitle evalue bitscore pident" >> "\${OUT}"
    """

    stub:
    def out_name = "${meta.id}.${chunk_fa.baseName}.cdd.tsv"
    """
    set -euo pipefail
    python3 -c '
from pathlib import Path

cols = "qseqid\\tqstart\\tqend\\tsseqid\\tstitle\\tevalue\\tbitscore\\tpident"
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
    if qid is not None and qlen >= 40:
        lines.append(f"{qid}\\t10\\t{min(qlen, 180)}\\tpfam00680\\tRdRP_1: RNA-dependent RNA polymerase\\t1e-30\\t135.0\\t62.5")
Path("${out_name}").write_text("\\n".join(lines) + "\\n", encoding="utf-8")
'
    """
}
