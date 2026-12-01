process DIAMOND_BLASTX_NR {
    tag "${meta.id}:${chunk_fa.baseName}"
    label 'process_diamond_chunk'
    label 'container_align'

    input:
    tuple val(gkey), val(meta), path(chunk_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(gkey), val('diamond_blastx'), val(meta), path("${meta.id}.${chunk_fa.baseName}.blastx.tsv"), emit: hits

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

    OUT="${meta.id}.${chunk_fa.baseName}.blastx.tsv"
    RAW="raw_blastx.tsv"
    : > "\${RAW}"

    if [ -s "${chunk_fa}" ] && [ -n "${dmnd_path}" ] && [ -s "${dmnd_path}" ]; then
        DB_TO_USE="${dmnd_path}"
        if [ ${do_stage} -eq 1 ] && [ -n "\${JOBFS_ROOT}" ] && [ -d "\${JOBFS_ROOT}" ]; then
            check_jobfs_headroom.sh "\${JOBFS_ROOT}" "${dmnd_path}" 20
            cp -f "${dmnd_path}" "\${JOBFS_ROOT}/clustered_nr.dmnd"
            DB_TO_USE="\${JOBFS_ROOT}/clustered_nr.dmnd"
        fi

        DMND_TMP="\${JOBFS_ROOT:-\${TMPDIR}}/diamond_tmp_${meta.id}"
        mkdir -p "\${DMND_TMP}"
        trap 'rm -rf "\${DMND_TMP}"' EXIT

        diamond blastx \\
            --db "\${DB_TO_USE}" \\
            --query "${chunk_fa}" \\
            -F 15 \\
            --evalue ${params.diamond_evalue} \\
            --max-target-seqs 25 \\
            --block-size 8 \\
            -c 1 \\
            --tmpdir "\${DMND_TMP}" \\
            --threads ${task.cpus} \\
            --outfmt 6 qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore staxids \\
            -o "\${RAW}"
    fi

    normalize_diamond_blastx.py --in "\${RAW}" --out "\${OUT}"
    """

    stub:
    def out_name = "${meta.id}.${chunk_fa.baseName}.blastx.tsv"
    """
    set -euo pipefail
    # Exercise frameshift -F 15 reverse-strand nt->AA normalization + <contig>_0 qseqid preservation
    python3 -c '
from pathlib import Path

lines = []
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
    if cid is not None and clen >= 120:
        aa_aln = max(35, (clen // 3) - 10)
        qstart_nt = min(clen, clen - 6)
        qend_nt = max(1, qstart_nt - (aa_aln * 3) + 1)
        lines.append(f"{cid}\\t{clen}\\tYP_009724390.1\\tsurface glycoprotein [SARS-CoV-2]\\t96.0\\t{aa_aln}\\t{qstart_nt}\\t{qend_nt}\\t1\\t{aa_aln}\\t1e-45\\t210.0\\t2697049")
Path("raw_blastx.tsv").write_text(("\\n".join(lines) + "\\n") if lines else "", encoding="utf-8")
'
    normalize_diamond_blastx.py --in raw_blastx.tsv --out "${out_name}"
    """
}
