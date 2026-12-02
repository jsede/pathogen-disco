process RRNA_DEPLETE_RIBODETECTOR {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_rrna'

    input:
    tuple val(meta), path(r1), path(r2)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_nonrrna_R1.fastq.gz"), path("${meta.id}_nonrrna_R2.fastq.gz"), emit: nonrrna_reads
    tuple val(meta), path("${meta.id}_rrna_R1.fastq.gz"), path("${meta.id}_rrna_R2.fastq.gz")      , emit: rrna_reads
    tuple val(meta), path("${meta.id}_rrna_deplete_counts.json")                                   , emit: counts_json

    script:
    """
    set -euo pipefail
    READ_LEN=\$(python3 -c '
import gzip, sys

path = sys.argv[1]
total_len = 0
n_reads = 0
try:
    with open(path, "rb") as probe:
        is_gz = probe.read(2) == bytes([31, 139])
    opener = gzip.open if is_gz else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        while n_reads < 10000:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline()
            fh.readline()
            fh.readline()
            if not seq:
                break
            s = seq.strip()
            if s:
                total_len += len(s)
                n_reads += 1
except Exception:
    n_reads = 0
mean_len = int(round(total_len / n_reads)) if n_reads > 0 else 150
print(max(50, mean_len))
' "${r1}")

    ribodetector_cpu \\
        -t ${task.cpus} \\
        -l "\${READ_LEN}" \\
        -i "${r1}" "${r2}" \\
        -e rrna \\
        --chunk_size 256 \\
        -r "${meta.id}_rrna_R1.fastq.gz" "${meta.id}_rrna_R2.fastq.gz" \\
        -o "${meta.id}_nonrrna_R1.fastq.gz" "${meta.id}_nonrrna_R2.fastq.gz"

    NONRRNA_LINES=\$(pigz -dc "${meta.id}_nonrrna_R1.fastq.gz" | wc -l)
    RRNA_LINES=\$(pigz -dc "${meta.id}_rrna_R1.fastq.gz" | wc -l)
    NONRRNA_PAIRS=\$(( NONRRNA_LINES / 4 ))
    RRNA_PAIRS=\$(( RRNA_LINES / 4 ))
    POST_PAIRS=\$(( NONRRNA_PAIRS + RRNA_PAIRS ))
    TOTAL_PCT=\$(awk -v r="\${RRNA_PAIRS}" -v p="\${POST_PAIRS}" 'BEGIN { if (p > 0) printf "%.2f", (r / p) * 100.0; else print "0.0" }')
    printf '{"post_complexity_pairs": %s, "nonrrna_pairs": %s, "rrna_pairs": %s, "rrna_total_pct": %s}\\n' "\${POST_PAIRS}" "\${NONRRNA_PAIRS}" "\${RRNA_PAIRS}" "\${TOTAL_PCT}" > "${meta.id}_rrna_deplete_counts.json"
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    cp -L "${r1}" "${meta.id}_nonrrna_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_nonrrna_R2.fastq.gz"
    cp -L "${r1}" "${meta.id}_rrna_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_rrna_R2.fastq.gz"
    if [ ${is_ntc} -eq 1 ]; then
        printf '{"post_complexity_pairs": 40, "nonrrna_pairs": 30, "rrna_pairs": 10, "rrna_total_pct": 25.0}\\n' > "${meta.id}_rrna_deplete_counts.json"
    else
        printf '{"post_complexity_pairs": 4600, "nonrrna_pairs": 3800, "rrna_pairs": 800, "rrna_total_pct": 17.39}\\n' > "${meta.id}_rrna_deplete_counts.json"
    fi
    """
}
