process FASTP_AND_COMPLEXITY {
    tag "${meta.id}"
    label 'process_low'
    label 'container_qc'

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_qc_R1.fastq.gz"), path("${meta.id}_qc_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}_fastp.json")                                       , emit: fastp_json

    script:
    def dedup_flag = (meta.input_type == 'dna') ? '--dedup' : ''
    """
    set -euo pipefail
    fastp \\
        -i "${r1}" \\
        -I "${r2}" \\
        -o "${meta.id}_fastp_R1.fastq.gz" \\
        -O "${meta.id}_fastp_R2.fastq.gz" \\
        ${dedup_flag} \\
        --detect_adapter_for_pe \\
        --trim_poly_x \\
        --length_required 50 \\
        --thread ${task.cpus} \\
        --json "${meta.id}_fastp.json" \\
        --html "${meta.id}_fastp.html"

    bbduk.sh \\
        in1="${meta.id}_fastp_R1.fastq.gz" \\
        in2="${meta.id}_fastp_R2.fastq.gz" \\
        out1="${meta.id}_qc_R1.fastq.gz" \\
        out2="${meta.id}_qc_R2.fastq.gz" \\
        entropy=0.7 \\
        entropywindow=50 \\
        entropyk=5 \\
        threads=${task.cpus}
    """

    stub:
    def is_ntc = meta.is_negative_control ? 'true' : 'false'
    def dedup_note = (meta.input_type == 'dna') ? '--dedup' : 'no_dedup'
    """
    set -euo pipefail
    # Mode gate: ${dedup_note}
    cp -L "${r1}" "${meta.id}_qc_R1.fastq.gz"
    cp -L "${r2}" "${meta.id}_qc_R2.fastq.gz"
    python3 -c '
import json
from pathlib import Path
is_ntc = "${is_ntc}" == "true"
raw_reads = 100 if is_ntc else 10000
after_reads = 80 if is_ntc else 9200
payload = {
    "summary": {
        "before_filtering": {"total_reads": raw_reads, "total_bases": raw_reads * 150, "q30_rate": 0.94},
        "after_filtering": {"total_reads": after_reads, "total_bases": after_reads * 148, "q30_rate": 0.96}
    },
    "filtering_result": {"passed_filter_reads": after_reads, "low_quality_reads": 10, "too_short_reads": 10}
}
Path("${meta.id}_fastp.json").write_text(json.dumps(payload, indent=2) + "\\n", encoding="utf-8")
'
    """
}
