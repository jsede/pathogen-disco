process KRAKEN2_RRNA {
    tag "${meta.id}"
    label 'process_medium'
    label 'container_kmer'

    input:
    tuple val(meta), path(rrna_r1), path(rrna_r2), path(counts_json)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}_rrna_stats.json"), emit: rrna_stats

    script:
    def silva_db = manifest_map?.databases?.kraken2_silva?.path ?: ''
    """
    set -euo pipefail
    NONRRNA_PAIRS=\$(gawk -F'[:,}]' '{for(i=1;i<=NF;i++) if(\$i ~ /nonrrna_pairs/) print \$(i+1)+0}' "${counts_json}" | head -n1)
    RRNA_PAIRS=\$(gawk -F'[:,}]' '{for(i=1;i<=NF;i++) if(\$i ~ /rrna_pairs/) print \$(i+1)+0}' "${counts_json}" | head -n1)
    POST_PAIRS=\$(( NONRRNA_PAIRS + RRNA_PAIRS ))

    HOST_PCT=0.0
    BAC_PCT=0.0
    EUK_PCT=0.0
    OTHER_PCT=0.0

    if [ -n "${silva_db}" ] && [ -e "${silva_db}/hash.k2d" ] && [ "\${RRNA_PAIRS}" -gt 0 ]; then
        kraken2 --db "${silva_db}" --threads ${task.cpus} --paired "${rrna_r1}" "${rrna_r2}" --report "${meta.id}_silva_report.tsv" --output /dev/null
        HOST_PCT=\$(gawk -F'\\t' '\$6 ~ /Mammalia|Chordata|Homo|Aves/ {v+=\$1} END {printf "%.2f", v+0}' "${meta.id}_silva_report.tsv")
        BAC_PCT=\$(gawk -F'\\t' '\$6 ~ /Bacteria/ {v+=\$1} END {printf "%.2f", v+0}' "${meta.id}_silva_report.tsv")
        EUK_PCT=\$(gawk -F'\\t' '\$6 ~ /Fungi|Alveolata|Stramenopiles/ {v+=\$1} END {printf "%.2f", v+0}' "${meta.id}_silva_report.tsv")
    fi

    TOTAL_PCT=\$(gawk -v r="\${RRNA_PAIRS}" -v p="\${POST_PAIRS}" 'BEGIN { if (p > 0) printf "%.2f", (r / p) * 100.0; else print "0.0" }')
    cat <<EOF > "${meta.id}_rrna_stats.json"
{
  "post_complexity_pairs": \${POST_PAIRS},
  "rrna_pairs": \${RRNA_PAIRS},
  "nonrrna_pairs": \${NONRRNA_PAIRS},
  "rrna_total_pct": \${TOTAL_PCT},
  "rrna_host_pct": \${HOST_PCT},
  "rrna_bacterial_pct": \${BAC_PCT},
  "rrna_euk_microbial_pct": \${EUK_PCT},
  "rrna_other_pct": \${OTHER_PCT}
}
EOF
    """

    stub:
    def is_ntc = meta.is_negative_control ? 1 : 0
    """
    set -euo pipefail
    if [ ${is_ntc} -eq 1 ]; then
        cat <<EOF > "${meta.id}_rrna_stats.json"
{
  "post_complexity_pairs": 40,
  "rrna_pairs": 10,
  "nonrrna_pairs": 30,
  "rrna_total_pct": 25.0,
  "rrna_host_pct": 20.0,
  "rrna_bacterial_pct": 5.0,
  "rrna_euk_microbial_pct": 0.0,
  "rrna_other_pct": 0.0
}
EOF
    else
        cat <<EOF > "${meta.id}_rrna_stats.json"
{
  "post_complexity_pairs": 4600,
  "rrna_pairs": 800,
  "nonrrna_pairs": 3800,
  "rrna_total_pct": 17.39,
  "rrna_host_pct": 15.0,
  "rrna_bacterial_pct": 2.39,
  "rrna_euk_microbial_pct": 0.0,
  "rrna_other_pct": 0.0
}
EOF
    fi
    """
}
