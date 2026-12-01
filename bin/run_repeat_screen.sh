#!/usr/bin/env bash
set -euo pipefail

# Screen contigs against Dfam / host repeat database -> REPEAT_SCREEN_COLS TSV.
CONTIGS=""
REPEAT_FASTA=""
THREADS="4"
OUT_TSV=""
STUB_MODE="false"

while [ $# -gt 0 ]; do
    case "$1" in
        --contigs) CONTIGS="$2"; shift 2 ;;
        --repeat-fasta) REPEAT_FASTA="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --out) OUT_TSV="$2"; shift 2 ;;
        --stub) STUB_MODE="true"; shift 1 ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done

HEADER="contig_id\trepeat_name\trepeat_family\tpident\taligned_bp\tcoverage_pct"
printf "%b\n" "${HEADER}" > "${OUT_TSV}"

if [ "${STUB_MODE}" = "true" ] || [ ! -s "${CONTIGS}" ] || [ -z "${REPEAT_FASTA}" ] || [ ! -s "${REPEAT_FASTA}" ]; then
    exit 0
fi

export TMPDIR="${NXF_TASK_WORKDIR:-${PBS_JOBFS:-/tmp}}"
[ -d "${TMPDIR}" ] || mkdir -p "${TMPDIR}"

minimap2 -x asm20 -t "${THREADS}" "${REPEAT_FASTA}" "${CONTIGS}" > repeat_hits.paf

if [ -s repeat_hits.paf ]; then
    awk -F'\t' '
        BEGIN { OFS="\t" }
        NF >= 11 && $11 > 0 && $2 > 0 {
            pident = ($10 / $11) * 100.0;
            cov_pct = (($4 - $3) / $2) * 100.0;
            if (pident >= 70.0 && $11 >= 50) {
                print $1, $6, "host_repeat", sprintf("%.2f", pident), $11, sprintf("%.2f", cov_pct);
            }
        }
    ' repeat_hits.paf >> "${OUT_TSV}"
fi
