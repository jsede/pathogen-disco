#!/usr/bin/env bash
set -euo pipefail

# Screen contigs against NCBI UniVec_Core -> 12-column UNIVEC_COLS TSV.
CONTIGS=""
UNIVEC_PREFIX=""
THREADS="4"
OUT_TSV=""
STUB_MODE="false"

while [ $# -gt 0 ]; do
    case "$1" in
        --contigs) CONTIGS="$2"; shift 2 ;;
        --univec-prefix) UNIVEC_PREFIX="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --out) OUT_TSV="$2"; shift 2 ;;
        --stub) STUB_MODE="true"; shift 1 ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done

HEADER="qseqid\tqlen\tsseqid\tstitle\tpident\tlength\tqstart\tqend\tsstart\tsend\tevalue\tbitscore"
printf "%b\n" "${HEADER}" > "${OUT_TSV}"

if [ "${STUB_MODE}" = "true" ] || [ ! -s "${CONTIGS}" ] || [ -z "${UNIVEC_PREFIX}" ]; then
    exit 0
fi

if [ ! -e "${UNIVEC_PREFIX}.nhr" ] && [ ! -e "${UNIVEC_PREFIX}.nal" ]; then
    exit 0
fi

DB_TO_USE="${UNIVEC_PREFIX}"
if [ -n "${PBS_JOBFS:-}" ] && [ -d "${PBS_JOBFS}" ]; then
    UNIVEC_DIR="$(dirname "${UNIVEC_PREFIX}")"
    UNIVEC_BASE="$(basename "${UNIVEC_PREFIX}")"
    check_jobfs_headroom.sh "${PBS_JOBFS}" "${UNIVEC_DIR}" 5
    mkdir -p "${PBS_JOBFS}/univec"
    cp -a "${UNIVEC_DIR}/." "${PBS_JOBFS}/univec/"
    DB_TO_USE="${PBS_JOBFS}/univec/${UNIVEC_BASE}"
fi

blastn -task blastn \
    -db "${DB_TO_USE}" \
    -query "${CONTIGS}" \
    -evalue 1e-5 \
    -num_threads "${THREADS}" \
    -outfmt "6 qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore" >> "${OUT_TSV}" || true
