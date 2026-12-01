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

export TMPDIR="${NXF_TASK_WORKDIR:-${PBS_JOBFS:-/tmp}}"
[ -d "${TMPDIR}" ] || mkdir -p "${TMPDIR}"
DB_TO_USE="${UNIVEC_PREFIX}"
JOBFS_ROOT="${PBS_JOBFS:-${NXF_TASK_WORKDIR:-}}"
if [ -n "${JOBFS_ROOT}" ] && [ -d "${JOBFS_ROOT}" ]; then
    UNIVEC_DIR="$(dirname "${UNIVEC_PREFIX}")"
    UNIVEC_BASE="$(basename "${UNIVEC_PREFIX}")"
    if command -v check_jobfs_headroom.sh >/dev/null 2>&1; then
        check_jobfs_headroom.sh "${JOBFS_ROOT}" "${UNIVEC_DIR}" 5
    elif [ -x "$(dirname "$0")/check_jobfs_headroom.sh" ]; then
        "$(dirname "$0")/check_jobfs_headroom.sh" "${JOBFS_ROOT}" "${UNIVEC_DIR}" 5
    fi
    mkdir -p "${JOBFS_ROOT}/univec"
    cp -a "${UNIVEC_DIR}/." "${JOBFS_ROOT}/univec/"
    DB_TO_USE="${JOBFS_ROOT}/univec/${UNIVEC_BASE}"
fi

blastn -task blastn \
    -db "${DB_TO_USE}" \
    -query "${CONTIGS}" \
    -evalue 1e-5 \
    -num_threads "${THREADS}" \
    -outfmt "6 qseqid qlen sseqid stitle pident length qstart qend sstart send evalue bitscore" >> "${OUT_TSV}"
