#!/usr/bin/env bash
set -euo pipefail

# Verify $PBS_JOBFS has >= (db_size_kb + headroom_gb * 1048576) available before $PBS_JOBFS staging.
JOBFS_DIR="${1:-}"
SOURCE_PATH="${2:-}"
HEADROOM_GB="${3:-20}"

if [ -z "${JOBFS_DIR}" ] || [ ! -d "${JOBFS_DIR}" ]; then
    exit 0
fi

if [ -z "${SOURCE_PATH}" ] || [ ! -e "${SOURCE_PATH}" ]; then
    exit 0
fi

AVAIL_KB=$(df -Pk "${JOBFS_DIR}" | awk 'NR==2 {print $4}')
DB_KB=$(du -skL "${SOURCE_PATH}" | awk '{print $1}')
HEADROOM_KB=$(( HEADROOM_GB * 1024 * 1024 ))
REQUIRED_KB=$(( DB_KB + HEADROOM_KB ))

if [ "${AVAIL_KB}" -lt "${REQUIRED_KB}" ]; then
    echo "ERROR: Insufficient JOBFS space in ${JOBFS_DIR}: avail=${AVAIL_KB}KB < required=${REQUIRED_KB}KB (db=${DB_KB}KB + headroom=${HEADROOM_KB}KB)" >&2
    exit 1
fi
