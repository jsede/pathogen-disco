#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO_ROOT}"

export NXF_ANSI_LOG=false
export NXF_DISABLE_CHECK_LATEST=true

if [[ "${1:-}" == "--self-check" ]]; then
    shift
    exec uv --project packages/pathogen-disco-core run pytest tests/e2e_phase1b -m self_check -v "$@"
elif [[ "${1:-}" == "--collect" ]]; then
    shift
    exec uv --project packages/pathogen-disco-core run pytest tests/e2e_phase1b --collect-only -q "$@"
else
    exec uv --project packages/pathogen-disco-core run pytest tests/e2e_phase1b -v "$@"
fi
