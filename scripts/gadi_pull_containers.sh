#!/usr/bin/env bash
set -euo pipefail

# Provision all 6 pathogen-disco v2.0 Singularity (.sif) containers offline
# on NCI Gadi (run from gadi-login-01, which has outbound internet access).
# Keeps $HOME clean of Singularity/Apptainer OCI caches and temp files.

SCRIPT_NAME="$(basename "$0")"
USER_NAME="${USER:-$(id -un)}"
ROLES=(qc assemble kmer rrna align core)

CACHE_DIR="${NXF_SINGULARITY_CACHEDIR:-/scratch/on47/${USER_NAME}/nxf_singularity_cache}"
REGISTRY="${PD_CONTAINER_REGISTRY:-ghcr.io/jsede}"
TAG="${PD_CONTAINER_TAG:-2.0.0}"
CORE_TAG="${PD_CORE_CONTAINER_TAG:-2.0.1}"
SINGULARITY_MODULE="${PD_SINGULARITY_MODULE:-singularity}"
ALLOW_HOME="${PD_ALLOW_HOME_CACHE:-false}"
FORCE="false"
DRY_RUN="false"
CLEAN_TMP="false"
TMP_ROOT=""

usage() {
  cat <<EOF
Usage: ${SCRIPT_NAME} [OPTIONS]

Pull all 6 pathogen-disco v2.0 linux/amd64 OCI images into an offline Singularity
cache directory on NCI Gadi (/scratch/on47/\$USER/nxf_singularity_cache by default)
with Nextflow (.img) and preflight (<role>.sif) relative symlinks.

Options:
  --cache-dir <dir>    Target Singularity .sif/.img cache directory
                       (default: \$NXF_SINGULARITY_CACHEDIR or /scratch/on47/\$USER/nxf_singularity_cache)
  --registry <reg>     Container registry prefix (default: ${REGISTRY})
  --tag <tag>          Bio-container image tag for qc/assemble/kmer/rrna/align (default: ${TAG})
  --core-tag <tag>     Core container image tag for core (default: ${CORE_TAG})
  --force              Re-pull and overwrite existing non-empty .sif files
  --dry-run            Print planned directories, env vars, pulls, and symlinks without modifying files
  --clean-tmp          Remove temporary Singularity OCI cache/tmp subdirs after pulling
  --allow-home         Explicitly allow cache/tmp paths under \$HOME (not recommended on Gadi)
  -h, --help           Show this help message and exit
EOF
}

die() {
  echo "ERROR: $*" >&2
  exit 1
}

require_arg() {
  local opt="$1"
  local remaining="$2"
  if [[ "${remaining}" -lt 2 ]]; then
    die "Option ${opt} requires an argument."
  fi
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cache-dir)
      require_arg "$1" "$#"
      CACHE_DIR="$2"
      shift 2
      ;;
    --registry)
      require_arg "$1" "$#"
      REGISTRY="$2"
      shift 2
      ;;
    --tag)
      require_arg "$1" "$#"
      TAG="$2"
      shift 2
      ;;
    --core-tag)
      require_arg "$1" "$#"
      CORE_TAG="$2"
      shift 2
      ;;
    --force)
      FORCE="true"
      shift
      ;;
    --dry-run)
      DRY_RUN="true"
      shift
      ;;
    --clean-tmp)
      CLEAN_TMP="true"
      shift
      ;;
    --allow-home)
      ALLOW_HOME="true"
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      die "Unknown option: $1 (use --help for usage)"
      ;;
  esac
done

REGISTRY="${REGISTRY%/}"
CACHE_DIR="${CACHE_DIR%/}"
[[ -n "${CACHE_DIR}" ]] || die "CACHE_DIR must not be empty."
[[ -n "${REGISTRY}" ]] || die "REGISTRY must not be empty."
[[ -n "${TAG}" ]] || die "TAG must not be empty."
[[ -n "${CORE_TAG}" ]] || die "CORE_TAG must not be empty."

if [[ -n "${PD_SINGULARITY_TMP_ROOT:-}" ]]; then
  TMP_ROOT="${PD_SINGULARITY_TMP_ROOT%/}"
elif [[ "${CACHE_DIR}" == "/scratch/on47/${USER_NAME}"* ]]; then
  TMP_ROOT="/scratch/on47/${USER_NAME}/singularity_tmp"
else
  TMP_ROOT="${CACHE_DIR}/.singularity_tmp"
fi

check_off_home() {
  local label="$1"
  local path_val="$2"
  local home_norm="${HOME:-}"
  home_norm="${home_norm%/}"
  if [[ "${ALLOW_HOME}" == "true" || "${ALLOW_HOME}" == "1" ]]; then
    return 0
  fi
  if [[ -n "${home_norm}" && ( "${path_val}" == "${home_norm}" || "${path_val}" == "${home_norm}/"* ) ]]; then
    die "${label} (${path_val}) is inside \$HOME (${home_norm}), which risks exhausting Gadi's 10 GB \$HOME quota. Use /scratch/on47/${USER_NAME}/... or pass --allow-home to override."
  fi
}

check_off_home "Cache directory" "${CACHE_DIR}"
check_off_home "Singularity temp root" "${TMP_ROOT}"

# Redirect all Singularity/Apptainer/Nextflow cache & temp directories off $HOME,
# separating internal OCI blob/squashfs staging (${TMP_ROOT}) from final .sif/.img (${CACHE_DIR}).
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export SINGULARITY_CACHEDIR="${TMP_ROOT}/cache"
export APPTAINER_CACHEDIR="${TMP_ROOT}/cache"
export SINGULARITY_TMPDIR="${TMP_ROOT}/tmp"
export APPTAINER_TMPDIR="${TMP_ROOT}/tmp"
export TMPDIR="${TMP_ROOT}/tmp"

ACTIVE_PART_FILES=()
cleanup() {
  local part
  for part in "${ACTIVE_PART_FILES[@]:-}"; do
    if [[ -n "${part}" && -e "${part}" ]]; then
      rm -f "${part}"
    fi
  done
}
trap cleanup EXIT

ensure_singularity() {
  if command -v singularity >/dev/null 2>&1; then
    return 0
  fi
  if [[ "${DRY_RUN}" == "true" ]]; then
    echo "[DRY-RUN] singularity not currently on PATH; on Gadi would run: module load ${SINGULARITY_MODULE}"
    return 0
  fi
  if ! command -v module >/dev/null 2>&1 && [[ -r /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
  fi
  if command -v module >/dev/null 2>&1 || type module >/dev/null 2>&1; then
    module load "${SINGULARITY_MODULE}"
  fi
  command -v singularity >/dev/null 2>&1 || die "singularity command not found (even after attempting 'module load ${SINGULARITY_MODULE}')."
}

compute_sha256() {
  local target_file="$1"
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "${target_file}" | awk '{print $1}'
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "${target_file}" | awk '{print $1}'
  else
    die "Neither sha256sum nor shasum is available to verify container digests."
  fi
}

echo "=== pathogen-disco Gadi Singularity Container Provisioner ==="
echo "Registry:                ${REGISTRY}"
echo "Tag (bio-containers):    ${TAG}"
echo "Core tag:                ${CORE_TAG}"
echo "NXF_SINGULARITY_CACHEDIR:${NXF_SINGULARITY_CACHEDIR}"
echo "SINGULARITY_CACHEDIR:    ${SINGULARITY_CACHEDIR}"
echo "SINGULARITY_TMPDIR:      ${SINGULARITY_TMPDIR}"
echo "Dry-run:                 ${DRY_RUN}"
echo "Force overwrite:         ${FORCE}"
echo ""

ensure_singularity

if [[ "${DRY_RUN}" == "true" ]]; then
  echo "[DRY-RUN] mkdir -p \"${CACHE_DIR}\" \"${SINGULARITY_CACHEDIR}\" \"${SINGULARITY_TMPDIR}\""
else
  mkdir -p "${CACHE_DIR}" "${SINGULARITY_CACHEDIR}" "${SINGULARITY_TMPDIR}"
fi

dashed_registry="${REGISTRY//\//-}"
dashed_registry="${dashed_registry//:/-}"

sha_tmp=""
if [[ "${DRY_RUN}" != "true" ]]; then
  sha_tmp="${CACHE_DIR}/.containers.sha256.tmp.$$"
  : > "${sha_tmp}"
fi

for role in "${ROLES[@]}"; do
  role_tag="${TAG}"
  if [[ "${role}" == "core" ]]; then
    role_tag="${CORE_TAG}"
  fi
  role_dashed_tag="${role_tag//\//-}"
  role_dashed_tag="${role_dashed_tag//:/-}"

  image_uri="docker://${REGISTRY}/pathogen-disco-${role}:${role_tag}"
  sif_name="${dashed_registry}-pathogen-disco-${role}-${role_dashed_tag}.sif"
  img_name="${dashed_registry}-pathogen-disco-${role}-${role_dashed_tag}.img"
  role_sif_name="${role}.sif"
  named_sif_name="pathogen-disco-${role}.sif"

  target_sif="${CACHE_DIR}/${sif_name}"
  part_sif="${CACHE_DIR}/.${sif_name}.part.$$.sif"

  if [[ "${DRY_RUN}" == "true" ]]; then
    if [[ -s "${target_sif}" && "${FORCE}" != "true" ]]; then
      echo "[DRY-RUN] SKIP pull (exists and non-empty): ${target_sif}"
    else
      echo "[DRY-RUN] singularity pull --force \"${part_sif}\" \"${image_uri}\" && mv -f \"${part_sif}\" \"${target_sif}\""
    fi
    echo "[DRY-RUN] (cd \"${CACHE_DIR}\" && ln -sfn \"${sif_name}\" \"${img_name}\" && ln -sfn \"${sif_name}\" \"${role_sif_name}\" && ln -sfn \"${sif_name}\" \"${named_sif_name}\")"
    continue
  fi

  if [[ -s "${target_sif}" && "${FORCE}" != "true" ]]; then
    echo "[SKIP] ${sif_name} already exists and is non-empty (use --force to re-pull)."
  else
    echo "[PULL] ${image_uri} -> ${target_sif}"
    ACTIVE_PART_FILES+=("${part_sif}")
    singularity pull --force "${part_sif}" "${image_uri}"
    [[ -s "${part_sif}" ]] || die "Pulled image is missing or empty: ${part_sif}"
    mv -f "${part_sif}" "${target_sif}"
  fi

  (
    cd "${CACHE_DIR}"
    ln -sfn "${sif_name}" "${img_name}"
    ln -sfn "${sif_name}" "${role_sif_name}"
    ln -sfn "${sif_name}" "${named_sif_name}"
  )

  for link_name in "${sif_name}" "${img_name}" "${role_sif_name}" "${named_sif_name}"; do
    [[ -s "${CACHE_DIR}/${link_name}" ]] || die "Expected container path missing or empty: ${CACHE_DIR}/${link_name}"
  done

  digest="$(compute_sha256 "${target_sif}")"
  printf "%s  %s\n" "${digest}" "${sif_name}" >> "${sha_tmp}"
done

if [[ "${DRY_RUN}" == "true" ]]; then
  if [[ "${CLEAN_TMP}" == "true" ]]; then
    echo "[DRY-RUN] rm -rf \"${SINGULARITY_CACHEDIR}\" \"${SINGULARITY_TMPDIR}\""
  fi
  echo ""
  echo "[DRY-RUN] Completed plan for ${#ROLES[@]} containers (no files modified)."
  exit 0
fi

mv -f "${sha_tmp}" "${CACHE_DIR}/containers.sha256"

if [[ "${CLEAN_TMP}" == "true" ]]; then
  echo "[CLEAN] Removing Singularity temp/OCI cache under ${TMP_ROOT}"
  rm -rf "${SINGULARITY_CACHEDIR}" "${SINGULARITY_TMPDIR}"
fi

echo ""
echo "=== Verification & SHA256 Summary (${CACHE_DIR}/containers.sha256) ==="
cat "${CACHE_DIR}/containers.sha256"
echo "All ${#ROLES[@]} containers provisioned successfully."
