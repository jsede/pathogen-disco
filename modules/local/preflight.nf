def resolveProjectGitCommit(projDir, wfCommitId) {
    if (wfCommitId && wfCommitId.toString().trim() && wfCommitId.toString().trim().toLowerCase() != 'unknown') {
        return wfCommitId.toString().trim()
    }
    try {
        def gitDir = new File(projDir.toString(), '.git')
        if (gitDir.isFile()) {
            def ptr = gitDir.getText('UTF-8').trim()
            if (ptr.startsWith('gitdir:')) {
                def rel = ptr.substring(7).trim()
                def cand = new File(rel)
                gitDir = cand.isAbsolute() ? cand : new File(projDir.toString(), rel)
            }
        }
        def headFile = new File(gitDir, 'HEAD')
        if (headFile.isFile()) {
            def headTxt = headFile.getText('UTF-8').trim()
            if (headTxt.startsWith('ref:')) {
                def refName = headTxt.substring(4).trim()
                def refFile = new File(gitDir, refName)
                if (refFile.isFile()) {
                    def sha = refFile.getText('UTF-8').trim()
                    if (sha) return sha
                }
                def packed = new File(gitDir, 'packed-refs')
                if (packed.isFile()) {
                    def matchedSha = packed.readLines('UTF-8').findResult { line ->
                        def t = line.trim()
                        if (!t || t.startsWith('#') || t.startsWith('^')) return null
                        def parts = t.split(/\s+/)
                        return (parts.length >= 2 && parts[1] == refName) ? parts[0] : null
                    }
                    if (matchedSha) return matchedSha
                }
            } else if (headTxt ==~ /^[0-9a-fA-F]{7,64}$/) {
                return headTxt
            }
        }
    } catch (Exception ignored) {
    }
    return ''
}

process PREFLIGHT {
    tag "${effective_mode}:${effective_input_type}"
    label 'process_tiny'
    label 'container_core'

    publishDir "${params.outdir}", pattern: "{preflight_report.json,provenance.json}", mode: 'copy'

    input:
    path samplesheet
    path db_manifest
    path extra_configs
    val run_config_name
    val db_override_name
    val samplesheet_dir_str
    val manifest_dir_str
    val effective_mode
    val effective_input_type
    val effective_host
    val effective_specimen_class
    val effective_stage_core_nt

    output:
    path "preflight_report.json", emit: report
    path "provenance.json"      , emit: provenance
    path "resolved_manifest.json", emit: resolved_manifest
    path "samples_meta.json"    , emit: samples_meta

    script:
    def ext = samplesheet.name.toLowerCase().endsWith('.tsv') ? '.tsv' : '.csv'
    def resolved_sheet = "resolved_samplesheet${ext}"
    def sanitize_run_cfg = (run_config_name && !effective_stage_core_nt)
    def effective_run_cfg = sanitize_run_cfg ? "resolved_run_config.json" : run_config_name
    def run_cfg_flag = effective_run_cfg ? "--run-config '${effective_run_cfg}'" : ""
    def override_flag = db_override_name ? "--db-override '${db_override_name}'" : ""
    def xtalk_flag = params.check_lane_crosstalk ? "--check-lane-crosstalk" : "--no-check-lane-crosstalk"
    def ntc_flag = params.strict_clinical_ntc ? "--strict-clinical-ntc" : "--no-strict-clinical-ntc"
    def stage_flag = effective_stage_core_nt ? "--stage-core-nt-to-jobfs" : ""
    def site_root_arg = params.site_root ? params.site_root.toString() : ""
    def resolved_git_commit = resolveProjectGitCommit(projectDir, workflow.commitId)
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    if [ "${sanitize_run_cfg ? 'true' : 'false'}" = "true" ]; then
        PY_YAML_BIN="python3"
        if ! python3 -c "import yaml" >/dev/null 2>&1; then
            if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/python3" ]; then
                PY_YAML_BIN="${projectDir}/packages/pathogen-disco-core/.venv/bin/python3"
            else
                PY_YAML_BIN=""
            fi
        fi
        if [ -n "\${PY_YAML_BIN}" ]; then
            "\${PY_YAML_BIN}" - "${run_config_name}" "resolved_run_config.json" <<'PYEOF'
import json
import sys
from pathlib import Path
import yaml

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
raw_text = src.read_text(encoding="utf-8")
loaded = yaml.safe_load(raw_text)
if isinstance(loaded, dict):
    loaded["stage_core_nt_to_jobfs"] = False
    dst.write_text(json.dumps(loaded, indent=2) + "\\n", encoding="utf-8")
else:
    dst.write_text(raw_text, encoding="utf-8")
PYEOF
        else
            uv --project "${projectDir}/packages/pathogen-disco-core" run python3 - "${run_config_name}" "resolved_run_config.json" <<'PYEOF'
import json
import sys
from pathlib import Path
import yaml

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
raw_text = src.read_text(encoding="utf-8")
loaded = yaml.safe_load(raw_text)
if isinstance(loaded, dict):
    loaded["stage_core_nt_to_jobfs"] = False
    dst.write_text(json.dumps(loaded, indent=2) + "\\n", encoding="utf-8")
else:
    dst.write_text(raw_text, encoding="utf-8")
PYEOF
        fi
    fi

    prepare_preflight_inputs.py \\
        --samplesheet "${samplesheet}" \\
        --manifest "${db_manifest}" \\
        --launch-dir "${launchDir}" \\
        --project-dir "${projectDir}" \\
        --samplesheet-dir "${samplesheet_dir_str}" \\
        --manifest-dir "${manifest_dir_str}" \\
        --site-root "${site_root_arg}" \\
        --default-batch-id "${params.batch_id}" \\
        --default-mode "${effective_mode}" \\
        --default-input-type "${effective_input_type}" \\
        --default-specimen-class "${effective_specimen_class}" \\
        --default-host "${effective_host}" \\
        --out-samplesheet "${resolved_sheet}" \\
        --out-samples-meta samples_meta.json \\
        --out-site-root resolved_site_root.txt \\
        --out-host resolved_host.txt

    RESOLVED_SITE_ROOT="\$(cat resolved_site_root.txt)"
    RESOLVED_HOST="\$(cat resolved_host.txt)"
    SITE_ROOT_ARGS=()
    if [ -n "\${RESOLVED_SITE_ROOT}" ]; then
        SITE_ROOT_ARGS=(--site-root "\${RESOLVED_SITE_ROOT}")
    fi
    if [ -z "\${PATHOGEN_DISCO_GIT_COMMIT:-}" ]; then
        PATHOGEN_DISCO_GIT_COMMIT="${resolved_git_commit}"
        if [ -z "\${PATHOGEN_DISCO_GIT_COMMIT}" ] && command -v git >/dev/null 2>&1; then
            PATHOGEN_DISCO_GIT_COMMIT="\$(git -C "${projectDir}" rev-parse HEAD 2>/dev/null || true)"
        fi
        export PATHOGEN_DISCO_GIT_COMMIT
    fi

    pathogen-disco preflight \\
        --samplesheet "${resolved_sheet}" \\
        --manifest "${db_manifest}" \\
        ${run_cfg_flag} \\
        ${override_flag} \\
        --mode "${effective_mode}" \\
        --input-type "${effective_input_type}" \\
        --specimen-class "${effective_specimen_class}" \\
        --host "\${RESOLVED_HOST}" \\
        \${SITE_ROOT_ARGS[@]+"\${SITE_ROOT_ARGS[@]}"} \\
        ${xtalk_flag} \\
        ${ntc_flag} \\
        ${stage_flag} \\
        --out preflight_report.json \\
        --provenance-out provenance.json

    python3 -c '
import json
from pathlib import Path
prov = json.loads(Path("provenance.json").read_text(encoding="utf-8"))
Path("resolved_manifest.json").write_text(json.dumps(prov.get("resolved_manifest", {}), indent=2) + "\\n", encoding="utf-8")
'
    """

    stub:
    def ext = samplesheet.name.toLowerCase().endsWith('.tsv') ? '.tsv' : '.csv'
    def resolved_sheet = "resolved_samplesheet${ext}"
    def sanitize_run_cfg = (run_config_name && !effective_stage_core_nt)
    def effective_run_cfg = sanitize_run_cfg ? "resolved_run_config.json" : run_config_name
    def run_cfg_flag = effective_run_cfg ? "--run-config '${effective_run_cfg}'" : ""
    def override_flag = db_override_name ? "--db-override '${db_override_name}'" : ""
    def xtalk_flag = params.check_lane_crosstalk ? "--check-lane-crosstalk" : "--no-check-lane-crosstalk"
    def ntc_flag = params.strict_clinical_ntc ? "--strict-clinical-ntc" : "--no-strict-clinical-ntc"
    def stage_flag = effective_stage_core_nt ? "--stage-core-nt-to-jobfs" : ""
    def site_root_arg = params.site_root ? params.site_root.toString() : ""
    def resolved_git_commit = resolveProjectGitCommit(projectDir, workflow.commitId)
    """
    set -euo pipefail
    if ! command -v pathogen-disco >/dev/null 2>&1; then
        if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/pathogen-disco" ]; then
            export PATH="${projectDir}/packages/pathogen-disco-core/.venv/bin:\$PATH"
        else
            pathogen-disco() {
                uv --project "${projectDir}/packages/pathogen-disco-core" run pathogen-disco "\$@"
            }
            export -f pathogen-disco
        fi
    fi

    if [ "${sanitize_run_cfg ? 'true' : 'false'}" = "true" ]; then
        PY_YAML_BIN="python3"
        if ! python3 -c "import yaml" >/dev/null 2>&1; then
            if [ -x "${projectDir}/packages/pathogen-disco-core/.venv/bin/python3" ]; then
                PY_YAML_BIN="${projectDir}/packages/pathogen-disco-core/.venv/bin/python3"
            else
                PY_YAML_BIN=""
            fi
        fi
        if [ -n "\${PY_YAML_BIN}" ]; then
            "\${PY_YAML_BIN}" - "${run_config_name}" "resolved_run_config.json" <<'PYEOF'
import json
import sys
from pathlib import Path
import yaml

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
raw_text = src.read_text(encoding="utf-8")
loaded = yaml.safe_load(raw_text)
if isinstance(loaded, dict):
    loaded["stage_core_nt_to_jobfs"] = False
    dst.write_text(json.dumps(loaded, indent=2) + "\\n", encoding="utf-8")
else:
    dst.write_text(raw_text, encoding="utf-8")
PYEOF
        else
            uv --project "${projectDir}/packages/pathogen-disco-core" run python3 - "${run_config_name}" "resolved_run_config.json" <<'PYEOF'
import json
import sys
from pathlib import Path
import yaml

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
raw_text = src.read_text(encoding="utf-8")
loaded = yaml.safe_load(raw_text)
if isinstance(loaded, dict):
    loaded["stage_core_nt_to_jobfs"] = False
    dst.write_text(json.dumps(loaded, indent=2) + "\\n", encoding="utf-8")
else:
    dst.write_text(raw_text, encoding="utf-8")
PYEOF
        fi
    fi

    prepare_preflight_inputs.py \\
        --samplesheet "${samplesheet}" \\
        --manifest "${db_manifest}" \\
        --launch-dir "${launchDir}" \\
        --project-dir "${projectDir}" \\
        --samplesheet-dir "${samplesheet_dir_str}" \\
        --manifest-dir "${manifest_dir_str}" \\
        --site-root "${site_root_arg}" \\
        --default-batch-id "${params.batch_id}" \\
        --default-mode "${effective_mode}" \\
        --default-input-type "${effective_input_type}" \\
        --default-specimen-class "${effective_specimen_class}" \\
        --default-host "${effective_host}" \\
        --out-samplesheet "${resolved_sheet}" \\
        --out-samples-meta samples_meta.json \\
        --out-site-root resolved_site_root.txt \\
        --out-host resolved_host.txt

    RESOLVED_SITE_ROOT="\$(cat resolved_site_root.txt)"
    RESOLVED_HOST="\$(cat resolved_host.txt)"
    SITE_ROOT_ARGS=()
    if [ -n "\${RESOLVED_SITE_ROOT}" ]; then
        SITE_ROOT_ARGS=(--site-root "\${RESOLVED_SITE_ROOT}")
    fi
    if [ -z "\${PATHOGEN_DISCO_GIT_COMMIT:-}" ]; then
        PATHOGEN_DISCO_GIT_COMMIT="${resolved_git_commit}"
        if [ -z "\${PATHOGEN_DISCO_GIT_COMMIT}" ] && command -v git >/dev/null 2>&1; then
            PATHOGEN_DISCO_GIT_COMMIT="\$(git -C "${projectDir}" rev-parse HEAD 2>/dev/null || true)"
        fi
        export PATHOGEN_DISCO_GIT_COMMIT
    fi

    pathogen-disco preflight \\
        --samplesheet "${resolved_sheet}" \\
        --manifest "${db_manifest}" \\
        ${run_cfg_flag} \\
        ${override_flag} \\
        --mode "${effective_mode}" \\
        --input-type "${effective_input_type}" \\
        --specimen-class "${effective_specimen_class}" \\
        --host "\${RESOLVED_HOST}" \\
        \${SITE_ROOT_ARGS[@]+"\${SITE_ROOT_ARGS[@]}"} \\
        ${xtalk_flag} \\
        ${ntc_flag} \\
        ${stage_flag} \\
        --out preflight_report.json \\
        --provenance-out provenance.json

    python3 -c '
import json
from pathlib import Path
prov = json.loads(Path("provenance.json").read_text(encoding="utf-8"))
Path("resolved_manifest.json").write_text(json.dumps(prov.get("resolved_manifest", {}), indent=2) + "\\n", encoding="utf-8")
'
    """
}
