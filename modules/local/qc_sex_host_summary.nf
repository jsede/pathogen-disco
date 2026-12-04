def normQcHostName(String s) {
    return s.trim().toLowerCase().replace('_', ' ')
}

def findQcHostByName(Map hostsMap, String candidate) {
    if (!candidate) return null
    def exact = hostsMap.find { k, v -> k.toString() == candidate }
    if (exact) return exact
    def targetNorm = normQcHostName(candidate)
    return hostsMap.find { k, v -> normQcHostName(k.toString()) == targetNorm }
}

def resolveQcHostEntry(Map manifestMap, Map meta, def defaultHost) {
    def hostsMap = (manifestMap?.hosts instanceof Map) ? manifestMap.hosts : [:]
    def rawMetaHost = (meta?.declared_host_name ?: '').toString().trim()
    def entry = findQcHostByName(hostsMap, rawMetaHost)
    if (!entry && meta?.declared_host_taxid != null) {
        def targetTaxid = meta.declared_host_taxid.toString().trim()
        entry = hostsMap.find { k, v -> v?.host_taxid != null && v.host_taxid.toString().trim() == targetTaxid }
    }
    if (!entry && !rawMetaHost) {
        entry = findQcHostByName(hostsMap, (defaultHost ?: '').toString().trim())
    }
    return entry
}

process QC_SEX_AND_HOST_SUMMARY {
    tag "${meta.id}:${meta.declared_host_name}"
    label 'process_low'
    label 'container_core'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(meta), path(fastp_json), path(rrna_stats_files), path(spikein_json_files), path(metacoxi_pileup), path(host_pileup), path(nonhost_counts_json), path(handler_rpm_files)
    val manifest_sha256
    path resolved_manifest
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.host_qc.json")        , emit: host_qc
    tuple val(meta), path("${meta.id}.metacoxi_summary.tsv"), emit: metacoxi_tsv
    tuple val(meta), path("${meta.id}.sex_check.tsv")       , emit: sex_tsv
    tuple val(meta), path("${meta.id}.sample_context.json") , emit: sample_ctx

    script:
    def resolved_entry = resolveQcHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def raw_meta_host = (meta.declared_host_name ?: '').toString().trim()
    def host_key = resolved_entry ? resolved_entry.key.toString() : (raw_meta_host ?: (params.host ?: '').toString().trim())
    def host_entry = resolved_entry ? resolved_entry.value : null
    def sex_system = host_entry?.sex_system ?: ''
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def metacoxi_meta = manifest_map?.databases?.metacoxi?.taxonomy_tsv ?: ''
    def rrna_flag = (meta.input_type == 'rna' && rrna_stats_files) ? "--rrna-stats '${rrna_stats_files}'" : ""
    def sex_flag = (meta.declared_sex && meta.declared_sex != 'Unknown') ? "--declared-sex '${meta.declared_sex}'" : ""
    def ntc_flag = meta.is_negative_control ? "--is-negative-control" : ""
    def pos_ctrl_flag = meta.is_positive_control ? "--is-positive-control" : ""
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

    TAXDUMP_ARG=()
    if [ -n "${taxdump_dir}" ] && [ -d "${taxdump_dir}" ]; then
        TAXDUMP_ARG=(--taxdump-dir "${taxdump_dir}")
    fi
    MC_META_ARG=()
    if [ -n "${metacoxi_meta}" ] && [ -f "${metacoxi_meta}" ]; then
        MC_META_ARG=(--metacoxi-metadata "${metacoxi_meta}")
    fi

    python3 -c '
import json
from pathlib import Path

fastp = json.loads(Path("${fastp_json}").read_text(encoding="utf-8"))
spike_path = "${spikein_json_files}"
spike = json.loads(Path(spike_path).read_text(encoding="utf-8")) if (spike_path and Path(spike_path).exists()) else {}
nh = json.loads(Path("${nonhost_counts_json}").read_text(encoding="utf-8"))
handler_rpm = 0.0
handler_path = "${handler_rpm_files}"
if handler_path and Path(handler_path).exists():
    handler_rpm = float(json.loads(Path(handler_path).read_text(encoding="utf-8")).get("human_handler_reads_rpm", 0.0))

manifest_obj = json.loads(Path("${resolved_manifest}").read_text(encoding="utf-8"))
dbs = manifest_obj.get("databases") if isinstance(manifest_obj, dict) else {}
dbs = dbs if isinstance(dbs, dict) else {}
opt_specs = [
    ("SPIKEIN_SCREEN_SKIPPED_NO_DB", ("phix174_ercc92", "spikein"), ("bowtie2_prefix", "path", "db_prefix")),
    ("KRAKEN2_RRNA_SKIPPED_NO_DB", ("kraken2_silva", "kraken2_rrna"), ("path",)),
    ("AMRFINDER_SKIPPED_NO_DB", ("amrfinder",), ("path",)),
    ("UNIVEC_SCREEN_SKIPPED_NO_DB", ("univec",), ("fasta_prefix", "bowtie2_prefix", "path", "db_prefix")),
    ("REPEAT_SCREEN_SKIPPED_NO_DB", ("dfam_repeats", "repeat_screen"), ("dfam_host_repeats_fasta", "host_class_proteins_dmnd", "path")),
]
skipped_optional_dbs = []
for flag, keys, fields in opt_specs:
    found = False
    for k in keys:
        entry = dbs.get(k)
        if isinstance(entry, dict):
            has_field = any(isinstance(entry.get(f), str) and entry.get(f, "").strip() for f in fields)
            has_refs = isinstance(entry.get("refs"), list) and any(isinstance(r, str) and r.strip() for r in entry["refs"])
            if has_field or has_refs:
                found = True
                break
    if not found:
        skipped_optional_dbs.append(flag)

raw_reads = int(fastp.get("summary", {}).get("before_filtering", {}).get("total_reads", 0))
raw_pairs = max(0, raw_reads // 2)
after_reads = int(fastp.get("summary", {}).get("after_filtering", {}).get("total_reads", 0))
post_fastp_pairs = min(raw_pairs, max(0, after_reads // 2)) if after_reads > 0 else None
nonhost_pairs = min(raw_pairs, max(0, int(nh.get("nonhost_read_pairs", 0))))
phix = int(spike.get("phix_removed", 0))
ercc = int(spike.get("ercc_removed", 0))

Path("qc_params.json").write_text(json.dumps({
    "raw_read_pairs": raw_pairs,
    "post_fastp_read_pairs": post_fastp_pairs,
    "nonhost_read_pairs": nonhost_pairs,
    "phix_removed": phix,
    "ercc_removed": ercc,
    "handler_rpm": handler_rpm,
}), encoding="utf-8")

ctx = {
    "sample_id": "${meta.id}",
    "batch_id": "${meta.batch_id}",
    "mode": "${meta.mode}",
    "input_type": "${meta.input_type}",
    "specimen_class": "${meta.specimen_class}",
    "declared_host_name": "${host_key}",
    "declared_host_taxid": ${meta.declared_host_taxid != null ? meta.declared_host_taxid : 'None'},
    "declared_sex": "${meta.declared_sex ?: 'Unknown'}",
    "sex_system": "${sex_system}" or None,
    "flowcell_lane": "${meta.flowcell_lane ?: ''}" or None,
    "i7_index": "${meta.i7_index ?: ''}" or None,
    "i5_index": "${meta.i5_index ?: ''}" or None,
    "is_negative_control": ${meta.is_negative_control ? 'True' : 'False'},
    "is_positive_control": ${meta.is_positive_control ? 'True' : 'False'},
    "input_dna_rna_ng_ul": ${meta.input_dna_rna_ng_ul != null ? meta.input_dna_rna_ng_ul : 'None'},
    "read_layout": "${meta.read_layout ?: 'paired_end'}",
    "raw_read_pairs": raw_pairs,
    "post_fastp_read_pairs": post_fastp_pairs,
    "nonhost_read_pairs": nonhost_pairs,
    "skipped_optional_dbs": skipped_optional_dbs,
}
Path("${meta.id}.sample_context.json").write_text(json.dumps(ctx, indent=2) + "\\n", encoding="utf-8")
'

    PHIX_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['phix_removed'])")
    ERCC_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['ercc_removed'])")
    RPM_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['handler_rpm'])")

    pathogen-disco qc-host \\
        --sample-id "${meta.id}" \\
        --mode "${meta.mode}" \\
        --input-type "${meta.input_type}" \\
        --manifest "${resolved_manifest}" \\
        --host "${host_key}" \\
        --metacoxi-pileup "${metacoxi_pileup}" \\
        \${MC_META_ARG[@]+"\${MC_META_ARG[@]}"} \\
        --host-pileup "${host_pileup}" \\
        --fastp-json "${fastp_json}" \\
        ${rrna_flag} \\
        \${TAXDUMP_ARG[@]+"\${TAXDUMP_ARG[@]}"} \\
        ${sex_flag} \\
        ${ntc_flag} \\
        ${pos_ctrl_flag} \\
        --phix-removed "\${PHIX_VAL}" \\
        --ercc-removed "\${ERCC_VAL}" \\
        --human-handler-reads-rpm "\${RPM_VAL}" \\
        --out-qc-json "${meta.id}.host_qc.json" \\
        --out-metacoxi-tsv "${meta.id}.metacoxi_summary.tsv" \\
        --out-sex-tsv "${meta.id}.sex_check.tsv"
    """

    stub:
    def resolved_entry = resolveQcHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def raw_meta_host = (meta.declared_host_name ?: '').toString().trim()
    def host_key = resolved_entry ? resolved_entry.key.toString() : (raw_meta_host ?: (params.host ?: '').toString().trim())
    def host_entry = resolved_entry ? resolved_entry.value : null
    def sex_system = host_entry?.sex_system ?: ''
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def metacoxi_meta = manifest_map?.databases?.metacoxi?.taxonomy_tsv ?: ''
    def rrna_flag = (meta.input_type == 'rna' && rrna_stats_files) ? "--rrna-stats '${rrna_stats_files}'" : ""
    def sex_flag = (meta.declared_sex && meta.declared_sex != 'Unknown') ? "--declared-sex '${meta.declared_sex}'" : ""
    def ntc_flag = meta.is_negative_control ? "--is-negative-control" : ""
    def pos_ctrl_flag = meta.is_positive_control ? "--is-positive-control" : ""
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

    TAXDUMP_ARG=()
    if [ -n "${taxdump_dir}" ] && [ -d "${taxdump_dir}" ]; then
        TAXDUMP_ARG=(--taxdump-dir "${taxdump_dir}")
    fi
    MC_META_ARG=()
    if [ -n "${metacoxi_meta}" ] && [ -f "${metacoxi_meta}" ]; then
        MC_META_ARG=(--metacoxi-metadata "${metacoxi_meta}")
    fi

    python3 -c '
import json
from pathlib import Path

fastp = json.loads(Path("${fastp_json}").read_text(encoding="utf-8"))
spike_path = "${spikein_json_files}"
spike = json.loads(Path(spike_path).read_text(encoding="utf-8")) if (spike_path and Path(spike_path).exists()) else {}
nh = json.loads(Path("${nonhost_counts_json}").read_text(encoding="utf-8"))
handler_rpm = 0.0
handler_path = "${handler_rpm_files}"
if handler_path and Path(handler_path).exists():
    handler_rpm = float(json.loads(Path(handler_path).read_text(encoding="utf-8")).get("human_handler_reads_rpm", 0.0))

manifest_obj = json.loads(Path("${resolved_manifest}").read_text(encoding="utf-8"))
dbs = manifest_obj.get("databases") if isinstance(manifest_obj, dict) else {}
dbs = dbs if isinstance(dbs, dict) else {}
opt_specs = [
    ("SPIKEIN_SCREEN_SKIPPED_NO_DB", ("phix174_ercc92", "spikein"), ("bowtie2_prefix", "path", "db_prefix")),
    ("KRAKEN2_RRNA_SKIPPED_NO_DB", ("kraken2_silva", "kraken2_rrna"), ("path",)),
    ("AMRFINDER_SKIPPED_NO_DB", ("amrfinder",), ("path",)),
    ("UNIVEC_SCREEN_SKIPPED_NO_DB", ("univec",), ("fasta_prefix", "bowtie2_prefix", "path", "db_prefix")),
    ("REPEAT_SCREEN_SKIPPED_NO_DB", ("dfam_repeats", "repeat_screen"), ("dfam_host_repeats_fasta", "host_class_proteins_dmnd", "path")),
]
skipped_optional_dbs = []
for flag, keys, fields in opt_specs:
    found = False
    for k in keys:
        entry = dbs.get(k)
        if isinstance(entry, dict):
            has_field = any(isinstance(entry.get(f), str) and entry.get(f, "").strip() for f in fields)
            has_refs = isinstance(entry.get("refs"), list) and any(isinstance(r, str) and r.strip() for r in entry["refs"])
            if has_field or has_refs:
                found = True
                break
    if not found:
        skipped_optional_dbs.append(flag)

raw_reads = int(fastp.get("summary", {}).get("before_filtering", {}).get("total_reads", 0))
raw_pairs = max(0, raw_reads // 2)
after_reads = int(fastp.get("summary", {}).get("after_filtering", {}).get("total_reads", 0))
post_fastp_pairs = min(raw_pairs, max(0, after_reads // 2)) if after_reads > 0 else None
nonhost_pairs = min(raw_pairs, max(0, int(nh.get("nonhost_read_pairs", 0))))
phix = int(spike.get("phix_removed", 0))
ercc = int(spike.get("ercc_removed", 0))

Path("qc_params.json").write_text(json.dumps({
    "raw_read_pairs": raw_pairs,
    "post_fastp_read_pairs": post_fastp_pairs,
    "nonhost_read_pairs": nonhost_pairs,
    "phix_removed": phix,
    "ercc_removed": ercc,
    "handler_rpm": handler_rpm,
}), encoding="utf-8")

ctx = {
    "sample_id": "${meta.id}",
    "batch_id": "${meta.batch_id}",
    "mode": "${meta.mode}",
    "input_type": "${meta.input_type}",
    "specimen_class": "${meta.specimen_class}",
    "declared_host_name": "${host_key}",
    "declared_host_taxid": ${meta.declared_host_taxid != null ? meta.declared_host_taxid : 'None'},
    "declared_sex": "${meta.declared_sex ?: 'Unknown'}",
    "sex_system": "${sex_system}" or None,
    "flowcell_lane": "${meta.flowcell_lane ?: ''}" or None,
    "i7_index": "${meta.i7_index ?: ''}" or None,
    "i5_index": "${meta.i5_index ?: ''}" or None,
    "is_negative_control": ${meta.is_negative_control ? 'True' : 'False'},
    "is_positive_control": ${meta.is_positive_control ? 'True' : 'False'},
    "input_dna_rna_ng_ul": ${meta.input_dna_rna_ng_ul != null ? meta.input_dna_rna_ng_ul : 'None'},
    "read_layout": "${meta.read_layout ?: 'paired_end'}",
    "raw_read_pairs": raw_pairs,
    "post_fastp_read_pairs": post_fastp_pairs,
    "nonhost_read_pairs": nonhost_pairs,
    "skipped_optional_dbs": skipped_optional_dbs,
}
Path("${meta.id}.sample_context.json").write_text(json.dumps(ctx, indent=2) + "\\n", encoding="utf-8")
'

    PHIX_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['phix_removed'])")
    ERCC_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['ercc_removed'])")
    RPM_VAL=\$(python3 -c "import json; print(json.load(open('qc_params.json'))['handler_rpm'])")

    pathogen-disco qc-host \\
        --sample-id "${meta.id}" \\
        --mode "${meta.mode}" \\
        --input-type "${meta.input_type}" \\
        --manifest "${resolved_manifest}" \\
        --host "${host_key}" \\
        --metacoxi-pileup "${metacoxi_pileup}" \\
        \${MC_META_ARG[@]+"\${MC_META_ARG[@]}"} \\
        --host-pileup "${host_pileup}" \\
        --fastp-json "${fastp_json}" \\
        ${rrna_flag} \\
        \${TAXDUMP_ARG[@]+"\${TAXDUMP_ARG[@]}"} \\
        ${sex_flag} \\
        ${ntc_flag} \\
        ${pos_ctrl_flag} \\
        --phix-removed "\${PHIX_VAL}" \\
        --ercc-removed "\${ERCC_VAL}" \\
        --human-handler-reads-rpm "\${RPM_VAL}" \\
        --out-qc-json "${meta.id}.host_qc.json" \\
        --out-metacoxi-tsv "${meta.id}.metacoxi_summary.tsv" \\
        --out-sex-tsv "${meta.id}.sex_check.tsv"
    """
}
