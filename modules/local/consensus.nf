def normConsHostName(String s) {
    return s.trim().toLowerCase().replace('_', ' ')
}

def findConsHostByName(Map hostsMap, String candidate) {
    if (!candidate) return null
    def exact = hostsMap.find { k, v -> k.toString() == candidate }
    if (exact) return exact
    def targetNorm = normConsHostName(candidate)
    return hostsMap.find { k, v -> normConsHostName(k.toString()) == targetNorm }
}

def resolveConsHostEntry(Map manifestMap, Map meta, def defaultHost) {
    def hostsMap = (manifestMap?.hosts instanceof Map) ? manifestMap.hosts : [:]
    def rawMetaHost = (meta?.declared_host_name ?: '').toString().trim()
    def entry = findConsHostByName(hostsMap, rawMetaHost)
    if (!entry && meta?.declared_host_taxid != null) {
        def targetTaxid = meta.declared_host_taxid.toString().trim()
        entry = hostsMap.find { k, v -> v?.host_taxid != null && v.host_taxid.toString().trim() == targetTaxid }
    }
    if (!entry && !rawMetaHost) {
        entry = findConsHostByName(hostsMap, (defaultHost ?: '').toString().trim())
    }
    return entry
}

process GATHER_CONSENSUS {
    tag "${meta.id}"
    label 'process_consensus'
    label 'container_core'

    publishDir "${params.outdir}/consensus",
        pattern: "*.{taxon_summary.json,taxon_summary.parquet,contig_calls.parquet}",
        mode: 'copy'

    publishDir "${params.outdir}/consensus",
        pattern: "*.contig_calls.tsv.gz",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    publishDir "${params.outdir}/sequences",
        pattern: "*.viral_and_pathogen_contigs.fa",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    publishDir "${params.outdir}/evidence",
        pattern: "*.{blastn_core_nt,diamond_blastp,diamond_blastx,rpsblast_cdd}.parquet",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), val(has_contigs), path(contigs_fa), path(blastn_files), path(diamond_blastp_files), path(diamond_blastx_files), path(cdd_files), path(orf_map_files), path(amrfinder_files), path(univec_files), path(repeat_files), path(rdna_files), path(abundance_files), path(cov_files), path(unassembled_files), path(sample_ctx_json)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.taxon_summary.json")           , emit: taxon_json
    tuple val(meta), path("${meta.id}.taxon_summary.parquet")        , emit: taxon_parquet
    tuple val(meta), path("${meta.id}.contig_calls.parquet")         , emit: contig_parquet
    tuple val(meta), path("${meta.id}.contig_calls.tsv")             , emit: contig_tsv
    tuple val(meta), path("${meta.id}.contig_calls.tsv.gz")          , emit: contig_tsv_gz
    tuple val(meta), path("${meta.id}.viral_and_pathogen_contigs.fa"), emit: viral_and_pathogen_contigs
    tuple val(meta), path("${meta.id}.blastn_core_nt.parquet")       , emit: blastn_parquet
    tuple val(meta), path("${meta.id}.diamond_blastp.parquet")       , emit: diamond_blastp_parquet
    tuple val(meta), path("${meta.id}.diamond_blastx.parquet")       , emit: diamond_blastx_parquet
    tuple val(meta), path("${meta.id}.rpsblast_cdd.parquet")         , emit: cdd_parquet

    script:
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def taxdump_policy = manifest_map?.taxonomy?.ncbi_taxdump?.stage_to_jobfs_policy ?: 'always'
    def ictv_vmr = manifest_map?.taxonomy?.ictv_vmr?.path ?: (manifest_map?.databases?.ictv_vmr?.path ?: '')
    def blocklist = manifest_map?.databases?.contaminant_blocklist?.path ?: "${projectDir}/conf/contaminant_blocklist.tsv"
    def cdd_dir = manifest_map?.databases?.cdd_rpsblast?.path ?: ''
    def cdd_id_tbl = manifest_map?.databases?.cdd_rpsblast?.cdd_id_table ?: ''
    def wl_entries = (manifest_map?.tier1_watchlist?.entries instanceof List) ? manifest_map.tier1_watchlist.entries : []
    def wl_taxids_str = wl_entries.collect { e -> e?.taxid }.findAll { it != null }.join(',')
    def resolved_entry = resolveConsHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def expected_host_class = resolved_entry?.value?.expected_host_class ?: ''
    def contigs_file = (contigs_fa instanceof List ? (contigs_fa ? contigs_fa[0].name : '') : (contigs_fa ? contigs_fa.name : ''))
    def blast_list = (blastn_files instanceof List ? blastn_files : (blastn_files ? [blastn_files] : [])).collect { it.name }.sort().join(',')
    def blastp_list = (diamond_blastp_files instanceof List ? diamond_blastp_files : (diamond_blastp_files ? [diamond_blastp_files] : [])).collect { it.name }.sort().join(',')
    def blastx_list = (diamond_blastx_files instanceof List ? diamond_blastx_files : (diamond_blastx_files ? [diamond_blastx_files] : [])).collect { it.name }.sort().join(',')
    def cdd_list = (cdd_files instanceof List ? cdd_files : (cdd_files ? [cdd_files] : [])).collect { it.name }.sort().join(',')
    def orf_file = (orf_map_files instanceof List ? (orf_map_files ? orf_map_files[0].name : '') : (orf_map_files ? orf_map_files.name : ''))
    def amr_file = (amrfinder_files instanceof List ? (amrfinder_files ? amrfinder_files[0].name : '') : (amrfinder_files ? amrfinder_files.name : ''))
    def uni_file = (univec_files instanceof List ? (univec_files ? univec_files[0].name : '') : (univec_files ? univec_files.name : ''))
    def rep_file = (repeat_files instanceof List ? (repeat_files ? repeat_files[0].name : '') : (repeat_files ? repeat_files.name : ''))
    def rdna_file = (rdna_files instanceof List ? (rdna_files ? rdna_files[0].name : '') : (rdna_files ? rdna_files.name : ''))
    def ab_file = (abundance_files instanceof List ? (abundance_files ? abundance_files[0].name : '') : (abundance_files ? abundance_files.name : ''))
    def cov_file = (cov_files instanceof List ? (cov_files ? cov_files[0].name : '') : (cov_files ? cov_files.name : ''))
    def unasm_file = (unassembled_files instanceof List ? (unassembled_files ? unassembled_files[0].name : '') : (unassembled_files ? unassembled_files.name : ''))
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

    export TMPDIR="\${NXF_TASK_WORKDIR:-\${PBS_JOBFS:-/tmp}}"
    [ -d "\${TMPDIR}" ] || mkdir -p "\${TMPDIR}"
    JOBFS_ROOT="\${PBS_JOBFS:-\${NXF_TASK_WORKDIR:-}}"

    export TAXDUMP_USE="${taxdump_dir}"
    if [ -n "${taxdump_dir}" ] && [ -d "${taxdump_dir}" ] && [ "${taxdump_policy}" = "always" ] && [ -n "\${JOBFS_ROOT}" ] && [ -d "\${JOBFS_ROOT}" ]; then
        check_jobfs_headroom.sh "\${JOBFS_ROOT}" "${taxdump_dir}" 2
        mkdir -p "\${JOBFS_ROOT}/taxdump_${meta.id}"
        cp -r "${taxdump_dir}/." "\${JOBFS_ROOT}/taxdump_${meta.id}/"
        export TAXDUMP_USE="\${JOBFS_ROOT}/taxdump_${meta.id}"
    fi

    python3 -c '
import json
from pathlib import Path

ctx = json.loads(Path("${sample_ctx_json}").read_text(encoding="utf-8"))
args = [
    "--sample-id", "${meta.id}",
    "--mode", "${meta.mode}",
    "--input-type", "${meta.input_type}",
    "--specimen-class", "${meta.specimen_class}",
    "--raw-read-pairs", str(int(ctx.get("raw_read_pairs", 0))),
    "--nonhost-read-pairs", str(int(ctx.get("nonhost_read_pairs", 0))),
    "--out-dir", "consensus_out",
]
taxdump_use = "${taxdump_dir}"
import os
if os.environ.get("TAXDUMP_USE") and Path(os.environ["TAXDUMP_USE"]).is_dir():
    args.extend(["--taxdump-dir", os.environ["TAXDUMP_USE"]])
elif taxdump_use and Path(taxdump_use).is_dir():
    args.extend(["--taxdump-dir", taxdump_use])

if "${ictv_vmr}" and Path("${ictv_vmr}").is_file():
    args.extend(["--ictv-vmr", "${ictv_vmr}"])
if "${blocklist}" and Path("${blocklist}").is_file():
    args.extend(["--contaminant-blocklist", "${blocklist}"])
if "${expected_host_class}":
    args.extend(["--expected-host-class", "${expected_host_class}"])
if "${wl_taxids_str}":
    wl_lines = [tok.strip() for tok in "${wl_taxids_str}".split(",") if tok.strip()]
    if wl_lines:
        Path("tier1_watchlist.txt").write_text("\\n".join(wl_lines) + "\\n", encoding="utf-8")
        args.extend(["--tier1-watchlist", "tier1_watchlist.txt"])
if "${cdd_id_tbl}" and Path("${cdd_id_tbl}").is_file():
    args.extend(["--cdd-id-table", "${cdd_id_tbl}"])
elif "${cdd_dir}" and Path("${cdd_dir}").is_dir():
    for cand_tbl in ("cddid_all.tbl", "cddid_all.tbl.gz"):
        cand_p = Path("${cdd_dir}") / cand_tbl
        if cand_p.is_file():
            args.extend(["--cdd-id-table", str(cand_p)])
            break

if "${contigs_file}" and Path("${contigs_file}").exists():
    args.extend(["--contigs", "${contigs_file}"])
for b in [x for x in "${blast_list}".split(",") if x]:
    if Path(b).exists():
        args.extend(["--blast", b])
for dp in [x for x in "${blastp_list}".split(",") if x]:
    if Path(dp).exists():
        args.extend(["--diamond-blastp", dp])
for dx in [x for x in "${blastx_list}".split(",") if x]:
    if Path(dx).exists():
        args.extend(["--diamond-blastx", dx])
for c in [x for x in "${cdd_list}".split(",") if x]:
    if Path(c).exists():
        args.extend(["--cdd", c])

opt_map = [
    ("--orf-map", "${orf_file}"),
    ("--amrfinder", "${amr_file}"),
    ("--univec", "${uni_file}"),
    ("--repeat-screen", "${rep_file}"),
    ("--rdna-tags", "${rdna_file}"),
    ("--abundance", "${ab_file}"),
    ("--per-base-coverage", "${cov_file}"),
    ("--unassembled", "${unasm_file}"),
]
for flag, p in opt_map:
    if p and Path(p).exists():
        args.extend([flag, p])

import shlex
Path("consensus_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco consensus \$(cat consensus_args.txt)"

    cp consensus_out/taxon_summary.json "${meta.id}.taxon_summary.json"
    cp consensus_out/taxon_summary.parquet "${meta.id}.taxon_summary.parquet"
    cp consensus_out/contig_calls.parquet "${meta.id}.contig_calls.parquet"
    cp consensus_out/contig_calls.tsv "${meta.id}.contig_calls.tsv"
    cp consensus_out/contig_calls.tsv.gz "${meta.id}.contig_calls.tsv.gz"
    cp consensus_out/viral_and_pathogen_contigs.fa "${meta.id}.viral_and_pathogen_contigs.fa"
    cp consensus_out/blastn_core_nt.parquet "${meta.id}.blastn_core_nt.parquet"
    cp consensus_out/diamond_blastp.parquet "${meta.id}.diamond_blastp.parquet"
    cp consensus_out/diamond_blastx.parquet "${meta.id}.diamond_blastx.parquet"
    cp consensus_out/rpsblast_cdd.parquet "${meta.id}.rpsblast_cdd.parquet"
    """

    stub:
    def taxdump_dir = manifest_map?.taxonomy?.ncbi_taxdump?.path ?: ''
    def ictv_vmr = manifest_map?.taxonomy?.ictv_vmr?.path ?: (manifest_map?.databases?.ictv_vmr?.path ?: '')
    def blocklist = manifest_map?.databases?.contaminant_blocklist?.path ?: "${projectDir}/conf/contaminant_blocklist.tsv"
    def cdd_dir = manifest_map?.databases?.cdd_rpsblast?.path ?: ''
    def cdd_id_tbl = manifest_map?.databases?.cdd_rpsblast?.cdd_id_table ?: ''
    def wl_entries = (manifest_map?.tier1_watchlist?.entries instanceof List) ? manifest_map.tier1_watchlist.entries : []
    def wl_taxids_str = wl_entries.collect { e -> e?.taxid }.findAll { it != null }.join(',')
    def resolved_entry = resolveConsHostEntry((manifest_map ?: [:]) as Map, (meta ?: [:]) as Map, params.host)
    def expected_host_class = resolved_entry?.value?.expected_host_class ?: ''
    def contigs_file = (contigs_fa instanceof List ? (contigs_fa ? contigs_fa[0].name : '') : (contigs_fa ? contigs_fa.name : ''))
    def blast_list = (blastn_files instanceof List ? blastn_files : (blastn_files ? [blastn_files] : [])).collect { it.name }.sort().join(',')
    def blastp_list = (diamond_blastp_files instanceof List ? diamond_blastp_files : (diamond_blastp_files ? [diamond_blastp_files] : [])).collect { it.name }.sort().join(',')
    def blastx_list = (diamond_blastx_files instanceof List ? diamond_blastx_files : (diamond_blastx_files ? [diamond_blastx_files] : [])).collect { it.name }.sort().join(',')
    def cdd_list = (cdd_files instanceof List ? cdd_files : (cdd_files ? [cdd_files] : [])).collect { it.name }.sort().join(',')
    def orf_file = (orf_map_files instanceof List ? (orf_map_files ? orf_map_files[0].name : '') : (orf_map_files ? orf_map_files.name : ''))
    def amr_file = (amrfinder_files instanceof List ? (amrfinder_files ? amrfinder_files[0].name : '') : (amrfinder_files ? amrfinder_files.name : ''))
    def uni_file = (univec_files instanceof List ? (univec_files ? univec_files[0].name : '') : (univec_files ? univec_files.name : ''))
    def rep_file = (repeat_files instanceof List ? (repeat_files ? repeat_files[0].name : '') : (repeat_files ? repeat_files.name : ''))
    def rdna_file = (rdna_files instanceof List ? (rdna_files ? rdna_files[0].name : '') : (rdna_files ? rdna_files.name : ''))
    def ab_file = (abundance_files instanceof List ? (abundance_files ? abundance_files[0].name : '') : (abundance_files ? abundance_files.name : ''))
    def cov_file = (cov_files instanceof List ? (cov_files ? cov_files[0].name : '') : (cov_files ? cov_files.name : ''))
    def unasm_file = (unassembled_files instanceof List ? (unassembled_files ? unassembled_files[0].name : '') : (unassembled_files ? unassembled_files.name : ''))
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

    python3 -c '
import json, shlex
from pathlib import Path

ctx = json.loads(Path("${sample_ctx_json}").read_text(encoding="utf-8"))
args = [
    "--sample-id", "${meta.id}",
    "--mode", "${meta.mode}",
    "--input-type", "${meta.input_type}",
    "--specimen-class", "${meta.specimen_class}",
    "--raw-read-pairs", str(int(ctx.get("raw_read_pairs", 0))),
    "--nonhost-read-pairs", str(int(ctx.get("nonhost_read_pairs", 0))),
    "--out-dir", "consensus_out",
]
if "${taxdump_dir}" and Path("${taxdump_dir}").is_dir():
    args.extend(["--taxdump-dir", "${taxdump_dir}"])
if "${ictv_vmr}" and Path("${ictv_vmr}").is_file():
    args.extend(["--ictv-vmr", "${ictv_vmr}"])
if "${blocklist}" and Path("${blocklist}").is_file():
    args.extend(["--contaminant-blocklist", "${blocklist}"])
if "${expected_host_class}":
    args.extend(["--expected-host-class", "${expected_host_class}"])
if "${wl_taxids_str}":
    wl_lines = [tok.strip() for tok in "${wl_taxids_str}".split(",") if tok.strip()]
    if wl_lines:
        Path("tier1_watchlist.txt").write_text("\\n".join(wl_lines) + "\\n", encoding="utf-8")
        args.extend(["--tier1-watchlist", "tier1_watchlist.txt"])
if "${cdd_id_tbl}" and Path("${cdd_id_tbl}").is_file():
    args.extend(["--cdd-id-table", "${cdd_id_tbl}"])
elif "${cdd_dir}" and Path("${cdd_dir}").is_dir():
    for cand_tbl in ("cddid_all.tbl", "cddid_all.tbl.gz"):
        cand_p = Path("${cdd_dir}") / cand_tbl
        if cand_p.is_file():
            args.extend(["--cdd-id-table", str(cand_p)])
            break

if "${contigs_file}" and Path("${contigs_file}").exists():
    args.extend(["--contigs", "${contigs_file}"])
for b in [x for x in "${blast_list}".split(",") if x]:
    if Path(b).exists():
        args.extend(["--blast", b])
for dp in [x for x in "${blastp_list}".split(",") if x]:
    if Path(dp).exists():
        args.extend(["--diamond-blastp", dp])
for dx in [x for x in "${blastx_list}".split(",") if x]:
    if Path(dx).exists():
        args.extend(["--diamond-blastx", dx])
for c in [x for x in "${cdd_list}".split(",") if x]:
    if Path(c).exists():
        args.extend(["--cdd", c])

opt_map = [
    ("--orf-map", "${orf_file}"),
    ("--amrfinder", "${amr_file}"),
    ("--univec", "${uni_file}"),
    ("--repeat-screen", "${rep_file}"),
    ("--rdna-tags", "${rdna_file}"),
    ("--abundance", "${ab_file}"),
    ("--per-base-coverage", "${cov_file}"),
    ("--unassembled", "${unasm_file}"),
]
for flag, p in opt_map:
    if p and Path(p).exists():
        args.extend([flag, p])

Path("consensus_args.txt").write_text(" ".join(shlex.quote(a) for a in args) + "\\n", encoding="utf-8")
'

    eval "pathogen-disco consensus \$(cat consensus_args.txt)"

    cp consensus_out/taxon_summary.json "${meta.id}.taxon_summary.json"
    cp consensus_out/taxon_summary.parquet "${meta.id}.taxon_summary.parquet"
    cp consensus_out/contig_calls.parquet "${meta.id}.contig_calls.parquet"
    cp consensus_out/contig_calls.tsv "${meta.id}.contig_calls.tsv"
    cp consensus_out/contig_calls.tsv.gz "${meta.id}.contig_calls.tsv.gz"
    cp consensus_out/viral_and_pathogen_contigs.fa "${meta.id}.viral_and_pathogen_contigs.fa"
    cp consensus_out/blastn_core_nt.parquet "${meta.id}.blastn_core_nt.parquet"
    cp consensus_out/diamond_blastp.parquet "${meta.id}.diamond_blastp.parquet"
    cp consensus_out/diamond_blastx.parquet "${meta.id}.diamond_blastx.parquet"
    cp consensus_out/rpsblast_cdd.parquet "${meta.id}.rpsblast_cdd.parquet"
    """
}
