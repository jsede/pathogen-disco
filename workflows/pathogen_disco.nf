nextflow.enable.dsl = 2

include { PREFLIGHT               } from '../modules/local/preflight'
include { QC_HOST                 } from '../subworkflows/local/qc_host'
include { QC_SEX_AND_HOST_SUMMARY } from '../modules/local/qc_sex_host_summary'
include { ASSEMBLE_RECOVER        } from '../subworkflows/local/assemble_recover'
include { QUANT_AND_UNASSEMBLED   } from '../subworkflows/local/quant_unassembled'
include { GENE_CALLING            } from '../subworkflows/local/gene_calling'
include { SCATTER_ALIGN           } from '../subworkflows/local/scatter_align'
include { GATHER_CONSENSUS        } from '../modules/local/consensus'
include { BATCH_QC                } from '../modules/local/batch_qc'
include { FINAL_REPORT            } from '../modules/local/final_report'

def hasCliFlag(String cmdLine, String flagName) {
    return java.util.regex.Pattern.compile('(?:^|\\s)--' + java.util.regex.Pattern.quote(flagName) + '(?:=|\\s|$)').matcher(cmdLine).find()
}

def snakeToCamel(String snake) {
    def parts = snake.split('_')
    if (parts.size() <= 1) {
        return snake
    }
    return parts[0] + parts[1..-1].collect { it.capitalize() }.join('')
}

def toBool(Object v) {
    if (v instanceof Boolean) {
        return v
    }
    if (v == null) {
        return false
    }
    return v.toString().trim().toLowerCase() in ['true', '1', 'yes', 'y']
}

def resolveParam(String snake, Object defaultVal, String cmdLine, Map pfMap, Map runCfgMap, Map nfParams, boolean isBool = false) {
    def kebab = snake.replace('_', '-')
    def camel = snakeToCamel(snake)

    // 1. Explicit CLI snake_case flag
    if (hasCliFlag(cmdLine, snake)) {
        return nfParams[snake]
    }
    // 2. Explicit CLI kebab-case flag
    if (kebab != snake && hasCliFlag(cmdLine, kebab)) {
        if (nfParams.containsKey(camel)) {
            return nfParams[camel]
        }
        if (nfParams.containsKey(kebab)) {
            return nfParams[kebab]
        }
        return nfParams[snake]
    }
    // 3. -params-file (pfMap) having snake, camel, or kebab
    def pfKey = [snake, camel, kebab].unique().find { key ->
        pfMap.containsKey(key) && pfMap[key] != null && (isBool || pfMap[key].toString().trim() != '')
    }
    if (pfKey != null) {
        return pfMap[pfKey]
    }
    // 4. params[snake] non-default (compared against nextflow.config default)
    if (nfParams.containsKey(snake) && nfParams[snake] != null) {
        if (isBool) {
            if (toBool(nfParams[snake]) != toBool(defaultVal)) {
                return nfParams[snake]
            }
        } else {
            def curStr = nfParams[snake].toString().trim()
            if (curStr != '' && curStr != defaultVal.toString()) {
                return nfParams[snake]
            }
        }
    }
    // 5. run_cfg_map[snake] if present and non-null (for strings also non-empty)
    if (runCfgMap.containsKey(snake) && runCfgMap[snake] != null) {
        if (isBool || runCfgMap[snake].toString().trim() != '') {
            return runCfgMap[snake]
        }
    }
    // 6. params[snake] default
    return nfParams.containsKey(snake) ? nfParams[snake] : defaultVal
}

workflow PATHOGEN_DISCO {
    def run_cfg_file = params.run_config ? file(params.run_config, checkIfExists: true) : null
    def run_cfg_map = [:]
    if (run_cfg_file) {
        def parsed_cfg = run_cfg_file.name.toLowerCase().endsWith('.json')
            ? new groovy.json.JsonSlurperClassic().parseText(run_cfg_file.text)
            : new groovy.yaml.YamlSlurper().parseText(run_cfg_file.text)
        if (parsed_cfg instanceof Map) {
            run_cfg_map = parsed_cfg
        }
    }

    def cmd_line = (workflow.commandLine ?: '').toString()
    def pf_map = [:]
    (cmd_line =~ /(?:^|\s)-params-file(?:=|\s+)("[^"]+"|'[^']+'|\S+)/).each { match ->
        def pf_raw = match[1].toString()
        if ((pf_raw.startsWith('"') && pf_raw.endsWith('"')) || (pf_raw.startsWith("'") && pf_raw.endsWith("'"))) {
            pf_raw = pf_raw.substring(1, pf_raw.length() - 1)
        }
        def pf_file = file(pf_raw)
        if (pf_file.exists()) {
            def parsed_pf = pf_file.name.toLowerCase().endsWith('.json')
                ? new groovy.json.JsonSlurperClassic().parseText(pf_file.text)
                : new groovy.yaml.YamlSlurper().parseText(pf_file.text)
            if (parsed_pf instanceof Map) {
                pf_map.putAll(parsed_pf)
            }
        }
    }

    def raw_mode = resolveParam('mode', 'clinical', cmd_line, pf_map, run_cfg_map, params)
    def raw_input_type = resolveParam('input_type', 'rna', cmd_line, pf_map, run_cfg_map, params)
    def host_val = resolveParam('host', 'Homo_sapiens', cmd_line, pf_map, run_cfg_map, params).toString()
    def specimen_class_val = resolveParam('specimen_class', 'unspecified', cmd_line, pf_map, run_cfg_map, params).toString()
    def raw_rrna_engine = resolveParam('rrna_engine', 'ribodetector', cmd_line, pf_map, run_cfg_map, params)
    def bad_rc_pub_key = ['publish_mode', 'publish-mode', 'publishMode'].find { k -> run_cfg_map.containsKey(k) }
    if (bad_rc_pub_key != null) {
        error "Unsupported key '${bad_rc_pub_key}' in --run_config: publish_mode cannot be configured via --run_config because Nextflow evaluates publishDir directives at process load time. Pass --publish_mode / --publish-mode on the CLI or via -params-file instead."
    }
    def raw_publish_mode = resolveParam('publish_mode', 'standard', cmd_line, pf_map, run_cfg_map, params)
    def allow_partial_batch_val = toBool(resolveParam('allow_partial_batch', false, cmd_line, pf_map, run_cfg_map, params, true))
    def stage_core_nt_val = toBool(resolveParam('stage_core_nt_to_jobfs', false, cmd_line, pf_map, run_cfg_map, params, true))

    def mode_val = (raw_mode ?: '').toString().toLowerCase()
    if (!(mode_val in ['clinical', 'wildlife'])) {
        error "Invalid --mode '${raw_mode}'. Allowed values: clinical, wildlife."
    }

    def input_type_val = (raw_input_type ?: '').toString().toLowerCase()
    if (!(input_type_val in ['rna', 'dna'])) {
        error "Invalid --input_type '${raw_input_type}'. Allowed values: rna, dna."
    }

    def rrna_engine_val = (raw_rrna_engine ?: 'ribodetector').toString().toLowerCase()
    if (!(rrna_engine_val in ['ribodetector', 'sortmerna'])) {
        error "Invalid --rrna_engine '${raw_rrna_engine}'. Allowed values: ribodetector, sortmerna."
    }

    def publish_mode_val = (raw_publish_mode == null ? 'standard' : raw_publish_mode.toString().trim().toLowerCase())
    if (!(publish_mode_val in ['minimal', 'standard', 'full'])) {
        error "Invalid --publish_mode '${raw_publish_mode}'. Allowed values: minimal, standard, full."
    }

    if (!params.samplesheet) {
        error "Missing required --samplesheet parameter."
    }
    def samplesheet_file = file(params.samplesheet, checkIfExists: true)
    def manifest_file = file(params.db_manifest, checkIfExists: true)
    def override_file = params.db_override ? file(params.db_override, checkIfExists: true) : null
    def batch_manifest_opt = params.batch_manifest ? file(params.batch_manifest, checkIfExists: true) : []

    def extra_configs = [run_cfg_file, override_file].findAll { it != null }
    def run_cfg_name = run_cfg_file ? run_cfg_file.name : ''
    def override_name = override_file ? override_file.name : ''

    PREFLIGHT(
        samplesheet_file,
        manifest_file,
        extra_configs,
        run_cfg_name,
        override_name,
        samplesheet_file.parent.toAbsolutePath().toString(),
        manifest_file.parent.toAbsolutePath().toString(),
        mode_val,
        input_type_val,
        host_val,
        specimen_class_val,
        stage_core_nt_val
    )

    def ch_manifest_sha = PREFLIGHT.out.provenance
        .map { prov -> new groovy.json.JsonSlurperClassic().parseText(prov.text).manifest_sha256.toString() }

    def ch_resolved_manifest_file = PREFLIGHT.out.resolved_manifest

    def ch_manifest_map = PREFLIGHT.out.resolved_manifest
        .map { mf -> new groovy.json.JsonSlurperClassic().parseText(mf.text) }

    def ch_samples = PREFLIGHT.out.samples_meta
        .flatMap { json_file ->
            def rows = new groovy.json.JsonSlurperClassic().parseText(json_file.text)
            rows.collect { r ->
                def meta = [
                    id                 : r.sample_id,
                    batch_id           : r.batch_id ?: params.batch_id,
                    mode               : mode_val,
                    input_type         : input_type_val,
                    specimen_class     : r.specimen_class ?: specimen_class_val,
                    declared_host_name : r.declared_host_name ?: host_val,
                    declared_host_taxid: r.declared_host_taxid,
                    declared_sex       : r.declared_sex ?: 'Unknown',
                    flowcell_lane      : r.flowcell_lane,
                    i7_index           : r.i7_index,
                    i5_index           : r.i5_index,
                    is_negative_control: (r.is_negative_control ?: false) as boolean,
                    is_positive_control: (r.is_positive_control ?: false) as boolean,
                    input_dna_rna_ng_ul: r.input_dna_rna_ng_ul,
                    read_layout        : r.read_layout ?: 'paired_end',
                    stub_contig_count  : (r.stub_contig_count != null ? r.stub_contig_count as int : 3)
                ]
                tuple(meta, file(r.fastq_1, checkIfExists: true), file(r.fastq_2, checkIfExists: true))
            }
        }

    QC_HOST(ch_samples, ch_manifest_sha, ch_manifest_map, rrna_engine_val)

    QC_SEX_AND_HOST_SUMMARY(
        QC_HOST.out.qc_bundle,
        ch_manifest_sha,
        ch_resolved_manifest_file,
        ch_manifest_map
    )

    ASSEMBLE_RECOVER(QC_HOST.out.nonhost_reads)

    def ch_quant_in = ASSEMBLE_RECOVER.out.contigs
        .join(QC_HOST.out.nonhost_reads, by: 0)
        .join(QC_HOST.out.fastp_json, by: 0)

    QUANT_AND_UNASSEMBLED(ch_quant_in, ch_manifest_sha, ch_manifest_map)

    def ch_asm_branched = ASSEMBLE_RECOVER.out.contigs
        .branch { meta, contigs_fa, n_contigs ->
            has_contigs : (n_contigs as int) > 0
            zero_contigs: true
        }

    GENE_CALLING(ch_asm_branched.has_contigs)

    SCATTER_ALIGN(
        ch_asm_branched.has_contigs,
        GENE_CALLING.out.orfs_aa,
        GENE_CALLING.out.low_coding_contigs,
        ch_manifest_sha,
        ch_manifest_map,
        stage_core_nt_val
    )

    def ch_has_contigs_consensus = ch_asm_branched.has_contigs
        .map { meta, fa, nc -> tuple(meta, fa) }
        .join(SCATTER_ALIGN.out.aligned_bundle, by: 0)
        .join(GENE_CALLING.out.orf_map, by: 0)
        .join(QUANT_AND_UNASSEMBLED.out.abundance, by: 0)
        .join(QUANT_AND_UNASSEMBLED.out.per_base_coverage, by: 0)
        .join(QUANT_AND_UNASSEMBLED.out.unassembled, by: 0)
        .join(QC_SEX_AND_HOST_SUMMARY.out.sample_ctx, by: 0)
        .map { meta, contigs_fa, blastn_list, diamond_blastp_list, diamond_blastx_list, cdd_list, amr_tsv, univec_tsv, repeat_tsv, rdna_tsv, orf_map_pq, ab_tsv, cov_tsv, unasm_tsv, ctx_json ->
            tuple(
                meta,
                true,
                contigs_fa,
                blastn_list,
                diamond_blastp_list,
                diamond_blastx_list,
                cdd_list,
                orf_map_pq,
                amr_tsv,
                univec_tsv,
                repeat_tsv,
                rdna_tsv,
                ab_tsv,
                cov_tsv,
                unasm_tsv,
                ctx_json
            )
        }

    def ch_zero_contigs_consensus = ch_asm_branched.zero_contigs
        .map { meta, fa, nc -> tuple(meta, fa) }
        .join(QUANT_AND_UNASSEMBLED.out.abundance, by: 0)
        .join(QUANT_AND_UNASSEMBLED.out.per_base_coverage, by: 0)
        .join(QUANT_AND_UNASSEMBLED.out.unassembled, by: 0)
        .join(QC_SEX_AND_HOST_SUMMARY.out.sample_ctx, by: 0)
        .map { meta, contigs_fa, ab_tsv, cov_tsv, unasm_tsv, ctx_json ->
            tuple(
                meta,
                false,
                contigs_fa,
                [],
                [],
                [],
                [],
                [],
                [],
                [],
                [],
                [],
                ab_tsv,
                cov_tsv,
                unasm_tsv,
                ctx_json
            )
        }

    def ch_consensus_in = ch_has_contigs_consensus.mix(ch_zero_contigs_consensus)

    GATHER_CONSENSUS(ch_consensus_in, ch_manifest_sha, ch_manifest_map)

    BATCH_QC(
        GATHER_CONSENSUS.out.taxon_json.map { meta, f -> f }.collect(),
        QC_SEX_AND_HOST_SUMMARY.out.host_qc.map { meta, f -> f }.collect(),
        QC_SEX_AND_HOST_SUMMARY.out.sample_ctx.map { meta, f -> f }.collect(),
        batch_manifest_opt,
        mode_val,
        allow_partial_batch_val
    )

    FINAL_REPORT(
        BATCH_QC.out.adjusted_taxons.flatten().collect(),
        GATHER_CONSENSUS.out.contig_parquet.map { meta, f -> f }.collect(),
        BATCH_QC.out.adjusted_qcs.flatten().collect(),
        QC_SEX_AND_HOST_SUMMARY.out.sample_ctx.map { meta, f -> f }.collect(),
        BATCH_QC.out.summary,
        PREFLIGHT.out.provenance
    )
}
