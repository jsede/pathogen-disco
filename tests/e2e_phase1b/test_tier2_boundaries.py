"""Tier 2 — Boundary, Negative, and Corner Cases across FA1..FA6 (30 tests)."""

from __future__ import annotations

import gzip
import json
import re
import subprocess
from pathlib import Path

import pytest
import yaml
from conftest import (
    CONTAINERS_DIR,
    EXPECTED_CONTAINER_ROLES,
    FIXTURES_STUB_DIR,
    GADI_PULL_SCRIPT,
    GHCR_WORKFLOW_PATH,
    REPO_ROOT,
    _base_env,
    _core_src_on_sys_path,
    build_minimal_taxdump,
    evaluate_nf_memory_gb,
    find_stub_manifest,
    find_stub_samplesheet,
    list_stub_samplesheets,
    mock_singularity_env,
    parse_nf_memory_gb,
    parse_yaml_file,
    read_samplesheet_rows,
    run_cli,
    run_nextflow_config_json,
    run_nextflow_stub,
    semantic_process_map,
    write_valid_fastq_gz,
)

pytestmark = pytest.mark.tier2


def _trace_roles(trace_rows: list[dict[str, str]], role_map: dict[str, str]) -> set[str]:
    roles: set[str] = set()
    for row in trace_rows:
        proc_part = row.get("name", "").split("(")[0].strip()
        short_proc = proc_part.split(":")[-1].strip()
        role = role_map.get(short_proc) or role_map.get(proc_part)
        if role:
            roles.add(role)
    return roles


# ======================================================================
# FA1 Boundaries (5 tests)
# ======================================================================


def test_t2_fa1_01_zero_contig_sample_exits_zero_and_completed_no_contigs(tmp_path: Path) -> None:
    """T2-FA1-01: 0-contig sample exits 0 and records COMPLETED_NO_CONTIGS."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna", zero_contig_hint=True)
    res = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode == 0, f"0-contig -stub-run failed:\n{res.stdout}\n{res.stderr}"

    status_found = False
    for json_path in [*res.find_outputs("*taxon_summary.json"), *res.find_outputs("*sample_report.json")]:
        payload = json.loads(json_path.read_text(encoding="utf-8"))
        if isinstance(payload, dict) and payload.get("status") == "COMPLETED_NO_CONTIGS":
            status_found = True
            break
    assert status_found, (
        "Expected at least one taxon_summary.json or sample_report.json with status == 'COMPLETED_NO_CONTIGS'"
    )


def test_t2_fa1_02_invalid_mode_or_input_type_fails_loudly(tmp_path: Path) -> None:
    """T2-FA1-02: Invalid --mode or --input_type fails loudly with non-zero exit code."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")

    bad_mode = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="invalid_mode",
        input_type="rna",
        tmp_path=tmp_path / "bad_mode",
    )
    assert bad_mode.returncode != 0, "Expected non-zero exit for --mode invalid_mode"

    bad_input = run_nextflow_stub(
        samplesheet=samplesheet,
        manifest=manifest,
        mode="clinical",
        input_type="protein",
        tmp_path=tmp_path / "bad_input",
    )
    assert bad_input.returncode != 0, "Expected non-zero exit for --input_type protein"


def test_t2_fa1_03_missing_samplesheet_fails_cleanly(tmp_path: Path) -> None:
    """T2-FA1-03: Nonexistent --samplesheet path fails cleanly with non-zero exit code."""
    manifest = find_stub_manifest()
    res = run_nextflow_stub(
        samplesheet=tmp_path / "does_not_exist.csv",
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
    )
    assert res.returncode != 0, "Expected non-zero exit for missing samplesheet"


def test_t2_fa1_04_dna_mode_skips_rrna_depletion_tasks(tmp_path: Path) -> None:
    """T2-FA1-04: DNA mode executes 0 rRNA depletion tasks while RNA mode executes >=1."""
    manifest = find_stub_manifest()
    role_map = semantic_process_map()

    dna_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="dna"),
        manifest=manifest,
        mode="clinical",
        input_type="dna",
        tmp_path=tmp_path / "dna",
    )
    assert dna_res.returncode == 0, f"DNA -stub-run failed:\n{dna_res.stdout}\n{dna_res.stderr}"
    dna_roles = _trace_roles(dna_res.trace_rows, role_map)
    assert "rrna_deplete" not in dna_roles, (
        f"DNA mode must bypass rRNA depletion tasks, found roles: {dna_roles}"
    )

    rna_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "rna",
    )
    assert rna_res.returncode == 0
    rna_roles = _trace_roles(rna_res.trace_rows, role_map)
    assert "rrna_deplete" in rna_roles, f"RNA mode must run rRNA depletion, found roles: {rna_roles}"


def test_t2_fa1_05_wildlife_mode_skips_hprc_depletion_tasks(tmp_path: Path) -> None:
    """T2-FA1-05: Wildlife mode executes 0 HPRC host-depletion tasks while clinical executes >=1."""
    manifest = find_stub_manifest()
    role_map = semantic_process_map()

    wild_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="wildlife", input_type="rna"),
        manifest=manifest,
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path / "wildlife",
    )
    assert wild_res.returncode == 0, f"Wildlife -stub-run failed:\n{wild_res.stdout}\n{wild_res.stderr}"
    wild_roles = _trace_roles(wild_res.trace_rows, role_map)
    assert "hprc_deplete" not in wild_roles, (
        f"Wildlife mode must skip HPRC Kraken2 depletion, found roles: {wild_roles}"
    )

    clin_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "clinical",
    )
    assert clin_res.returncode == 0
    clin_roles = _trace_roles(clin_res.trace_rows, role_map)
    assert "hprc_deplete" in clin_roles, (
        f"Clinical mode must wire HPRC Kraken2 depletion, found roles: {clin_roles}"
    )


# ======================================================================
# FA2 Boundaries (5 tests)
# ======================================================================


def test_t2_fa2_01_gadi_highmem_queue_routing_boundary(tmp_path: Path) -> None:
    """T2-FA2-01: Gadi queue routing routes <=250.GB to normalbw and >250.GB to hugemem."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    params = cfg.get("params", {})
    thresh_gb = parse_nf_memory_gb(params.get("gadi_highmem_thresh"))
    assert thresh_gb is not None and abs(thresh_gb - 250.0) < 1e-3, (
        f"Expected gadi_highmem_thresh == 250.GB, got {params.get('gadi_highmem_thresh')!r}"
    )
    assert params.get("gadi_queue_standard") == "normalbw"

    process_cfg = cfg.get("process", {})
    diamond_mem_raw = (process_cfg.get("withLabel:process_diamond_chunk") or {}).get("memory")
    diamond_mem = evaluate_nf_memory_gb(diamond_mem_raw, params=params, attempt=1)
    assert diamond_mem is not None and abs(diamond_mem - 192.0) < 1e-3 and diamond_mem <= 250.0, (
        f"Expected process_diamond_chunk attempt-1 memory == 192.GB (<= 250.GB), got {diamond_mem} from {diamond_mem_raw!r}"
    )
    diamond_retry_mem = evaluate_nf_memory_gb(diamond_mem_raw, params=params, attempt=2)
    assert diamond_retry_mem is not None and diamond_retry_mem > 250.0, (
        f"Expected process_diamond_chunk retry scaling to cross 250.GB, got {diamond_retry_mem}"
    )

    queue_expr = str(process_cfg.get("queue") or "")
    assert "gadi_highmem_thresh" in queue_expr or "250" in queue_expr
    assert "gadi_queue_highmem" in queue_expr or "hugemem" in queue_expr
    assert "gadi_queue_standard" in queue_expr or "normalbw" in queue_expr


def test_t2_fa2_02_gadi_stage_core_nt_to_jobfs_toggle(tmp_path: Path) -> None:
    """T2-FA2-02: stage_core_nt_to_jobfs toggle raises process_blast_chunk ext.jobfs >= 300.GB."""
    default_cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path / "default")
    default_params = default_cfg.get("params") or {}
    assert default_params.get("stage_core_nt_to_jobfs") is False
    blast_default = (default_cfg.get("process") or {}).get("withLabel:process_blast_chunk") or {}
    default_jobfs = evaluate_nf_memory_gb(
        (blast_default.get("ext") or {}).get("jobfs"),
        params=default_params,
    )
    assert default_jobfs is not None and default_jobfs < 300.0, (
        f"Default blast_chunk ext.jobfs must be < 300.GB, got {default_jobfs}"
    )

    override_cfg = tmp_path / "stage_override.config"
    override_cfg.write_text("params.stage_core_nt_to_jobfs = true\n", encoding="utf-8")
    staged_cfg = run_nextflow_config_json(
        profile="gadi",
        tmp_path=tmp_path / "staged",
        config_files=(override_cfg,),
    )
    staged_params = staged_cfg.get("params") or {}
    assert staged_params.get("stage_core_nt_to_jobfs") is True
    blast_staged = (staged_cfg.get("process") or {}).get("withLabel:process_blast_chunk") or {}
    staged_jobfs = evaluate_nf_memory_gb(
        (blast_staged.get("ext") or {}).get("jobfs"),
        params=staged_params,
    )
    assert staged_jobfs is not None and staged_jobfs >= 300.0, (
        f"With stage_core_nt_to_jobfs=true, blast_chunk ext.jobfs must be >= 300.GB, got {staged_jobfs}"
    )

    # Also verify real Nextflow runtime evaluation with CLI `--stage_core_nt_to_jobfs true`
    rt_dir = tmp_path / "runtime_probe"
    rt_dir.mkdir(parents=True, exist_ok=True)
    probe_nf = rt_dir / "probe_jobfs.nf"
    probe_nf.write_text(
        (
            "nextflow.enable.dsl = 2\n"
            "process P_BLAST {\n"
            "    label 'process_blast_chunk'\n"
            "    exec:\n"
            "    println 'EVAL_JOBFS=' + task.ext.jobfs\n"
            "}\n"
            "workflow {\n"
            "    P_BLAST()\n"
            "}\n"
        ),
        encoding="utf-8",
    )
    local_override = rt_dir / "local.config"
    local_override.write_text(
        (
            "process.executor = 'local'\n"
            "process.beforeScript = ''\n"
            "process.scratch = null\n"
            "process.resourceLimits = [ cpus: 2, memory: 4.GB, time: 1.h ]\n"
            "singularity.enabled = false\n"
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(rt_dir / "nf.log"),
            "-c",
            str(REPO_ROOT / "nextflow.config"),
            "-c",
            str(local_override),
            "run",
            str(probe_nf),
            "-profile",
            "gadi",
            "--stage_core_nt_to_jobfs",
            "true",
            "-w",
            str(rt_dir / "work"),
        ],
        cwd=str(rt_dir),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert proc.returncode == 0, f"Runtime jobfs probe failed:\n{proc.stdout}\n{proc.stderr}"
    match = re.search(r"EVAL_JOBFS=(.+)", proc.stdout)
    assert match is not None, f"Missing EVAL_JOBFS in Nextflow output:\n{proc.stdout}"
    rt_jobfs = parse_nf_memory_gb(match.group(1).strip())
    assert rt_jobfs is not None and rt_jobfs >= 300.0, (
        f"Nextflow evaluated task.ext.jobfs={match.group(1)!r}, expected >= 300.GB"
    )


def test_t2_fa2_03_gadi_retry_exit_codes_and_bounded_max_retries(tmp_path: Path) -> None:
    """T2-FA2-03: Gadi errorStrategy retries transient PBS/OOM exit codes with bounded maxRetries."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    proc = cfg.get("process", {})
    max_retries = proc.get("maxRetries")
    assert isinstance(max_retries, int) and 1 <= max_retries <= 3, (
        f"Expected bounded maxRetries in [1, 3], got {max_retries!r}"
    )

    err_strategy = str(proc.get("errorStrategy") or "")
    assert "retry" in err_strategy and "finish" in err_strategy, (
        f"Expected retry/finish errorStrategy in resolved Gadi config, got {err_strategy!r}"
    )
    for code in ("137", "140", "143", "265", "271"):
        assert re.search(rf"\b{code}\b", err_strategy), (
            f"Resolved Gadi errorStrategy missing transient exit code {code}: {err_strategy!r}"
        )


def test_t2_fa2_04_gadi_cli_override_gadi_project(tmp_path: Path) -> None:
    """T2-FA2-04: CLI --gadi_project overrides params.gadi_project and process.project."""
    override_cfg = tmp_path / "project_override.config"
    override_cfg.write_text("params.gadi_project = 'xy99'\n", encoding="utf-8")
    cfg = run_nextflow_config_json(
        profile="gadi",
        tmp_path=tmp_path / "cfg_override",
        config_files=(override_cfg,),
    )
    assert cfg.get("params", {}).get("gadi_project") == "xy99"

    # Verify CLI `--gadi_project xy99` updates both params.gadi_project and process.project (task.project)
    rt_dir = tmp_path / "runtime_probe"
    rt_dir.mkdir(parents=True, exist_ok=True)
    probe_nf = rt_dir / "probe_project.nf"
    probe_nf.write_text(
        (
            "nextflow.enable.dsl = 2\n"
            "process P_PROJ {\n"
            "    exec:\n"
            "    println 'TASK_PROJECT=' + task.project\n"
            "}\n"
            "workflow {\n"
            "    println 'PARAM_PROJECT=' + params.gadi_project\n"
            "    P_PROJ()\n"
            "}\n"
        ),
        encoding="utf-8",
    )
    local_override = rt_dir / "local.config"
    local_override.write_text(
        (
            "process.executor = 'local'\n"
            "process.beforeScript = ''\n"
            "process.scratch = null\n"
            "process.resourceLimits = [ cpus: 2, memory: 4.GB, time: 1.h ]\n"
            "singularity.enabled = false\n"
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(rt_dir / "nf.log"),
            "-c",
            str(REPO_ROOT / "nextflow.config"),
            "-c",
            str(local_override),
            "run",
            str(probe_nf),
            "-profile",
            "gadi",
            "--gadi_project",
            "xy99",
            "-w",
            str(rt_dir / "work"),
        ],
        cwd=str(rt_dir),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert proc.returncode == 0, f"Runtime gadi_project probe failed:\n{proc.stdout}\n{proc.stderr}"
    assert "PARAM_PROJECT=xy99" in proc.stdout, (
        f"CLI --gadi_project xy99 did not update params.gadi_project:\n{proc.stdout}"
    )
    assert "TASK_PROJECT=xy99" in proc.stdout, (
        f"CLI --gadi_project xy99 did not update process.project:\n{proc.stdout}"
    )


def test_t2_fa2_05_gadi_singularity_binds_cover_all_storage_roots(tmp_path: Path) -> None:
    """T2-FA2-05: Gadi Singularity binds cover all 5 storage roots and $PBS_JOBFS."""
    cfg = run_nextflow_config_json(profile="gadi", tmp_path=tmp_path)
    run_opts = str(cfg.get("singularity", {}).get("runOptions") or "")
    gadi_text = (REPO_ROOT / "conf" / "profiles" / "gadi.config").read_text(encoding="utf-8")
    combined = f"{run_opts}\n{gadi_text}"
    for root in ("/scratch/on47", "/g/data/on47", "/g/data/xb25", "/scratch/bk56", "/g/data/bk56", "PBS_JOBFS"):
        assert root in combined, f"Singularity bind configuration missing '{root}'"
    assert "PBS_JOBFS" in str(cfg.get("singularity", {}).get("envWhitelist") or "")


def test_t2_fa2_06_gadi_cluster_options_single_comma_joined_dash_l(tmp_path: Path) -> None:
    """T2-FA2-06: Runtime Gadi clusterOptions emits one comma-joined -l ncpus=...,mem=...MB,jobfs=...,storage=... without -P."""
    rt_dir = tmp_path / "cluster_opts_probe"
    rt_dir.mkdir(parents=True, exist_ok=True)
    probe_nf = rt_dir / "probe_cluster_opts.nf"
    probe_nf.write_text(
        (
            "nextflow.enable.dsl = 2\n"
            "process P_DIAMOND {\n"
            "    label 'process_diamond_chunk'\n"
            "    exec:\n"
            "    println 'CLUSTER_OPTS=' + task.clusterOptions\n"
            "    println 'QUEUE_VAL=' + task.queue\n"
            "}\n"
            "workflow {\n"
            "    P_DIAMOND()\n"
            "}\n"
        ),
        encoding="utf-8",
    )
    local_override = rt_dir / "local.config"
    local_override.write_text(
        (
            "process.executor = 'local'\n"
            "executor.cpus = 48\n"
            "executor.memory = 256.GB\n"
            "process.beforeScript = ''\n"
            "process.scratch = null\n"
            "process.resourceLimits = [ cpus: 48, memory: 256.GB, time: 48.h ]\n"
            "singularity.enabled = false\n"
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(rt_dir / "nf.log"),
            "-c",
            str(REPO_ROOT / "nextflow.config"),
            "-c",
            str(local_override),
            "run",
            str(probe_nf),
            "-profile",
            "gadi",
            "-w",
            str(rt_dir / "work"),
        ],
        cwd=str(rt_dir),
        env=_base_env(),
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert proc.returncode == 0, f"clusterOptions probe failed:\n{proc.stdout}\n{proc.stderr}"
    match = re.search(r"CLUSTER_OPTS=(.+)", proc.stdout)
    assert match is not None, f"Missing CLUSTER_OPTS in output:\n{proc.stdout}"
    opts = match.group(1).strip()
    assert len(re.findall(r"(?:^|\s)-l\b", opts)) == 1, f"Expected single -l in clusterOptions: {opts!r}"
    assert "-P" not in opts, f"Unexpected -P in clusterOptions: {opts!r}"
    assert re.match(
        r"^-l\s+ncpus=28,mem=196608MB,jobfs=20GB,storage=scratch/on47\+gdata/on47\+gdata/xb25\+scratch/bk56\+gdata/bk56$",
        opts,
    ), f"Unexpected clusterOptions format: {opts!r}"
    q_match = re.search(r"QUEUE_VAL=(.+)", proc.stdout)
    assert q_match is not None and q_match.group(1).strip() == "normalbw", (
        f"Expected 192.GB DIAMOND attempt 1 to route to normalbw, got {q_match.group(1) if q_match else None!r}"
    )


# ======================================================================
# FA3 Boundaries (5 tests)
# ======================================================================


def test_t2_fa3_01_preflight_rejects_clinical_non_human_host(tmp_path: Path) -> None:
    """T2-FA3-01: Clinical preflight rejects non-human host Pteropus_alecto."""
    manifest = find_stub_manifest()
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")
    proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host",
            "Pteropus_alecto",
            "--out",
            str(tmp_path / "pf.json"),
            "--provenance-out",
            str(tmp_path / "prov.json"),
        ],
        cwd=REPO_ROOT,
    )
    assert proc.returncode == 1, f"Expected exit 1 for clinical non-human host, got {proc.returncode}"


def test_t2_fa3_02_preflight_rejects_corrupt_or_empty_fastq(tmp_path: Path) -> None:
    """T2-FA3-02: Corrupt or 0-byte .fastq.gz fails preflight (samplesheet_and_fastqs FAIL)."""
    manifest = find_stub_manifest()
    empty_fq = tmp_path / "empty_R1.fastq.gz"
    empty_fq.write_bytes(b"")
    valid_r2 = write_valid_fastq_gz(tmp_path / "empty_R2.fastq.gz", "r2")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    sheet = tmp_path / "bad_sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,is_negative_control",
                f"S1,{empty_fq},{valid_r2},L001,ATCACG,TAGATC,Homo_sapiens,9606,false",
                f"NTC,{ntc1},{ntc2},L001,CGATGT,CTCTCT,Homo_sapiens,9606,true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    out_report = tmp_path / "pf.json"
    proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(out_report),
            "--provenance-out",
            str(tmp_path / "prov.json"),
        ],
        cwd=REPO_ROOT,
    )
    assert proc.returncode == 1
    report = json.loads(out_report.read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in report["checks"]}
    assert by_name["samplesheet_and_fastqs"]["status"] == "FAIL"


def test_t2_fa3_03_preflight_fails_when_jobfs_budget_below_300gb(tmp_path: Path) -> None:
    """T2-FA3-03: preflight fails when --jobfs-budget-gb 200 cannot accommodate 180 GB diamond_nr + 50 GB headroom."""
    mock_site = tmp_path / "site"
    mock_backup = tmp_path / "backup"
    (mock_site / "core_nt").mkdir(parents=True)
    (mock_site / "core_nt" / "core_nt.nal").write_text("nal\n", encoding="utf-8")
    (mock_site / "diamond").mkdir(parents=True)
    (mock_site / "diamond" / "clustered_nr.dmnd").write_bytes(b"DMND")
    (mock_site / "kraken2" / "pluspf_20240319").mkdir(parents=True)
    (mock_site / "kraken2" / "pluspf_20240319" / "hash.k2d").write_bytes(b"K2")
    (mock_site / "kraken2" / "HPRC_db").mkdir(parents=True)
    (mock_site / "kraken2" / "HPRC_db" / "hash.k2d").write_bytes(b"K2HPRC")
    (mock_site / "bowtie2" / "metacoxi").mkdir(parents=True)
    (mock_site / "bowtie2" / "metacoxi" / "MetaCOXI.1.bt2").write_bytes(b"BT2")
    (mock_site / "bowtie2" / "metacoxi" / "MetaCOXI_Taxonomy_Metadata.tsv").write_text(
        "Accession\tSpecies_Taxid\nA\t9606\n", encoding="utf-8"
    )
    host_dir = mock_backup / "bowtie2" / "Homo_sapiens"
    host_dir.mkdir(parents=True)
    (host_dir / "Homo_sapiens.1.bt2").write_bytes(b"BT2")

    taxdump_dir = build_minimal_taxdump(mock_backup / "taxdump")
    cdd_dir = mock_backup / "blast"
    cdd_dir.mkdir(parents=True)
    (cdd_dir / "cdd.rps").write_bytes(b"CDD")

    override = tmp_path / "override.yaml"
    override.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Mock backup paths for JOBFS budget boundary test",
                "taxonomy": {"ncbi_taxdump": {"path": str(taxdump_dir)}},
                "hosts": {
                    "Homo_sapiens": {
                        "hostile_masked_bowtie2_prefix": str(host_dir / "Homo_sapiens")
                    }
                },
                "databases": {
                    "cdd_rpsblast": {"path": str(cdd_dir), "db_prefix": str(cdd_dir / "cdd")},
                    "diamond_nr": {"stage_to_jobfs_policy": "always", "recommended_jobfs_gb": 300.0},
                },
            }
        ),
        encoding="utf-8",
    )

    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")
    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,is_negative_control",
                f"S1,{fq1},{fq2},L001,ATCACG,TAGATC,Homo_sapiens,9606,false",
                f"NTC,{ntc1},{ntc2},L001,CGATGT,CTCTCT,Homo_sapiens,9606,true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    out_report = tmp_path / "pf.json"
    proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(REPO_ROOT / "db_manifest.yaml"),
            "--site-root",
            str(mock_site),
            "--db-override",
            str(override),
            "--jobfs-budget-gb",
            "200",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(out_report),
            "--provenance-out",
            str(tmp_path / "prov.json"),
        ],
        cwd=tmp_path,
    )
    assert proc.returncode == 1, f"Expected preflight fail for 200 GB JOBFS budget, got {proc.returncode}"
    report = json.loads(out_report.read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in report["checks"]}
    assert by_name["manifest_and_jobfs"]["status"] == "FAIL"


def test_t2_fa3_04_preflight_strict_clinical_ntc_missing_fails(tmp_path: Path) -> None:
    """T2-FA3-04: Clinical batch without NTC fails under --strict-clinical-ntc and passes with --no-strict-clinical-ntc."""
    manifest = find_stub_manifest()
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    sheet = tmp_path / "no_ntc.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,is_negative_control",
                f"S1,{fq1},{fq2},L001,ATCACG,TAGATC,Homo_sapiens,9606,false",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    strict_proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--strict-clinical-ntc",
            "--out",
            str(tmp_path / "strict.json"),
            "--provenance-out",
            str(tmp_path / "strict_prov.json"),
        ],
        cwd=REPO_ROOT,
    )
    assert strict_proc.returncode == 1

    relaxed_proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(manifest),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--no-strict-clinical-ntc",
            "--out",
            str(tmp_path / "relaxed.json"),
            "--provenance-out",
            str(tmp_path / "relaxed_prov.json"),
        ],
        cwd=REPO_ROOT,
    )
    assert relaxed_proc.returncode == 0, (
        f"Expected --no-strict-clinical-ntc to pass:\n{relaxed_proc.stdout}\n{relaxed_proc.stderr}"
    )


def test_t2_fa3_05_db_override_changes_manifest_sha256_and_requires_reason(tmp_path: Path) -> None:
    """T2-FA3-05: --db-override requires override_reason and deterministically updates manifest_sha256."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.manifest import load_manifest

    manifest = find_stub_manifest()
    _, base_sha = load_manifest(manifest)
    samplesheet = find_stub_samplesheet(mode="clinical", input_type="rna")

    bad_override = tmp_path / "bad_override.yaml"
    bad_override.write_text(
        yaml.safe_dump({"override_reason": "   ", "databases": {"diamond_nr": {"version": "v2"}}}),
        encoding="utf-8",
    )
    bad_proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--db-override",
            str(bad_override),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(tmp_path / "bad_pf.json"),
            "--provenance-out",
            str(tmp_path / "bad_prov.json"),
        ],
        cwd=REPO_ROOT,
    )
    assert bad_proc.returncode == 1

    good_override = tmp_path / "good_override.yaml"
    good_override.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Pin updated diamond_nr metadata version",
                "databases": {"diamond_nr": {"version": "2026-11-27-patched"}},
            }
        ),
        encoding="utf-8",
    )
    prov_out = tmp_path / "good_prov.json"
    good_proc = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(samplesheet),
            "--manifest",
            str(manifest),
            "--db-override",
            str(good_override),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(tmp_path / "good_pf.json"),
            "--provenance-out",
            str(prov_out),
        ],
        cwd=REPO_ROOT,
    )
    assert good_proc.returncode == 0, f"Valid --db-override failed:\n{good_proc.stdout}\n{good_proc.stderr}"
    prov = json.loads(prov_out.read_text(encoding="utf-8"))
    assert prov["manifest_sha256"] != base_sha
    assert prov["override_reasons"] == ["Pin updated diamond_nr metadata version"]


# ======================================================================
# FA4 Boundaries (5 tests)
# ======================================================================


def test_t2_fa4_01_no_latest_tags_in_dockerfiles_or_ci() -> None:
    """T2-FA4-01: Neither Dockerfiles nor GHCR workflow use `:latest` image tags."""
    for role in EXPECTED_CONTAINER_ROLES:
        df = CONTAINERS_DIR / role / "Dockerfile"
        assert df.exists(), f"Missing {df}"
        text = df.read_text(encoding="utf-8")
        assert not re.search(r"pathogen-disco-[a-z]+:latest\b", text), f"{df} uses :latest"
        assert "amrfinder/latest" not in text.lower()
    wf_text = GHCR_WORKFLOW_PATH.read_text(encoding="utf-8")
    assert ":latest" not in wf_text, f"{GHCR_WORKFLOW_PATH} must not publish :latest tags"


def test_t2_fa4_02_core_dockerfile_uses_frozen_uv_lock_without_dev() -> None:
    """T2-FA4-02: containers/core/Dockerfile installs via `uv sync --frozen --no-dev`."""
    core_df = CONTAINERS_DIR / "core" / "Dockerfile"
    assert core_df.exists(), f"Missing {core_df}"
    text = core_df.read_text(encoding="utf-8")
    assert "uv sync" in text
    assert "--frozen" in text
    assert "--no-dev" in text
    assert "pathogen-disco-core" in text


def test_t2_fa4_03_rrna_dockerfile_isolated_from_qc_and_no_cuda_bloat() -> None:
    """T2-FA4-03: containers/rrna/Dockerfile is CPU-only ONNX, and containers/qc/Dockerfile excludes ribodetector."""
    rrna_df = CONTAINERS_DIR / "rrna" / "Dockerfile"
    qc_df = CONTAINERS_DIR / "qc" / "Dockerfile"
    assert rrna_df.exists() and qc_df.exists()

    rrna_text = rrna_df.read_text(encoding="utf-8").lower()
    assert "onnxruntime" in rrna_text
    assert "nvidia/cuda" not in rrna_text and "torch-cuda" not in rrna_text

    qc_text = qc_df.read_text(encoding="utf-8").lower()
    assert "ribodetector" not in qc_text, "RiboDetector must stay isolated in containers/rrna/Dockerfile"


def test_t2_fa4_04_dockerfiles_non_root_readable_permissions_and_locale() -> None:
    """T2-FA4-04: Dockerfiles avoid non-readable /root/.local traps and expose UTF-8 locale or PATH."""
    for role in EXPECTED_CONTAINER_ROLES:
        df = CONTAINERS_DIR / role / "Dockerfile"
        assert df.exists(), f"Missing {df}"
        text = df.read_text(encoding="utf-8")
        assert "ENV PATH=" in text or "ENV PATH " in text or "/opt/" in text or "/usr/local/" in text, (
            f"{df} should place tools on system PATH outside /root"
        )
        assert "/root/.local/bin" not in text or "chmod" in text, (
            f"{df} must not hide runtime binaries under unreadable /root/.local/bin"
        )
        assert "UTF-8" in text or "utf-8" in text or "C.UTF-8" in text or "en_US.UTF-8" in text, (
            f"{df} should set UTF-8 locale (`LANG`/`LC_ALL`)"
        )


def test_t2_fa4_05_ghcr_workflow_matrix_exact_6_roles_no_arm64_default() -> None:
    """T2-FA4-05: GHCR workflow builds exact 6 roles targeting linux/amd64 (never arm64-only)."""
    data = parse_yaml_file(GHCR_WORKFLOW_PATH)
    serialized = json.dumps(data)
    assert "linux/amd64" in serialized
    assert "linux/arm64" not in serialized, "containers.yml must target linux/amd64, not linux/arm64"
    for role in EXPECTED_CONTAINER_ROLES:
        assert re.search(rf"\b{role}\b", serialized), f"Missing role '{role}' in GHCR matrix"


# ======================================================================
# FA5 Boundaries (5 tests)
# ======================================================================


def test_t2_fa5_01_gadi_pull_fails_loudly_on_singularity_pull_error(tmp_path: Path) -> None:
    """T2-FA5-01: gadi_pull_containers.sh exits non-zero when `singularity pull` fails."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path, pull_exit_code=1)
    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode != 0, "Pull script must fail loudly when singularity pull returns 1"


def test_t2_fa5_02_gadi_pull_handles_missing_user_or_custom_cache_env(tmp_path: Path) -> None:
    """T2-FA5-02: Pull script respects custom NXF_SINGULARITY_CACHEDIR and guards unset USER."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    custom_cache = tmp_path / "custom_sif_dir"
    custom_env = dict(sandbox.env)
    custom_env["NXF_SINGULARITY_CACHEDIR"] = str(custom_cache)
    custom_env.pop("SINGULARITY_CACHE_DIR", None)

    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=custom_env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, f"Custom cache dir failed:\n{proc.stdout}\n{proc.stderr}"
    assert any(custom_cache.glob("*.sif")), f"No .sif files created in {custom_cache}"

    no_user_env = dict(sandbox.env)
    no_user_env.pop("USER", None)
    no_user_env.pop("NXF_SINGULARITY_CACHEDIR", None)
    no_user_env.pop("SINGULARITY_CACHE_DIR", None)
    # Without USER or explicit cache dir, $(id -un) resolves a non-empty user and never `/scratch/on47//`
    no_user_dry = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT), "--dry-run"],
        cwd=str(tmp_path),
        env=no_user_env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert no_user_dry.returncode == 0, (
        f"--dry-run with unset USER failed:\n{no_user_dry.stdout}\n{no_user_dry.stderr}"
    )
    combined_dry = no_user_dry.stdout + "\n" + no_user_dry.stderr
    assert "/scratch/on47//" not in combined_dry, (
        f"Empty user segment leaked into cache path:\n{combined_dry}"
    )
    assert re.search(
        r"NXF_SINGULARITY_CACHEDIR:/scratch/on47/[A-Za-z0-9_.-]+/nxf_singularity_cache",
        no_user_dry.stdout,
    ), f"Expected non-empty user fallback via id -un in dry-run output:\n{no_user_dry.stdout}"

    empty_cache_proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT), "--cache-dir", ""],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert empty_cache_proc.returncode != 0, (
        "Expected pull script to fail clearly when --cache-dir is empty"
    )


def test_t2_fa5_03_gadi_pull_never_writes_to_dot_singularity_in_home(tmp_path: Path) -> None:
    """T2-FA5-03: Pull script succeeds even when $HOME is read-only (chmod 555)."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    sandbox.home_dir.chmod(0o555)
    try:
        proc = subprocess.run(
            ["bash", str(GADI_PULL_SCRIPT)],
            cwd=str(tmp_path),
            env=sandbox.env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        assert proc.returncode == 0, f"Pull script failed with read-only HOME:\n{proc.stdout}\n{proc.stderr}"
    finally:
        sandbox.home_dir.chmod(0o755)


def test_t2_fa5_04_gadi_pull_rejects_or_handles_corrupt_zero_byte_sif(tmp_path: Path) -> None:
    """T2-FA5-04: Pre-existing 0-byte .sif is re-pulled/repaired or rejected (never left 0-byte with rc=0)."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    sandbox.cache_dir.mkdir(parents=True, exist_ok=True)
    zero_sif = sandbox.cache_dir / "ghcr.io-jsede-pathogen-disco-qc-2.0.0.sif"
    zero_sif.write_bytes(b"")

    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    if proc.returncode == 0:
        assert zero_sif.stat().st_size > 0, (
            f"Pull script exited 0 while leaving corrupt 0-byte {zero_sif}"
        )


def test_t2_fa5_05_gadi_pull_uses_docker_uri_scheme(tmp_path: Path) -> None:
    """T2-FA5-05: Every singularity pull uses `docker://ghcr.io/jsede/pathogen-disco-<role>:2.0.0`."""
    assert GADI_PULL_SCRIPT.exists(), f"Missing {GADI_PULL_SCRIPT}"
    sandbox = mock_singularity_env(tmp_path)
    proc = subprocess.run(
        ["bash", str(GADI_PULL_SCRIPT)],
        cwd=str(tmp_path),
        env=sandbox.env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0
    log_text = sandbox.log_file.read_text(encoding="utf-8")
    for role in EXPECTED_CONTAINER_ROLES:
        assert f"docker://ghcr.io/jsede/pathogen-disco-{role}:2.0.0" in log_text, (
            f"Missing docker:// URI for role '{role}' in singularity calls:\n{log_text}"
        )


# ======================================================================
# FA6 Boundaries (5 tests)
# ======================================================================


def test_t2_fa6_01_stub_fastq_headers_and_pair_counts_valid() -> None:
    """T2-FA6-01: Every stub .fastq.gz is valid gzip with '@' headers, 4-line records, and matching R1/R2 counts."""
    assert FIXTURES_STUB_DIR.exists(), f"Missing {FIXTURES_STUB_DIR}"
    fastqs = sorted(FIXTURES_STUB_DIR.rglob("*.fastq.gz"))
    assert fastqs, f"No .fastq.gz files under {FIXTURES_STUB_DIR}"

    line_counts: dict[Path, int] = {}
    for fq in fastqs:
        with gzip.open(fq, "rt", encoding="utf-8") as handle:
            lines = handle.read().splitlines()
        assert lines, f"Empty FASTQ: {fq}"
        assert len(lines) % 4 == 0, f"FASTQ {fq} line count {len(lines)} is not divisible by 4"
        assert lines[0].startswith("@"), f"FASTQ {fq} does not start with '@'"
        assert lines[2].startswith("+"), f"FASTQ {fq} missing '+' separator on line 3"
        line_counts[fq] = len(lines)

    for sheet in list_stub_samplesheets():
        for row in read_samplesheet_rows(sheet):
            fq1 = row.get("fastq_1") or row.get("r1") or ""
            fq2 = row.get("fastq_2") or row.get("r2") or ""
            if fq1 and fq2:
                p1 = (REPO_ROOT / fq1) if not Path(fq1).is_absolute() else Path(fq1)
                p2 = (REPO_ROOT / fq2) if not Path(fq2).is_absolute() else Path(fq2)
                if p1 in line_counts and p2 in line_counts:
                    assert line_counts[p1] == line_counts[p2], (
                        f"R1/R2 read count mismatch for {row.get('sample_id')}: {p1} vs {p2}"
                    )


def test_t2_fa6_02_stub_samplesheets_have_unique_ids_and_valid_hosts() -> None:
    """T2-FA6-02: Stub samplesheets have unique sample_ids, lane/index columns, and valid manifest hosts."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.manifest import load_manifest

    manifest, _ = load_manifest(find_stub_manifest())
    for sheet in list_stub_samplesheets():
        rows = read_samplesheet_rows(sheet)
        assert rows, f"Empty samplesheet: {sheet}"
        sids = [r["sample_id"] for r in rows]
        assert len(sids) == len(set(sids)), f"Duplicate sample_id in {sheet}: {sids}"
        for row in rows:
            assert row.get("flowcell_lane") and row.get("i7_index") and row.get("i5_index"), (
                f"Missing lane/index metadata in {sheet}: {row}"
            )
            host_name = row.get("declared_host_name") or row.get("host") or ""
            if host_name:
                assert host_name in manifest.hosts, (
                    f"Host '{host_name}' in {sheet} missing from mini_manifest.yaml hosts"
                )


def test_t2_fa6_03_no_untracked_or_modified_files_in_base_scripts() -> None:
    """T2-FA6-03: Base_scripts/ has zero modified or untracked files in git."""
    untracked = subprocess.run(
        ["git", "ls-files", "--others", "--exclude-standard", "--", "Base_scripts/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert untracked.returncode == 0 and untracked.stdout.strip() == "", (
        f"Untracked files in Base_scripts/:\n{untracked.stdout}"
    )
    diff_head = subprocess.run(
        ["git", "diff", "HEAD", "--", "Base_scripts/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert diff_head.returncode == 0 and diff_head.stdout.strip() == "", (
        f"Modified files in Base_scripts/:\n{diff_head.stdout}"
    )


def test_t2_fa6_04_stub_taxdump_has_4_required_dmps_and_valid_nodes() -> None:
    """T2-FA6-04: Stub TaxDump in mini_manifest.yaml has all 4 .dmp files and loads via load_taxdump."""
    _core_src_on_sys_path()
    from pathogen_disco.consensus.taxdump import load_taxdump
    from pathogen_disco.schemas.manifest import load_manifest

    manifest, _ = load_manifest(find_stub_manifest())
    taxdump_path = Path(manifest.taxonomy.ncbi_taxdump.path)
    if not taxdump_path.is_absolute():
        taxdump_path = REPO_ROOT / taxdump_path
    assert taxdump_path.is_dir(), f"Missing stub taxdump directory: {taxdump_path}"
    for req in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
        p = taxdump_path / req
        assert p.exists() and p.stat().st_size > 0, f"Missing/empty TaxDump file: {p}"
    idx = load_taxdump(taxdump_path)
    assert len(idx.nodes) > 0 and len(idx.names) > 0


def test_t2_fa6_05_no_stale_placeholders_in_configs_or_manifests() -> None:
    """T2-FA6-05: Configs and manifests contain zero unresolved <PLACEHOLDER>/TODO/FIXME tokens."""
    targets = [
        REPO_ROOT / "nextflow.config",
        REPO_ROOT / "db_manifest.yaml",
        REPO_ROOT / "mini_manifest.yaml",
        *(sorted((REPO_ROOT / "conf").rglob("*.config")) if (REPO_ROOT / "conf").exists() else []),
    ]
    for path in targets:
        assert path.exists(), f"Missing expected config/manifest: {path}"
        text = path.read_text(encoding="utf-8")
        assert not re.search(r"<[A-Z_]{3,}>", text), f"Unresolved placeholder token in {path}"
        assert not re.search(r"\b(?:TODO|FIXME)\b", text), f"Stale TODO/FIXME token in {path}"
