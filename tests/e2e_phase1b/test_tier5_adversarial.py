"""Tier 5 — White-box adversarial hardening & edge-case tests across Phase 1b."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from conftest import (
    REPO_ROOT,
    _base_env,
    _core_src_on_sys_path,
    find_stub_manifest,
    find_stub_samplesheet,
    run_nextflow_stub,
    write_valid_fastq_gz,
)

pytestmark = pytest.mark.tier5

BIN_DIR: Path = REPO_ROOT / "bin"


def _write_minimal_stub_dbs(dst: Path) -> None:
    """Copy checked-in stub DB tree into `dst` (e.g. a path containing spaces)."""
    src = REPO_ROOT / "tests" / "fixtures" / "stub" / "dbs"
    for item in src.rglob("*"):
        rel = item.relative_to(src)
        target = dst / rel
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())


def test_t5_01_preflight_site_root_with_spaces_stub_run(tmp_path: Path) -> None:
    """T5-01: `--site_root` containing spaces must pass PREFLIGHT without shell word-splitting."""
    site_dir = tmp_path / "site with spaces"
    _write_minimal_stub_dbs(site_dir)

    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        extra_args=("--site_root", str(site_dir)),
    )
    assert res.returncode == 0, (
        f"PREFLIGHT failed when --site_root contained spaces:\n{res.stdout}\n{res.stderr}"
    )
    prov_files = res.find_outputs("provenance.json")
    assert prov_files, "Expected provenance.json after --site_root with spaces"
    prov = json.loads(prov_files[0].read_text(encoding="utf-8"))
    assert prov["resolved_manifest"]["site_root"] == str(site_dir)


def test_t5_02_host_case_insensitive_and_taxid_only_propagation(tmp_path: Path) -> None:
    """T5-02: Case-variant host names and taxid-only host rows must resolve canonical manifest host."""
    fq1_a = write_valid_fastq_gz(tmp_path / "h1_R1.fastq.gz", "h1")
    fq2_a = write_valid_fastq_gz(tmp_path / "h1_R2.fastq.gz", "h1")
    fq1_b = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    fq2_b = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    # 1. Lowercase declared_host_name (`homo_sapiens`) in clinical RNA
    clin_sheet = tmp_path / "clin_lower_host.csv"
    clin_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1_a},{fq2_a},batch_001,homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{fq1_b},{fq2_b},batch_001,homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    clin_res = run_nextflow_stub(
        samplesheet=clin_sheet,
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "clin_lower",
    )
    assert clin_res.returncode == 0, f"Lowercase host stub-run failed:\n{clin_res.stderr}"
    ctx = json.loads((clin_res.outdir / "qc" / "S1.sample_context.json").read_text(encoding="utf-8"))
    assert ctx["sex_system"] == "XY", f"Expected sex_system=='XY' for homo_sapiens, got {ctx}"

    # 2. Wildlife samplesheet specifying declared_host_taxid=9402 without declared_host_name
    bat_sheet = tmp_path / "wild_taxid_only.csv"
    bat_sheet.write_text(
        "\n".join(
            [
                "sample_id,r1,r2,batch_id,declared_host_taxid,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"BAT_1,{fq1_a},{fq2_a},batch_001,9402,L001,ATTACTCG,TATAGCCT,false,3",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    wild_res = run_nextflow_stub(
        samplesheet=bat_sheet,
        manifest=find_stub_manifest(),
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path / "wild_taxid",
    )
    assert wild_res.returncode == 0, f"Taxid-only host stub-run failed:\n{wild_res.stderr}"
    bat_ctx = json.loads(
        (wild_res.outdir / "qc" / "BAT_1.sample_context.json").read_text(encoding="utf-8")
    )
    assert bat_ctx["declared_host_name"] == "Pteropus_alecto", (
        f"Expected declared_host_taxid=9402 to resolve to Pteropus_alecto, got {bat_ctx}"
    )


def test_t5_03_batch_manifest_batch_id_mismatch_must_not_bypass_completeness(
    tmp_path: Path,
) -> None:
    """T5-03: Passing --batch_manifest with non-default batch_id must enforce completeness (not silently ignore missing samples)."""
    fq1_a = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2_a = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    fq1_b = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    fq2_b = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1_a},{fq2_a},my_custom_batch,Homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{fq1_b},{fq2_b},my_custom_batch,Homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    bm = tmp_path / "batch_manifest.tsv"
    bm.write_text(
        "\n".join(
            [
                "sample_id\tbatch_id\tis_negative_control\tstatus\tflowcell_lane\ti7_index\ti5_index",
                "S1\tmy_custom_batch\tfalse\tCOMPLETED\tL001\tATTACTCG\tTATAGCCT",
                "S_MISSING\tmy_custom_batch\tfalse\tCOMPLETED\tL001\tGGGGGGGG\tCCCCCCCC",
                "NTC\tmy_custom_batch\ttrue\tCOMPLETED\tL001\tTCCGGAGA\tCCTATCCT",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path,
        extra_args=("--batch_manifest", str(bm)),
    )
    assert res.returncode != 0, (
        "BATCH_QC must fail loudly when --batch_manifest contains missing sample S_MISSING "
        "even if --batch_id was left at Nextflow default 'batch_001'"
    )


def test_t5_04_direct_gdata_policy_never_stages_to_jobfs(tmp_path: Path) -> None:
    """T5-04: `stage_to_jobfs_policy: direct_gdata` must bypass $PBS_JOBFS staging in script mode."""
    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    jobfs_dir = tmp_path / "jobfs"
    jobfs_dir.mkdir()
    db_dir = tmp_path / "db"
    db_dir.mkdir()
    dmnd_file = db_dir / "clustered_nr.dmnd"
    dmnd_file.write_text("MOCK_DMND\n", encoding="utf-8")
    cdd_prefix = db_dir / "cdd"
    (db_dir / "cdd.rps").write_text("MOCK_CDD\n", encoding="utf-8")

    # Symlink repo bin scripts + mock diamond/rpsblast
    for script in BIN_DIR.iterdir():
        if script.is_file():
            os.symlink(script, bin_dir / script.name)

    diamond_mock = bin_dir / "diamond"
    diamond_mock.write_text(
        "#!/usr/bin/env bash\n"
        'echo "DIAMOND_ARGS=$*" >&2\n'
        'if [[ "$*" != *"--block-size 8"* ]] || [[ "$*" != *"-c 1"* ]] || [[ "$*" != *"--tmpdir"* ]]; then\n'
        '  echo "MISSING_BLOCK_OR_TMPDIR_FLAGS: $*" >&2; exit 8;\n'
        "fi\n"
        f'if [[ "$*" == *"--db {jobfs_dir}"* ]] || [[ -e "{jobfs_dir}/clustered_nr.dmnd" ]]; then\n'
        '  echo "STAGED_DMND_TO_JOBFS_UNEXPECTEDLY" >&2; exit 9;\n'
        "fi\n",
        encoding="utf-8",
    )
    diamond_mock.chmod(0o755)

    rps_mock = bin_dir / "rpsblast"
    rps_mock.write_text(
        "#!/usr/bin/env bash\n"
        'echo "RPS_ARGS=$*" >&2\n'
        f'if [[ "$*" == *"{jobfs_dir}"* ]]; then echo "STAGED_TO_JOBFS_UNEXPECTEDLY" >&2; exit 9; fi\n',
        encoding="utf-8",
    )
    rps_mock.chmod(0o755)

    chunk_fa = tmp_path / "chunk.fa"
    chunk_fa.write_text(">orf1\nMASTKVLGDRMASTKVLGDRMASTKVLGDRMASTKVLGDR\n", encoding="utf-8")

    probe_nf = tmp_path / "probe_stage.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ DIAMOND_BLASTP_NR }} from '{REPO_ROOT}/modules/local/diamond_blastp_nr'",
                f"include {{ RPSBLAST_CDD }} from '{REPO_ROOT}/modules/local/rpsblast_cdd'",
                "workflow {",
                "    def meta = [id: 'S1', mode: 'clinical', input_type: 'rna']",
                "    def mmap = [databases: [",
                f"        diamond_nr: [path: '{dmnd_file}', stage_to_jobfs_policy: 'direct_gdata'],",
                f"        cdd_rpsblast: [db_prefix: '{cdd_prefix}', path: '{db_dir}', stage_to_jobfs_policy: 'direct_gdata']",
                "    ]]",
                f"    DIAMOND_BLASTP_NR(Channel.of(tuple('S1', meta, file('{chunk_fa}'))), Channel.value('sha1'), Channel.value(mmap))",
                f"    RPSBLAST_CDD(Channel.of(tuple('S1', meta, file('{chunk_fa}'))), Channel.value('sha1'), Channel.value(mmap))",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    probe_cfg = tmp_path / "probe.config"
    probe_cfg.write_text(
        "params.diamond_evalue = '1e-5'\nparams.cdd_evalue = '1e-5'\n",
        encoding="utf-8",
    )

    env = _base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}", "PBS_JOBFS": str(jobfs_dir)})
    proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(tmp_path / "nf.log"),
            "-c",
            str(probe_cfg),
            "run",
            str(probe_nf),
            "-w",
            str(tmp_path / "work"),
        ],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, (
        f"direct_gdata policy staged to PBS_JOBFS or failed:\n{proc.stdout}\n{proc.stderr}"
    )
    assert list(jobfs_dir.iterdir()) == [], (
        f"Expected empty PBS_JOBFS under direct_gdata, found: {list(jobfs_dir.iterdir())}"
    )


def test_t5_05_prepare_preflight_inputs_strips_csv_whitespace_and_supports_r1_r2(
    tmp_path: Path,
) -> None:
    """T5-05: prepare_preflight_inputs.py strips header/field whitespace and resolves r1/r2 columns."""
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    sheet = tmp_path / "ws.csv"
    sheet.write_text(
        f" sample_id , r1 , r2 , flowcell_lane , i7_index , i5_index \n"
        f" S_WS , {fq1} , {fq2} , L001 , ATCACG , TAGATC \n",
        encoding="utf-8",
    )
    out_ss = tmp_path / "resolved.csv"
    out_meta = tmp_path / "samples_meta.json"
    out_sr = tmp_path / "site_root.txt"

    proc = subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "prepare_preflight_inputs.py"),
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(find_stub_manifest()),
            "--launch-dir",
            str(tmp_path),
            "--project-dir",
            str(REPO_ROOT),
            "--samplesheet-dir",
            str(tmp_path),
            "--manifest-dir",
            str(REPO_ROOT),
            "--out-samplesheet",
            str(out_ss),
            "--out-samples-meta",
            str(out_meta),
            "--out-site-root",
            str(out_sr),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    assert len(meta) == 1
    assert meta[0]["sample_id"] == "S_WS", f"Whitespace header broke sample_id: {meta}"
    assert meta[0]["fastq_1"] == str(fq1.resolve())
    assert meta[0]["fastq_2"] == str(fq2.resolve())
    assert meta[0]["flowcell_lane"] == "L001"


def test_t5_06_check_jobfs_headroom_symlinks_and_threshold(tmp_path: Path) -> None:
    """T5-06: check_jobfs_headroom.sh dereferences symlinks (`du -skL`) and fails loudly on insufficient headroom."""
    script = BIN_DIR / "check_jobfs_headroom.sh"
    jobfs = tmp_path / "jobfs"
    real_db = tmp_path / "real_db"
    jobfs.mkdir()
    real_db.mkdir()
    (real_db / "payload.bin").write_bytes(b"\x00" * (2 * 1024 * 1024))
    sym_db = tmp_path / "sym_db"
    os.symlink(real_db, sym_db)

    ok_proc = subprocess.run(
        ["bash", str(script), str(jobfs), str(sym_db), "0"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert ok_proc.returncode == 0, f"Unexpected failure on sufficient space: {ok_proc.stderr}"

    fail_proc = subprocess.run(
        ["bash", str(script), str(jobfs), str(sym_db), "999999"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert fail_proc.returncode == 1
    assert "Insufficient JOBFS space" in fail_proc.stderr

    # Verify du -skL vs du -sk: db= in error message must reflect >= 2048 KB, never 0 KB
    assert "db=0KB" not in fail_proc.stderr, (
        f"check_jobfs_headroom.sh measured symlink as 0KB instead of dereferencing target:\n{fail_proc.stderr}"
    )


def test_t5_07_run_config_drives_2x2_mode_and_input_type(tmp_path: Path) -> None:
    """T5-07: `--run_config` alone drives mode/input_type/host without requiring duplicate CLI flags."""
    run_cfg = REPO_ROOT / "tests" / "fixtures" / "stub" / "run_configs" / "wildlife_dna.yaml"
    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="wildlife", input_type="dna"),
        manifest=find_stub_manifest(),
        mode=None,
        input_type=None,
        tmp_path=tmp_path,
        extra_args=("--run_config", str(run_cfg)),
    )
    assert res.returncode == 0, (
        f"--run_config wildlife_dna.yaml failed without explicit --mode/--input_type:\n{res.stdout}\n{res.stderr}"
    )
    prov_files = res.find_outputs("provenance.json")
    assert prov_files
    prov = json.loads(prov_files[0].read_text(encoding="utf-8"))
    assert prov["mode"] == "wildlife"
    assert prov["input_type"] == "dna"


def test_t5_08_nextflow_workflow_accounting_and_shadow_audit_e2e(tmp_path: Path) -> None:
    """T5-08: `--workflow accounting` (with qstat_json + collision guard) and `--workflow shadow_audit` work via Nextflow."""
    trace_file = tmp_path / "pipeline_trace.txt"
    with trace_file.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "task_id",
                "hash",
                "native_id",
                "name",
                "status",
                "exit",
                "submit",
                "start",
                "complete",
                "duration",
                "realtime",
                "%cpu",
                "peak_rss",
                "peak_vmem",
                "rchar",
                "wchar",
            ]
        )
        w.writerow(
            [
                "1",
                "aa/111111",
                "12345.gadi-pbs",
                "PATHOGEN_DISCO:PREFLIGHT (clinical:rna)",
                "COMPLETED",
                "0",
                "2026-11-27 00:00:00.000",
                "2026-11-27 00:00:01.000",
                "2026-11-27 00:00:11.000",
                "10s",
                "10s",
                "100.0%",
                "512 MB",
                "1 GB",
                "1 MB",
                "1 MB",
            ]
        )

    qstat_file = tmp_path / "qstat.json"
    qstat_file.write_text(
        json.dumps(
            {
                "Jobs": {
                    "12345.gadi-pbs": {
                        "queue": "normal",
                        "Resource_List": {"ncpus": 1, "mem": "4gb", "jobfs": "2gb", "walltime": "00:30:00"},
                        "resources_used": {"cput": "00:00:10", "walltime": "00:00:10", "mem": "512mb", "jobfs": "10mb"},
                    }
                }
            }
        ),
        encoding="utf-8",
    )

    acct_res = run_nextflow_stub(
        samplesheet=None,
        manifest=None,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "acct",
        with_dag=False,
        with_trace=False,
        extra_args=(
            "--workflow",
            "accounting",
            "--trace_file",
            str(trace_file),
            "--qstat_json",
            str(qstat_file),
            "--gadi_project",
            "on47",
        ),
    )
    assert acct_res.returncode == 0, f"--workflow accounting failed:\n{acct_res.stdout}\n{acct_res.stderr}"
    assert acct_res.find_outputs("su_accounting_report.json")
    assert acct_res.find_outputs("su_accounting_report.tsv")

    # Trace collision guard: --trace_file inside <outdir>/pipeline_info/trace.txt must fail loudly
    coll_outdir = tmp_path / "coll_out"
    (coll_outdir / "pipeline_info").mkdir(parents=True)
    coll_trace = coll_outdir / "pipeline_info" / "trace.txt"
    coll_trace.write_text(trace_file.read_text(encoding="utf-8"), encoding="utf-8")
    coll_res = run_nextflow_stub(
        samplesheet=None,
        manifest=None,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "coll",
        outdir=coll_outdir,
        with_dag=False,
        with_trace=False,
        extra_args=("--workflow", "accounting", "--trace_file", str(coll_trace)),
    )
    assert coll_res.returncode != 0, "Expected collision error when --trace_file == <outdir>/pipeline_info/trace.txt"

    # Shadow audit workflow
    v1_sum = REPO_ROOT / "tests" / "fixtures" / "stub" / "shadow_v1" / "CLIN_RNA_POS_S1.pipeline-summary.tsv"
    v2_rep = tmp_path / "CLIN_RNA_POS_S1.sample_report.json"
    v2_rep.write_text(json.dumps({"sample_id": "CLIN_RNA_POS_S1", "calls": []}), encoding="utf-8")
    sa_res = run_nextflow_stub(
        samplesheet=None,
        manifest=None,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "shadow",
        with_dag=False,
        with_trace=False,
        extra_args=(
            "--workflow",
            "shadow_audit",
            "--v1_summary",
            str(v1_sum),
            "--v2_report",
            str(v2_rep),
            "--sample_id",
            "CLIN_RNA_POS_S1",
        ),
    )
    assert sa_res.returncode == 0, f"--workflow shadow_audit failed:\n{sa_res.stdout}\n{sa_res.stderr}"
    assert sa_res.find_outputs("shadow_delta_report.json")
    assert sa_res.find_outputs("shadow_delta_report.tsv")


def test_t5_09_sortmerna_branch_and_invalid_rrna_engine(tmp_path: Path) -> None:
    """T5-09: `--rrna_engine sortmerna` routes to RRNA_DEPLETE_SORTMERNA and invalid engine fails loudly."""
    manifest = find_stub_manifest()
    sheet = find_stub_samplesheet(mode="clinical", input_type="rna")

    sort_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "sortmerna",
        extra_args=("--rrna_engine", "sortmerna"),
    )
    assert sort_res.returncode == 0, f"--rrna_engine sortmerna failed:\n{sort_res.stderr}"
    names = [r.get("name", "") for r in sort_res.trace_rows]
    assert any("RRNA_DEPLETE_SORTMERNA" in n for n in names)
    assert not any("RRNA_DEPLETE_RIBODETECTOR" in n for n in names)

    bad_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "bad_engine",
        extra_args=("--rrna_engine", "invalid_rrna"),
    )
    assert bad_res.returncode != 0


def test_t5_10_multichunk_scatter_gather_and_empty_low_coding_and_all_zero_contigs(
    tmp_path: Path,
) -> None:
    """T5-10: Multi-chunk scatter-gather (`chunk_size=1`), 1-contig empty low-coding, and all-0-contig cohort pass."""
    manifest = find_stub_manifest()

    # 1. Multi-chunk scatter-gather
    mc_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "multichunk",
        extra_args=(
            "--blast_chunk_size",
            "1",
            "--diamond_blastp_chunk_size",
            "1",
            "--diamond_blastx_chunk_size",
            "1",
            "--cdd_chunk_size",
            "1",
        ),
    )
    assert mc_res.returncode == 0, f"Multi-chunk scatter-gather failed:\n{mc_res.stderr}"
    blastn_tasks = [r for r in mc_res.trace_rows if "BLASTN_CORE_NT" in r.get("name", "")]
    assert len(blastn_tasks) == 3, f"Expected 3 BLASTn chunk tasks, got {len(blastn_tasks)}"

    # 2. 1-contig sample (empty low_coding_contigs.fa)
    fq1 = write_valid_fastq_gz(tmp_path / "one_R1.fastq.gz", "one")
    fq2 = write_valid_fastq_gz(tmp_path / "one_R2.fastq.gz", "one")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")
    one_sheet = tmp_path / "one_contig.csv"
    one_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"ONE_C,{fq1},{fq2},batch_001,Homo_sapiens,9606,L001,ATTACTCG,TATAGCCT,false,1",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    one_res = run_nextflow_stub(
        samplesheet=one_sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "one_contig",
    )
    assert one_res.returncode == 0, f"1-contig empty low_coding failed:\n{one_res.stderr}"

    # 3. All-0-contig cohort
    zero_sheet = tmp_path / "all_zero.csv"
    zero_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"Z1,{fq1},{fq2},batch_001,Homo_sapiens,9606,L001,ATTACTCG,TATAGCCT,false,0",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    zero_res = run_nextflow_stub(
        samplesheet=zero_sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "all_zero",
    )
    assert zero_res.returncode == 0, f"All-0-contig cohort failed:\n{zero_res.stderr}"
    assert zero_res.find_outputs("cohort_report.html")
    assert zero_res.find_outputs("cohort_summary.tsv")


def test_t5_11_bin_helpers_edge_cases_and_evidence_schema_conformance(tmp_path: Path) -> None:
    """T5-11: bin/*.py and bin/*.sh edge cases produce valid schemas accepted by pathogen_disco.schemas.evidence."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.evidence import (
        read_abundance,
        read_diamond_hits,
        read_per_base_coverage,
        read_repeat_screen,
        read_unassembled_evidence,
        read_univec_hits,
    )

    # canonicalize_contigs.py: filter < min_len + deterministic (-len, sha256) sort
    raw_fa = tmp_path / "raw.fa"
    raw_fa.write_text(
        ">c1\n" + ("T" * 200) + "\n>c2\n" + ("A" * 200) + "\n>short\nACGT\n",
        encoding="utf-8",
    )
    canon_fa = tmp_path / "canon.fa"
    canon_cnt = tmp_path / "canon.cnt"
    subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "canonicalize_contigs.py"),
            "--sample-id",
            "S1",
            "--min-len",
            "200",
            "--in-fasta",
            str(raw_fa),
            "--out-fasta",
            str(canon_fa),
            "--out-count",
            str(canon_cnt),
        ],
        check=True,
    )
    assert canon_cnt.read_text(encoding="utf-8").strip() == "2"

    # compute_abundance.py: NaN Salmon TPM sanitized to 0.0 + DNA tpm_nonhost==0.0
    salmon_nan = tmp_path / "quant.sf"
    salmon_nan.write_text(
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\nS1__contig_1\t200\t150\tnan\t10\n",
        encoding="utf-8",
    )
    ab_tsv = tmp_path / "ab.tsv"
    cov_tsv = tmp_path / "cov.tsv"
    subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "compute_abundance.py"),
            "--sample-id",
            "S1",
            "--input-type",
            "rna",
            "--contigs",
            str(canon_fa),
            "--raw-read-pairs",
            "100",
            "--salmon-quant",
            str(salmon_nan),
            "--out-abundance",
            str(ab_tsv),
            "--out-coverage",
            str(cov_tsv),
        ],
        check=True,
    )
    ab_df = read_abundance(ab_tsv)
    assert ab_df["tpm_nonhost"].to_list() == [0.0, 0.0]
    assert read_per_base_coverage(cov_tsv).height == 2

    # normalize_diamond_blastx.py: reverse-strand coordinates + qlen_nt < 3
    raw_bx = tmp_path / "raw_bx.tsv"
    raw_bx.write_text(
        "S1__contig_2\t2\tYP_1\tspike\t95.0\t35\t900\t30\t1\t290\t1e-10\t120.0\t2697049\n",
        encoding="utf-8",
    )
    norm_bx = tmp_path / "norm_bx.tsv"
    subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "normalize_diamond_blastx.py"),
            "--in",
            str(raw_bx),
            "--out",
            str(norm_bx),
        ],
        check=True,
    )
    bx_df = read_diamond_hits(norm_bx)
    assert bx_df["qseqid"].to_list() == ["S1__contig_2_0"]
    assert bx_df["qstart"].to_list() == [1]

    # verify_unassembled.py + run_univec_screen.sh + run_repeat_screen.sh
    cand_tsv = tmp_path / "cand.tsv"
    cand_tsv.write_text(
        "taxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\trpm_total_reads\treads_sampled_for_verify\tmean_k2_conf\tpriority_tier\tis_tier1_candidate\n"
        "2697049\tSARS-CoV-2\t10\t300\t3\t100.0\t1\t0.90\t1\ttrue\n",
        encoding="utf-8",
    )
    cand_fa = tmp_path / "cand.fa"
    cand_fa.write_text(">r1|k2_taxid=2697049|k2_conf=0.90\n" + ("A" * 100) + "\n", encoding="utf-8")
    unasm_tsv = tmp_path / "unasm.tsv"
    subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "verify_unassembled.py"),
            "--sample-id",
            "S1",
            "--candidates-tsv",
            str(cand_tsv),
            "--candidates-fa",
            str(cand_fa),
            "--out",
            str(unasm_tsv),
        ],
        cwd=str(tmp_path),
        check=True,
    )
    assert read_unassembled_evidence(unasm_tsv)["verified_by_alignment"].to_list() == [False]

    uni_tsv = tmp_path / "univec.tsv"
    rep_tsv = tmp_path / "repeat.tsv"
    subprocess.run(
        ["bash", str(BIN_DIR / "run_univec_screen.sh"), "--contigs", str(canon_fa), "--out", str(uni_tsv), "--stub"],
        cwd=str(tmp_path),
        check=True,
    )
    subprocess.run(
        ["bash", str(BIN_DIR / "run_repeat_screen.sh"), "--contigs", str(canon_fa), "--out", str(rep_tsv), "--stub"],
        cwd=str(tmp_path),
        check=True,
    )
    assert read_univec_hits(uni_tsv).height == 0
    assert read_repeat_screen(rep_tsv).height == 0


def test_t5_12_repo_root_hygiene_includes_dot_nextflow_and_results() -> None:
    """T5-12: Repository root must not contain stray .nextflow/ cache or results/ output directories."""
    assert not (REPO_ROOT / ".nextflow").exists(), (
        f"Stray .nextflow/ directory in repo root: {REPO_ROOT / '.nextflow'}"
    )
    assert not (REPO_ROOT / "results").exists(), (
        f"Stray results/ directory in repo root: {REPO_ROOT / 'results'}"
    )
    # Also ensure mini_manifest.yaml remains valid YAML
    loaded = yaml.safe_load(find_stub_manifest().read_text(encoding="utf-8"))
    assert isinstance(loaded, dict) and loaded.get("schema_version") == "2.0"


def test_t5_13_rrna_engine_from_run_config_and_mixed_case_cli(tmp_path: Path) -> None:
    """T5-13: rrna_engine from --run_config or mixed-case CLI routes QC_HOST to SortMeRNA/RiboDetector."""
    manifest = find_stub_manifest()
    sheet = find_stub_samplesheet(mode="clinical", input_type="rna")

    # 1. --run_config setting rrna_engine: sortmerna (without --rrna_engine CLI flag)
    rc_sort = tmp_path / "rc_sortmerna.yaml"
    rc_sort.write_text(
        yaml.safe_dump({"mode": "clinical", "input_type": "rna", "rrna_engine": "sortmerna"}),
        encoding="utf-8",
    )
    rc_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "rc_sort",
        extra_args=("--run_config", str(rc_sort)),
    )
    assert rc_res.returncode == 0, f"--run_config rrna_engine=sortmerna failed:\n{rc_res.stderr}"
    rc_names = [r.get("name", "") for r in rc_res.trace_rows]
    assert any("RRNA_DEPLETE_SORTMERNA" in n for n in rc_names), rc_names
    assert not any("RRNA_DEPLETE_RIBODETECTOR" in n for n in rc_names), rc_names

    # 2. Mixed-case CLI --rrna_engine SortMeRNA
    cli_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "cli_mixed",
        extra_args=("--rrna_engine", "SortMeRNA"),
    )
    assert cli_res.returncode == 0, f"--rrna_engine SortMeRNA failed:\n{cli_res.stderr}"
    cli_names = [r.get("name", "") for r in cli_res.trace_rows]
    assert any("RRNA_DEPLETE_SORTMERNA" in n for n in cli_names), cli_names
    assert not any("RRNA_DEPLETE_RIBODETECTOR" in n for n in cli_names), cli_names

    # 3. Mixed-case CLI --rrna_engine RiboDetector overrides --run_config rrna_engine: sortmerna
    ovr_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "cli_override",
        extra_args=("--run_config", str(rc_sort), "--rrna_engine", "RiboDetector"),
    )
    assert ovr_res.returncode == 0, f"CLI RiboDetector override failed:\n{ovr_res.stderr}"
    ovr_names = [r.get("name", "") for r in ovr_res.trace_rows]
    assert any("RRNA_DEPLETE_RIBODETECTOR" in n for n in ovr_names), ovr_names
    assert not any("RRNA_DEPLETE_SORTMERNA" in n for n in ovr_names), ovr_names


def test_t5_14_space_separated_host_name_passes_preflight(tmp_path: Path) -> None:
    """T5-14: Space-separated host names ('Homo sapiens', 'Pteropus alecto') canonicalize before preflight."""
    manifest = find_stub_manifest()
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    clin_sheet = tmp_path / "clin_space_host.csv"
    clin_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1},{fq2},batch_001,Homo sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{ntc1},{ntc2},batch_001,  homo sapiens  ,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    clin_res = run_nextflow_stub(
        samplesheet=clin_sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "clin_space",
    )
    assert clin_res.returncode == 0, (
        f"Clinical RNA with declared_host_name='Homo sapiens' failed:\n{clin_res.stdout}\n{clin_res.stderr}"
    )
    s1_ctx = json.loads((clin_res.outdir / "qc" / "S1.sample_context.json").read_text(encoding="utf-8"))
    assert s1_ctx["declared_host_name"] == "Homo_sapiens", s1_ctx
    assert s1_ctx["sex_system"] == "XY", s1_ctx

    wild_sheet = tmp_path / "wild_space_host.csv"
    wild_sheet.write_text(
        "\n".join(
            [
                "sample_id,r1,r2,batch_id,host,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"BAT,{fq1},{fq2},batch_001,Pteropus alecto,L001,ATTACTCG,TATAGCCT,false,3",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    wild_res = run_nextflow_stub(
        samplesheet=wild_sheet,
        manifest=manifest,
        mode="wildlife",
        input_type="rna",
        tmp_path=tmp_path / "wild_space",
    )
    assert wild_res.returncode == 0, (
        f"Wildlife RNA with host='Pteropus alecto' failed:\n{wild_res.stdout}\n{wild_res.stderr}"
    )
    bat_ctx = json.loads((wild_res.outdir / "qc" / "BAT.sample_context.json").read_text(encoding="utf-8"))
    assert bat_ctx["declared_host_name"] == "Pteropus_alecto", bat_ctx


def test_t5_15_run_config_allow_partial_batch_propagates_to_batch_qc(tmp_path: Path) -> None:
    """T5-15: allow_partial_batch and stage_core_nt_to_jobfs in --run_config propagate to BATCH_QC, PREFLIGHT, and BLASTN_CORE_NT."""
    manifest = find_stub_manifest()
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1},{fq2},batch_001,Homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    bm = tmp_path / "bm_partial.tsv"
    bm.write_text(
        "\n".join(
            [
                "sample_id\tbatch_id\tis_negative_control\tstatus\tflowcell_lane\ti7_index\ti5_index",
                "S1\tbatch_001\tfalse\tCOMPLETED\tL001\tATTACTCG\tTATAGCCT",
                "S_MISSING\tbatch_001\tfalse\tCOMPLETED\tL001\tGGGGGGGG\tCCCCCCCC",
                "NTC\tbatch_001\ttrue\tCOMPLETED\tL001\tTCCGGAGA\tCCTATCCT",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    rc_partial = tmp_path / "rc_partial.yaml"
    rc_partial.write_text(
        yaml.safe_dump(
            {
                "mode": "clinical",
                "input_type": "rna",
                "allow_partial_batch": True,
            }
        ),
        encoding="utf-8",
    )

    res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "run_partial",
        extra_args=("--run_config", str(rc_partial), "--batch_manifest", str(bm)),
    )
    assert res.returncode == 0, (
        f"--run_config allow_partial_batch=true failed at BATCH_QC:\n{res.stdout}\n{res.stderr}"
    )
    summary_files = res.find_outputs("batch_qc_summary.json")
    assert summary_files, "Expected batch_qc_summary.json"
    summary = json.loads(summary_files[0].read_text(encoding="utf-8"))
    assert summary["batch_incomplete"] is True, summary

    # Verify stage_core_nt_to_jobfs=true from --run_config propagates to PREFLIGHT and BLASTN_CORE_NT
    stage_manifest_data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    stage_manifest_data["site_root"] = str((REPO_ROOT / "tests" / "fixtures" / "stub" / "dbs").resolve())
    stage_manifest_data["databases"]["blast_core_nt"]["recommended_jobfs_gb"] = 300.0
    stage_manifest = tmp_path / "stage_manifest.yaml"
    stage_manifest.write_text(yaml.safe_dump(stage_manifest_data), encoding="utf-8")

    rc_stage = tmp_path / "rc_stage.yaml"
    rc_stage.write_text(
        yaml.safe_dump(
            {
                "mode": "clinical",
                "input_type": "rna",
                "stage_core_nt_to_jobfs": True,
            }
        ),
        encoding="utf-8",
    )
    stage_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=stage_manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "run_stage",
        extra_args=("--run_config", str(rc_stage)),
    )
    assert stage_res.returncode == 0, (
        f"--run_config stage_core_nt_to_jobfs=true failed:\n{stage_res.stdout}\n{stage_res.stderr}"
    )
    preflight_cmds = [
        p.read_text(encoding="utf-8")
        for p in stage_res.work_dir.rglob(".command.sh")
        if "pathogen-disco preflight" in p.read_text(encoding="utf-8")
    ]
    assert preflight_cmds and "--stage-core-nt-to-jobfs" in preflight_cmds[0], preflight_cmds

    # Verify BLASTN_CORE_NT honors stage_core_nt_to_jobfs=false vs true under direct_gdata
    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    for script in BIN_DIR.iterdir():
        if script.is_file():
            os.symlink(script, bin_dir / script.name)
    jobfs_dir = tmp_path / "jobfs"
    jobfs_dir.mkdir()
    core_nt_dir = tmp_path / "core_nt"
    core_nt_dir.mkdir()
    (core_nt_dir / "core_nt.nal").write_text("TITLE mock\n", encoding="utf-8")
    blastn_mock = bin_dir / "blastn"
    blastn_mock.write_text(
        "#!/usr/bin/env bash\n"
        'echo "BLASTN_ARGS=$*" >&2\n',
        encoding="utf-8",
    )
    blastn_mock.chmod(0o755)

    chunk_fa = tmp_path / "c1.fa"
    chunk_fa.write_text(">S1__contig_1\n" + ("ACGT" * 60) + "\n", encoding="utf-8")
    probe_nf = tmp_path / "probe_blastn_stage.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ BLASTN_CORE_NT }} from '{REPO_ROOT}/modules/local/blastn_core_nt'",
                "params.stage_flag = false",
                "workflow {",
                "    def meta = [id: 'S1', mode: 'clinical', input_type: 'rna']",
                "    def mmap = [databases: [blast_core_nt: [",
                f"        path: '{core_nt_dir}', db_prefix: '{core_nt_dir / 'core_nt'}', stage_to_jobfs_policy: 'direct_gdata'",
                "    ]]]",
                f"    BLASTN_CORE_NT(Channel.of(tuple('S1', meta, file('{chunk_fa}'))), Channel.value('sha1'), Channel.value(mmap), params.stage_flag)",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    probe_cfg = tmp_path / "probe_blastn.config"
    probe_cfg.write_text(
        "params.blast_max_hsps = 5\nparams.blast_max_target_seqs = 250\nparams.blast_evalue = '1e-5'\n",
        encoding="utf-8",
    )

    nostage_proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(tmp_path / "nf_blastn_nostage.log"),
            "-c",
            str(probe_cfg),
            "run",
            str(probe_nf),
            "-w",
            str(tmp_path / "work_blastn_nostage"),
        ],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}", "PBS_JOBFS": str(jobfs_dir)}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert nostage_proc.returncode == 0, (
        f"BLASTN_CORE_NT stage_flag=false failed:\n{nostage_proc.stdout}\n{nostage_proc.stderr}"
    )
    assert list(jobfs_dir.iterdir()) == [], f"Expected empty PBS_JOBFS when stage_flag=false: {list(jobfs_dir.iterdir())}"

    stage_proc = subprocess.run(
        [
            "nextflow",
            "-log",
            str(tmp_path / "nf_blastn.log"),
            "-c",
            str(probe_cfg),
            "run",
            str(probe_nf),
            "-w",
            str(tmp_path / "work_blastn"),
            "--stage_flag",
            "true",
        ],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}", "PBS_JOBFS": str(jobfs_dir)}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    combined_stage = stage_proc.stdout + "\n" + stage_proc.stderr
    assert (
        (stage_proc.returncode == 0 and (jobfs_dir / "core_nt" / "core_nt.nal").exists())
        or (stage_proc.returncode != 0 and "Insufficient JOBFS space" in combined_stage)
    ), f"Expected BLASTN_CORE_NT stage_flag=true to enter JOBFS staging:\n{combined_stage}"


def test_t5_16_nonfinite_float_sanitization_in_bin_helpers(tmp_path: Path) -> None:
    """T5-16: prepare_preflight_inputs.py and compute_abundance.py sanitize nan/NA/inf without crashing."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.evidence import read_abundance

    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    # 1. prepare_preflight_inputs.py with nan / NA / inf / -inf / finite float
    sheet = tmp_path / "nan_sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,input_dna_rna_ng_ul,stub_contig_count",
                f"S_NAN,{fq1},{fq2},batch_001,Homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,nan,3",
                f"S_INF,{fq1},{fq2},batch_001,Homo_sapiens,9606,F,L001,CGATGTCC,AGGCGAAG,false,inf,3",
                f"S_OK,{fq1},{fq2},batch_001,Homo_sapiens,9606,M,L001,TGACCAAC,GTAGAGGA,false,12.5,3",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,NA,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    out_ss = tmp_path / "resolved.csv"
    out_meta = tmp_path / "samples_meta.json"
    out_sr = tmp_path / "site_root.txt"
    prep_proc = subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "prepare_preflight_inputs.py"),
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(find_stub_manifest()),
            "--launch-dir",
            str(tmp_path),
            "--project-dir",
            str(REPO_ROOT),
            "--samplesheet-dir",
            str(tmp_path),
            "--manifest-dir",
            str(REPO_ROOT),
            "--out-samplesheet",
            str(out_ss),
            "--out-samples-meta",
            str(out_meta),
            "--out-site-root",
            str(out_sr),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert prep_proc.returncode == 0, prep_proc.stderr

    def _reject_nan_const(tok: str) -> None:
        raise ValueError(f"Non-standard JSON constant {tok!r}")

    meta_rows = json.loads(out_meta.read_text(encoding="utf-8"), parse_constant=_reject_nan_const)
    assert [r["input_dna_rna_ng_ul"] for r in meta_rows] == [None, None, 12.5, None], meta_rows

    # Also verify full main.nf -stub-run parses samples_meta.json cleanly via JsonSlurperClassic
    nf_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=find_stub_manifest(),
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "nf_nan",
    )
    assert nf_res.returncode == 0, f"main.nf -stub-run failed with nan/NA/inf:\n{nf_res.stdout}\n{nf_res.stderr}"

    # 2. compute_abundance.py with TPM=NA / NumReads=nan and TPM=inf / NumReads=NA
    contigs_fa = tmp_path / "contigs.fa"
    contigs_fa.write_text(
        ">S1__contig_1\n" + ("A" * 250) + "\n>S1__contig_2\n" + ("C" * 250) + "\n",
        encoding="utf-8",
    )
    quant_sf = tmp_path / "quant.sf"
    quant_sf.write_text(
        "\n".join(
            [
                "Name\tLength\tEffectiveLength\tTPM\tNumReads",
                "S1__contig_1\t250\t150\tNA\tnan",
                "S1__contig_2\t250\t150\tinf\tNA",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ab_tsv = tmp_path / "ab.tsv"
    cov_tsv = tmp_path / "cov.tsv"
    ab_proc = subprocess.run(
        [
            sys.executable,
            str(BIN_DIR / "compute_abundance.py"),
            "--sample-id",
            "S1",
            "--input-type",
            "rna",
            "--contigs",
            str(contigs_fa),
            "--raw-read-pairs",
            "100",
            "--salmon-quant",
            str(quant_sf),
            "--out-abundance",
            str(ab_tsv),
            "--out-coverage",
            str(cov_tsv),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert ab_proc.returncode == 0, f"compute_abundance.py crashed on NA/nan/inf:\n{ab_proc.stderr}"
    ab_df = read_abundance(ab_tsv)
    assert ab_df["tpm_nonhost"].to_list() == [0.0, 0.0]
    assert ab_df["mapped_reads"].to_list() == [0, 0]


def test_t5_17_kebab_case_cli_flags_route_rrna_engine_and_input_type(tmp_path: Path) -> None:
    """T5-17: Kebab-case CLI flags (--rrna-engine, --input-type, --specimen-class) route DAG branches."""
    manifest = find_stub_manifest()

    # 1. --rrna-engine sortmerna routes clinical RNA to RRNA_DEPLETE_SORTMERNA
    sort_res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "kebab_sort",
        extra_args=("--rrna-engine", "sortmerna"),
    )
    assert sort_res.returncode == 0, f"--rrna-engine sortmerna failed:\n{sort_res.stdout}\n{sort_res.stderr}"
    sort_names = [r.get("name", "") for r in sort_res.trace_rows]
    assert any("RRNA_DEPLETE_SORTMERNA" in n for n in sort_names), sort_names
    assert not any("RRNA_DEPLETE_RIBODETECTOR" in n for n in sort_names), sort_names

    # 2. --input-type dna and --specimen-class non_sterile route to DNA branch (bypassing rRNA depletion)
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")
    dna_sheet = tmp_path / "clin_dna_no_spec.csv"
    dna_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1},{fq2},batch_001,Homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    dna_res = run_nextflow_stub(
        samplesheet=dna_sheet,
        manifest=manifest,
        mode="clinical",
        input_type=None,
        tmp_path=tmp_path / "kebab_dna",
        extra_args=("--input-type", "dna", "--specimen-class", "non_sterile"),
    )
    assert dna_res.returncode == 0, f"--input-type dna failed:\n{dna_res.stdout}\n{dna_res.stderr}"
    dna_names = [r.get("name", "") for r in dna_res.trace_rows]
    assert not any("RRNA_DEPLETE" in n or "KRAKEN2_RRNA" in n for n in dna_names), dna_names
    prov_files = dna_res.find_outputs("provenance.json")
    assert prov_files, "Expected provenance.json for --input-type dna"
    prov = json.loads(prov_files[0].read_text(encoding="utf-8"))
    assert prov["input_type"] == "dna", prov
    s1_ctx = json.loads((dna_res.outdir / "qc" / "S1.sample_context.json").read_text(encoding="utf-8"))
    assert s1_ctx["specimen_class"] == "non_sterile", s1_ctx


def test_t5_18_stage_core_nt_false_overrides_run_config_in_preflight(tmp_path: Path) -> None:
    """T5-18: --stage_core_nt_to_jobfs false overrides --run_config stage_core_nt_to_jobfs=true in PREFLIGHT."""
    manifest = find_stub_manifest()
    sheet = find_stub_samplesheet(mode="clinical", input_type="rna")

    rc_stage_true = tmp_path / "rc_stage_true.yaml"
    rc_stage_true.write_text(
        yaml.safe_dump({"mode": "clinical", "input_type": "rna", "stage_core_nt_to_jobfs": True}),
        encoding="utf-8",
    )

    # Without override, mini_manifest has no JOBFS budget for core_nt staging and must fail PREFLIGHT
    fail_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "unoverridden_true",
        extra_args=("--run_config", str(rc_stage_true)),
    )
    assert fail_res.returncode != 0, "Expected PREFLIGHT to reject stage_core_nt_to_jobfs=true without JOBFS budget"

    # Snake-case CLI false override must sanitize run_config in PREFLIGHT and pass without PBS_JOBFS staging
    for label, cli_flag in (("snake", "--stage_core_nt_to_jobfs"), ("kebab", "--stage-core-nt-to-jobfs")):
        ok_res = run_nextflow_stub(
            samplesheet=sheet,
            manifest=manifest,
            mode=None,
            input_type=None,
            tmp_path=tmp_path / f"override_{label}",
            extra_args=("--run_config", str(rc_stage_true), cli_flag, "false"),
        )
        assert ok_res.returncode == 0, (
            f"{cli_flag} false failed to override --run_config in PREFLIGHT:\n{ok_res.stdout}\n{ok_res.stderr}"
        )
        sanitized_cfgs = list(ok_res.work_dir.rglob("resolved_run_config.json"))
        assert sanitized_cfgs, "Expected PREFLIGHT to emit resolved_run_config.json"
        sanitized = json.loads(sanitized_cfgs[0].read_text(encoding="utf-8"))
        assert sanitized["stage_core_nt_to_jobfs"] is False, sanitized
        preflight_cmds = [
            p.read_text(encoding="utf-8")
            for p in ok_res.work_dir.rglob(".command.sh")
            if "pathogen-disco preflight" in p.read_text(encoding="utf-8")
        ]
        assert preflight_cmds
        assert (
            "--run-config 'resolved_run_config.json'" in preflight_cmds[0]
            or "--run-config resolved_run_config.json" in preflight_cmds[0]
        ), preflight_cmds[0]
        assert "--stage-core-nt-to-jobfs" not in preflight_cmds[0], preflight_cmds[0]
        assert any("BLASTN_CORE_NT" in r.get("name", "") for r in ok_res.trace_rows)


def test_t5_19_cli_false_overrides_kebab_params_file_allow_partial_batch(tmp_path: Path) -> None:
    """T5-19: Explicit CLI --allow_partial_batch false overrides -params-file allow-partial-batch=true."""
    manifest = find_stub_manifest()
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_host_name,declared_host_taxid,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1},{fq2},batch_001,Homo_sapiens,9606,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{ntc1},{ntc2},batch_001,Homo_sapiens,9606,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    bm = tmp_path / "bm_incomplete.tsv"
    bm.write_text(
        "\n".join(
            [
                "sample_id\tbatch_id\tis_negative_control\tstatus\tflowcell_lane\ti7_index\ti5_index",
                "S1\tbatch_001\tfalse\tCOMPLETED\tL001\tATTACTCG\tTATAGCCT",
                "S_MISSING\tbatch_001\tfalse\tCOMPLETED\tL001\tGGGGGGGG\tCCCCCCCC",
                "NTC\tbatch_001\ttrue\tCOMPLETED\tL001\tTCCGGAGA\tCCTATCCT",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    pf_json = tmp_path / "params_kebab.json"
    pf_json.write_text(json.dumps({"allow-partial-batch": True}), encoding="utf-8")

    # Baseline: -params-file kebab key alone enables partial batch
    pf_only_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "pf_only",
        extra_args=("-params-file", str(pf_json), "--batch_manifest", str(bm)),
    )
    assert pf_only_res.returncode == 0, f"-params-file allow-partial-batch=true failed:\n{pf_only_res.stderr}"
    summaries = pf_only_res.find_outputs("batch_qc_summary.json")
    assert summaries and json.loads(summaries[0].read_text(encoding="utf-8"))["batch_incomplete"] is True

    # Override: CLI --allow_partial_batch false must beat -params-file allow-partial-batch=true and fail BATCH_QC
    ovr_res = run_nextflow_stub(
        samplesheet=sheet,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "cli_false_ovr",
        extra_args=(
            "-params-file",
            str(pf_json),
            "--batch_manifest",
            str(bm),
            "--allow_partial_batch",
            "false",
        ),
    )
    assert ovr_res.returncode != 0, (
        "Expected --allow_partial_batch false to override -params-file allow-partial-batch=true and fail BATCH_QC"
    )
    combined = ovr_res.stdout + "\n" + ovr_res.stderr
    assert "Incomplete batch" in combined or "S_MISSING" in combined, combined


def test_t5_20_space_separated_cli_host_canonicalized_in_preflight(tmp_path: Path) -> None:
    """T5-20: Space-separated --host via CLI or --run_config canonicalizes before PREFLIGHT while invalid hosts fail."""
    manifest = find_stub_manifest()
    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    # 1. Clinical RNA without host column + CLI --host "Homo sapiens"
    clin_nohost = tmp_path / "clin_nohost.csv"
    clin_nohost.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,declared_sex,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"S1,{fq1},{fq2},batch_001,F,L001,ATTACTCG,TATAGCCT,false,3",
                f"NTC,{ntc1},{ntc2},batch_001,Unknown,L001,TCCGGAGA,CCTATCCT,true,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    clin_res = run_nextflow_stub(
        samplesheet=clin_nohost,
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "cli_hs",
        extra_args=("--host", "Homo sapiens"),
    )
    assert clin_res.returncode == 0, f'--host "Homo sapiens" failed:\n{clin_res.stdout}\n{clin_res.stderr}'
    clin_pf = json.loads(clin_res.find_outputs("preflight_report.json")[0].read_text(encoding="utf-8"))
    assert clin_pf["host"] == "Homo_sapiens", clin_pf
    clin_ctx = json.loads((clin_res.outdir / "qc" / "S1.sample_context.json").read_text(encoding="utf-8"))
    assert clin_ctx["declared_host_name"] == "Homo_sapiens", clin_ctx
    assert clin_ctx["sex_system"] == "XY", clin_ctx

    # 2. Wildlife DNA without host column + CLI --host "Anser anser"
    wild_nohost = tmp_path / "wild_nohost.csv"
    wild_nohost.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,batch_id,flowcell_lane,i7_index,i5_index,is_negative_control,stub_contig_count",
                f"GOOSE,{fq1},{fq2},batch_001,L001,ATTACTCG,TATAGCCT,false,3",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    wild_res = run_nextflow_stub(
        samplesheet=wild_nohost,
        manifest=manifest,
        mode="wildlife",
        input_type="dna",
        tmp_path=tmp_path / "cli_anser",
        extra_args=("--host", "Anser anser"),
    )
    assert wild_res.returncode == 0, f'--host "Anser anser" failed:\n{wild_res.stdout}\n{wild_res.stderr}'
    wild_pf = json.loads(wild_res.find_outputs("preflight_report.json")[0].read_text(encoding="utf-8"))
    assert wild_pf["host"] == "Anser_anser", wild_pf
    wild_ctx = json.loads((wild_res.outdir / "qc" / "GOOSE.sample_context.json").read_text(encoding="utf-8"))
    assert wild_ctx["declared_host_name"] == "Anser_anser", wild_ctx
    assert wild_ctx["sex_system"] == "ZW", wild_ctx

    # 3. --run_config with host: "Anser anser" also resolves cleanly
    rc_anser = tmp_path / "rc_anser.yaml"
    rc_anser.write_text(
        yaml.safe_dump({"mode": "wildlife", "input_type": "dna", "host": "Anser anser"}),
        encoding="utf-8",
    )
    rc_res = run_nextflow_stub(
        samplesheet=wild_nohost,
        manifest=manifest,
        mode=None,
        input_type=None,
        tmp_path=tmp_path / "rc_anser",
        extra_args=("--run_config", str(rc_anser)),
    )
    assert rc_res.returncode == 0, f'--run_config host="Anser anser" failed:\n{rc_res.stdout}\n{rc_res.stderr}'
    rc_pf = json.loads(rc_res.find_outputs("preflight_report.json")[0].read_text(encoding="utf-8"))
    assert rc_pf["host"] == "Anser_anser", rc_pf

    # 4. Genuinely invalid host must still fail preflight loudly
    bad_res = run_nextflow_stub(
        samplesheet=wild_nohost,
        manifest=manifest,
        mode="wildlife",
        input_type="dna",
        tmp_path=tmp_path / "bad_host",
        extra_args=("--host", "Invalidus rex"),
    )
    assert bad_res.returncode != 0, "Expected invalid --host 'Invalidus rex' to fail PREFLIGHT"
    assert "not found in manifest.hosts" in (bad_res.stdout + bad_res.stderr)


def test_t5_21_optional_db_short_circuit_and_skipped_no_db_provenance(tmp_path: Path) -> None:
    """T5-21: Unconfigured optional DBs emit 0 Nextflow tasks, preserve rrna_total_pct, and record *_SKIPPED_NO_DB."""
    manifest = find_stub_manifest()
    override_yaml = tmp_path / "no_optional_dbs.yaml"
    override_yaml.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Test optional DB short-circuiting with all 5 optional DBs null",
                "databases": {
                    "phix174_ercc92": None,
                    "kraken2_silva": None,
                    "amrfinder": None,
                    "univec": None,
                    "dfam_repeats": None,
                },
            }
        ),
        encoding="utf-8",
    )

    res = run_nextflow_stub(
        samplesheet=find_stub_samplesheet(mode="clinical", input_type="rna"),
        manifest=manifest,
        mode="clinical",
        input_type="rna",
        tmp_path=tmp_path / "opt_skip",
        extra_args=("--db_override", str(override_yaml)),
    )
    assert res.returncode == 0, f"Optional DB short-circuit -stub-run failed:\n{res.stdout}\n{res.stderr}"

    trace_names = [r.get("name", "") for r in res.trace_rows]
    for skipped_proc in (
        "SPIKEIN_SCREEN",
        "KRAKEN2_RRNA",
        "AMRFINDER",
        "UNIVEC_SCREEN",
        "REPEAT_SCREEN",
    ):
        assert not any(skipped_proc in n for n in trace_names), (
            f"Expected 0 tasks for unconfigured {skipped_proc}, got: {trace_names}"
        )

    expected_flags = {
        "SPIKEIN_SCREEN_SKIPPED_NO_DB",
        "KRAKEN2_RRNA_SKIPPED_NO_DB",
        "AMRFINDER_SKIPPED_NO_DB",
        "UNIVEC_SCREEN_SKIPPED_NO_DB",
        "REPEAT_SCREEN_SKIPPED_NO_DB",
    }
    pf = json.loads(res.find_outputs("preflight_report.json")[0].read_text(encoding="utf-8"))
    prov = json.loads(res.find_outputs("provenance.json")[0].read_text(encoding="utf-8"))
    assert expected_flags.issubset(set(pf.get("skipped_optional_dbs", []))), pf
    assert expected_flags.issubset(set(prov.get("skipped_optional_dbs", []))), prov

    ctx_files = res.find_outputs("*.sample_context.json")
    assert ctx_files
    for ctx_f in ctx_files:
        ctx_data = json.loads(ctx_f.read_text(encoding="utf-8"))
        assert expected_flags.issubset(set(ctx_data.get("skipped_optional_dbs", []))), ctx_data

    qc_files = res.find_outputs("*.host_qc.json")
    assert qc_files
    for qc_f in qc_files:
        qc_data = json.loads(qc_f.read_text(encoding="utf-8"))
        assert qc_data.get("rrna_total_pct") is not None and qc_data["rrna_total_pct"] > 0.0, qc_data


def test_t5_22_host_deplete_bt2l_bbmap_xmx_and_metacoxi_filter(tmp_path: Path) -> None:
    """T5-22: HOST_DEPLETE supports .1.bt2l + fails loudly on missing index; BBMap uses -Xmx; METACOXI filters zero-read rows."""
    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    for script in BIN_DIR.iterdir():
        if script.is_file():
            os.symlink(script, bin_dir / script.name)

    args_log = tmp_path / "tool_args.log"
    (bin_dir / "bowtie2").write_text(
        "#!/usr/bin/env bash\n"
        f'echo "BT2_ARGS=$*" >> "{args_log}"\n'
        'out_sam=""\n'
        'while [ $# -gt 0 ]; do\n'
        '  if [ "$1" = "-S" ]; then out_sam="$2"; shift 2; else shift 1; fi\n'
        'done\n'
        'if [ -n "${out_sam}" ]; then\n'
        '  printf "@HD\\tVN:1.6\\n@SQ\\tSN:chr1\\tLN:1000\\n" > "${out_sam}"\n'
        'else\n'
        '  printf "@HD\\tVN:1.6\\n@SQ\\tSN:chr1\\tLN:1000\\n"\n'
        'fi\n',
        encoding="utf-8",
    )
    (bin_dir / "samtools").write_text(
        "#!/usr/bin/env bash\n"
        'cmd="$1"; shift\n'
        'if [ "$cmd" = "view" ]; then\n'
        '  out_o=""\n'
        '  while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out_o="$2"; shift 2; else shift 1; fi; done\n'
        '  cat >/dev/null || true\n'
        '  if [ -n "$out_o" ]; then echo "MOCKBAM" > "$out_o"; else echo "MOCKBAM"; fi\n'
        '  exit 0\n'
        'fi\n'
        'if [ "$cmd" = "collate" ]; then\n'
        '  out_o=""\n'
        '  while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out_o="$2"; shift 2; else shift 1; fi; done\n'
        '  if [ -n "$out_o" ]; then echo "MOCKBAM" > "$out_o"; else echo "MOCKBAM"; fi\n'
        '  exit 0\n'
        'fi\n'
        'if [ "$cmd" = "sort" ]; then\n'
        '  out_o=""\n'
        '  while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out_o="$2"; shift 2; else shift 1; fi; done\n'
        '  echo "MOCKBAM" > "$out_o"; exit 0\n'
        'fi\n'
        'if [ "$cmd" = "fastq" ]; then\n'
        '  r1=""; r2=""\n'
        '  while [ $# -gt 0 ]; do case "$1" in -1) r1="$2"; shift 2;; -2) r2="$2"; shift 2;; *) shift 1;; esac; done\n'
        '  python3 -c "import gzip, sys; [gzip.open(p, \'wt\').write(\'@r1\\nACGTACGT\\n+\\nIIIIIIII\\n\') for p in sys.argv[1:]]" "$r1" "$r2"\n'
        '  exit 0\n'
        'fi\n',
        encoding="utf-8",
    )
    (bin_dir / "filter_host_bam.py").unlink(missing_ok=True)
    (bin_dir / "filter_host_bam.py").write_text(
        "#!/usr/bin/env python3\n"
        "import argparse; from pathlib import Path\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('--in-bam'); p.add_argument('--mode')\n"
        "p.add_argument('--out-host-bam', default=None)\n"
        "p.add_argument('--out-nonhost-bam', required=True)\n"
        "p.add_argument('--out-pileup', default=None)\n"
        "p.add_argument('--threads', default='1')\n"
        "a = p.parse_args()\n"
        "Path(a.out_nonhost_bam).write_text('MOCK')\n"
        "if a.out_host_bam:\n"
        "    Path(a.out_host_bam).write_text('MOCK')\n"
        "if a.out_pileup:\n"
        "    Path(a.out_pileup).write_text(\n"
        "        '#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n'\n"
        "        'NC_060925.1\\t0.1\\t1000\\t0.0\\t10.0\\t100\\t1\\t0\\t0.5\\t0\\t0.0\\n'\n"
        "    )\n",
        encoding="utf-8",
    )
    (bin_dir / "pileup.sh").write_text(
        "#!/usr/bin/env bash\n"
        f'echo "PILEUP_ARGS=$*" >> "{args_log}"\n'
        'out_p=""\n'
        'for tok in "$@"; do case "$tok" in out=*) out_p="${tok#out=}";; esac; done\n'
        'printf "#ID\\tAvg_fold\\tLength\\tRef_GC\\tCovered_percent\\tCovered_bases\\tPlus_reads\\tMinus_reads\\tRead_GC\\tMedian_fold\\tStd_Dev\\n" > "$out_p"\n'
        'printf "ZERO_ROW\\t0.0\\t500\\t0.5\\t0.0\\t0\\t0\\t0\\t0.0\\t0.0\\t0.0\\n" >> "$out_p"\n'
        'printf "HIT_ROW\\t5.0\\t500\\t0.5\\t50.0\\t250\\t3\\t2\\t0.5\\t5.0\\t1.0\\n" >> "$out_p"\n',
        encoding="utf-8",
    )
    (bin_dir / "pigz").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "$1" = "-dc" ]; then python3 -c "import gzip, sys; sys.stdout.write(gzip.open(sys.argv[1], \'rt\').read())" "$2"; fi\n',
        encoding="utf-8",
    )
    for tool in ("bowtie2", "samtools", "filter_host_bam.py", "pileup.sh", "pigz"):
        (bin_dir / tool).chmod(0o755)

    fq1 = write_valid_fastq_gz(tmp_path / "s_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s_R2.fastq.gz", "s1")
    bt2l_prefix = tmp_path / "host_bt2l"
    (tmp_path / "host_bt2l.1.bt2l").write_bytes(b"BT2L")
    mc_prefix = tmp_path / "mc"
    (tmp_path / "mc.1.bt2").write_bytes(b"BT2")

    probe_nf = tmp_path / "probe_qc.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ HOST_DEPLETE }} from '{REPO_ROOT}/modules/local/host_deplete'",
                f"include {{ METACOXI_PROFILE }} from '{REPO_ROOT}/modules/local/metacoxi_profile'",
                "params.bad_host = false",
                "workflow {",
                "    def meta = [id: 'S1', mode: 'wildlife', input_type: 'rna', declared_host_name: 'Pteropus_alecto']",
                f"    def prefix = params.bad_host ? '{tmp_path / 'missing_host'}' : '{bt2l_prefix}'",
                "    def mmap = [hosts: [Pteropus_alecto: [host_taxid: 9402, hostile_masked_bowtie2_prefix: prefix]],",
                f"               databases: [metacoxi: [bowtie2_prefix: '{mc_prefix}']]]",
                f"    def ch_reads = Channel.of(tuple(meta, file('{fq1}'), file('{fq2}')))",
                "    HOST_DEPLETE(ch_reads, Channel.value('sha1'), Channel.value(mmap))",
                "    METACOXI_PROFILE(ch_reads, Channel.value('sha1'), Channel.value(mmap))",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    probe_cfg = tmp_path / "probe.config"
    probe_cfg.write_text("process.memory = 8.GB\nprocess.cpus = 2\nparams.host = 'Homo_sapiens'\n", encoding="utf-8")

    env = _base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"})
    ok_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_ok.log"), "-c", str(probe_cfg), "run", str(probe_nf), "-w", str(tmp_path / "work_ok")],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert ok_proc.returncode == 0, f"HOST_DEPLETE(.1.bt2l) / METACOXI failed:\n{ok_proc.stdout}\n{ok_proc.stderr}"
    log_txt = args_log.read_text(encoding="utf-8")
    pileup_calls = [ln for ln in log_txt.splitlines() if ln.startswith("PILEUP_ARGS=")]
    assert len(pileup_calls) == 1, f"Expected pileup.sh ONLY from METACOXI_PROFILE (not HOST_DEPLETE), got:\n{log_txt}"
    assert "-Xmx5734m" in pileup_calls[0], f"Expected -Xmx5734m (70% of 8 GB) on pileup.sh, got:\n{log_txt}"
    assert any(
        ln.startswith("BT2_ARGS=") and "--no-unal" in ln and str(mc_prefix) in ln
        for ln in log_txt.splitlines()
    ), f"Expected METACOXI_PROFILE bowtie2 to pass --no-unal without -S, got:\n{log_txt}"
    assert not list((tmp_path / "work_ok").rglob("*.sam")), "Aligners must stream directly without writing .sam files to JobFS"
    assert not list((tmp_path / "work_ok").rglob("host_aligned.bam")), "HOST_DEPLETE must not create host_aligned.bam"
    host_pileups = list((tmp_path / "work_ok").rglob("S1_host.pileup.tsv"))
    assert host_pileups, "Missing S1_host.pileup.tsv from HOST_DEPLETE"
    mc_pileups = list((tmp_path / "work_ok").rglob("S1_metacoxi.pileup.tsv"))
    assert mc_pileups, "Missing S1_metacoxi.pileup.tsv"
    mc_text = mc_pileups[0].read_text(encoding="utf-8")
    assert "HIT_ROW" in mc_text and "ZERO_ROW" not in mc_text, mc_text

    fail_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_fail.log"), "-c", str(probe_cfg), "run", str(probe_nf), "--bad_host", "true", "-w", str(tmp_path / "work_fail")],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert fail_proc.returncode != 0, "HOST_DEPLETE must fail loudly when both .1.bt2 and .1.bt2l are missing"


def test_t5_23_wildlife_handler_bowtie2_and_oom_propagation(tmp_path: Path) -> None:
    """T5-23: WILDLIFE_HANDLER_CHECK uses Bowtie2 against Homo_sapiens, preserves reads, and propagates OOM 137."""
    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    for script in BIN_DIR.iterdir():
        if script.is_file():
            os.symlink(script, bin_dir / script.name)

    (bin_dir / "bowtie2").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "${MOCK_OOM:-0}" = "1" ]; then exit 137; fi\n'
        'out_sam=""\n'
        'while [ $# -gt 0 ]; do if [ "$1" = "-S" ]; then out_sam="$2"; shift 2; else shift 1; fi; done\n'
        'SEQ100="$(python3 -c \'print("A"*100)\')"\n'
        'QUAL100="$(python3 -c \'print("I"*100)\')"\n'
        'emit_sam() {\n'
        '  printf "@HD\\tVN:1.6\\n"\n'
        '  printf "readGood\\t99\\tchr1\\t10\\t42\\t100M\\t=\\t110\\t200\\t%s\\t%s\\tNM:i:2\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readGood\\t147\\tchr1\\t110\\t42\\t100M\\t=\\t10\\t-200\\t%s\\t%s\\tNM:i:1\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readBadNM\\t99\\tchr1\\t10\\t42\\t100M\\t=\\t110\\t200\\t%s\\t%s\\tNM:i:6\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readBadNM\\t147\\tchr1\\t110\\t42\\t100M\\t=\\t10\\t-200\\t%s\\t%s\\tNM:i:0\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readLowMapq\\t99\\tchr1\\t10\\t10\\t100M\\t=\\t110\\t200\\t%s\\t%s\\tNM:i:0\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readLowMapq\\t147\\tchr1\\t110\\t10\\t100M\\t=\\t10\\t-200\\t%s\\t%s\\tNM:i:0\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readNotProper\\t65\\tchr1\\t10\\t42\\t100M\\t=\\t110\\t200\\t%s\\t%s\\tNM:i:0\\n" "$SEQ100" "$QUAL100"\n'
        '  printf "readNotProper\\t129\\tchr1\\t110\\t42\\t100M\\t=\\t10\\t-200\\t%s\\t%s\\tNM:i:0\\n" "$SEQ100" "$QUAL100"\n'
        '}\n'
        'if [ -n "${out_sam}" ]; then emit_sam > "${out_sam}"; else emit_sam; fi\n',
        encoding="utf-8",
    )
    (bin_dir / "samtools").write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        "if not args or args[0] != 'view':\n"
        "    sys.exit(0)\n"
        "req_f, excl_F, min_q = 0, 0, 0\n"
        "sam_path = '-'\n"
        "i = 1\n"
        "while i < len(args):\n"
        "    if args[i] == '-f': req_f = int(args[i+1]); i += 2\n"
        "    elif args[i] == '-F': excl_F = int(args[i+1]); i += 2\n"
        "    elif args[i] == '-q': min_q = int(args[i+1]); i += 2\n"
        "    elif args[i] == '-': sam_path = '-'; i += 1\n"
        "    elif args[i].startswith('-'): i += 1\n"
        "    else: sam_path = args[i]; i += 1\n"
        "fh = sys.stdin if sam_path == '-' else open(sam_path, encoding='utf-8')\n"
        "for ln in fh:\n"
        "    if ln.startswith('@') or not ln.strip(): continue\n"
        "    cols = ln.rstrip('\\n').split('\\t')\n"
        "    fl, mq = int(cols[1]), int(cols[4])\n"
        "    if (fl & req_f) != req_f or (fl & excl_F) != 0 or mq < min_q: continue\n"
        "    sys.stdout.write(ln)\n",
        encoding="utf-8",
    )
    (bin_dir / "pigz").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "$1" = "-dc" ]; then python3 -c "import gzip, sys; sys.stdout.write(gzip.open(sys.argv[1], \'rt\').read())" "$2"; fi\n',
        encoding="utf-8",
    )
    for tool in ("bowtie2", "samtools", "pigz"):
        (bin_dir / tool).chmod(0o755)

    fq1 = write_valid_fastq_gz(tmp_path / "w_R1.fastq.gz", "w1")
    fq2 = write_valid_fastq_gz(tmp_path / "w_R2.fastq.gz", "w1")
    fastp_json = tmp_path / "BAT1_fastp.json"
    fastp_json.write_text(
        json.dumps({"summary": {"before_filtering": {"total_reads": 2000}}}),
        encoding="utf-8",
    )
    human_prefix = tmp_path / "Homo_sapiens_masked"
    (tmp_path / "Homo_sapiens_masked.1.bt2").write_bytes(b"BT2")

    probe_nf = tmp_path / "probe_handler.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ WILDLIFE_HANDLER_CHECK }} from '{REPO_ROOT}/modules/local/wildlife_handler_check'",
                "workflow {",
                "    def meta = [id: 'BAT1', mode: 'wildlife', input_type: 'rna']",
                f"    def mmap = [hosts: [Homo_sapiens: [host_taxid: 9606, hostile_masked_bowtie2_prefix: '{human_prefix}']]]",
                f"    WILDLIFE_HANDLER_CHECK(Channel.of(tuple(meta, file('{fq1}'), file('{fq2}'), file('{fastp_json}'))), Channel.value('sha1'), Channel.value(mmap))",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ok_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_ok.log"), "run", str(probe_nf), "-w", str(tmp_path / "work_ok")],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert ok_proc.returncode == 0, f"WILDLIFE_HANDLER_CHECK failed:\n{ok_proc.stdout}\n{ok_proc.stderr}"
    rpm_files = list((tmp_path / "work_ok").rglob("BAT1_handler_rpm.json"))
    assert rpm_files
    rpm_payload = json.loads(rpm_files[0].read_text(encoding="utf-8"))
    assert rpm_payload["human_handler_read_pairs"] == 1, rpm_payload
    assert rpm_payload["denominator_raw_read_pairs"] == 1000, rpm_payload
    assert abs(rpm_payload["human_handler_reads_rpm"] - 1000.0) < 1e-3, rpm_payload

    oom_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_oom.log"), "run", str(probe_nf), "-w", str(tmp_path / "work_oom")],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}", "MOCK_OOM": "1"}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert oom_proc.returncode != 0, "WILDLIFE_HANDLER_CHECK must not swallow OOM 137 via || true"


def test_t5_24_adaptive_scatter_and_unassembled_verify_wiring(tmp_path: Path) -> None:
    """T5-24: SEQKIT_SPLIT_CHUNKS emits clean .fa chunks and UNASSEMBLED_KMER -> UNASSEMBLED_VERIFY emits 16-col TSV & fails on 137."""
    _core_src_on_sys_path()
    from pathogen_disco.schemas.evidence import read_unassembled_evidence

    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    for script in BIN_DIR.iterdir():
        if script.is_file():
            os.symlink(script, bin_dir / script.name)

    (bin_dir / "pigz").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "$1" = "-dc" ]; then python3 -c "import gzip, sys; sys.stdout.write(gzip.open(sys.argv[1], \'rt\').read())" "$2"; fi\n',
        encoding="utf-8",
    )
    (bin_dir / "kraken2").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "${MOCK_K2_OOM:-0}" = "1" ]; then exit 137; fi\n'
        'out_f=""; rep_f=""\n'
        'while [ $# -gt 0 ]; do case "$1" in --output) out_f="$2"; shift 2;; --report) rep_f="$2"; shift 2;; --paired) shift 1;; --db|--threads|--confidence) shift 2;; *) shift 1;; esac; done\n'
        'printf "C\\tread_1\\t2697049\\t100\\t2697049:35\\nC\\tread_2\\t2697049\\t100\\t2697049:35\\n" > "$out_f"\n'
        'printf "100.00\\t2\\t2\\tS\\t2697049\\tSevere acute respiratory syndrome coronavirus 2\\n" > "$rep_f"\n',
        encoding="utf-8",
    )
    (bin_dir / "blastn").write_text(
        "#!/usr/bin/env bash\n"
        'q=""\n'
        'while [ $# -gt 0 ]; do if [ "$1" = "-query" ]; then q="$2"; shift 2; else shift 1; fi; done\n'
        'python3 -c "import sys; hdrs=[l[1:].split()[0] for l in open(sys.argv[1]) if l.startswith(\'>\')]; [print(f\'{h}\\t2697049\\t99.0\\t1e-30\\t120.0\') for h in hdrs]" "$q"\n',
        encoding="utf-8",
    )
    for tool in ("pigz", "kraken2", "blastn"):
        (bin_dir / tool).chmod(0o755)

    fq1 = tmp_path / "u_R1.fastq.gz"
    fq2 = tmp_path / "u_R2.fastq.gz"
    fqs = tmp_path / "u_singletons.fastq.gz"
    import gzip as _gz
    with _gz.open(fq1, "wt", encoding="utf-8") as h1, _gz.open(fq2, "wt", encoding="utf-8") as h2, _gz.open(fqs, "wt", encoding="utf-8") as hs:
        h1.write("@read_1\n" + ("ACGT" * 25) + "\n+\n" + ("I" * 100) + "\n@read_2\n" + ("TGCA" * 25) + "\n+\n" + ("I" * 100) + "\n")
        h2.write("@read_1\n" + ("ACGT" * 25) + "\n+\n" + ("I" * 100) + "\n@read_2\n" + ("TGCA" * 25) + "\n+\n" + ("I" * 100) + "\n")
        hs.write("")

    k2_dir = tmp_path / "k2_db"
    k2_dir.mkdir()
    (k2_dir / "hash.k2d").write_bytes(b"K2")
    nt_dir = tmp_path / "nt_db"
    nt_dir.mkdir()
    (nt_dir / "core_nt.nal").write_text("TITLE mock\n", encoding="utf-8")
    taxdump_dir = tmp_path / "taxdump"
    taxdump_dir.mkdir()
    (taxdump_dir / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "10239\t|\t1\t|\tsuperkingdom\t|\n"
        "2697049\t|\t10239\t|\tspecies\t|\n",
        encoding="utf-8",
    )
    (taxdump_dir / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "10239\t|\tViruses\t|\t\t|\tscientific name\t|\n"
        "2697049\t|\tSevere acute respiratory syndrome coronavirus 2\t|\t\t|\tscientific name\t|\n",
        encoding="utf-8",
    )
    (taxdump_dir / "merged.dmp").write_text("", encoding="utf-8")

    ctg_fa = tmp_path / "contigs.fa"
    ctg_fa.write_text(">c1\n" + ("A" * 800) + "\n>c2\n" + ("C" * 800) + "\n>c3\n" + ("G" * 800) + "\n", encoding="utf-8")
    orf_fa = tmp_path / "orfs.faa"
    orf_fa.write_text(">orf1\n" + ("M" * 60) + "\n", encoding="utf-8")
    low_fa = tmp_path / "low.fa"
    low_fa.write_text("", encoding="utf-8")

    probe_nf = tmp_path / "probe_unasm_split.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ SEQKIT_SPLIT_CHUNKS }} from '{REPO_ROOT}/modules/local/seqkit_split_chunks'",
                f"include {{ UNASSEMBLED_KMER }} from '{REPO_ROOT}/modules/local/unassembled_kmer'",
                f"include {{ UNASSEMBLED_VERIFY }} from '{REPO_ROOT}/modules/local/unassembled_verify'",
                "workflow {",
                "    def meta = [id: 'S1', mode: 'clinical', input_type: 'rna']",
                f"    def mmap = [taxonomy: [ncbi_taxdump: [path: '{taxdump_dir}']], databases: [kraken2_pluspfp: [path: '{k2_dir}'], blast_core_nt: [db_prefix: '{nt_dir / 'core_nt'}']]]",
                f"    SEQKIT_SPLIT_CHUNKS(Channel.of(tuple(meta, file('{ctg_fa}'), file('{orf_fa}'), file('{low_fa}'))))",
                f"    UNASSEMBLED_KMER(Channel.of(tuple(meta, file('{fq1}'), file('{fq2}'), file('{fqs}'))), Channel.value('sha1'), Channel.value(mmap))",
                "    UNASSEMBLED_VERIFY(UNASSEMBLED_KMER.out.candidates, Channel.value('sha1'), Channel.value(mmap))",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    probe_cfg = tmp_path / "probe.config"
    probe_cfg.write_text(
        "\n".join(
            [
                "params.blast_chunk_size = null",
                "params.blast_target_bp = 1000",
                "params.blast_min_chunks = 1",
                "params.blast_max_chunks = 2",
                "params.diamond_blastp_chunk_size = null",
                "params.diamond_blastp_target_records = 30000",
                "params.diamond_blastp_min_chunks = 1",
                "params.diamond_blastp_max_chunks = 3",
                "params.diamond_blastx_chunk_size = null",
                "params.diamond_blastx_target_records = 5000",
                "params.diamond_blastx_min_chunks = 1",
                "params.diamond_blastx_max_chunks = 3",
                "params.cdd_chunk_size = null",
                "params.cdd_target_records = 20000",
                "params.cdd_min_chunks = 1",
                "params.cdd_max_chunks = 2",
                "params.unasm_verify_max_reads = 5000",
                "params.unasm_verify_dc_megablast = false",
                "params.unasm_verify_dmnd_fallback = false",
                "params.blast_evalue = '1e-5'",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    ok_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_ok.log"), "-c", str(probe_cfg), "run", str(probe_nf), "-w", str(tmp_path / "work_ok")],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert ok_proc.returncode == 0, f"Split/Unasm probe failed:\n{ok_proc.stdout}\n{ok_proc.stderr}"

    contig_parts = list((tmp_path / "work_ok").rglob("chunks_contigs/*.fa"))
    assert len(contig_parts) == 2, f"Expected clamped 2 chunks, got: {contig_parts}"
    assert all(not p.name.endswith(".fa.fa") for p in contig_parts), contig_parts

    ev_files = list((tmp_path / "work_ok").rglob("S1.unassembled_evidence.tsv"))
    assert ev_files
    ev_df = read_unassembled_evidence(ev_files[0])
    assert ev_df.height == 1
    assert ev_df["verified_by_alignment"].to_list() == [True]
    assert ev_df["reads_taxon_confirmed"].to_list() == [2]

    oom_proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_oom.log"), "-c", str(probe_cfg), "run", str(probe_nf), "-w", str(tmp_path / "work_oom")],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}", "MOCK_K2_OOM": "1"}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert oom_proc.returncode != 0, "UNASSEMBLED_KMER must propagate kraken2 OOM 137"


def test_t5_25_ribodetector_dynamic_read_length_pe100_plain_and_clamp(tmp_path: Path) -> None:
    """T5-25: RRNA_DEPLETE_RIBODETECTOR auto-detects PE100/.gz/plain read length, clamps >=50, and falls back to 150."""
    import gzip as _gz

    bin_dir = tmp_path / "mock_bin"
    bin_dir.mkdir()
    captured_log = tmp_path / "ribodetector_calls.log"

    (bin_dir / "ribodetector_cpu").write_text(
        "#!/usr/bin/env python3\n"
        "import gzip, sys\n"
        "args = sys.argv[1:]\n"
        "rlen = args[args.index('-l') + 1]\n"
        "r_idx = args.index('-r')\n"
        "o_idx = args.index('-o')\n"
        "r1_out, r2_out = args[r_idx + 1], args[r_idx + 2]\n"
        "o1_out, o2_out = args[o_idx + 1], args[o_idx + 2]\n"
        f"with open({str(captured_log)!r}, 'a', encoding='utf-8') as fh:\n"
        "    fh.write(f'{o1_out}:{rlen}\\n')\n"
        "rec = '@r1\\n' + ('ACGT' * 25) + '\\n+\\n' + ('I' * 100) + '\\n'\n"
        "for p in (r1_out, r2_out, o1_out, o2_out):\n"
        "    with gzip.open(p, 'wt', encoding='utf-8') as gz_fh:\n"
        "        gz_fh.write(rec)\n",
        encoding="utf-8",
    )
    (bin_dir / "pigz").write_text(
        "#!/usr/bin/env bash\n"
        'if [ "$1" = "-dc" ]; then python3 -c "import gzip, sys; sys.stdout.write(gzip.open(sys.argv[1], \'rt\').read())" "$2"; fi\n',
        encoding="utf-8",
    )
    for tool in ("ribodetector_cpu", "pigz"):
        (bin_dir / tool).chmod(0o755)

    # Case 1: gzipped PE100 post-fastp reads (96 bp + 100 bp -> rounded mean 98)
    pe100_r1 = tmp_path / "pe100_R1.fastq.gz"
    pe100_r2 = tmp_path / "pe100_R2.fastq.gz"
    with _gz.open(pe100_r1, "wt", encoding="utf-8") as h1, _gz.open(pe100_r2, "wt", encoding="utf-8") as h2:
        h1.write(f"@r1\n{'A' * 96}\n+\n{'I' * 96}\n@r2\n{'C' * 100}\n+\n{'I' * 100}\n")
        h2.write(f"@r1\n{'G' * 96}\n+\n{'I' * 96}\n@r2\n{'T' * 100}\n+\n{'I' * 100}\n")

    # Case 2: plain (uncompressed) ultra-short 30 bp reads -> clamped to 50
    short_r1 = tmp_path / "short_R1.fastq"
    short_r2 = tmp_path / "short_R2.fastq"
    short_r1.write_text(f"@s1\n{'A' * 30}\n+\n{'I' * 30}\n", encoding="utf-8")
    short_r2.write_text(f"@s1\n{'T' * 30}\n+\n{'I' * 30}\n", encoding="utf-8")

    # Case 3: empty gzipped FASTQ -> fallback 150
    empty_r1 = tmp_path / "empty_R1.fastq.gz"
    empty_r2 = tmp_path / "empty_R2.fastq.gz"
    with _gz.open(empty_r1, "wt", encoding="utf-8") as h1, _gz.open(empty_r2, "wt", encoding="utf-8") as h2:
        h1.write("")
        h2.write("")

    probe_nf = tmp_path / "probe_ribo.nf"
    probe_nf.write_text(
        "\n".join(
            [
                "nextflow.enable.dsl = 2",
                f"include {{ RRNA_DEPLETE_RIBODETECTOR }} from '{REPO_ROOT}/modules/local/rrna_deplete_ribodetector'",
                "workflow {",
                "    def ch = Channel.of(",
                f"        tuple([id: 'PE100', mode: 'clinical', input_type: 'rna'], file('{pe100_r1}'), file('{pe100_r2}')),",
                f"        tuple([id: 'SHORT', mode: 'clinical', input_type: 'rna'], file('{short_r1}'), file('{short_r2}')),",
                f"        tuple([id: 'EMPTY', mode: 'clinical', input_type: 'rna'], file('{empty_r1}'), file('{empty_r2}'))",
                "    )",
                "    RRNA_DEPLETE_RIBODETECTOR(ch, Channel.value('sha1'), Channel.value([:]))",
                "}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    proc = subprocess.run(
        ["nextflow", "-log", str(tmp_path / "nf_ribo.log"), "run", str(probe_nf), "-w", str(tmp_path / "work_ribo")],
        cwd=str(tmp_path),
        env=_base_env({"PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"}),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, f"RRNA_DEPLETE_RIBODETECTOR probe failed:\n{proc.stdout}\n{proc.stderr}"

    seen = dict(
        line.split(":", 1)
        for line in captured_log.read_text(encoding="utf-8").splitlines()
        if ":" in line
    )
    assert seen["PE100_nonrrna_R1.fastq.gz"] == "98", seen
    assert seen["SHORT_nonrrna_R1.fastq.gz"] == "50", seen
    assert seen["EMPTY_nonrrna_R1.fastq.gz"] == "150", seen
