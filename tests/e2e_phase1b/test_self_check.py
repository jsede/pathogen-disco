"""M5 self-check suite verifying E2E suite integrity, parsers, and CLI contracts."""

from __future__ import annotations

import ast
import csv
import json
import os
import subprocess
from pathlib import Path

import pytest
import yaml
from conftest import (
    EXPECTED_CLI_SUBCOMMANDS,
    TRACE_REQUIRED_FIELDS,
    build_minimal_taxdump,
    evaluate_nf_memory_gb,
    extract_nf_processes,
    get_nextflow_profiles,
    mock_singularity_env,
    parse_dockerfile,
    parse_dot_dag,
    parse_nextflow_config_json,
    parse_nextflow_profiles,
    parse_nf_memory_gb,
    parse_yaml_file,
    run_cli,
    run_nextflow_stub,
    run_uv_cli,
    strip_groovy_comments,
    write_valid_fastq_gz,
)

pytestmark = pytest.mark.self_check

SUITE_DIR = Path(__file__).resolve().parent


def _tier_test_files() -> list[Path]:
    return sorted(SUITE_DIR.glob("test_tier*.py"))


def test_self_check_zero_skip_or_xfail_in_tier_tests() -> None:
    """AST-scan all test_tier*.py files proving ZERO pytest.skip / skipif / xfail calls or decorators."""
    files = _tier_test_files()
    assert len(files) >= 8
    forbidden_attrs = {"skip", "skipif", "xfail"}

    for path in files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute) and node.attr in forbidden_attrs:
                if isinstance(node.value, ast.Name) and node.value.id == "pytest":
                    raise AssertionError(f"Forbidden pytest.{node.attr} in {path}:{node.lineno}")
                if (
                    isinstance(node.value, ast.Attribute)
                    and node.value.attr == "mark"
                    and isinstance(node.value.value, ast.Name)
                    and node.value.value.id == "pytest"
                ):
                    raise AssertionError(
                        f"Forbidden pytest.mark.{node.attr} in {path}:{node.lineno}"
                    )
            if isinstance(node, ast.Name) and node.id in {"skip", "skipif", "xfail"}:
                raise AssertionError(f"Forbidden skip/xfail symbol '{node.id}' in {path}:{node.lineno}")


def test_self_check_no_init_py_and_runner_syntax() -> None:
    """Verify no __init__.py in tests/ or tests/e2e_phase1b/, and run_e2e.sh passes bash -n."""
    assert not (SUITE_DIR / "__init__.py").exists(), "tests/e2e_phase1b/__init__.py must not exist"
    assert not (SUITE_DIR.parent / "__init__.py").exists(), "tests/__init__.py must not exist"

    runner = SUITE_DIR / "run_e2e.sh"
    assert runner.exists()
    assert os.access(runner, os.X_OK), f"{runner} must be executable"
    proc = subprocess.run(
        ["bash", "-n", str(runner)],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert proc.returncode == 0, f"bash -n failed:\n{proc.stderr}"


def test_self_check_tier_and_feature_area_counts() -> None:
    """Audit collected test counts across Tiers 1-5 and FA1-FA6."""
    counts_by_tier: dict[str, int] = {"tier1": 0, "tier2": 0, "tier3": 0, "tier4": 0, "tier5": 0}
    fa_counts_t1: dict[str, int] = {f"fa{i}": 0 for i in range(1, 7)}
    fa_counts_t2: dict[str, int] = {f"fa{i}": 0 for i in range(1, 7)}

    for path in _tier_test_files():
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        mod_tier: str | None = None
        for stmt in tree.body:
            if isinstance(stmt, ast.Assign):
                for target in stmt.targets:
                    if isinstance(target, ast.Name) and target.id == "pytestmark":
                        src_seg = ast.get_source_segment(path.read_text(encoding="utf-8"), stmt.value) or ""
                        for t in counts_by_tier:
                            if t in src_seg:
                                mod_tier = t

        for stmt in tree.body:
            if isinstance(stmt, ast.FunctionDef) and stmt.name.startswith("test_"):
                mult = 1
                for dec in stmt.decorator_list:
                    seg = ast.get_source_segment(path.read_text(encoding="utf-8"), dec) or ""
                    if "parametrize" in seg:
                        if "EXPECTED_CONTAINER_ROLES" in seg:
                            mult = 6
                        elif "clinical" in seg and "wildlife" in seg:
                            mult = 4
                tier = mod_tier
                assert tier in counts_by_tier, f"Could not determine tier for {path}:{stmt.name}"
                counts_by_tier[tier] += mult

                m = None
                for i in range(1, 7):
                    if f"_fa{i}_" in stmt.name:
                        m = f"fa{i}"
                        break
                if tier == "tier1" and m:
                    fa_counts_t1[m] += mult
                elif tier == "tier2" and m:
                    fa_counts_t2[m] += mult

    assert counts_by_tier["tier1"] >= 30, f"tier1={counts_by_tier['tier1']} < 30"
    assert counts_by_tier["tier2"] >= 30, f"tier2={counts_by_tier['tier2']} < 30"
    assert counts_by_tier["tier3"] >= 6, f"tier3={counts_by_tier['tier3']} < 6"
    assert counts_by_tier["tier4"] >= 5, f"tier4={counts_by_tier['tier4']} < 5"
    assert counts_by_tier["tier5"] >= 20, f"tier5={counts_by_tier['tier5']} < 20"
    total = sum(counts_by_tier.values())
    assert total >= 103, f"Total Tier 1-5 tests {total} < 103"

    for fa, cnt in fa_counts_t1.items():
        assert cnt >= 5, f"Tier 1 {fa} count {cnt} < 5"
    for fa, cnt in fa_counts_t2.items():
        assert cnt >= 5, f"Tier 2 {fa} count {cnt} < 5"


def test_self_check_dockerfile_parser_positive_and_negative(tmp_path: Path) -> None:
    """parse_dockerfile validates linux/amd64 + procps and rejects missing procps or missing linux/amd64."""
    good_df = tmp_path / "good.Dockerfile"
    good_df.write_text(
        "FROM --platform=linux/amd64 mambaorg/micromamba:1.5.8\n"
        "RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*\n",
        encoding="utf-8",
    )
    good_info = parse_dockerfile(good_df)
    assert good_info.has_linux_amd64 is True
    assert good_info.has_procps is True

    no_procps_df = tmp_path / "no_procps.Dockerfile"
    no_procps_df.write_text(
        "FROM --platform=linux/amd64 ubuntu:22.04\n"
        "# procps in comment must not count\n"
        "RUN apt-get update && apt-get install -y curl\n",
        encoding="utf-8",
    )
    no_procps_info = parse_dockerfile(no_procps_df)
    assert no_procps_info.has_linux_amd64 is True
    assert no_procps_info.has_procps is False

    no_amd64_df = tmp_path / "no_amd64.Dockerfile"
    no_amd64_df.write_text(
        "FROM --platform=linux/arm64 ubuntu:22.04\nRUN apt-get install -y procps\n",
        encoding="utf-8",
    )
    no_amd64_info = parse_dockerfile(no_amd64_df)
    assert no_amd64_info.has_linux_amd64 is False
    assert no_amd64_info.has_procps is True

    spoof_label_df = tmp_path / "spoof_label.Dockerfile"
    spoof_label_df.write_text(
        'FROM ubuntu:22.04\nLABEL target="linux/amd64"\nRUN apt-get install -y procps\n',
        encoding="utf-8",
    )
    spoof_label_info = parse_dockerfile(spoof_label_df)
    assert spoof_label_info.has_linux_amd64 is False
    assert spoof_label_info.has_procps is True

    spoof_echo_df = tmp_path / "spoof_echo.Dockerfile"
    spoof_echo_df.write_text(
        "FROM --platform=linux/amd64 ubuntu:22.04\nRUN echo procps\n",
        encoding="utf-8",
    )
    spoof_echo_info = parse_dockerfile(spoof_echo_df)
    assert spoof_echo_info.has_linux_amd64 is True
    assert spoof_echo_info.has_procps is False

    spoof_chained_echo_df = tmp_path / "spoof_chained.Dockerfile"
    spoof_chained_echo_df.write_text(
        "FROM --platform=linux/amd64 ubuntu:22.04\nRUN apt-get install -y curl && echo procps\n",
        encoding="utf-8",
    )
    spoof_chained_info = parse_dockerfile(spoof_chained_echo_df)
    assert spoof_chained_info.has_linux_amd64 is True
    assert spoof_chained_info.has_procps is False


def test_self_check_nextflow_config_json_and_memory_parser() -> None:
    """parse_nextflow_config_json strips leading WARN:/info stdout lines and parses MemoryUnit & closures."""
    sample_stdout = (
        "Nextflow 26.10.7 is available - Please consider updating your version to it\n"
        "WARN: Unrecognized config option 'process.project'\n"
        "{\n"
        '  "params": {"gadi_project": "on47", "stage_core_nt_to_jobfs": false},\n'
        '  "process": {\n'
        '    "withLabel:process_diamond_chunk": {"memory": "{ 64.GB * task.attempt }", "ext": {"jobfs": {"bytes": 322122547200, "giga": 300}}},\n'
        '    "withLabel:process_blast_chunk": {"ext": {"jobfs": "{ params.stage_core_nt_to_jobfs ? 300.GB : 50.GB }"}}\n'
        "  }\n"
        "}\n"
    )
    parsed = parse_nextflow_config_json(sample_stdout)
    assert parsed["params"]["gadi_project"] == "on47"
    jobfs_val = parsed["process"]["withLabel:process_diamond_chunk"]["ext"]["jobfs"]
    assert parse_nf_memory_gb(jobfs_val) == pytest.approx(300.0)
    assert parse_nf_memory_gb("50.GB") == pytest.approx(50.0)

    diamond_mem = parsed["process"]["withLabel:process_diamond_chunk"]["memory"]
    assert evaluate_nf_memory_gb(diamond_mem, attempt=1) == pytest.approx(64.0)
    assert evaluate_nf_memory_gb(diamond_mem, attempt=3) == pytest.approx(192.0)

    blast_jobfs = parsed["process"]["withLabel:process_blast_chunk"]["ext"]["jobfs"]
    assert evaluate_nf_memory_gb(blast_jobfs, params={"stage_core_nt_to_jobfs": False}) == pytest.approx(50.0)
    assert evaluate_nf_memory_gb(blast_jobfs, params={"stage_core_nt_to_jobfs": True}) == pytest.approx(300.0)


def test_self_check_get_nextflow_profiles_on_repo_and_parser(tmp_path: Path) -> None:
    """parse_nextflow_profiles and real `nextflow config -a` extract all profiles from nested blocks."""
    synthetic = """
    WARN: Unrecognized config option 'process.project'
    params {
       mode = 'clinical'
    }
    profiles {
       // comment with fake_prof { }
       standard {
          process {
             executor = 'local'
             msg = "ignore { fake_nested { } }"
          }
       }
       gadi {
          process {
             queue = { task.memory > 190.GB ? 'hugemem' : 'normal' }
          }
       }
    }
    """
    assert parse_nextflow_profiles(synthetic) == ["standard", "gadi"]

    real_profiles = get_nextflow_profiles(tmp_path / "nf_profiles_check")
    for expected in ("standard", "local_docker", "local_mamba", "stub", "gadi"):
        assert expected in real_profiles, f"Missing '{expected}' in {real_profiles}"


def test_self_check_extract_nf_processes_and_comment_stripping(tmp_path: Path) -> None:
    """extract_nf_processes skips quoted/comment braces (e.g. `echo \"}\"`) and strip_groovy_comments preserves strings."""
    nf_file = tmp_path / "sample.nf"
    nf_file.write_text(
        '''
        // process COMMENTED_OUT { script: "echo hi" }
        process TRICKY_BRACE {
            label 'process_tiny'
            script:
            """
            echo "}"
            echo '{'
            """
            // stub: commented out must not count if real stub absent, below is real stub
            stub:
            """
            echo "}"
            touch out.txt
            """
        }
        ''',
        encoding="utf-8",
    )
    procs = extract_nf_processes([nf_file])
    assert [p.name for p in procs] == ["TRICKY_BRACE"]
    proc = procs[0]
    assert proc.labels == ("process_tiny",)
    assert proc.has_script is True
    assert proc.has_stub is True
    assert "touch out.txt" in proc.body

    raw = '// /g/data/on47\n/* hugemem pbspro */\ndef path = "/g/data/xb25"\n'
    stripped = strip_groovy_comments(raw)
    assert "/g/data/on47" not in stripped
    assert "hugemem" not in stripped
    assert '"/g/data/xb25"' in stripped


def test_self_check_nextflow_stub_resume_shared_cwd(tmp_path: Path) -> None:
    """run_nextflow_stub with shared cwd and work_dir genuinely caches tasks on -resume."""
    proj_dir = tmp_path / "proj"
    proj_dir.mkdir()
    (proj_dir / "nextflow.config").write_text(
        (
            "params {\n"
            "  samplesheet = null\n"
            "  db_manifest = null\n"
            "  outdir = './results'\n"
            "}\n"
            "profiles {\n"
            "  stub {\n"
            "    process.executor = 'local'\n"
            "    process.cache = 'lenient'\n"
            "  }\n"
            "}\n"
        ),
        encoding="utf-8",
    )
    main_nf = proj_dir / "main.nf"
    main_nf.write_text(
        (
            "nextflow.enable.dsl = 2\n"
            "process STEP_A {\n"
            "    output: path 'a.txt'\n"
            "    script: 'echo a > a.txt'\n"
            "    stub: 'echo a > a.txt'\n"
            "}\n"
            "process STEP_B {\n"
            "    input: path a_file\n"
            "    output: path 'b.txt'\n"
            "    script: 'cat ${a_file} > b.txt'\n"
            "    stub: 'echo b > b.txt'\n"
            "}\n"
            "workflow {\n"
            "    STEP_A()\n"
            "    STEP_B(STEP_A.out)\n"
            "}\n"
        ),
        encoding="utf-8",
    )

    launch_cwd = tmp_path / "launch_cwd"
    shared_work = tmp_path / "shared_work"
    run1 = run_nextflow_stub(
        samplesheet=None,
        manifest=None,
        mode=None,
        input_type=None,
        tmp_path=tmp_path,
        cwd=launch_cwd,
        artifact_dir=tmp_path / "run1",
        work_dir=shared_work,
        main_nf=main_nf,
        with_dag=False,
    )
    assert run1.returncode == 0, f"Synthetic run1 failed:\n{run1.stdout}\n{run1.stderr}"
    assert len(run1.trace_rows) == 2
    assert all(r.get("status") == "COMPLETED" for r in run1.trace_rows)

    run2 = run_nextflow_stub(
        samplesheet=None,
        manifest=None,
        mode=None,
        input_type=None,
        tmp_path=tmp_path,
        cwd=launch_cwd,
        artifact_dir=tmp_path / "run2",
        work_dir=shared_work,
        main_nf=main_nf,
        resume=True,
        with_dag=False,
    )
    assert run2.returncode == 0, f"Synthetic run2 -resume failed:\n{run2.stdout}\n{run2.stderr}"
    combined = run2.stdout + "\n" + run2.stderr
    assert "Option -resume is ignored" not in combined and "Option '-resume' is ignored" not in combined
    assert len(run2.trace_rows) == 2
    assert all(r.get("status") == "CACHED" for r in run2.trace_rows), (
        f"Expected all tasks CACHED on shared-cwd -resume, got: {run2.trace_rows}"
    )


def test_self_check_dot_dag_parser_barriers_positive_and_negative() -> None:
    """parse_dot_dag verifies groupTuple/collect barriers and catches broken bypass edges."""
    good_dot = """
    digraph "dag" {
        v0 [label="BLASTN_CORE_NT"];
        v1 [shape=circle,label="",xlabel="groupTuple"];
        v2 [label="GATHER_CONSENSUS"];
        v3 [shape=circle,label="",xlabel="collect"];
        v4 [label="BATCH_QC"];
        v0 -> v1;
        v1 -> v2;
        v2 -> v3;
        v3 -> v4;
    }
    """
    dag = parse_dot_dag(good_dot)
    group_nodes = dag.find_nodes(lambda n: n.is_group_tuple)
    collect_nodes = dag.find_nodes(lambda n: n.is_collect)
    assert dag.paths_pass_through({"v0"}, {"v2"}, group_nodes) is True
    assert dag.paths_pass_through({"v2"}, {"v4"}, collect_nodes) is True

    broken_dot = good_dot.replace("}", "    v2 -> v4;\n}")
    broken_dag = parse_dot_dag(broken_dot)
    broken_collect = broken_dag.find_nodes(lambda n: n.is_collect)
    assert broken_dag.paths_pass_through({"v2"}, {"v4"}, broken_collect) is False


def test_self_check_yaml_parser_and_mock_singularity_isolation(tmp_path: Path) -> None:
    """parse_yaml_file and mock_singularity_env handle valid/invalid YAML and cache isolation."""
    good_yaml = tmp_path / "ok.yaml"
    good_yaml.write_text("schema_version: '2.0'\nroles: [qc, core]\n", encoding="utf-8")
    assert parse_yaml_file(good_yaml)["schema_version"] == "2.0"

    bad_yaml = tmp_path / "bad.yaml"
    bad_yaml.write_text("a: [1, 2\n", encoding="utf-8")
    with pytest.raises(yaml.YAMLError):
        parse_yaml_file(bad_yaml)

    sandbox = mock_singularity_env(tmp_path / "sb_ok")
    res = subprocess.run(
        ["bash", "-c", 'module load singularity && singularity pull "$NXF_SINGULARITY_CACHEDIR/qc.sif" docker://ghcr.io/jsede/pathogen-disco-qc:2.0.0'],
        env=sandbox.env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0
    assert (sandbox.cache_dir / "qc.sif").exists()
    assert list(sandbox.home_dir.rglob("*")) == []

    fail_sb = mock_singularity_env(tmp_path / "sb_fail", pull_exit_code=1)
    fail_res = subprocess.run(
        ["singularity", "pull", "out.sif", "docker://ghcr.io/jsede/pathogen-disco-qc:2.0.0"],
        env=fail_sb.env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert fail_res.returncode == 1


def test_self_check_cli_help_and_contracts(tmp_path: Path) -> None:
    """Verify real pathogen-disco CLI --help, synthetic preflight, 0-contig consensus, and accounting."""
    help_proc = run_uv_cli(["--help"])
    assert help_proc.returncode == 0
    for subcmd in EXPECTED_CLI_SUBCOMMANDS:
        assert subcmd in help_proc.stdout, f"Missing CLI subcommand '{subcmd}' in --help"

    # Synthetic mini manifest + clinical RNA samplesheet -> preflight PASS
    taxdump = build_minimal_taxdump(tmp_path / "taxdump")
    bt2_dir = tmp_path / "bt2"
    bt2_dir.mkdir()
    (bt2_dir / "Homo_sapiens_masked.1.bt2").write_bytes(b"BT2")
    (bt2_dir / "Anser_anser_masked.1.bt2").write_bytes(b"BT2")
    (bt2_dir / "MetaCOXI.1.bt2").write_bytes(b"BT2")
    (bt2_dir / "MetaCOXI_Taxonomy_Metadata.tsv").write_text(
        "Accession\tSpecies_Taxid\nACC1\t9606\n", encoding="utf-8"
    )
    core_nt_dir = tmp_path / "core_nt"
    core_nt_dir.mkdir()
    (core_nt_dir / "core_nt.nal").write_text("nal\n", encoding="utf-8")

    manifest_path = tmp_path / "mini_manifest.yaml"
    manifest_path.write_text(
        yaml.safe_dump(
            {
                "schema_version": "2.0",
                "manifest_id": "self_check_mini",
                "created_utc": "2026-11-27T00:00:00Z",
                "immutable": True,
                "taxonomy": {"ncbi_taxdump": {"path": str(taxdump)}},
                "databases": {
                    "blast_core_nt": {
                        "path": str(core_nt_dir),
                        "db_prefix": str(core_nt_dir / "core_nt"),
                        "approx_size_gb": 0.001,
                        "stage_to_jobfs_policy": "direct_gdata",
                    },
                    "metacoxi": {
                        "bowtie2_prefix": str(bt2_dir / "MetaCOXI"),
                        "taxonomy_tsv": str(bt2_dir / "MetaCOXI_Taxonomy_Metadata.tsv"),
                    },
                },
                "hosts": {
                    "Homo_sapiens": {
                        "host_taxid": 9606,
                        "assembly": "T2T",
                        "accession": "GCF_009914755.1",
                        "hostile_masked_bowtie2_prefix": str(bt2_dir / "Homo_sapiens_masked"),
                        "expected_host_class": "Mammalia",
                        "sex_system": "XY",
                        "chrX": "NC_060947.1",
                        "chrY": "NC_060948.1",
                        "chrX_nonpar_len_bp": 151000000,
                        "chrY_nonpar_len_bp": 59000000,
                        "sex_check_supported": True,
                    },
                    "Anser_anser": {
                        "host_taxid": 8843,
                        "assembly": "bAnsAns1",
                        "accession": "GCA_964211835.1",
                        "hostile_masked_bowtie2_prefix": str(bt2_dir / "Anser_anser_masked"),
                        "expected_host_class": "Aves",
                        "sex_system": "ZW",
                        "sex_check_supported": False,
                    },
                },
            }
        ),
        encoding="utf-8",
    )

    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")

    clin_sheet = tmp_path / "clin.csv"
    clin_sheet.write_text(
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
    pf_pass = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(clin_sheet),
            "--manifest",
            str(manifest_path),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(tmp_path / "pf_pass.json"),
            "--provenance-out",
            str(tmp_path / "prov_pass.json"),
        ],
        cwd=tmp_path,
    )
    assert pf_pass.returncode == 0, f"Synthetic preflight failed:\n{pf_pass.stdout}\n{pf_pass.stderr}"

    # Anser_anser declared_sex=F must fail preflight
    goose_sheet = tmp_path / "goose.csv"
    goose_sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,declared_sex,is_negative_control",
                f"G1,{fq1},{fq2},L001,ATCACG,TAGATC,Anser_anser,8843,F,false",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    pf_goose = run_cli(
        [
            "preflight",
            "--samplesheet",
            str(goose_sheet),
            "--manifest",
            str(manifest_path),
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--out",
            str(tmp_path / "pf_goose.json"),
            "--provenance-out",
            str(tmp_path / "prov_goose.json"),
        ],
        cwd=tmp_path,
    )
    assert pf_goose.returncode == 1
    assert "sex_check_supported=False" in (pf_goose.stdout + pf_goose.stderr)

    # Empty consensus -> exit 0 with COMPLETED_NO_CONTIGS
    cons_dir = tmp_path / "cons_out"
    cons_proc = run_cli(
        [
            "consensus",
            "--sample-id",
            "EMPTY_S1",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--taxdump-dir",
            str(taxdump),
            "--out-dir",
            str(cons_dir),
        ],
        cwd=tmp_path,
    )
    assert cons_proc.returncode == 0, f"0-contig consensus failed:\n{cons_proc.stderr}"
    tsum = json.loads((cons_dir / "taxon_summary.json").read_text(encoding="utf-8"))
    assert tsum["status"] == "COMPLETED_NO_CONTIGS"

    # Accounting parses synthetic 16-col trace.txt
    trace_file = tmp_path / "trace.txt"
    with trace_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(list(TRACE_REQUIRED_FIELDS))
        writer.writerow(
            [
                "1",
                "ab/123456",
                "99001.gadi-pbs",
                "QC_HOST:FASTP (S1)",
                "COMPLETED",
                "0",
                "2026-11-27 00:00:00.000",
                "2026-11-27 00:00:01.000",
                "2026-11-27 00:01:01.000",
                "1m 1s",
                "1m",
                "95.0%",
                "1.2 GB",
                "2.0 GB",
                "10 MB",
                "5 MB",
            ]
        )
    acc_dir = tmp_path / "acc_out"
    acc_proc = run_cli(
        [
            "accounting",
            "--trace",
            str(trace_file),
            "--gadi-project",
            "on47",
            "--out-dir",
            str(acc_dir),
        ],
        cwd=tmp_path,
    )
    assert acc_proc.returncode == 0, f"accounting failed:\n{acc_proc.stderr}"
    assert (acc_dir / "su_accounting_report.tsv").exists()
    assert (acc_dir / "su_accounting_report.json").exists()
