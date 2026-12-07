"""Unit and CLI tests for pathogen_disco.preflight."""

from __future__ import annotations

import gzip
import json
import subprocess
from pathlib import Path

import yaml
from typer.testing import CliRunner

from pathogen_disco.cli import app
from pathogen_disco.preflight import run_preflight
from pathogen_disco.schemas import (
    ProvenanceBundle,
    RunMode,
    compute_file_sha256,
)
from pathogen_disco.schemas.config import InputType


def _write_gz_fastq(path: Path, header: str = "@READ1\n") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as handle:
        handle.write(f"{header}ACGTACGT\n+\nIIIIIIII\n".encode())


def _create_valid_manifest_fixture(
    root: Path,
    *,
    core_nt_policy: str = "direct_gdata",
    nr_size_gb: float = 180.0,
    nr_recommended_jobfs: float = 300.0,
    containers: dict[str, str] | None = None,
    with_bad_nr_sha: bool = False,
) -> Path:
    db_root = root / "dbs"
    taxdump_dir = db_root / "taxdump"
    taxdump_dir.mkdir(parents=True, exist_ok=True)
    for name in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
        (taxdump_dir / name).write_text("1\t|\t1\t|\tno rank\t|\n", encoding="utf-8")

    core_nt_dir = db_root / "core_nt"
    core_nt_dir.mkdir(parents=True, exist_ok=True)
    (core_nt_dir / "core_nt.nal").write_text("TITLE core_nt\n", encoding="utf-8")

    nr_file = db_root / "clustered_nr.dmnd"
    nr_file.write_bytes(b"DMND_STUB")
    nr_sha = "0" * 64 if with_bad_nr_sha else compute_file_sha256(nr_file)

    cdd_dir = db_root / "cdd"
    cdd_dir.mkdir(parents=True, exist_ok=True)
    (cdd_dir / "cdd.rps").write_bytes(b"CDD_STUB")

    metacoxi_dir = db_root / "metacoxi"
    metacoxi_dir.mkdir(parents=True, exist_ok=True)
    (metacoxi_dir / "MetaCOXI.1.bt2").write_bytes(b"BT2")
    meta_tsv = metacoxi_dir / "MetaCOXI_Taxonomy_Metadata.tsv"
    meta_tsv.write_text("Accession\tSpecies\n", encoding="utf-8")

    hosts_dir = db_root / "hosts"
    hosts_dir.mkdir(parents=True, exist_ok=True)
    (hosts_dir / "human.1.bt2").write_bytes(b"BT2")
    (hosts_dir / "bat.1.bt2").write_bytes(b"BT2")

    manifest_dict = {
        "schema_version": "2.0",
        "manifest_id": "test_manifest_v2",
        "created_utc": "2026-11-27T00:00:00Z",
        "immutable": True,
        "site_root": str(db_root),
        "gadi_project": "on47",
        "singularity_cache_dir": str(root / "sif_cache"),
        "required_gadi_storage": ["gdata/xb25", "gdata/on47"],
        "taxonomy": {
            "ncbi_taxdump": {
                "path": str(taxdump_dir),
                "required_files": ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
                "approx_size_gb": 0.498,
                "stage_to_jobfs_policy": "always",
                "required_gadi_storage": ["gdata/on47"],
            }
        },
        "databases": {
            "blast_core_nt": {
                "db_prefix": "${site_root}/core_nt/core_nt",
                "path": "${site_root}/core_nt/",
                "approx_size_gb": 2300.0,
                "stage_to_jobfs_policy": core_nt_policy,
                "required_gadi_storage": ["gdata/xb25"],
            },
            "diamond_nr": {
                "path": "${site_root}/clustered_nr.dmnd",
                "sha256": nr_sha,
                "approx_size_gb": nr_size_gb,
                "recommended_jobfs_gb": nr_recommended_jobfs,
                "stage_to_jobfs_policy": "always",
                "required_gadi_storage": ["gdata/xb25"],
            },
            "cdd_rpsblast": {
                "db_prefix": "${site_root}/cdd/cdd",
                "path": "${site_root}/cdd/",
                "approx_size_gb": 3.6,
                "stage_to_jobfs_policy": "always",
                "required_gadi_storage": ["gdata/on47"],
            },
            "metacoxi": {
                "bowtie2_prefix": "${site_root}/metacoxi/MetaCOXI",
                "taxonomy_tsv": "${site_root}/metacoxi/MetaCOXI_Taxonomy_Metadata.tsv",
                "stage_to_jobfs_policy": "always",
                "required_gadi_storage": ["gdata/xb25"],
            },
        },
        "hosts": {
            "Homo_sapiens": {
                "host_taxid": 9606,
                "assembly": "T2T-CHM13v2.0",
                "accession": "GCF_009914755.1",
                "fcs_screened": True,
                "hostile_masked_bowtie2_prefix": "${site_root}/hosts/human",
                "expected_host_class": "Mammalia",
                "sex_system": "XY",
                "chrX": "NC_060947.1",
                "chrY": "NC_060948.1",
                "chrX_nonpar_len_bp": 151000000,
                "chrY_nonpar_len_bp": 59000000,
                "sex_check_supported": True,
            },
            "Pteropus_alecto": {
                "host_taxid": 9402,
                "assembly": "ASM32557v1",
                "accession": "GCF_000325575.1",
                "fcs_screened": True,
                "hostile_masked_bowtie2_prefix": "${site_root}/hosts/bat",
                "expected_host_class": "Mammalia",
                "sex_check_supported": False,
            },
        },
        "containers": containers or {},
    }
    manifest_path = root / "manifest.yaml"
    manifest_path.write_text(yaml.safe_dump(manifest_dict), encoding="utf-8")
    return manifest_path


def _write_samplesheet(path: Path, rows: list[dict[str, str]]) -> Path:
    headers = list(rows[0].keys())
    lines = [",".join(headers)]
    for row in rows:
        lines.append(",".join(row[h] for h in headers))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_preflight_pass_and_cli(tmp_path: Path) -> None:
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    ntc1 = tmp_path / "reads" / "NTC_R1.fastq.gz"
    ntc2 = tmp_path / "reads" / "NTC_R2.fastq.gz"
    for f in (fq1, fq2, ntc1, ntc2):
        _write_gz_fastq(f)

    sheet = _write_samplesheet(
        tmp_path / "samplesheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "ATTACTCG",
                "i5_index": "TATAGCCT",
                "is_negative_control": "false",
                "declared_sex": "F",
            },
            {
                "sample_id": "NTC_1",
                "fastq_1": str(ntc1),
                "fastq_2": str(ntc2),
                "flowcell_lane": "L001",
                "i7_index": "TCCGGAGA",
                "i5_index": "ATAGAGGC",
                "is_negative_control": "true",
                "declared_sex": "Unknown",
            },
        ],
    )

    out_report = tmp_path / "out" / "preflight_report.json"
    out_prov = tmp_path / "out" / "provenance.json"

    runner = CliRunner()
    result = runner.invoke(
        app,
        [
            "preflight",
            "--samplesheet",
            str(sheet),
            "--manifest",
            str(manifest_path),
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--host",
            "Homo_sapiens",
            "--gadi-storage-projects",
            "gdata/xb25+gdata/on47",
            "--out",
            str(out_report),
            "--provenance-out",
            str(out_prov),
        ],
    )
    assert result.exit_code == 0, result.output
    report = json.loads(out_report.read_text(encoding="utf-8"))
    assert report["status"] == "PASS"
    assert report["n_samples"] == 2

    prov = ProvenanceBundle.model_validate_json(out_prov.read_text(encoding="utf-8"))
    assert prov.preflight_passed is True
    assert prov.manifest_id == "test_manifest_v2"


def test_preflight_failures(tmp_path: Path) -> None:
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    _write_gz_fastq(fq1)
    _write_gz_fastq(fq2)

    valid_sheet = _write_samplesheet(
        tmp_path / "valid.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "CCCC",
                "is_negative_control": "false",
            },
            {
                "sample_id": "NTC1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "GGGG",
                "i5_index": "TTTT",
                "is_negative_control": "true",
            },
        ],
    )

    # 1. Missing mode & input_type without run_config
    code, rep = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=manifest_path,
        out_report=tmp_path / "r1.json",
        out_provenance=tmp_path / "p1.json",
    )
    assert code == 1
    assert any(c["name"] == "config_2x2" and c["status"] == "FAIL" for c in rep["checks"])

    # 2. Bad gzip & non-FASTQ header & fastq_1 == fastq_2
    bad_gz = tmp_path / "bad.fastq.gz"
    bad_gz.write_bytes(b"NOT_GZIP")
    not_fastq = tmp_path / "not_fastq.fastq.gz"
    _write_gz_fastq(not_fastq, header=">FASTA_NOT_FASTQ\n")
    bad_sheet = _write_samplesheet(
        tmp_path / "bad_fastqs.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(bad_gz),
                "fastq_2": str(bad_gz),
                "flowcell_lane": "L001",
                "i7_index": "AA",
                "i5_index": "CC",
                "is_negative_control": "true",
            },
            {
                "sample_id": "S1",
                "fastq_1": str(not_fastq),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AA",
                "i5_index": "CC",
                "is_negative_control": "false",
            },
        ],
    )
    code, rep = run_preflight(
        samplesheet=bad_sheet,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        out_report=tmp_path / "r2.json",
        out_provenance=tmp_path / "p2.json",
    )
    assert code == 1
    assert any("duplicate sample_id" in e for e in rep["errors"])
    assert any("not gzip-compressed" in e for e in rep["errors"])
    assert any("Duplicate (flowcell_lane, i7_index, i5_index)" in e for e in rep["errors"])

    # 3. Clinical non-human host + clinical missing NTC
    no_ntc_sheet = _write_samplesheet(
        tmp_path / "no_ntc.csv",
        [
            {
                "sample_id": "Bat1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AA",
                "i5_index": "CC",
                "is_negative_control": "false",
                "declared_sex": "M",
            }
        ],
    )
    code, rep = run_preflight(
        samplesheet=no_ntc_sheet,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        host="Pteropus_alecto",
        out_report=tmp_path / "r3.json",
        out_provenance=tmp_path / "p3.json",
    )
    assert code == 1
    assert any("Clinical mode requires Homo_sapiens" in e for e in rep["errors"])
    assert any("sex_check_supported=False" in e for e in rep["errors"])
    assert any("BATCH_CONTROLS_INCOMPLETE_AT_PREFLIGHT" in e for e in rep["errors"])

    # strict_clinical_ntc=False turns missing NTC into warning (passes in human RNA clinical)
    human_no_ntc = _write_samplesheet(
        tmp_path / "human_no_ntc.csv",
        [
            {
                "sample_id": "Hum1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AA",
                "i5_index": "CC",
                "is_negative_control": "false",
            }
        ],
    )
    code, rep = run_preflight(
        samplesheet=human_no_ntc,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        strict_clinical_ntc=False,
        out_report=tmp_path / "r3b.json",
        out_provenance=tmp_path / "p3b.json",
    )
    assert code == 0
    assert any("BATCH_CONTROLS_INCOMPLETE_AT_PREFLIGHT" in w for w in rep["warnings"])


def test_preflight_db_override_sha_jobfs_containers_and_gadi(tmp_path: Path) -> None:
    # SHA256 mismatch + core_nt always without opt-in
    bad_manifest = _create_valid_manifest_fixture(
        tmp_path,
        core_nt_policy="always",
        with_bad_nr_sha=True,
    )
    fq1 = tmp_path / "S1_R1.fastq.gz"
    fq2 = tmp_path / "S1_R2.fastq.gz"
    _write_gz_fastq(fq1)
    _write_gz_fastq(fq2)
    sheet = _write_samplesheet(
        tmp_path / "s.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AA",
                "i5_index": "CC",
                "is_negative_control": "true",
            }
        ],
    )
    code, rep = run_preflight(
        samplesheet=sheet,
        manifest_path=bad_manifest,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        gadi_storage_projects="gdata/xb25",  # missing gdata/on47
        jobfs_budget_gb=200.0,  # 180 + 50 = 230 > 200
        out_report=tmp_path / "r_bad.json",
        out_provenance=tmp_path / "p_bad.json",
    )
    assert code == 1
    assert any("SHA256 mismatch" in e for e in rep["errors"])
    assert any("Missing Gadi storage mount" in e for e in rep["errors"])
    assert any("stage_core_nt_to_jobfs=True" in e for e in rep["errors"])
    assert any("Insufficient JOBFS budget" in e for e in rep["errors"])

    # Valid manifest + --db-override + --check-containers + mocked --check-gadi
    sif_dir = tmp_path / "sif_cache"
    sif_dir.mkdir()
    (sif_dir / "core.sif").write_bytes(b"SIF")
    good_manifest = _create_valid_manifest_fixture(
        tmp_path,
        containers={"core": "core.sif"},
    )
    bad_override = tmp_path / "bad_override.yaml"
    bad_override.write_text(yaml.safe_dump({"override_reason": ""}), encoding="utf-8")
    code_bad_ov, _ = run_preflight(
        samplesheet=sheet,
        manifest_path=good_manifest,
        db_override_path=bad_override,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=tmp_path / "r_ov_bad.json",
        out_provenance=tmp_path / "p_ov_bad.json",
    )
    assert code_bad_ov == 1

    good_override = tmp_path / "good_override.yaml"
    good_override.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Local smoke test override",
                "databases": {"cdd_rpsblast": {"approx_size_gb": 3.5}},
            }
        ),
        encoding="utf-8",
    )

    def fake_runner_ok(cmd: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(cmd, 0, stdout="OK", stderr="")

    prov_path = tmp_path / "p_ok.json"
    code_ok, rep_ok = run_preflight(
        samplesheet=sheet,
        manifest_path=good_manifest,
        db_override_path=good_override,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        check_containers=True,
        singularity_cache_dir=sif_dir,
        check_gadi=True,
        command_runner=fake_runner_ok,
        out_report=tmp_path / "r_ok.json",
        out_provenance=prov_path,
    )
    assert code_ok == 0
    assert rep_ok["status"] == "PASS"
    prov_loaded = ProvenanceBundle.model_validate_json(prov_path.read_text(encoding="utf-8"))
    assert prov_loaded.override_reasons == ["Local smoke test override"]
    assert "core" in prov_loaded.container_digests
    assert len(prov_loaded.container_digests["core"]) == 64

    def fake_runner_fail(cmd: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="Insufficient SU")

    code_gadi_fail, rep_gadi_fail = run_preflight(
        samplesheet=sheet,
        manifest_path=good_manifest,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        check_gadi=True,
        command_runner=fake_runner_fail,
        out_report=tmp_path / "r_gf.json",
        out_provenance=tmp_path / "p_gf.json",
    )
    assert code_gadi_fail == 1
    assert any(
        c["name"] == "gadi_account_and_quota" and c["status"] == "FAIL"
        for c in rep_gadi_fail["checks"]
    )


def test_preflight_regression_corrupt_gzip_ragged_csv_and_sha_hex(tmp_path: Path) -> None:
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    _write_gz_fastq(fq2)

    # 1. Valid 1f8b magic + corrupt deflate payload -> structured FAIL + report written (no zlib.error crash)
    corrupt_gz = tmp_path / "reads" / "corrupt_deflate.fastq.gz"
    corrupt_gz.parent.mkdir(parents=True, exist_ok=True)
    corrupt_gz.write_bytes(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x02\xffCORRUPT_PAYLOAD")

    corrupt_sheet = _write_samplesheet(
        tmp_path / "corrupt_gz_sheet.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(corrupt_gz),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "CCCC",
                "is_negative_control": "true",
            }
        ],
    )
    corrupt_report = tmp_path / "corrupt_gz_report.json"
    code_gz, rep_gz = run_preflight(
        samplesheet=corrupt_sheet,
        manifest_path=manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=corrupt_report,
        out_provenance=tmp_path / "corrupt_gz_prov.json",
    )
    assert code_gz == 1
    assert corrupt_report.exists()
    assert any("Corrupt gzip FASTQ stream" in e for e in rep_gz["errors"])
    assert any(
        c["name"] == "samplesheet_and_fastqs" and c["status"] == "FAIL" for c in rep_gz["checks"]
    )

    # 2. Extra-column & short-column ragged CSV samplesheet -> structured FAIL + report written (no AttributeError)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    _write_gz_fastq(fq1)
    ragged_csv = tmp_path / "ragged_samplesheet.csv"
    ragged_csv.write_text(
        "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,is_negative_control\n"
        f"S1,{fq1},{fq2},L001,AAAA,CCCC,true,EXTRA_COL\n"
        f"S2,{fq1},{fq2},L001\n",
        encoding="utf-8",
    )
    ragged_report = tmp_path / "ragged_csv_report.json"
    code_csv, rep_csv = run_preflight(
        samplesheet=ragged_csv,
        manifest_path=manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=ragged_report,
        out_provenance=tmp_path / "ragged_csv_prov.json",
    )
    assert code_csv == 1
    assert ragged_report.exists()
    assert any("unexpected extra column(s)" in e for e in rep_csv["errors"])
    assert any("fewer columns than header" in e for e in rep_csv["errors"])

    # 3. Invalid SHA256 hex on taxdump.sha256, taxdump.sha256_manifest, and ictv_vmr.sha256
    manifest_data = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    ictv_file = tmp_path / "dbs" / "ictv_vmr.xlsx"
    ictv_file.write_bytes(b"ICTV_STUB")
    manifest_data["taxonomy"]["ncbi_taxdump"]["sha256"] = "not-valid-hex"
    manifest_data["taxonomy"]["ncbi_taxdump"]["sha256_manifest"] = {"nodes.dmp": "badhex"}
    manifest_data["taxonomy"]["ictv_vmr"] = {
        "path": str(ictv_file),
        "version": "2024",
        "sha256": "12345",
    }
    bad_hex_manifest = tmp_path / "bad_hex_manifest.yaml"
    bad_hex_manifest.write_text(yaml.safe_dump(manifest_data), encoding="utf-8")

    valid_sheet = _write_samplesheet(
        tmp_path / "valid_single.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "CCCC",
                "is_negative_control": "true",
            }
        ],
    )
    code_hex, rep_hex = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=bad_hex_manifest,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=tmp_path / "bad_hex_report.json",
        out_provenance=tmp_path / "bad_hex_prov.json",
    )
    assert code_hex == 1
    assert any("TaxDump invalid sha256 format" in e for e in rep_hex["errors"])
    assert any("TaxDump sha256_manifest invalid sha256 format" in e for e in rep_hex["errors"])
    assert any("ICTV VMR invalid sha256 format" in e for e in rep_hex["errors"])


def test_preflight_regression_manifest_dir_nonutf8_and_trailing_newline(tmp_path: Path) -> None:
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    _write_gz_fastq(fq1)
    _write_gz_fastq(fq2)

    valid_sheet = _write_samplesheet(
        tmp_path / "valid_single.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "CCCC",
                "is_negative_control": "true",
            }
        ],
    )

    # 1. taxdump.sha256_manifest pointing to a directory -> exit 1 + preflight_report.json written
    manifest_dir = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest_dir["taxonomy"]["ncbi_taxdump"]["sha256_manifest"] = str(tmp_path / "dbs" / "taxdump")
    dir_manifest_path = tmp_path / "dir_manifest.yaml"
    dir_manifest_path.write_text(yaml.safe_dump(manifest_dir), encoding="utf-8")

    dir_report = tmp_path / "dir_report.json"
    code_dir, rep_dir = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=dir_manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=dir_report,
        out_provenance=tmp_path / "dir_prov.json",
    )
    assert code_dir == 1
    assert dir_report.exists()
    assert any("not a regular file" in e for e in rep_dir["errors"])

    # 2. taxdump.sha256_manifest pointing to non-UTF8 binary file -> exit 1 + report written
    bin_manifest_file = tmp_path / "dbs" / "binary_sha256_manifest.bin"
    bin_manifest_file.write_bytes(b"\xff\xfe\x00\x80  nodes.dmp\n")
    manifest_bin = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest_bin["taxonomy"]["ncbi_taxdump"]["sha256_manifest"] = str(bin_manifest_file)
    bin_manifest_path = tmp_path / "bin_manifest.yaml"
    bin_manifest_path.write_text(yaml.safe_dump(manifest_bin), encoding="utf-8")

    bin_report = tmp_path / "bin_report.json"
    code_bin, rep_bin = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=bin_manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=bin_report,
        out_provenance=tmp_path / "bin_prov.json",
    )
    assert code_bin == 1
    assert bin_report.exists()
    assert any("Failed reading sha256_manifest" in e for e in rep_bin["errors"])

    # 3. taxdump.sha256 with trailing "\n" -> exit 1
    manifest_nl = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest_nl["taxonomy"]["ncbi_taxdump"]["sha256"] = ("a" * 64) + "\n"
    nl_manifest_path = tmp_path / "nl_manifest.yaml"
    nl_manifest_path.write_text(yaml.safe_dump(manifest_nl), encoding="utf-8")

    nl_report = tmp_path / "nl_report.json"
    code_nl, rep_nl = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=nl_manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=nl_report,
        out_provenance=tmp_path / "nl_prov.json",
    )
    assert code_nl == 1
    assert nl_report.exists()
    assert any("TaxDump invalid sha256 format" in e for e in rep_nl["errors"])


def test_preflight_regression_dict_sha256_manifest_dir(tmp_path: Path) -> None:
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    _write_gz_fastq(fq1)
    _write_gz_fastq(fq2)

    valid_sheet = _write_samplesheet(
        tmp_path / "valid_single.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "CCCC",
                "is_negative_control": "true",
            }
        ],
    )

    subdir = tmp_path / "dbs" / "taxdump" / "subdir"
    subdir.mkdir(parents=True, exist_ok=True)
    manifest_dict_dir = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest_dict_dir["taxonomy"]["ncbi_taxdump"]["sha256_manifest"] = {
        "subdir": "a" * 64,
    }
    dict_dir_manifest_path = tmp_path / "dict_dir_manifest.yaml"
    dict_dir_manifest_path.write_text(yaml.safe_dump(manifest_dict_dir), encoding="utf-8")

    dict_dir_report = tmp_path / "dict_dir_report.json"
    code, rep = run_preflight(
        samplesheet=valid_sheet,
        manifest_path=dict_dir_manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.DNA,
        host="Pteropus_alecto",
        out_report=dict_dir_report,
        out_provenance=tmp_path / "dict_dir_prov.json",
    )
    assert code == 1
    assert dict_dir_report.exists()
    assert any("not a regular file" in e for e in rep["errors"])

    # Verify CLI path also exits cleanly with 1 and writes preflight_report.json
    cli_report = tmp_path / "cli_dict_dir_report.json"
    cli_prov = tmp_path / "cli_dict_dir_prov.json"
    runner = CliRunner()
    res = runner.invoke(
        app,
        [
            "preflight",
            "--samplesheet",
            str(valid_sheet),
            "--manifest",
            str(dict_dir_manifest_path),
            "--mode",
            "wildlife",
            "--input-type",
            "dna",
            "--host",
            "Pteropus_alecto",
            "--out",
            str(cli_report),
            "--provenance-out",
            str(cli_prov),
        ],
    )
    assert res.exit_code == 1
    assert cli_report.exists()
    cli_payload = json.loads(cli_report.read_text(encoding="utf-8"))
    assert any("not a regular file" in e for e in cli_payload["errors"])


def test_preflight_m1a_host_indexes_bom_and_optional_db_skip_provenance(tmp_path: Path) -> None:
    """M1a: declared-host .bt2/.bt2l disk checks, wildlife human index check, BOM CSV, and *_SKIPPED_NO_DB."""
    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    _write_gz_fastq(fq1)
    _write_gz_fastq(fq2)

    # 1. UTF-8 BOM samplesheet & space-separated host name pass; all 5 optional DBs emit *_SKIPPED_NO_DB
    bom_sheet = tmp_path / "bom_samplesheet.csv"
    bom_sheet.write_bytes(
        b"\xef\xbb\xbf"
        + (
            "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,is_negative_control,declared_host_name,declared_host_taxid\n"
            f"W1,{fq1},{fq2},L001,AAAA,CCCC,false,Pteropus alecto,9402\n"
            f"NTC1,{fq1},{fq2},L001,GGGG,TTTT,true,Pteropus_alecto,9402\n"
        ).encode()
    )
    bom_cfg = tmp_path / "bom_cfg.yaml"
    bom_cfg.write_bytes(b"\xef\xbb\xbf" + b"mode: wildlife\ninput_type: rna\nhost: Homo_sapiens\n")
    rep_path = tmp_path / "m1a_rep.json"
    prov_path = tmp_path / "m1a_prov.json"
    code, rep = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=manifest_path,
        run_config_path=bom_cfg,
        out_report=rep_path,
        out_provenance=prov_path,
    )
    assert code == 0, rep["errors"]
    expected_skips = [
        "SPIKEIN_SCREEN_SKIPPED_NO_DB",
        "KRAKEN2_RRNA_SKIPPED_NO_DB",
        "AMRFINDER_SKIPPED_NO_DB",
        "UNIVEC_SCREEN_SKIPPED_NO_DB",
        "REPEAT_SCREEN_SKIPPED_NO_DB",
    ]
    assert rep["skipped_optional_dbs"] == expected_skips
    opt_check = next(c for c in rep["checks"] if c["name"] == "optional_databases")
    assert opt_check["status"] == "SKIP"
    assert opt_check["details"]["skipped_flags"] == expected_skips
    prov = ProvenanceBundle.model_validate_json(prov_path.read_text(encoding="utf-8"))
    assert prov.skipped_optional_dbs == expected_skips

    # 2. .1.bt2l (large Bowtie2 index) passes host validation
    (tmp_path / "dbs" / "hosts" / "bat.1.bt2").unlink()
    (tmp_path / "dbs" / "hosts" / "bat.1.bt2l").write_bytes(b"BT2L")
    code_bt2l, rep_bt2l = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        out_report=tmp_path / "bt2l_rep.json",
        out_provenance=tmp_path / "bt2l_prov.json",
    )
    assert code_bt2l == 0, rep_bt2l["errors"]

    # 3. Missing declared host .1.bt2/.1.bt2l fails loudly even when --host is Homo_sapiens
    (tmp_path / "dbs" / "hosts" / "bat.1.bt2l").unlink()
    code_no_bat, rep_no_bat = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        out_report=tmp_path / "nobat_rep.json",
        out_provenance=tmp_path / "nobat_prov.json",
    )
    assert code_no_bat == 1
    assert any("Bowtie2 index missing or empty" in e for e in rep_no_bat["errors"])

    # 4. Wildlife mode fails loudly if Homo_sapiens Bowtie2 index is missing even when --host is Pteropus_alecto
    (tmp_path / "dbs" / "hosts" / "bat.1.bt2").write_bytes(b"BT2")
    (tmp_path / "dbs" / "hosts" / "human.1.bt2").unlink()
    code_no_hum, rep_no_hum = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=manifest_path,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        host="Pteropus_alecto",
        out_report=tmp_path / "nohum_rep.json",
        out_provenance=tmp_path / "nohum_prov.json",
    )
    assert code_no_hum == 1
    assert any("Homo_sapiens Bowtie2 index" in e for e in rep_no_hum["errors"])

    # 5. Misconfigured optional DB (non-empty path missing on disk) still fails preflight loudly
    (tmp_path / "dbs" / "hosts" / "human.1.bt2").write_bytes(b"BT2")
    manifest_data = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest_data["databases"]["amrfinder"] = {"path": "/nonexistent/amrfinder_dir"}
    bad_opt_manifest = tmp_path / "bad_opt_manifest.yaml"
    bad_opt_manifest.write_text(yaml.safe_dump(manifest_data), encoding="utf-8")
    code_bad_opt, rep_bad_opt = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=bad_opt_manifest,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        out_report=tmp_path / "badopt_rep.json",
        out_provenance=tmp_path / "badopt_prov.json",
    )
    assert code_bad_opt == 1
    assert any("amrfinder" in e for e in rep_bad_opt["errors"])

    # 6. Optional DBs configured solely via univec.bowtie2_prefix or dfam_repeats.host_class_proteins_dmnd
    #    are recognized as configured (not emitted as *_SKIPPED_NO_DB).
    univec_bt2 = tmp_path / "dbs" / "univec_bt2"
    (tmp_path / "dbs" / "univec_bt2.1.bt2").write_bytes(b"BT2")
    host_dmnd = tmp_path / "dbs" / "host_class.dmnd"
    host_dmnd.write_bytes(b"DMND")
    alt_opt_data = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    alt_opt_data["databases"]["univec"] = {"bowtie2_prefix": str(univec_bt2)}
    alt_opt_data["databases"]["dfam_repeats"] = {"host_class_proteins_dmnd": str(host_dmnd)}
    alt_opt_manifest = tmp_path / "alt_opt_manifest.yaml"
    alt_opt_manifest.write_text(yaml.safe_dump(alt_opt_data), encoding="utf-8")

    code_alt_opt, rep_alt_opt = run_preflight(
        samplesheet=bom_sheet,
        manifest_path=alt_opt_manifest,
        mode=RunMode.WILDLIFE,
        input_type=InputType.RNA,
        host="Homo_sapiens",
        out_report=tmp_path / "altopt_rep.json",
        out_provenance=tmp_path / "altopt_prov.json",
    )
    assert code_alt_opt == 0, rep_alt_opt["errors"]
    assert "UNIVEC_SCREEN_SKIPPED_NO_DB" not in rep_alt_opt["skipped_optional_dbs"]
    assert "REPEAT_SCREEN_SKIPPED_NO_DB" not in rep_alt_opt["skipped_optional_dbs"]
    assert rep_alt_opt["skipped_optional_dbs"] == [
        "SPIKEIN_SCREEN_SKIPPED_NO_DB",
        "KRAKEN2_RRNA_SKIPPED_NO_DB",
        "AMRFINDER_SKIPPED_NO_DB",
    ]


def test_preflight_specimen_class_cli_and_samplesheet_inference(tmp_path: Path) -> None:
    """P2 #17c: --specimen-class propagates to provenance.json & preflight_report.json, with single-class inference fallback."""
    from pathogen_disco.schemas.config import SpecimenClass

    manifest_path = _create_valid_manifest_fixture(tmp_path)
    fq1 = tmp_path / "reads" / "S1_R1.fastq.gz"
    fq2 = tmp_path / "reads" / "S1_R2.fastq.gz"
    ntc1 = tmp_path / "reads" / "NTC_R1.fastq.gz"
    ntc2 = tmp_path / "reads" / "NTC_R2.fastq.gz"
    for f in (fq1, fq2, ntc1, ntc2):
        _write_gz_fastq(f)

    sheet_ns = _write_samplesheet(
        tmp_path / "sheet_ns.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "TTTT",
                "is_negative_control": "false",
                "specimen_class": "non_sterile",
            },
            {
                "sample_id": "NTC_1",
                "fastq_1": str(ntc1),
                "fastq_2": str(ntc2),
                "flowcell_lane": "L001",
                "i7_index": "CCCC",
                "i5_index": "GGGG",
                "is_negative_control": "true",
                "specimen_class": "non_sterile",
            },
        ],
    )
    out_rep = tmp_path / "cli_rep.json"
    out_prov = tmp_path / "cli_prov.json"
    res = CliRunner().invoke(
        app,
        [
            "preflight",
            "--samplesheet",
            str(sheet_ns),
            "--manifest",
            str(manifest_path),
            "--mode",
            "clinical",
            "--input-type",
            "dna",
            "--host",
            "Homo_sapiens",
            "--specimen-class",
            "non_sterile",
            "--out",
            str(out_rep),
            "--provenance-out",
            str(out_prov),
        ],
    )
    assert res.exit_code == 0, res.output
    rep_json = json.loads(out_rep.read_text(encoding="utf-8"))
    assert rep_json["specimen_class"] == "non_sterile"
    prov_cli = ProvenanceBundle.model_validate_json(out_prov.read_text(encoding="utf-8"))
    assert prov_cli.specimen_class == SpecimenClass.NON_STERILE

    # Single-class samplesheet inference when specimen_class is omitted/unspecified
    inf_rep = tmp_path / "inf_rep.json"
    inf_prov = tmp_path / "inf_prov.json"
    code_inf, _ = run_preflight(
        samplesheet=sheet_ns,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        host="Homo_sapiens",
        out_report=inf_rep,
        out_provenance=inf_prov,
    )
    assert code_inf == 0
    assert ProvenanceBundle.model_validate_json(inf_prov.read_text(encoding="utf-8")).specimen_class == SpecimenClass.NON_STERILE

    # Mixed sterile + non_sterile samplesheet -> remains UNSPECIFIED when specimen_class omitted
    sheet_mixed = _write_samplesheet(
        tmp_path / "sheet_mixed.csv",
        [
            {
                "sample_id": "S1",
                "fastq_1": str(fq1),
                "fastq_2": str(fq2),
                "flowcell_lane": "L001",
                "i7_index": "AAAA",
                "i5_index": "TTTT",
                "is_negative_control": "false",
                "specimen_class": "sterile",
            },
            {
                "sample_id": "NTC_1",
                "fastq_1": str(ntc1),
                "fastq_2": str(ntc2),
                "flowcell_lane": "L001",
                "i7_index": "CCCC",
                "i5_index": "GGGG",
                "is_negative_control": "true",
                "specimen_class": "non_sterile",
            },
        ],
    )
    mix_rep = tmp_path / "mix_rep.json"
    mix_prov = tmp_path / "mix_prov.json"
    code_mix, _ = run_preflight(
        samplesheet=sheet_mixed,
        manifest_path=manifest_path,
        mode=RunMode.CLINICAL,
        input_type=InputType.DNA,
        host="Homo_sapiens",
        out_report=mix_rep,
        out_provenance=mix_prov,
    )
    assert code_mix == 0
    assert ProvenanceBundle.model_validate_json(mix_prov.read_text(encoding="utf-8")).specimen_class == SpecimenClass.UNSPECIFIED
