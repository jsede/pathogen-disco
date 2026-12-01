"""Tier 1 — FA3: Manifests (`db_manifest.yaml` & `mini_manifest.yaml`) & Preflight (6 tests)."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
import yaml
from conftest import (
    EXPECTED_CONTAINER_ROLES,
    REPO_ROOT,
    _core_src_on_sys_path,
    build_minimal_taxdump,
    find_kraken2_entry,
    find_stub_manifest,
    find_stub_samplesheet,
    parse_yaml_file,
    run_cli,
    write_valid_fastq_gz,
)

pytestmark = pytest.mark.tier1


def _import_manifest_helpers():
    _core_src_on_sys_path()
    from pathogen_disco.schemas.manifest import (
        DatabaseManifest,
        compute_manifest_sha256,
        load_manifest,
    )

    return DatabaseManifest, compute_manifest_sha256, load_manifest


def test_t1_fa3_01_yaml_parse_and_schema_validation_both_manifests() -> None:
    """T1-FA3-01: Both db_manifest.yaml and mini_manifest.yaml parse and validate as DatabaseManifest v2.0."""
    DatabaseManifest, compute_manifest_sha256, _ = _import_manifest_helpers()

    for rel in ("db_manifest.yaml", "mini_manifest.yaml"):
        path = REPO_ROOT / rel
        raw = parse_yaml_file(path)
        assert isinstance(raw, dict), f"{rel} must parse to a YAML mapping"
        manifest = DatabaseManifest.model_validate(raw)
        assert manifest.schema_version == "2.0"
        assert manifest.immutable is True
        digest = compute_manifest_sha256(manifest)
        assert re.match(r"^[0-9a-f]{64}$", digest), f"Invalid SHA256 digest: {digest}"


def test_t1_fa3_02_db_manifest_measured_gadi_footprints_and_policies() -> None:
    """T1-FA3-02: db_manifest.yaml locks verified Gadi paths, measured footprints, and JOBFS policies."""
    _, _, load_manifest = _import_manifest_helpers()
    db_manifest_path = REPO_ROOT / "db_manifest.yaml"
    assert db_manifest_path.exists(), f"Missing {db_manifest_path}"

    manifest, _ = load_manifest(db_manifest_path)

    core_nt = manifest.databases["blast_core_nt"]
    assert "/g/data/xb25/SiftDx/core_nt" in (core_nt.path or core_nt.db_prefix or "")
    assert core_nt.approx_size_gb == pytest.approx(2300.0, abs=1.0)
    assert core_nt.stage_to_jobfs_policy == "direct_gdata"

    diamond = manifest.databases["diamond_nr"]
    assert (diamond.path or "").endswith("clustered_nr.dmnd")
    assert diamond.approx_size_gb == pytest.approx(180.0, abs=1.0)
    assert diamond.stage_to_jobfs_policy == "direct_gdata"
    rec_jobfs = diamond.recommended_jobfs_gb or getattr(diamond, "ext_jobfs_gb", None)
    assert rec_jobfs == pytest.approx(20.0, abs=1.0)

    _, k2 = find_kraken2_entry(manifest)
    assert "pluspf_20240319" in (k2.path or k2.db_prefix or "")
    assert k2.approx_size_gb == pytest.approx(92.0, abs=1.0)
    assert k2.stage_to_jobfs_policy == "direct_gdata"

    cdd = manifest.databases["cdd_rpsblast"]
    assert "/g/data/on47/backup-db/blast" in (cdd.path or cdd.db_prefix or "")
    assert cdd.approx_size_gb == pytest.approx(3.6, abs=0.1)
    assert cdd.stage_to_jobfs_policy == "always"

    taxdump = manifest.taxonomy.ncbi_taxdump
    assert "/g/data/on47/backup-db/taxdump" in taxdump.path
    assert taxdump.approx_size_gb == pytest.approx(0.498, abs=0.05)
    assert taxdump.stage_to_jobfs_policy == "always"
    for req_file in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
        assert req_file in taxdump.required_files

    metacoxi = manifest.databases["metacoxi"]
    assert (metacoxi.taxonomy_tsv or "").endswith("MetaCOXI_Taxonomy_Metadata.tsv")


def test_t1_fa3_03_db_manifest_hosts_and_anser_guard() -> None:
    """T1-FA3-03: db_manifest.yaml defines expected hosts with Anser_anser sex_check_supported=False."""
    _, _, load_manifest = _import_manifest_helpers()
    db_manifest_path = REPO_ROOT / "db_manifest.yaml"
    assert db_manifest_path.exists(), f"Missing {db_manifest_path}"

    raw_text = db_manifest_path.read_text(encoding="utf-8")
    assert "<placeholder>" not in raw_text.lower()

    manifest, _ = load_manifest(db_manifest_path)
    for host_key in ("Homo_sapiens", "Pteropus_alecto", "Anser_anser", "Sus_scrofa"):
        assert host_key in manifest.hosts, f"Missing host '{host_key}' in db_manifest.yaml"

    human = manifest.hosts["Homo_sapiens"]
    assert human.host_taxid == 9606
    assert human.sex_system == "XY"
    assert human.sex_check_supported is True
    assert human.chrX and human.chrY
    assert human.chrX_nonpar_len_bp and human.chrY_nonpar_len_bp

    bat = manifest.hosts["Pteropus_alecto"]
    assert bat.host_taxid == 9402
    assert bat.sex_check_supported is False

    goose = manifest.hosts["Anser_anser"]
    assert goose.host_taxid == 8843
    assert goose.expected_host_class == "Aves"
    assert goose.sex_system == "ZW"
    assert goose.sex_check_supported is False


def test_t1_fa3_04_mini_manifest_preflight_passes_all_quadrants(tmp_path: Path) -> None:
    """T1-FA3-04: `pathogen-disco preflight` passes on mini_manifest.yaml across all 4 quadrants."""
    _, _, load_manifest = _import_manifest_helpers()
    mini_manifest = find_stub_manifest()
    _, expected_sha = load_manifest(mini_manifest)

    for mode, input_type in (
        ("clinical", "rna"),
        ("clinical", "dna"),
        ("wildlife", "rna"),
        ("wildlife", "dna"),
    ):
        samplesheet = find_stub_samplesheet(mode=mode, input_type=input_type)
        q_dir = tmp_path / f"{mode}_{input_type}"
        q_dir.mkdir(parents=True, exist_ok=True)
        out_report = q_dir / "preflight_report.json"
        out_prov = q_dir / "provenance.json"

        proc = run_cli(
            [
                "preflight",
                "--samplesheet",
                str(samplesheet),
                "--manifest",
                str(mini_manifest),
                "--mode",
                mode,
                "--input-type",
                input_type,
                "--out",
                str(out_report),
                "--provenance-out",
                str(out_prov),
            ],
            cwd=REPO_ROOT,
        )
        assert proc.returncode == 0, (
            f"preflight failed for {mode}/{input_type} on {samplesheet}:\n{proc.stdout}\n{proc.stderr}"
        )
        report = json.loads(out_report.read_text(encoding="utf-8"))
        assert report["status"] == "PASS"
        assert not any(c["status"] == "FAIL" for c in report["checks"])
        prov = json.loads(out_prov.read_text(encoding="utf-8"))
        assert prov["manifest_sha256"] == expected_sha
        assert re.match(r"^[0-9a-f]{64}$", prov["manifest_sha256"])


def test_t1_fa3_05_db_manifest_preflight_against_mock_site_root(tmp_path: Path) -> None:
    """T1-FA3-05: db_manifest.yaml passes preflight against mock site_root with 350 GB JOBFS budget."""
    mock_site = tmp_path / "mock_siftdx"
    mock_backup = tmp_path / "mock_backup"

    # Populate mock files matching db_manifest.yaml relative paths
    (mock_site / "core_nt").mkdir(parents=True)
    (mock_site / "core_nt" / "core_nt.nal").write_text("TITLE mock core_nt\n", encoding="utf-8")
    (mock_site / "diamond").mkdir(parents=True)
    (mock_site / "diamond" / "clustered_nr.dmnd").write_bytes(b"DMNDMOCK")
    (mock_site / "kraken2" / "pluspf_20240319").mkdir(parents=True)
    (mock_site / "kraken2" / "pluspf_20240319" / "hash.k2d").write_bytes(b"K2MOCK")
    (mock_site / "kraken2" / "HPRC_db").mkdir(parents=True)
    (mock_site / "kraken2" / "HPRC_db" / "hash.k2d").write_bytes(b"K2HPRC")
    (mock_site / "bowtie2" / "metacoxi").mkdir(parents=True)
    (mock_site / "bowtie2" / "metacoxi" / "MetaCOXI.1.bt2").write_bytes(b"BT2")
    (mock_site / "bowtie2" / "metacoxi" / "MetaCOXI_Taxonomy_Metadata.tsv").write_text(
        "Accession\tSpecies_Taxid\nACC1\t9606\n", encoding="utf-8"
    )

    # Populate any extra site_root DB paths declared in db_manifest.yaml
    _, _, load_manifest = _import_manifest_helpers()
    raw_db_manifest = parse_yaml_file(REPO_ROOT / "db_manifest.yaml")
    manifest_obj, _ = load_manifest(REPO_ROOT / "db_manifest.yaml", site_root=str(mock_site))
    for entry in manifest_obj.databases.values():
        for fld in (
            "path",
            "taxonomy_tsv",
            "bracken_kmer_distrib",
            "pfam_hmm",
            "viral_hallmark_hmm",
            "fcs_blocklist_tsv",
            "dfam_host_repeats_fasta",
            "host_class_proteins_dmnd",
            "clinical_commensals_tsv",
        ):
            val = getattr(entry, fld)
            if val and str(mock_site) in val:
                p = Path(val)
                if val.endswith("/") or p.suffix == "":
                    p.mkdir(parents=True, exist_ok=True)
                    (p / "stub.dat").write_text("ok\n", encoding="utf-8")
                else:
                    p.parent.mkdir(parents=True, exist_ok=True)
                    if not p.exists():
                        p.write_text("ok\n", encoding="utf-8")
        for prefix_fld in ("db_prefix", "bowtie2_prefix", "fasta_prefix"):
            pval = getattr(entry, prefix_fld)
            if pval and str(mock_site) in pval:
                pp = Path(pval)
                pp.parent.mkdir(parents=True, exist_ok=True)
                (pp.parent / f"{pp.name}.1.dat").write_text("ok\n", encoding="utf-8")

    # Backup DB paths (/g/data/on47/backup-db/...) redirected via --db-override
    taxdump_dir = build_minimal_taxdump(mock_backup / "taxdump")
    cdd_dir = mock_backup / "blast"
    cdd_dir.mkdir(parents=True, exist_ok=True)
    (cdd_dir / "cdd.rps").write_bytes(b"CDDMOCK")

    override_payload: dict[str, object] = {
        "override_reason": "Local macOS mock backup-db path redirection for E2E test",
        "taxonomy": {"ncbi_taxdump": {"path": str(taxdump_dir)}},
        "databases": {
            "cdd_rpsblast": {
                "path": str(cdd_dir),
                "db_prefix": str(cdd_dir / "cdd"),
            }
        },
    }
    # Redirect any other /g/data paths outside mock_site into mock_backup
    for db_name, db_dict in (raw_db_manifest.get("databases") or {}).items():
        if isinstance(db_dict, dict):
            serialized = json.dumps(db_dict)
            if "/g/data/" in serialized and "${site_root}" not in serialized and db_name != "cdd_rpsblast":
                patch: dict[str, str] = {}
                for k in ("path", "db_prefix", "bowtie2_prefix", "fasta_prefix", "taxonomy_tsv"):
                    if isinstance(db_dict.get(k), str) and db_dict[k].startswith("/g/data/"):
                        target = mock_backup / db_name / Path(db_dict[k]).name
                        target.parent.mkdir(parents=True, exist_ok=True)
                        if db_dict[k].endswith("/"):
                            target.mkdir(parents=True, exist_ok=True)
                            (target / "stub.dat").write_text("ok\n", encoding="utf-8")
                        else:
                            (target.parent / f"{target.name}.dat").write_text("ok\n", encoding="utf-8")
                            target.write_text("ok\n", encoding="utf-8")
                        patch[k] = str(target)
                if patch:
                    override_payload["databases"][db_name] = patch  # type: ignore[index]

    host_overrides: dict[str, dict[str, str]] = {}
    for host_name, host_dict in (raw_db_manifest.get("hosts") or {}).items():
        if isinstance(host_dict, dict):
            prefix = host_dict.get("hostile_masked_bowtie2_prefix")
            if isinstance(prefix, str) and prefix.startswith("/g/data/"):
                host_dir = mock_backup / "bowtie2" / host_name
                host_dir.mkdir(parents=True, exist_ok=True)
                mock_prefix = host_dir / host_name
                (host_dir / f"{host_name}.1.bt2").write_bytes(b"BT2")
                host_overrides[host_name] = {"hostile_masked_bowtie2_prefix": str(mock_prefix)}
    if host_overrides:
        override_payload["hosts"] = host_overrides

    override_yaml = tmp_path / "override.yaml"
    override_yaml.write_text(yaml.safe_dump(override_payload), encoding="utf-8")

    fq1 = write_valid_fastq_gz(tmp_path / "s1_R1.fastq.gz", "s1")
    fq2 = write_valid_fastq_gz(tmp_path / "s1_R2.fastq.gz", "s1")
    ntc1 = write_valid_fastq_gz(tmp_path / "ntc_R1.fastq.gz", "ntc")
    ntc2 = write_valid_fastq_gz(tmp_path / "ntc_R2.fastq.gz", "ntc")
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "\n".join(
            [
                "sample_id,fastq_1,fastq_2,flowcell_lane,i7_index,i5_index,declared_host_name,declared_host_taxid,is_negative_control",
                f"S1,{fq1},{fq2},L001,ATCACG,TAGATC,Homo_sapiens,9606,false",
                f"NTC_1,{ntc1},{ntc2},L001,CGATGT,CTCTCT,Homo_sapiens,9606,true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    out_report = tmp_path / "preflight_report.json"
    out_prov = tmp_path / "provenance.json"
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
            str(override_yaml),
            "--jobfs-budget-gb",
            "350",
            "--mode",
            "clinical",
            "--input-type",
            "rna",
            "--out",
            str(out_report),
            "--provenance-out",
            str(out_prov),
        ],
        cwd=tmp_path,
    )
    assert proc.returncode == 0, f"preflight on mock db_manifest failed:\n{proc.stdout}\n{proc.stderr}"
    report = json.loads(out_report.read_text(encoding="utf-8"))
    check_by_name = {c["name"]: c for c in report["checks"]}
    assert check_by_name["manifest_and_jobfs"]["status"] == "PASS"


def test_t1_fa3_06_manifests_declare_all_6_container_refs() -> None:
    """T1-FA3-06: Both db_manifest.yaml and mini_manifest.yaml declare all 6 container refs."""
    _, _, load_manifest = _import_manifest_helpers()
    for rel in ("db_manifest.yaml", "mini_manifest.yaml"):
        manifest_path = REPO_ROOT / rel
        assert manifest_path.exists(), f"Missing {manifest_path}"
        manifest, _ = load_manifest(manifest_path)
        for role in EXPECTED_CONTAINER_ROLES:
            assert role in manifest.containers, (
                f"{rel} missing container key '{role}' in containers={manifest.containers}"
            )
            ref = manifest.containers[role]
            assert f"pathogen-disco-{role}" in ref, (
                f"{rel} container '{role}' has unexpected image ref: {ref!r}"
            )
