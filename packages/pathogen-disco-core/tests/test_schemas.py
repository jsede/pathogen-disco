"""Comprehensive unit tests for pathogen_disco.schemas (config, manifest, evidence, reports)."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest
import yaml
from pydantic import ValidationError

from pathogen_disco.schemas import (
    BLAST_OUTFMT6_COLS,
    CALL_TIER_ALIASES,
    CDD_OUTFMT6_COLS,
    DIAMOND_OUTFMT6_COLS,
    EMPTY_RUN_STATUS,
    EMPTY_STATUS_ALIASES,
    METACOXI_COVERAGE_COLS,
    METACOXI_METADATA_REQUIRED_COLS,
    ORF_MAP_COLS,
    TAXID_RESOLUTION_FLAG_ALIASES,
    UNIVEC_COLS,
    BatchManifestRow,
    ConfidenceTier,
    ContigDecisionRecord,
    DatabaseEntry,
    EvidenceBasis,
    HostSpec,
    InputType,
    KingdomGroup,
    ManifestOverride,
    ProvenanceBundle,
    QCStatus,
    QuarantineStatus,
    ReadLayout,
    RunConfig,
    RunMode,
    SampleContext,
    SchemaValidationError,
    ShadowDeltaCategory,
    ShadowDeltaRecord,
    SpecimenClass,
    TaxIDResolutionStatus,
    TaxonSummaryCall,
    apply_manifest_override,
    compute_manifest_sha256,
    default_gadi_manifest,
    expand_site_root,
    load_manifest,
    normalize_call_tier,
    normalize_empty_status,
    read_abundance,
    read_amrfinder,
    read_blast_hits,
    read_cdd_hits,
    read_contaminant_blocklist,
    read_diamond_hits,
    read_metacoxi_coverage,
    read_metacoxi_metadata,
    read_orf_map,
    read_per_base_coverage,
    read_rdna_tags,
    read_repeat_screen,
    read_unassembled_evidence,
    read_univec_hits,
)


def test_sample_context_and_aliases() -> None:
    ctx = SampleContext.model_validate(
        {
            "sample_id": "S1",
            "batch_id": "B1",
            "mode": "clinical",
            "input_type": "dna",
            "declared_sex": "female",
            "sex_system": "xy",
            "is_ntc": True,
            "raw_read_pairs": 1_000_000,
            "nonhost_read_pairs": 10_000,
        }
    )
    assert ctx.mode == RunMode.CLINICAL
    assert ctx.input_type == InputType.DNA
    assert ctx.declared_sex == "F"
    assert ctx.sex_system == "XY"
    assert ctx.is_negative_control is True
    assert ctx.read_layout == ReadLayout.PAIRED_END

    ctx2 = SampleContext.model_validate(
        {
            "sample_id": "S2",
            "batch_id": "B1",
            "mode": RunMode.WILDLIFE,
            "input_type": InputType.RNA,
            "declared_host_taxid": 9402,
            "declared_sex": "unknown",
            "sex_system": "none",
            "raw_read_pairs": 500,
            "nonhost_read_pairs": 500,
        }
    )
    assert ctx2.declared_sex == "Unknown"
    assert ctx2.sex_system is None

    with pytest.raises(ValidationError):
        SampleContext(
            sample_id="S_BAD",
            batch_id="B1",
            mode=RunMode.CLINICAL,
            input_type=InputType.RNA,
            raw_read_pairs=100,
            nonhost_read_pairs=101,
        )


def test_run_config_defaults_and_validators() -> None:
    cfg = RunConfig()
    assert cfg.domain_engine == "rpsblast"
    assert cfg.rrna_engine == "ribodetector"
    assert cfg.stage_core_nt_to_jobfs is False
    assert cfg.r_ntc_threshold == 10.0
    assert cfg.hop_udi_ceiling == 0.02
    assert cfg.hop_combinatorial_ceiling == 0.05
    assert cfg.hop_ani_min == 99.8
    assert cfg.unassembled_probable_min_pairs == 5
    assert cfg.unassembled_trace_min_pairs == 1
    assert cfg.eve_min_internal_stops == 2
    assert cfg.host_cigar_aligned_frac_dna == 0.70
    assert cfg.host_cigar_aligned_frac_rna == 0.65

    with pytest.raises(ValidationError):
        RunConfig(rho_short=0.98, rho_long=0.95)
    with pytest.raises(ValidationError):
        RunConfig(delta_b_min=200.0, delta_b_short_cap=150.0)
    with pytest.raises(ValidationError):
        RunConfig(w_ambiguous=1.5)
    with pytest.raises(ValidationError):
        RunConfig(r_ntc_likely_kitome=12.0, r_ntc_threshold=10.0)
    with pytest.raises(ValidationError):
        RunConfig(hop_udi_ceiling=0.08, hop_combinatorial_ceiling=0.05)
    with pytest.raises(ValidationError):
        RunConfig(unassembled_trace_min_pairs=6, unassembled_probable_min_pairs=5)
    with pytest.raises(ValidationError):
        RunConfig(rrna_warn_pct=80.0, rrna_fail_pct=70.0)


def test_batch_manifest_row_aliases() -> None:
    row = BatchManifestRow.model_validate(
        {
            "sample_id": "NTC_01",
            "is_ntc": True,
            "total_raw_reads": 25000,
            "status": "failed",
            "declared_sex": "male",
        }
    )
    assert row.is_negative_control is True
    assert row.raw_read_pairs == 25000
    assert row.status == "FAILED"
    assert row.declared_sex == "M"


def test_gadi_manifest_defaults_and_host_validator(tmp_path: Path) -> None:
    manifest = default_gadi_manifest()
    assert manifest.gadi_project == "on47"
    assert manifest.nextflow_module == "nextflow/25.10.4"
    assert manifest.singularity_module == "singularity"
    assert manifest.singularity_cache_dir == "/scratch/on47/$USER/nxf_singularity_cache"
    assert manifest.required_gadi_storage == ["gdata/xb25", "gdata/on47"]

    assert manifest.taxonomy.ncbi_taxdump.path == "/g/data/on47/backup-db/taxdump/"
    assert manifest.taxonomy.ncbi_taxdump.approx_size_gb == pytest.approx(0.498)
    assert manifest.taxonomy.ncbi_taxdump.stage_to_jobfs_policy == "always"

    core_nt = manifest.databases["blast_core_nt"]
    assert core_nt.approx_size_gb == pytest.approx(2300.0)
    assert core_nt.stage_to_jobfs_policy == "direct_gdata"

    nr = manifest.databases["diamond_nr"]
    assert nr.approx_size_gb == pytest.approx(180.0)
    assert nr.recommended_jobfs_gb == pytest.approx(20.0)
    assert nr.stage_to_jobfs_policy == "direct_gdata"

    cdd = manifest.databases["cdd_rpsblast"]
    assert cdd.approx_size_gb == pytest.approx(3.6)
    assert cdd.stage_to_jobfs_policy == "always"

    assert manifest.hosts["Homo_sapiens"].sex_check_supported is True
    assert manifest.hosts["Pteropus_alecto"].sex_check_supported is False

    expanded = expand_site_root(
        manifest,
        site_root_override="/tmp/siftdx",
        env={"USER": "js123"},
    )
    assert expanded.databases["diamond_nr"].path == "/tmp/siftdx/diamond/clustered_nr.dmnd"
    assert expanded.singularity_cache_dir == "/scratch/on47/js123/nxf_singularity_cache"

    # HostSpec XY/ZW validator rejection when sex_check_supported=True and incomplete
    with pytest.raises(ValidationError):
        HostSpec(
            host_taxid=8843,
            assembly="bAnsAns1",
            accession="GCA_964211835.1",
            hostile_masked_bowtie2_prefix="/db/anser",
            expected_host_class="Aves",
            sex_system="ZW",
            chrX="<PLACEHOLDER>",
            chrY="NC_000002.1",
            chrX_nonpar_len_bp=50_000_000,
            chrY_nonpar_len_bp=10_000_000,
            sex_check_supported=True,
        )

    with pytest.raises(ValidationError):
        DatabaseEntry(version="1.0")

    # ManifestOverride requires non-empty override_reason and changes manifest_sha256
    with pytest.raises(ValidationError):
        ManifestOverride(override_reason="   ")

    orig_sha = compute_manifest_sha256(manifest)
    override_file = tmp_path / "override.yaml"
    override_file.write_text(
        yaml.safe_dump(
            {
                "override_reason": "Use local validation taxdump",
                "databases": {
                    "cdd_rpsblast": {"approx_size_gb": 4.0},
                },
            }
        ),
        encoding="utf-8",
    )
    overridden, new_sha = load_manifest(override_path=override_file)
    assert overridden.immutable is False
    assert overridden.override_reasons == ["Use local validation taxdump"]
    assert overridden.databases["cdd_rpsblast"].approx_size_gb == pytest.approx(4.0)
    assert new_sha != orig_sha

    direct_override = apply_manifest_override(
        manifest,
        ManifestOverride(override_reason="Direct override", containers={"core": "core.sif"}),
    )
    assert direct_override.containers["core"] == "core.sif"


def test_evidence_blast_diamond_and_fail_loud(tmp_path: Path) -> None:
    # 14-col BLASTn headerless
    blast_tsv = tmp_path / "blast14.tsv"
    blast_tsv.write_text(
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n",
        encoding="utf-8",
    )
    bdf = read_blast_hits(blast_tsv)
    assert bdf.height == 1
    assert bdf["qcov"][0] == pytest.approx(0.8)

    # 9-col legacy BLASTn raises SchemaValidationError
    bad_blast = tmp_path / "blast9.tsv"
    bad_blast.write_text("c1\tNC_1\t98.5\t800\t1\t800\t1e-100\t1200.0\t11072\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="expected 14 columns, got 9"):
        read_blast_hits(bad_blast)

    # 13-col DIAMOND renames qlen -> qlen_aa
    dmnd_tsv = tmp_path / "diamond13.tsv"
    dmnd_tsv.write_text(
        "\t".join(DIAMOND_OUTFMT6_COLS)
        + "\n"
        + "c1_1\t200\tYP_1\tRdRp\t72.0\t150\t1\t150\t10\t159\t1e-40\t250.0\t11072\n",
        encoding="utf-8",
    )
    ddf = read_diamond_hits(dmnd_tsv)
    assert "qlen_aa" in ddf.columns
    assert "qlen" not in ddf.columns
    assert ddf["qcov"][0] == pytest.approx(0.75)

    # >50% numeric coercion failure raises SchemaValidationError
    corrupt_blast = tmp_path / "blast_corrupt.tsv"
    corrupt_blast.write_text(
        "\t".join(BLAST_OUTFMT6_COLS)
        + "\n"
        + "c1\t1000\tNC_1\tV\tbad\t800\t1\t800\t1\t800\tbad\tbad\t11072\tViruses\n"
        + "c2\t1000\tNC_2\tV\tbad\t800\t1\t800\t1\t800\tbad\tbad\t11072\tViruses\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="Numeric coercion failure"):
        read_blast_hits(corrupt_blast)

    # Coordinate invariant failure
    bad_coords = tmp_path / "blast_bad_coords.tsv"
    bad_coords.write_text(
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t500\t100\t10\t809\t1e-100\t1200.0\t11072\tViruses\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="Coordinate invariant"):
        read_blast_hits(bad_coords)

    # 0-byte & header-only empty tables return typed empty DataFrames
    empty_file = tmp_path / "empty.tsv"
    empty_file.write_text("", encoding="utf-8")
    empty_blast = read_blast_hits(empty_file)
    assert empty_blast.height == 0
    assert empty_blast.schema["qlen"] == pl.Int64

    header_only = tmp_path / "dmnd_header_only.tsv"
    header_only.write_text("\t".join(DIAMOND_OUTFMT6_COLS) + "\n", encoding="utf-8")
    empty_dmnd = read_diamond_hits(header_only)
    assert empty_dmnd.height == 0
    assert "qlen_aa" in empty_dmnd.columns


def test_evidence_other_tables(tmp_path: Path) -> None:
    # CDD 8-col
    cdd_path = tmp_path / "cdd.tsv"
    cdd_path.write_text(
        "\t".join(CDD_OUTFMT6_COLS) + "\no1\t5\t100\tpfam00680\tRdRp\t1e-20\t110.0\t45.0\n",
        encoding="utf-8",
    )
    assert read_cdd_hits(cdd_path).height == 1

    # UniVec 12-col
    univec_path = tmp_path / "univec.tsv"
    univec_path.write_text(
        "c1\t500\tgnl|uv|U1\tVector\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n",
        encoding="utf-8",
    )
    assert read_univec_hits(univec_path).height == 1

    # ORF map (TSV + Parquet)
    orf_tsv = tmp_path / "orf_map.tsv"
    orf_tsv.write_text(
        "\t".join(ORF_MAP_COLS) + "\nc1_1\t1_1\tc1\t1\t1\t300\t+\t300\t100\ttrue\n",
        encoding="utf-8",
    )
    orf_df = read_orf_map(orf_tsv)
    assert orf_df["retained_for_diamond"][0] is True
    orf_pq = tmp_path / "orf_map.parquet"
    orf_df.write_parquet(orf_pq)
    assert read_orf_map(orf_pq).height == 1

    # MetaCOXI coverage (#ID -> ID) & named-header MetaCOXI_Taxonomy_Metadata.tsv
    cov_path = tmp_path / "metacoxi_cov.tsv"
    cov_path.write_text(
        "\t".join(METACOXI_COVERAGE_COLS)
        + "\nNC_012920.1\t12.5\t650\t45.0\t80.0\t520\t50\t50\t44.0\t11.0\t2.0\n",
        encoding="utf-8",
    )
    cov_df = read_metacoxi_coverage(cov_path)
    assert "ID" in cov_df.columns
    assert cov_df["ID"][0] == "NC_012920.1"

    meta_path = tmp_path / "MetaCOXI_Taxonomy_Metadata.tsv"
    meta_path.write_text(
        "\t".join(METACOXI_METADATA_REQUIRED_COLS)
        + "\nNC_012920.1\t650\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tPrimates\t9443\t"
        "Hominidae\t9604\tHomo\t9605\tHomo sapiens\t9606\t2\tHomo sapiens\n",
        encoding="utf-8",
    )
    assert read_metacoxi_metadata(meta_path)["Species_Taxid"][0] == 9606

    bad_meta = tmp_path / "bad_meta.tsv"
    bad_meta.write_text("Accession\tSpecies\nNC_1\tHomo sapiens\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="Missing required columns"):
        read_metacoxi_metadata(bad_meta)

    # AMRFinderPlus, blocklist, repeat, rDNA, abundance, coverage, unassembled
    amr_path = tmp_path / "amr.tsv"
    amr_path.write_text(
        "Contig id\tGene symbol\tSequence name\tClass\tSubclass\n"
        "c1\tblaCTX-M-15\tCTX-M-15\tBETA-LACTAM\tCEPHALOSPORIN\n",
        encoding="utf-8",
    )
    assert read_amrfinder(amr_path)["gene_symbol"][0] == "blaCTX-M-15"

    blk_path = tmp_path / "blocklist.tsv"
    blk_path.write_text("accession\treason\nACC1\tsynthetic_contaminant\n", encoding="utf-8")
    assert read_contaminant_blocklist(blk_path).height == 1

    rep_path = tmp_path / "repeat.tsv"
    rep_path.write_text(
        "contig_id\trepeat_name\trepeat_family\tpident\taligned_bp\tcoverage_pct\n"
        "c1\tAluSx\tSINE/Alu\t92.0\t280\t80.0\n",
        encoding="utf-8",
    )
    assert read_repeat_screen(rep_path).height == 1

    rdna_path = tmp_path / "rdna.tsv"
    rdna_path.write_text(
        "contig_id\tmarker_type\taligned_bp\tcontig_cov_frac\tpident\nc1\t16S\t900\t0.85\t99.1\n",
        encoding="utf-8",
    )
    assert read_rdna_tags(rdna_path).height == 1

    ab_path = tmp_path / "abundance.tsv"
    ab_path.write_text(
        "contig_id\tcontig_len_bp\tmapped_reads\trpm_total_reads\ttpm_nonhost\tmean_depth\tmedian_depth\tcoverage_breadth_pct\n"
        "c1\t1000\t120\t55.0\t1200.0\t18.0\t16.0\t95.0\n",
        encoding="utf-8",
    )
    assert read_abundance(ab_path).height == 1

    pbc_path = tmp_path / "pbc.tsv"
    pbc_path.write_text(
        "contig_id\tstart\tend\tmedian_depth\tspanning_pairs\nc1\t1\t500\t10.0\t12\n",
        encoding="utf-8",
    )
    assert read_per_base_coverage(pbc_path).height == 1

    un_path = tmp_path / "unassembled.tsv"
    un_path.write_text(
        "sample_id\ttaxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\tverified_by_alignment\tbest_hit_taxid\tbest_pident\trpm_total_reads\n"
        "S1\t11072\tVirus X\t3\t420\t3\ttrue\t11072\t99.2\t1.5\n",
        encoding="utf-8",
    )
    assert read_unassembled_evidence(un_path)["verified_by_alignment"][0] is True


def test_reports_all_18_aliases_and_call_tier_permutations() -> None:
    # QuarantineStatus: all 10 states + HOST_BLEED_SUSPECT / CHIMERIC_CONTIG aliases
    assert len(QuarantineStatus) == 10
    assert QuarantineStatus("HOST_BLEED_SUSPECT") == QuarantineStatus.HOST_EXON_BLEED
    assert QuarantineStatus("CHIMERIC_CONTIG") == QuarantineStatus.CHIMERIC_SPLIT_QUARANTINE

    # KingdomGroup & TaxIDResolutionStatus aliases
    assert KingdomGroup("eukaryotic_parasites") == KingdomGroup.EUK_PARASITE
    assert KingdomGroup("host_vertebrata") == KingdomGroup.HOST_METAZOA
    assert TaxIDResolutionStatus("merged_remapped") == TaxIDResolutionStatus.MERGED
    assert TaxIDResolutionStatus("deleted_taxid") == TaxIDResolutionStatus.DELETED

    # taxid=None + string taxid coercion + unresolved_taxid_key
    call_deleted = TaxonSummaryCall(
        sample_id="S1",
        taxid=None,
        taxid_resolution_status=TaxIDResolutionStatus.DELETED,
        scientific_name="Novel Bat Coronavirus",
        rank="species",
        kingdom_group=KingdomGroup.VIRUSES,
        confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
        evidence_basis=EvidenceBasis.CONTIG_MULTI_MODALITY,
    )
    assert call_deleted.taxid is None
    assert call_deleted.unresolved_taxid_key == "DELETED:Novel Bat Coronavirus"
    assert call_deleted.call_tier == "PROBABLE_PATHOGEN"
    assert call_deleted.reported_as_pathogen is True

    call_str_taxid = TaxonSummaryCall.model_validate(
        {
            "sample_id": "S1",
            "taxid": "11072",
            "scientific_name": "Hendravirus",
            "rank": "species",
            "kingdom_group": "viruses",
            "confidence_tier": "high_confidence",
            "contamination_status": "CLEAN",
            "evidence_basis": "contig_multi_modality",
            "total_reads_attributed": 250,
            "donor_sample_id": "S2",
        }
    )
    assert call_str_taxid.taxid == 11072
    assert call_str_taxid.call_tier == "CONFIRMED_PATHOGEN"
    assert call_str_taxid.final_confidence == "high"
    assert call_str_taxid.contamination_status == "CLEAN"
    assert call_str_taxid.read_pairs == 250
    assert call_str_taxid.donor_sample == "S2"

    # Every quarantine/call_tier permutation
    def make_call(**kwargs: object) -> TaxonSummaryCall:
        base: dict[str, object] = {
            "sample_id": "S1",
            "taxid": 1234,
            "scientific_name": "Taxon X",
            "rank": "species",
            "kingdom_group": KingdomGroup.VIRUSES,
            "confidence_tier": ConfidenceTier.FLAGGED_ARTIFACT_OR_BACKGROUND,
            "quarantine_status": QuarantineStatus.CLEAN,
            "evidence_basis": EvidenceBasis.CONTIG_NT_ONLY,
        }
        base.update(kwargs)
        return TaxonSummaryCall.model_validate(base)

    assert (
        make_call(quarantine_status=QuarantineStatus.INDEX_HOP_SUSPECT).call_tier
        == "QUARANTINED_INDEX_HOP"
    )
    assert (
        make_call(quarantine_status=QuarantineStatus.CLONAL_STACK_ARTIFACT).call_tier
        == "REJECTED_NTC_OR_CLONAL_STACK"
    )
    assert (
        make_call(quarantine_status=QuarantineStatus.LIKELY_KITOME).call_tier
        == "QUARANTINED_KITOME_NTC"
    )
    assert (
        make_call(
            quarantine_status=QuarantineStatus.LIKELY_KITOME,
            assembly_status="unassembled_read_rescue",
        ).call_tier
        == "REJECTED_NTC_OR_CLONAL_STACK"
    )
    assert (
        make_call(quarantine_status=QuarantineStatus.POSSIBLE_KITOME).call_tier
        == "POSSIBLE_KITOME_REVIEW"
    )
    assert make_call(quarantine_status=QuarantineStatus.POSSIBLE_KITOME).final_confidence == "low"
    assert make_call(quarantine_status=QuarantineStatus.EVE_ARTIFACT).call_tier == "SUSPECTED_EVE"
    assert (
        make_call(
            quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
            is_spikein_artifact=True,
        ).call_tier
        == "QUARANTINED_SPIKEIN_ARTIFACT"
    )
    assert (
        make_call(
            quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT,
            is_univec_vector_artifact=True,
        ).call_tier
        == "QUARANTINED_VECTOR_ARTIFACT"
    )
    assert (
        make_call(quarantine_status=QuarantineStatus.VECTOR_OR_SPIKEIN_ARTIFACT).call_tier
        == "QUARANTINED_VECTOR_OR_SPIKEIN"
    )
    assert make_call(quarantine_status="HOST_BLEED_SUSPECT").call_tier == "QUARANTINED_HOST_BLEED"
    assert make_call(quarantine_status="CHIMERIC_CONTIG").call_tier == "QUARANTINED_CHIMERA"
    assert (
        make_call(quarantine_status=QuarantineStatus.DB_CONTAMINANT_OR_REPEAT).call_tier
        == "REJECTED_DB_CONTAMINATION"
    )
    assert make_call(kingdom_group=KingdomGroup.HOST_METAZOA).call_tier == "HOST_BACKGROUND"
    assert (
        make_call(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            is_split_daughter=True,
        ).call_tier
        == "SPLIT_LOW_CONFIDENCE"
    )
    assert (
        make_call(
            confidence_tier=ConfidenceTier.MODERATE_CONFIDENCE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            total_reads_attributed=8,
        ).call_tier
        == "PROBABLE_UNASSEMBLED"
    )
    assert (
        make_call(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            total_reads_attributed=3,
        ).call_tier
        == "LOW_CONFIDENCE_READ_CANDIDATE"
    )
    assert (
        make_call(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            total_reads_attributed=3,
            is_tier1_alert=True,
        ).call_tier
        == "TRACE_ALERT_REVIEW"
    )
    assert (
        make_call(
            confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
            evidence_basis=EvidenceBasis.READ_ONLY_VERIFIED,
            total_reads_attributed=0,
        ).call_tier
        == "LOW_CONFIDENCE_READ_CANDIDATE"
    )
    marker_call = make_call(
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        evidence_basis=EvidenceBasis.RRNA_MARKER_ONLY,
        warnings=["uncorroborated_marker_only"],
    )
    assert marker_call.call_tier == "LOW_CONFIDENCE_CANDIDATE"
    assert marker_call.status == "marker_only_review"

    # ContigDecisionRecord compatibility fields
    contig_rec = ContigDecisionRecord(
        sample_id="S1",
        contig_id="c1_part1",
        split_parent_contig_id="c1",
        contig_len_bp=700,
        mapped_reads=20,
        rpm_total_reads=15.0,
        is_chimeric_suspect=True,
        is_rrna_or_its_locus=True,
        final_taxid=None,
        final_name="Bacteria",
        final_rank="superkingdom",
        final_kingdom_group=KingdomGroup.BACTERIA,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        quarantine_status=QuarantineStatus.CLEAN,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
        support_fraction=0.80,
    )
    assert contig_rec.final_assignment == "Bacteria"
    assert contig_rec.final_confidence == "low"
    assert contig_rec.is_chimeric is True
    assert contig_rec.is_rrna_marker is True
    assert "derived_from_chimeric_split" in contig_rec.flags
    assert contig_rec.call_tier == "SPLIT_LOW_CONFIDENCE"

    # QCStatus computed fields & flag synchronization
    qc = QCStatus(
        sample_id="S1",
        ribo_depletion_status="FAIL",
        genetic_sex_call="INDETERMINATE_LOW_DEPTH",
        qc_flags=["HOST_COI_MISMATCH", "SEX_DISCORDANCE"],
    )
    assert qc.ribo_depletion_qc_status == "FAIL_RIBO_DEPLETION"
    assert qc.called_sex == "Undetermined_Low_Depth"
    assert "SAMPLE_SWAP_OR_CROSS_SPECIES_CONTAMINATION" in qc.qc_flags
    assert "SEX_MISMATCH_ALERT" in qc.qc_flags

    assert (
        QCStatus(ribo_depletion_status="WARN").ribo_depletion_qc_status
        == "PARTIAL_RIBO_DEPLETION_WARN"
    )
    assert (
        QCStatus(ribo_depletion_status="NOT_APPLICABLE").ribo_depletion_qc_status
        == "NOT_APPLICABLE_DNA"
    )
    assert QCStatus(ribo_depletion_status="PASS", genetic_sex_call="Male").called_sex == "Male"

    # Alias helpers
    assert normalize_call_tier("QUARANTINED_KITOME") == CALL_TIER_ALIASES["QUARANTINED_KITOME"]
    assert normalize_empty_status("EMPTY_NO_CONTIGS") == EMPTY_RUN_STATUS
    assert "COMPLETED_EMPTY_INPUT" in EMPTY_STATUS_ALIASES
    assert TAXID_RESOLUTION_FLAG_ALIASES["merged_taxid_resolved"] == "TAXID_REDIRECTED"

    # ProvenanceBundle & ShadowDeltaRecord
    prov = ProvenanceBundle(
        manifest_id="m1",
        manifest_sha256="abc123",
        override_reasons=["test reason"],
        preflight_passed=True,
        mode=RunMode.CLINICAL,
        input_type=InputType.RNA,
        specimen_class=SpecimenClass.STERILE,
        created_utc="2026-11-27T00:00:00Z",
    )
    assert prov.preflight_passed is True
    assert prov.tradeoffs_applied["7"] == "A"

    delta = ShadowDeltaRecord(
        sample_id="S1",
        taxid=11072,
        scientific_name="Hendravirus",
        delta_category=ShadowDeltaCategory.RESCUED_FROM_TOP10_OCCLUSION,
        v1_present=True,
        v1_top10_included=False,
        v2_present=True,
    )
    assert delta.delta_category == ShadowDeltaCategory.RESCUED_FROM_TOP10_OCCLUSION


def test_regression_m1_remediation_schemas(tmp_path: Path) -> None:
    # 1. Short ragged outfmt6 row 2 raises SchemaValidationError (BLAST, DIAMOND, CDD, UniVec)
    ragged_blast = tmp_path / "ragged_blast.tsv"
    ragged_blast.write_text(
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n"
        "c2\t500\tNC_2\tVirus B\t99.0\t500\t1\t500\t1\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 14 columns, got 9"):
        read_blast_hits(ragged_blast)

    ragged_univec = tmp_path / "ragged_univec.tsv"
    ragged_univec.write_text(
        "c1\t500\tgnl|uv|U1\tVector\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n"
        "c2\t500\tgnl|uv|U2\tVector\t99.0\t100\t1\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 12 columns, got 7"):
        read_univec_hits(ragged_univec)

    # 2. >50% "NaN" / "inf" string literals in numeric float columns trigger SchemaValidationError
    nan_blast = tmp_path / "nan_blast.tsv"
    nan_blast.write_text(
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t1\t800\t10\t809\t1e-100\tNaN\t11072\tViruses\n"
        "c2\t1000\tNC_2\tVirus B\t98.5\t800\t1\t800\t10\t809\t1e-100\tinf\t11072\tViruses\n"
        "c3\t1000\tNC_3\tVirus C\t98.5\t800\t1\t800\t10\t809\t1e-100\t900.0\t11072\tViruses\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"Numeric coercion failure.*bitscore"):
        read_blast_hits(nan_blast)

    # 3. Negative taxid symmetry between int and str in TaxonSummaryCall & ContigDecisionRecord
    call_neg_int = TaxonSummaryCall(
        sample_id="S1",
        taxid=-5,
        taxid_resolution_status=TaxIDResolutionStatus.MISSING_OR_ZERO,
        scientific_name="Unresolved",
        rank="no rank",
        kingdom_group=KingdomGroup.UNCLASSIFIED,
        confidence_tier=ConfidenceTier.LOW_CONFIDENCE_CANDIDATE,
        evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
    )
    call_neg_str = TaxonSummaryCall.model_validate(
        {
            "sample_id": "S1",
            "taxid": "-5",
            "taxid_resolution_status": "missing_or_zero",
            "scientific_name": "Unresolved",
            "rank": "no rank",
            "kingdom_group": "unclassified",
            "confidence_tier": "low_confidence_candidate",
            "evidence_basis": "contig_nt_only",
        }
    )
    assert call_neg_int.taxid is None
    assert call_neg_str.taxid is None

    with pytest.raises(ValidationError):
        TaxonSummaryCall.model_validate(
            {
                "sample_id": "S1",
                "taxid": "not_an_int",
                "scientific_name": "Unresolved",
                "rank": "no rank",
                "kingdom_group": "unclassified",
                "confidence_tier": "low_confidence_candidate",
                "evidence_basis": "contig_nt_only",
            }
        )

    # 4. $USER boundary expansion does not collide with $USER_custom
    manifest = default_gadi_manifest().model_copy(
        update={"singularity_cache_dir": "/scratch/$USER_custom/${USER}/cache"}
    )
    expanded = expand_site_root(manifest, env={"USER": "alice"})
    assert expanded.singularity_cache_dir == "/scratch/$USER_custom/alice/cache"


def test_regression_m1_iter3_boundary_schemas(tmp_path: Path) -> None:
    from pathogen_disco.schemas.reports import _coerce_optional_taxid

    # 1. Short ragged row 2 in named TSV readers (read_abundance & read_orf_map) -> SchemaValidationError
    ragged_ab = tmp_path / "ragged_abundance.tsv"
    ragged_ab.write_text(
        "contig_id\tcontig_len_bp\tmapped_reads\trpm_total_reads\ttpm_nonhost\tmean_depth\tmedian_depth\tcoverage_breadth_pct\n"
        "c2\t1000\t50\t10.0\t20.0\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 8 columns, got 5"):
        read_abundance(ragged_ab)

    ws_ab = tmp_path / "ws_abundance.tsv"
    ws_ab.write_text(
        "contig_id\tcontig_len_bp\tmapped_reads\trpm_total_reads\ttpm_nonhost\tmean_depth\tmedian_depth\tcoverage_breadth_pct\n"
        "   \n"
        "c1\t1000\t50\t10.0\t20.0\t5.0\t4.0\t80.0\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 8 columns, got 1"):
        read_abundance(ws_ab)

    ragged_orf = tmp_path / "ragged_orf_map.tsv"
    ragged_orf.write_text(
        "\t".join(ORF_MAP_COLS) + "\n" + "c2_orf1\t2_1\tc2\t1\t1\t300\t+\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 10 columns, got 7"):
        read_orf_map(ragged_orf)

    # 2. Whitespace-only line "   \n" in read_blast_hits & read_univec_hits -> SchemaValidationError
    ws_blast = tmp_path / "ws_blast.tsv"
    ws_blast.write_text(
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n"
        "   \n"
        "c2\t1000\tNC_2\tVirus B\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 14 columns, got 1"):
        read_blast_hits(ws_blast)

    ws_univec = tmp_path / "ws_univec.tsv"
    ws_univec.write_text(
        "c1\t500\tgnl|uv|U1\tVector\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n   \n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"line 2.*expected 12 columns, got 1"):
        read_univec_hits(ws_univec)

    # 3. _coerce_optional_taxid & TaxonSummaryCall reject float inputs (incl. 11072.5 and inf)
    with pytest.raises(ValueError, match="float"):
        _coerce_optional_taxid(11072.5)
    with pytest.raises(ValueError, match="float"):
        _coerce_optional_taxid(float("inf"))

    for bad_taxid in (11072.5, float("inf")):
        with pytest.raises(ValidationError):
            TaxonSummaryCall(
                sample_id="S1",
                taxid=bad_taxid,  # type: ignore[arg-type]
                scientific_name="Hendravirus",
                rank="species",
                kingdom_group=KingdomGroup.VIRUSES,
                confidence_tier=ConfidenceTier.HIGH_CONFIDENCE,
                evidence_basis=EvidenceBasis.CONTIG_NT_ONLY,
            )


def test_regression_m1_iter4_blank_lines(tmp_path: Path) -> None:
    # Leading, interior, and trailing blank lines ("\n") in non-empty TSVs raise SchemaValidationError
    ab_hdr = "contig_id\tcontig_len_bp\tmapped_reads\trpm_total_reads\ttpm_nonhost\tmean_depth\tmedian_depth\tcoverage_breadth_pct\n"
    ab_row1 = "c1\t1000\t50\t10.0\t20.0\t5.0\t4.0\t80.0\n"
    ab_row2 = "c2\t1200\t60\t12.0\t24.0\t6.0\t5.0\t85.0\n"

    for label, content, expected_line in (
        ("ab_leading", "\n" + ab_hdr + ab_row1, "line 1"),
        ("ab_interior", ab_hdr + ab_row1 + "\n" + ab_row2, "line 3"),
        ("ab_trailing", ab_hdr + ab_row1 + "\n", "line 3"),
        ("ab_hdr_trailing", ab_hdr + "\n", "line 2"),
    ):
        p = tmp_path / f"{label}.tsv"
        p.write_text(content, encoding="utf-8")
        with pytest.raises(SchemaValidationError, match=expected_line):
            read_abundance(p)

    blast_hdr = "\t".join(BLAST_OUTFMT6_COLS) + "\n"
    blast_row1 = (
        "c1\t1000\tNC_1\tVirus A\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n"
    )
    blast_row2 = (
        "c2\t1000\tNC_2\tVirus B\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n"
    )

    for label, content, expected_line in (
        ("blast_hl_leading", "\n" + blast_row1, "line 1"),
        ("blast_hl_interior", blast_row1 + "\n" + blast_row2, "line 2"),
        ("blast_hl_trailing", blast_row1 + "\n", "line 2"),
        ("blast_hd_leading", "\n" + blast_hdr + blast_row1, "line 1"),
        ("blast_hd_interior", blast_hdr + blast_row1 + "\n" + blast_row2, "line 3"),
        ("blast_hd_trailing", blast_hdr + blast_row1 + "\n", "line 3"),
    ):
        p = tmp_path / f"{label}.tsv"
        p.write_text(content, encoding="utf-8")
        with pytest.raises(SchemaValidationError, match=expected_line):
            read_blast_hits(p)

    univec_hdr = "qseqid\tqlen\tsseqid\tstitle\tpident\tlength\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\n"
    univec_row1 = "c1\t500\tgnl|uv|U1\tVector\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n"
    univec_row2 = "c2\t500\tgnl|uv|U2\tVector\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n"

    for label, content, expected_line in (
        ("univec_hl_leading", "\n" + univec_row1, "line 1"),
        ("univec_hl_interior", univec_row1 + "\n" + univec_row2, "line 2"),
        ("univec_hl_trailing", univec_row1 + "\n", "line 2"),
        ("univec_hd_leading", "\n" + univec_hdr + univec_row1, "line 1"),
        ("univec_hd_interior", univec_hdr + univec_row1 + "\n" + univec_row2, "line 3"),
        ("univec_hd_trailing", univec_hdr + univec_row1 + "\n", "line 3"),
        ("univec14_hl_interior", blast_row1 + "\n" + blast_row2, "line 2"),
    ):
        p = tmp_path / f"{label}.tsv"
        p.write_text(content, encoding="utf-8")
        with pytest.raises(SchemaValidationError, match=expected_line):
            read_univec_hits(p)

    # All-blank TSVs preserve clean 0-row typed empty DataFrame return
    all_blank = tmp_path / "all_blank.tsv"
    all_blank.write_text("\n\n", encoding="utf-8")
    assert read_abundance(all_blank).height == 0
    assert read_blast_hits(all_blank).height == 0
    assert read_univec_hits(all_blank).height == 0


def test_m1a_manifest_optional_db_null_and_taxid_9402(tmp_path: Path) -> None:
    """M1a: Pteropus_alecto taxid=9402, diamond_nr direct_gdata, and null/empty optional DBs."""
    from pathogen_disco.schemas import DatabaseManifest

    repo_root = Path(__file__).resolve().parents[3]
    for manifest_name in ("db_manifest.yaml", "mini_manifest.yaml"):
        manifest_path = repo_root / manifest_name
        loaded, _ = load_manifest(manifest_path=manifest_path)
        assert loaded.hosts["Pteropus_alecto"].host_taxid == 9402
        assert loaded.databases["diamond_nr"].stage_to_jobfs_policy == "direct_gdata"
        assert loaded.databases["diamond_nr"].recommended_jobfs_gb == pytest.approx(20.0)

    default_m = default_gadi_manifest()
    assert default_m.hosts["Pteropus_alecto"].host_taxid == 9402

    # Null / empty-location optional DBs are dropped cleanly in DatabaseManifest and ManifestOverride
    bom_manifest = tmp_path / "bom_manifest.yaml"
    bom_manifest.write_bytes(
        b"\xef\xbb\xbf"
        + yaml.safe_dump(
            {
                "manifest_id": "bom_test",
                "created_utc": "2026-11-28T00:00:00Z",
                "taxonomy": {"ncbi_taxdump": {"path": "/tmp/taxdump"}},
                "databases": {
                    "blast_core_nt": {"db_prefix": "/tmp/core_nt"},
                    "amrfinder": None,
                    "univec": {"fasta_prefix": "  "},
                    "dfam_repeats": {"dfam_host_repeats_fasta": None, "version": "1.0"},
                    "phix174_ercc92": {"bowtie2_prefix": ""},
                    "kraken2_silva": None,
                },
            }
        ).encode("utf-8")
    )
    loaded_bom, _ = load_manifest(manifest_path=bom_manifest)
    for opt_k in ("amrfinder", "univec", "dfam_repeats", "phix174_ercc92", "kraken2_silva"):
        assert opt_k not in loaded_bom.databases

    # Override setting an optional DB to None pops it without ValidationError
    cleared = apply_manifest_override(
        loaded_bom.model_copy(
            update={
                "databases": {
                    **loaded_bom.databases,
                    "amrfinder": DatabaseEntry(path="/tmp/amr"),
                }
            }
        ),
        ManifestOverride(override_reason="Disable amrfinder", databases={"amrfinder": None}),
    )
    assert "amrfinder" not in cleared.databases

    # Non-optional DB with null/empty location still fails validation, as does DatabaseEntry(version="1.0")
    with pytest.raises(ValidationError):
        DatabaseManifest.model_validate(
            {
                "manifest_id": "bad_req",
                "created_utc": "2026-11-28T00:00:00Z",
                "taxonomy": {"ncbi_taxdump": {"path": "/tmp/taxdump"}},
                "databases": {"blast_core_nt": None},
            }
        )


def test_m1a_tsv_resilience_latin1_quotes_tab_repair_metacoxi_and_unassembled(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """M1a: utf8-lossy, quote_char=None, stitle tab-rejoin, nullable MetaCOXI, and unassembled M1b schema."""
    import logging

    # 1. BLASTn with Latin-1 bytes, unmatched quotes, UTF-8 BOM, and embedded \t in stitle
    blast_resilient = tmp_path / "blast_resilient.tsv"
    blast_resilient.write_bytes(
        b"\xef\xbb\xbf"
        + b'c1\t1000\tNC_1\tVirus "quoted\ttabbed_desc \xe9\t98.5\t800\t1\t800\t10\t809\t1e-100\t1200.0\t11072\tViruses\n'
    )
    with caplog.at_level(logging.WARNING, logger="pathogen_disco.schemas.evidence"):
        bdf = read_blast_hits(blast_resilient)
    assert bdf.height == 1
    assert bdf["stitle"][0] == 'Virus "quoted tabbed_desc \ufffd'
    assert bdf["qcov"][0] == pytest.approx(0.8)
    assert any("repaired_rows=1" in rec.message for rec in caplog.records)

    # 2. DIAMOND with embedded \t in stitle (14 cols) repairs, whereas 14-col BLASTn-as-DIAMOND fails with '13'
    dmnd_tab = tmp_path / "dmnd_tab.tsv"
    dmnd_tab.write_bytes(
        b"c1_1\t200\tYP_1\thypothetical\tprotein \xf1\t72.0\t150\t1\t150\t10\t159\t1e-40\t250.0\t11072\n"
    )
    ddf = read_diamond_hits(dmnd_tab)
    assert ddf.height == 1
    assert ddf["stitle"][0] == "hypothetical protein \ufffd"

    blast14_as_dmnd = tmp_path / "blast14_as_dmnd.tsv"
    blast14_as_dmnd.write_text(
        "k141_1_1\t150\tWP_1\tprotein\t95.0\t140\t1\t140\t1\t140\t1e-40\t250.0\t573\tBacteria\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="expected 13 columns, got 14"):
        read_diamond_hits(blast14_as_dmnd)

    # 3. CDD and UniVec with unmatched quotes & Latin-1 & stitle tab
    cdd_resilient = tmp_path / "cdd_resilient.tsv"
    cdd_resilient.write_bytes(
        b'o1\t5\t100\tpfam00680\tRdRp "unmatched\tdomain \xe9\t1e-20\t110.0\t45.0\n'
    )
    cdf = read_cdd_hits(cdd_resilient)
    assert cdf.height == 1
    assert cdf["stitle"][0] == 'RdRp "unmatched domain \ufffd'

    univec_resilient = tmp_path / "univec_resilient.tsv"
    univec_resilient.write_bytes(
        b'c1\t500\tgnl|uv|U1\tVector "unmatched \xe9\t99.0\t100\t1\t100\t1\t100\t1e-40\t180.0\n'
    )
    assert read_univec_hits(univec_resilient).height == 1

    # 4. MetaCOXI metadata with null Species_Taxid / Sequence_Length / GeneticCode, Latin-1, and 37 ragged cols
    meta_ragged = tmp_path / "meta_ragged.tsv"
    hdr = "\t".join([*METACOXI_METADATA_REQUIRED_COLS, "country_address", "Provenance_DB"])
    row_null_tid = (
        "ACC_1\t\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tPrimates\t9443\t"
        "Hominidae\t9604\tHomo\t9605\tHomo sapiens\t\t\tHomo sapiens\tCaf\xe9\tMetaCOXI"
    )
    row_ragged_37 = (
        "ACC_2\t658\tMetazoa\t33208\tChordata\t7711\tMammalia\t40674\tChiroptera\t9397\t"
        "Pteropodidae\t9400\tPteropus\t9401\tPteropus alecto\t9402\t2\tPteropus alecto\tAddr\tMetaCOXI"
        + ("\textra" * 17)
    )
    meta_ragged.write_bytes(
        hdr.encode("utf-8")
        + b"\n"
        + row_null_tid.encode("latin-1")
        + b"\n"
        + row_ragged_37.encode("utf-8")
        + b"\n"
    )
    mdf = read_metacoxi_metadata(meta_ragged)
    assert mdf.height == 2
    assert mdf["Species_Taxid"].to_list() == [None, 9402]
    assert mdf["Sequence_Length"].to_list() == [None, 658]
    assert mdf["MitochondrialGeneticCode"].to_list() == [None, 2]

    # 5. Unassembled evidence: new M1b columns + is_tier1_alert boolean parsing + verified_fraction bounds
    unasm_m1b = tmp_path / "unasm_m1b.tsv"
    unasm_m1b.write_text(
        "sample_id\ttaxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\t"
        "read_dispersion_kmer_bins\tverified_by_alignment\tbest_hit_taxid\tbest_pident\t"
        "rpm_total_reads\treads_sampled_for_verify\treads_aligned\treads_taxon_confirmed\t"
        "verified_fraction\tbest_hit_evalue\tis_tier1_alert\n"
        "S1\t11072\tJapanese encephalitis virus\t10\t900\t5\ttrue\t11072\t99.0\t4.5\t10\t8\t7\t0.7\t1e-30\tFalse\n",
        encoding="utf-8",
    )
    udf = read_unassembled_evidence(unasm_m1b)
    assert udf["reads_sampled_for_verify"][0] == 10
    assert udf["verified_fraction"][0] == pytest.approx(0.7)
    assert udf["is_tier1_alert"][0] is False

    bad_frac = tmp_path / "unasm_bad_frac.tsv"
    bad_frac.write_text(
        "sample_id\ttaxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\t"
        "read_dispersion_kmer_bins\tverified_by_alignment\tbest_hit_taxid\tbest_pident\t"
        "rpm_total_reads\treads_sampled_for_verify\treads_aligned\treads_taxon_confirmed\t"
        "verified_fraction\n"
        "S1\t11072\tVirus\t10\t900\t5\ttrue\t11072\t99.0\t4.5\t10\t8\t7\t1.5\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="verified_fraction"):
        read_unassembled_evidence(bad_frac)


def test_m1a_univec_line1_embedded_tab_repair_and_invalid_rejection(tmp_path: Path) -> None:
    """M1a r2: headerless UniVec repairs embedded tab in stitle on line 1 across 12/13/14 widths and rejects invalid rows."""
    # 1. Challenger exact reproduction: 12-col UniVec with embedded \t in stitle on line 1 (13 tokens)
    uv12_line1 = tmp_path / "uv12_line1.tsv"
    uv12_line1.write_text(
        "contig_1\t500\tUV_1\tVector\tpUC19\t99.0\t100\t1\t100\t1\t100\t1e-30\t180.0\n"
        "contig_2\t500\tUV_2\tVector pBR322\t98.5\t100\t1\t100\t1\t100\t1e-25\t170.0\n",
        encoding="utf-8",
    )
    df12 = read_univec_hits(uv12_line1)
    assert df12.height == 2
    assert df12.columns == UNIVEC_COLS
    assert df12["stitle"].to_list() == ["Vector pUC19", "Vector pBR322"]
    assert df12["pident"][0] == pytest.approx(99.0)

    # 2. 13-col UniVec with embedded \t in stitle on line 1 (14 tokens)
    uv13_line1 = tmp_path / "uv13_line1.tsv"
    uv13_line1.write_text(
        "contig_1\t500\tUV_1\tVector\tpUC19\t99.0\t100\t1\t100\t1\t100\t1e-30\t180.0\t32630\n",
        encoding="utf-8",
    )
    df13 = read_univec_hits(uv13_line1)
    assert df13.height == 1
    assert df13.columns == DIAMOND_OUTFMT6_COLS
    assert df13["stitle"][0] == "Vector pUC19"
    assert df13["staxids"][0] == "32630"

    # 3. 14-col UniVec with embedded \t in stitle on line 1 (15 tokens)
    uv14_line1 = tmp_path / "uv14_line1.tsv"
    uv14_line1.write_text(
        "contig_1\t500\tUV_1\tVector\tpUC19\t99.0\t100\t1\t100\t1\t100\t1e-30\t180.0\t32630\tother sequences\n"
        "contig_2\t500\tUV_2\tVector pBR322\t98.5\t100\t1\t100\t1\t100\t1e-25\t170.0\t32630\tother sequences\n",
        encoding="utf-8",
    )
    df14 = read_univec_hits(uv14_line1)
    assert df14.height == 2
    assert df14.columns == BLAST_OUTFMT6_COLS
    assert df14["stitle"].to_list() == ["Vector pUC19", "Vector pBR322"]
    assert df14["sskingdoms"].to_list() == ["other sequences", "other sequences"]

    # 4. Invalid 15-token row (extra trailing column / unrepairable numeric alignment) fails loudly
    uv15_invalid_trailing = tmp_path / "uv15_invalid_trailing.tsv"
    uv15_invalid_trailing.write_text(
        "contig_1\t500\tUV_1\tVector\t99.0\t100\t1\t100\t1\t100\t1e-30\t180.0\t32630\tother\tEXTRA\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="expected 12, 13, 14 columns, got 15"):
        read_univec_hits(uv15_invalid_trailing)

    uv15_invalid_num = tmp_path / "uv15_invalid_num.tsv"
    uv15_invalid_num.write_text(
        "contig_1\t500\tUV_1\tVector\tpUC19\tNOT_NUM\t100\t1\t100\t1\t100\t1e-30\t180.0\t32630\tother\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match="expected 12, 13, 14 columns, got 15"):
        read_univec_hits(uv15_invalid_num)

    # 5. Valid-width 12-col UniVec with non-numeric pident on line 1 still reports Numeric coercion failure
    uv12_bad_num = tmp_path / "uv12_bad_num.tsv"
    uv12_bad_num.write_text(
        "contig_1\t500\tUV_1\tVector\tNOT_NUM\t100\t1\t100\t1\t100\t1e-30\t180.0\n",
        encoding="utf-8",
    )
    with pytest.raises(SchemaValidationError, match=r"Numeric coercion failure.*pident"):
        read_univec_hits(uv12_bad_num)


def test_r4_parquet_evidence_readers_roundtrip(tmp_path: Path) -> None:
    """BLASTn, DIAMOND, and CDD readers natively ingest Parquet files from results/evidence."""
    import polars as pl

    blast_pq = tmp_path / "blastn.parquet"
    pl.DataFrame(
        {
            "qseqid": ["c1"],
            "qlen": [1000],
            "sseqid": ["NC_1"],
            "stitle": ["Influenza C virus"],
            "pident": [99.0],
            "length": [800],
            "qstart": [1],
            "qend": [800],
            "sstart": [10],
            "send": [809],
            "evalue": [0.0],
            "bitscore": [1400.0],
            "staxids": ["2955935"],
            "sskingdoms": ["Viruses"],
        }
    ).write_parquet(blast_pq)
    bdf = read_blast_hits(blast_pq)
    assert bdf.height == 1
    assert bdf["qcov"][0] == pytest.approx(0.8)

    dmnd_pq = tmp_path / "diamond.parquet"
    pl.DataFrame(
        {
            "qseqid": ["c1_1"],
            "qlen_aa": [300],
            "sseqid": ["YP_1"],
            "stitle": ["HEF protein"],
            "pident": [95.0],
            "length": [270],
            "qstart": [1],
            "qend": [270],
            "sstart": [1],
            "send": [270],
            "evalue": [1e-100],
            "bitscore": [500.0],
            "staxids": [None],
            "qcov": [0.9],
        },
        schema_overrides={"staxids": pl.Utf8},
    ).write_parquet(dmnd_pq)
    ddf = read_diamond_hits(dmnd_pq)
    assert ddf.height == 1
    assert ddf["qlen_aa"][0] == 300
    assert ddf["qcov"][0] == pytest.approx(0.9)

    cdd_pq = tmp_path / "cdd.parquet"
    pl.DataFrame(
        {
            "qseqid": ["c1_1"],
            "qstart": [10],
            "qend": [200],
            "sseqid": ["gnl|CDD|12345"],
            "stitle": ["pfam00001"],
            "evalue": [1e-20],
            "bitscore": [110.0],
            "pident": [45.0],
        }
    ).write_parquet(cdd_pq)
    cdf = read_cdd_hits(cdd_pq)
    assert cdf.height == 1
    assert cdf["sseqid"][0] == "gnl|CDD|12345"

    empty_blast_pq = tmp_path / "empty_blast.parquet"
    pl.DataFrame(schema=bdf.schema).write_parquet(empty_blast_pq)
    assert read_blast_hits(empty_blast_pq).height == 0
