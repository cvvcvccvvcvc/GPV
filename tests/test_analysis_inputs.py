from __future__ import annotations

import json
import shutil
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from analytics.io import run_inputs as run_inputs_module
from analytics.io.artifacts import content_identity
from analytics.io.performance import PerformanceProfile
from analytics.io.run_inputs import (
    build_analysis_inputs,
    resolve_analysis_workspace,
    resolve_report_html,
    resolve_source_runs,
)
from analytics.analyses.variant_summary_aggregation import (
    resolve_variant_aggregation_source,
)
from genomics.taxonomy import TAXONOMY_FIELDS
from provenance.evidence_inventory import (
    EVIDENCE_SCOPES,
    inventory_file_descriptor,
    write_evidence_inventory,
)


VARIANT_FIELDS = [
    "variant_key",
    "gene_id",
    "event_type",
    "ref",
    "alt",
    "lookup_status",
    "strategies",
    "gnomad_af",
    "clinvar_id",
    "clinvar_sig",
    "clinvar_review_stars",
    "clinvar_scv_count",
    "vep_status",
    "vep_primary_consequence",
    "vep_consequence_terms",
]
TEST_CALCULATION_IDENTITY = {
    "semantics_version": 1,
    "cache_versions": {"test": 1},
    "runtime": {"python": {"version": "test"}},
}
TEST_CODE_PROVENANCE = {"git_commit": "a" * 40, "git_dirty": False}


def test_archive_source_releases_only_its_restore_and_preserves_scientific_identity(tmp_path, monkeypatch):
    from analytics.io import archive_sources as archive_module
    from analytics.io.variant_source import resolve_variant_table_source, variant_source_sql
    from analytics.analyses.variant_summary_aggregation import aggregate_strategy_masks
    import duckdb

    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"reference")
    Path(str(clinvar) + ".tbi").write_bytes(b"index")
    original = _make_source_run(tmp_path / "batch_001", gene_id="1", clinvar_vcf=clinvar)
    original_source = resolve_source_runs([original], clinvar_vcf=clinvar)[0]
    tree = "a" * 64
    restored = []

    class Drive:
        def require_google_drive(self, root):
            assert root == "gdrive:GAPH"

    monkeypatch.setattr(archive_module, "read_archive_manifest", lambda *a, **kw: {
        "tree_sha256": tree, "total_bytes": 10000,
    })

    def restore(*args, destination, **kwargs):
        assert kwargs["expected_tree_sha256"] == tree
        shutil.copytree(tmp_path / destination.name, destination)
        restored.append(destination)

    monkeypatch.setattr(archive_module, "restore_run", restore)

    def derivative(directory):
        def build(run, *, analytics_dir, **kwargs):
            path = analytics_dir / directory
            path.mkdir(parents=True)
            for name in {
                "alignment_aggregates": ["strategy_summary.tsv.gz", "feature_coverage.tsv.gz"],
                "annotation_support": ["variant_strategy_support.tsv.gz"],
                "taxonomy_summary": ["taxonomy_summary.tsv.gz"],
            }[directory]:
                if name == "variant_strategy_support.tsv.gz":
                    rows = [{"variant_key": "1:101:A>G", "gene_id": "1", "strategy": "s1",
                             "alt_support_ortholog_count": "1", "human_lineage_depth": "0"}]
                    pd.DataFrame(rows).to_csv(path / name, sep="\t", index=False, compression="gzip")
                    _json(path / "manifest.json", {"variant_strategy_support": {"row_count": len(rows)}})
                else:
                    (path / name).write_bytes(b"derived")
        return build

    monkeypatch.setattr(archive_module, "resolve_alignment_aggregate_paths", derivative("alignment_aggregates"))
    monkeypatch.setattr(archive_module, "resolve_annotation_support_paths", derivative("annotation_support"))
    monkeypatch.setattr(archive_module, "resolve_taxonomy_summary_path", derivative("taxonomy_summary"))
    manager = archive_module.ArchiveSources(
        analytics_root=tmp_path / "analytics", remote_root="gdrive:GAPH",
        calculation_identity=TEST_CALCULATION_IDENTITY, cache_policy="keep",
        disk_budget_bytes=10000000, workers=1, client=Drive(),
    )
    prepared = manager.prepare(["batch_001"])[0]
    assert original.exists() and not restored[0].exists()
    assert not (prepared.run_dir / archive_module.SUPPORT_TSV).exists()
    assert prepared.source_id == original_source.source_id
    assert prepared.requested_gene_ids == original_source.requested_gene_ids
    raw = resolve_variant_table_source(original_source.variant_annotations_source, required_columns=set())
    compact = resolve_variant_table_source(prepared.variant_annotations_source, required_columns=set())
    with duckdb.connect() as connection:
        assert connection.execute(f"SELECT * FROM {variant_source_sql(raw)}").fetchall() == connection.execute(
            f"SELECT * FROM {variant_source_sql(compact)}"
        ).fetchall()
    raw_masks = aggregate_strategy_masks(resolve_variant_aggregation_source(original_source.variant_annotations_source), threads=1)
    prepared_masks = aggregate_strategy_masks(resolve_variant_aggregation_source(prepared.variant_annotations_source), threads=1)
    assert raw_masks == prepared_masks
    from analytics.analyses import candidate_conservation as candidate
    from analytics.analyses.conservation import PositionScores, parse_tracks
    from analytics.io.variant_source import variant_source_blocks

    second = _make_source_run(tmp_path / "batch_002", gene_id="2", clinvar_vcf=clinvar, variant_key="1:101:A>G")
    third = _make_source_run(tmp_path / "batch_003", gene_id="3", clinvar_vcf=clinvar, variant_key="1:10000001:C>T")
    prepared_many = manager.prepare(["batch_001", "batch_002", "batch_003"])
    combined = resolve_variant_table_source([s.variant_annotations_source for s in prepared_many], required_columns=set())
    blocks = variant_source_blocks(combined)
    assert len(blocks) == 2
    assert sorted(b.row_count for b in blocks) == [1, 2]
    raw_sources = resolve_source_runs([original, second, third], clinvar_vcf=clinvar)
    raw_combined = resolve_variant_table_source([s.variant_annotations_source for s in raw_sources], required_columns=set())
    track = parse_tracks("phyloP100way")[0]
    scores = PositionScores(track, {("chr1", 100): -1.5, ("chr1", 10000000): 2.0}, {"status": "complete"})
    results = []
    for pieces in [(raw_combined,), blocks]:
        accumulator = candidate.CandidateDistributions()
        for piece in pieces:
            store = candidate.build_candidate_allele_store(
                variant_annotations_source=piece, strategies=["s1"],
                annotation_failures_path=None, temp_dir=tmp_path / "duckdb_tmp",
            )
            try:
                candidate._materialize_candidate_scores(store, scores, chunk_size=1)
                accumulator.add(store)
            finally:
                store.close()
        results.append(accumulator.finish())
    pd.testing.assert_frame_equal(results[0][0], results[1][0])
    pd.testing.assert_frame_equal(results[0][1], results[1][1])
    assert results[0][2:] == results[1][2:]
    from analytics.analyses.variant_summary_aggregation import aggregate_variant_groups
    summaries = [aggregate_variant_groups(
        resolve_variant_aggregation_source([s.variant_annotations_source for s in sources]), threads=1,
        temp_dir=tmp_path / "summary_tmp",
    ) for sources in (raw_sources, prepared_many)]
    assert summaries[0].masks == summaries[1].masks
    assert summaries[0].gene_count == summaries[1].gene_count
    for name in ("global_groups", "allele_gene_groups", "gnomad_af_summary", "pathogenic_rows"):
        pd.testing.assert_frame_equal(getattr(summaries[0], name), getattr(summaries[1], name))
    assert manager.prepare(["batch_001"])[0].source_id == prepared.source_id
    assert len(restored) == 3
    from analytics.io.prepared_dataset import preserve_prepared_dataset, load_prepared_dataset

    profile = tmp_path / "preparation.json"
    _json(profile, {"command": ["--analytics-root", str(tmp_path / "analytics"), "--cache-policy", "keep",
                                "--gdrive-root", "gdrive:GAPH", "--gdrive-run-id", "batch_001",
                                "--gdrive-run-id", "batch_002", "--gdrive-run-id", "batch_003"]})
    partial_file = tmp_path / "prepared_dataset.partial/batches/batch_001/variant_rows/manifest.json"
    partial_file.parent.mkdir(parents=True)
    partial_file.hardlink_to(prepared.variant_annotations_source)
    permanent = preserve_prepared_dataset(manager.root, tmp_path / "prepared_dataset", profile, "a" * 40)
    destination_file = permanent / "batches/batch_001/variant_rows/manifest.json"
    assert destination_file.samefile(prepared.variant_annotations_source)
    manager.finish()
    assert prepared.run_dir.exists()  # keep mode
    manager.cache_policy = "discard"
    manager.finish()
    assert original.exists() and not prepared.run_dir.exists()
    # Source cleanup cannot remove the permanent links, and reopening them never
    # consults the archive provider.
    monkeypatch.setattr(archive_module, "read_archive_manifest", lambda *a, **kw: pytest.fail("Unexpected archive query"))
    permanent_sources, supplement = load_prepared_dataset(permanent)
    assert supplement is None
    assert [s.source_id for s in permanent_sources] == [s.source_id for s in prepared_many]
    selected, selected_supplement = load_prepared_dataset(permanent, run_ids=("batch_002",))
    assert selected_supplement == supplement
    assert [s.source_id for s in selected] == [prepared_many[1].source_id]
    with pytest.raises(ValueError, match="selection"):
        load_prepared_dataset(permanent, run_ids=("nonexistent",))
    permanent_result = aggregate_variant_groups(resolve_variant_aggregation_source(
        [s.variant_annotations_source for s in permanent_sources]), threads=1)
    assert permanent_result.masks == summaries[1].masks
    with pytest.raises(ValueError, match="receipt changed"):
        receipt = permanent / "batches/batch_001/prepared_source.json"
        receipt.write_bytes(receipt.read_bytes() + b"\n")
        load_prepared_dataset(permanent)


@pytest.mark.parametrize("changed", [False, True])
def test_compact_prepared_support_checks_values_and_resumes(tmp_path, monkeypatch, changed):
    from analytics.io import archive_sources as archives
    from analytics.io.variant_blocks import prepare_parquet_dataset
    from analytics.io.variant_source import resolve_variant_table_source

    pack = tmp_path / "batch_001"
    tsv = pack / archives.SUPPORT_TSV
    fields = ["variant_key", "gene_id", "alt_support_ortholog_count", "ortholog_support_profile"]
    rows = [dict(zip(fields, ("1:2:A>G", "1", "3", "4:500:3")))] * 2
    _table(tsv, fields, rows)
    source = tsv
    if changed:
        source = tmp_path / "changed.tsv.gz"
        _table(source, fields, [rows[0], {**rows[1], "ortholog_support_profile": "4:400:3"}])
    prepare_parquet_dataset(resolve_variant_table_source(source, required_columns=set(fields)),
                            pack / "filter_support", "source:support")
    outputs = {str(p.relative_to(pack)): {**content_identity(p), "mtime_ns": p.stat().st_mtime_ns}
               for p in pack.rglob("*") if p.is_file()}
    tree = "a" * 64
    receipt = pack / "prepared_source.json"
    _json(receipt, {"schema": archives.PACK_SCHEMA, "preparation_version": 3,
                    "archive_tree_sha256": tree, "outputs": outputs})
    if changed:
        with pytest.raises(ValueError, match="support data differs"):
            archives.compact_prepared_support(pack, tree)
        assert tsv.is_file()
        return

    replace = Path.replace
    with monkeypatch.context() as patch:
        def fail_commit(path, target):
            if target == receipt:
                raise OSError("interrupted before receipt was committed")
            return replace(path, target)
        patch.setattr(Path, "replace", fail_commit)
        with pytest.raises(OSError, match="interrupted"):
            archives.compact_prepared_support(pack, tree)
    assert not tsv.exists()
    archives.compact_prepared_support(pack, tree)
    current = json.loads(receipt.read_text())
    assert current["preparation_version"] == archives.PREPARATION_VERSION
    assert archives.SUPPORT_TSV not in current["outputs"]
    assert current["outputs"] == {k: v for k, v in outputs.items() if k != archives.SUPPORT_TSV}


def test_archive_source_checks_budget_before_downloading(tmp_path, monkeypatch):
    from analytics.io import archive_sources as archive_module

    class Drive:
        def require_google_drive(self, root):
            pass

    monkeypatch.setattr(archive_module, "read_archive_manifest", lambda *a, **kw: {
        "tree_sha256": "a" * 64, "total_bytes": 10000,
    })
    monkeypatch.setattr(archive_module, "restore_run", lambda *a, **kw: pytest.fail("restore before capacity check"))
    manager = archive_module.ArchiveSources(
        analytics_root=tmp_path / "analytics", remote_root="gdrive:GAPH",
        calculation_identity=TEST_CALCULATION_IDENTITY, cache_policy="discard",
        disk_budget_bytes=100, workers=1, client=Drive(),
    )
    with pytest.raises(ValueError, match="budget exceeded"):
        manager.prepare(["batch_001"])


def _json(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _table(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=fields).fillna("").to_csv(
        path,
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )


def _make_source_run(
    path: Path,
    *,
    gene_id: str,
    clinvar_vcf: Path,
    variant_key: str | None = None,
    gnomad_af: str = "",
    unaligned_gene_id: str | None = None,
) -> Path:
    fetch = path / "fetch"
    alignment = path / "alignment"
    annotation = path / "annotation"
    targets = fetch / "sequences" / "targets"
    targets.mkdir(parents=True)
    alignment.mkdir(parents=True)
    annotation.mkdir(parents=True)
    target_gene_ids = [gene_id] + ([unaligned_gene_id] if unaligned_gene_id else [])
    (fetch / "input.ids.tsv").write_text(
        "input_position\tline_number\traw_value\tgene_id\taccepted\t"
        "accepted_index\tduplicate_of_index\n"
        + "".join(
            f"{i}\t{i}\t{target}\t{target}\ttrue\t{i}\t\n"
            for i, target in enumerate(target_gene_ids, start=1)
        )
    )
    _table(
        fetch / "genes.tsv.gz",
        [
            "gene_id",
            "genomic_accession",
            "chromosome",
            "begin",
            "end",
            "sequence_length",
        ],
        [
            {
                "gene_id": target,
                "genomic_accession": "NC_000001.11",
                "chromosome": "1",
                "begin": 1,
                "end": 10,
                "sequence_length": 10,
            }
            for target in target_gene_ids
        ],
    )
    _table(
        fetch / "target_features.tsv.gz",
        ["gene_id", "feature_type", "target_start0", "target_end0"],
        [
            {
                "gene_id": target,
                "feature_type": "gene",
                "target_start0": 0,
                "target_end0": 10,
            }
            for target in target_gene_ids
        ],
    )
    _table(
        fetch / "orthologs.selected.tsv.gz",
        ["query_gene_id", "ortholog_gene_id", "tax_id"],
        [
            {
                "query_gene_id": gene_id,
                "ortholog_gene_id": f"{gene_id}_o1",
                "tax_id": "9598",
            }
        ],
    )
    taxonomy = {field: "" for field in TAXONOMY_FIELDS}
    taxonomy.update(
        {
            "tax_id": "9598",
            "taxonomy_status": "resolved",
            "lineage_tax_ids": "2759,33208,7742,32523,32524,40674,9443,9598",
            "species_id": "9598",
            "genus_id": "9596",
            "family_id": "9604",
            "order_id": "9443",
        }
    )
    _table(fetch / "taxonomy.tsv.gz", TAXONOMY_FIELDS, [taxonomy])
    for target in target_gene_ids:
        (targets / f"{target}.fa.gz").write_bytes(b"target")
    _table(
        annotation / "failures.tsv.gz",
        ["source", "scope", "chrom", "start", "end"],
        [],
    )

    shard = (
        annotation
        / "variant_annotations"
        / "partitions"
        / "partition_000001"
        / "shard_000001.tsv.gz"
    )
    _table(
        shard,
        VARIANT_FIELDS,
        [
            {
                "variant_key": variant_key or f"1:{100 + int(gene_id)}:A>G",
                "gene_id": gene_id,
                "event_type": "snv",
                "ref": "A",
                "alt": "G",
                "lookup_status": "ok",
                "strategies": "s1",
                "gnomad_af": gnomad_af,
                "clinvar_id": "",
                "clinvar_sig": "",
                "clinvar_review_stars": "",
                "clinvar_scv_count": "",
                "vep_status": "ok",
                "vep_primary_consequence": "missense_variant",
                "vep_consequence_terms": "missense_variant",
            }
        ],
    )
    descriptor = {
        "schema": "gaph_variant_annotation_dataset_v1",
        "status": "complete",
        "layout": "partitioned",
        "format": "tsv_gzip_v1",
        "path": "variant_annotations/manifest.json",
        "partition_count": 1,
        "shard_count": 1,
        "row_count": 1,
        "fields": VARIANT_FIELDS,
        "vep_config": {"backend": "local", "release": "116"},
        "vep_status_counts": {"ok": 1},
        "partitions": [
            {
                "partition_id": "partition_000001",
                "shard_count": 1,
                "row_count": 1,
                "shards": [
                    {
                        "shard_id": "shard_000001",
                        "path": "partitions/partition_000001/shard_000001.tsv.gz",
                        "row_count": 1,
                        "size_bytes": shard.stat().st_size,
                    }
                ],
            }
        ],
    }
    _json(annotation / "variant_annotations" / "manifest.json", descriptor)
    _json(
        path / "run_manifest.json",
        {
            "schema_version": 3,
            "pipeline": "gaph_v2",
            "status": "complete",
            "success": True,
            "git_commit": "a" * 40,
            "git_dirty": False,
            "session_id": path.name,
        },
    )
    _json(
        fetch / "manifest.json",
        {
            "stage": "fetch",
            "status": "complete",
            "unique_gene_count": len(target_gene_ids),
            "target_assembly_accession": "GCF_000001405.40",
            "target_assembly_name": "GRCh38.p14",
            "target_tax_id": "9606",
            "target_annotation_gff3_sha256": "gff3",
            "ortholog_scope": "all",
            "datasets_versions": {"datasets": "18"},
        },
    )
    _json(
        alignment / "manifest.json",
        {
            "stage": "alignment",
            "gene_ids": [gene_id],
            "strategies": ["s1"],
            "strategy_parameters": {"s1": {}},
            "alignment_event_mode": "compact_support",
            "event_ortholog_support_format": "event_group_id_v2",
        },
    )
    _json(
        annotation / "manifest.json",
        {
            "stage": "annotation",
            "schema": "normalized_annotation_evidence_v5",
            "gnomad_api_url": "https://example.invalid",
            "gnomad_dataset": "gnomad_r4",
            "gnomad_observation_window": {
                "started_at_utc": f"2026-03-0{gene_id}T00:00:00+00:00",
                "finished_at_utc": f"2026-03-0{gene_id}T00:00:01+00:00",
            },
            "clinvar_vcf": content_identity(clinvar_vcf),
            "clinvar_tbi": content_identity(Path(f"{clinvar_vcf}.tbi")),
            "variant_annotations": descriptor,
        },
    )
    inventory_path = path / "evidence_inventory.json"
    write_evidence_inventory(inventory_path, {scope: path / scope for scope in EVIDENCE_SCOPES})
    root_path = path / "run_manifest.json"
    root = json.loads(root_path.read_text())
    root["evidence_inventory"] = inventory_file_descriptor(inventory_path)
    _json(root_path, root)
    return path


def _snapshot(path: Path) -> dict[str, tuple[int, int]]:
    return {
        item.relative_to(path).as_posix(): (item.stat().st_size, item.stat().st_mtime_ns)
        for item in path.rglob("*")
        if item.is_file()
    }


def _stub_derived_builders(monkeypatch: pytest.MonkeyPatch) -> None:
    def alignment(_run: Path, *, analytics_dir: Path):
        summary = analytics_dir / "alignment_aggregates" / "strategy_summary.tsv.gz"
        coverage = analytics_dir / "alignment_aggregates" / "feature_coverage.tsv.gz"
        _table(
            summary,
            [
                "strategy",
                "gene_count",
                "summary_row_count",
                "aligned_summary_row_count",
                "event_count",
            ],
            [{"strategy": "s1", "gene_count": 1}],
        )
        _table(coverage, ["gene_id", "strategy", "feature_type"], [])
        return SimpleNamespace(
            strategy_summary_tsv=summary,
            feature_coverage_tsv=coverage,
        )

    def annotation(
        _run: Path,
        *,
        analytics_dir: Path,
        workers: int = 1,
        progress_callback=None,
        variant_annotations_override=None,
    ):
        assert workers >= 1
        support = analytics_dir / "annotation_support" / "variant_strategy_support.tsv.gz"
        _table(
            support,
            [
                "variant_key",
                "gene_id",
                "strategy",
                "alt_support_row_count",
                "alt_support_ortholog_count",
                "human_lineage_depth",
            ],
            [],
        )
        if progress_callback is not None:
            progress_callback(
                {
                    "partition_total": 2,
                    "partition_completed": 2,
                    "partition_built": 2,
                }
            )
        return SimpleNamespace(
            variant_strategy_support_tsv=support,
        )

    def taxonomy(_run: Path, *, analytics_dir: Path):
        output = analytics_dir / "taxonomy_summary" / "taxonomy_summary.tsv.gz"
        _table(
            output,
            [
                "taxonomic_scope",
                "evidence_unit",
                "gene_count",
                "ortholog_count",
                "taxon_count",
                "unit_count",
                "orthologs_per_gene_median",
                "units_per_gene_median",
            ],
            [],
        )
        return output

    monkeypatch.setattr(run_inputs_module, "resolve_alignment_aggregate_paths", alignment)
    monkeypatch.setattr(run_inputs_module, "resolve_annotation_support_paths", annotation)
    monkeypatch.setattr(run_inputs_module, "resolve_taxonomy_summary_path", taxonomy)


def test_analysis_workspace_is_order_independent_and_source_runs_are_read_only(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run_a = _make_source_run(tmp_path / "run-a", gene_id="1", clinvar_vcf=clinvar)
    run_b = _make_source_run(tmp_path / "run-b", gene_id="2", clinvar_vcf=clinvar)
    before = {run: _snapshot(run) for run in (run_a, run_b)}
    _stub_derived_builders(monkeypatch)

    first_sources = resolve_source_runs([run_a, run_b], clinvar_vcf=clinvar)
    second_sources = resolve_source_runs([run_b, run_a], clinvar_vcf=clinvar)
    first = build_analysis_inputs(
        first_sources,
        analytics_root=tmp_path / "analytics",
        scientific_config={"test": True},
        calculation_identity=TEST_CALCULATION_IDENTITY,
        code_provenance=TEST_CODE_PROVENANCE,
    )
    second = build_analysis_inputs(
        second_sources,
        analytics_root=tmp_path / "analytics",
        scientific_config={"test": True},
        calculation_identity=TEST_CALCULATION_IDENTITY,
        code_provenance=TEST_CODE_PROVENANCE,
    )

    assert first.analysis_id == second.analysis_id
    assert first.analysis_dir == second.analysis_dir
    changed_runtime = {
        **TEST_CALCULATION_IDENTITY,
        "runtime": {"python": {"version": "different"}},
    }
    changed_workspace = resolve_analysis_workspace(
        first_sources,
        analytics_root=tmp_path / "analytics",
        scientific_config={"test": True},
        calculation_identity=changed_runtime,
    )
    assert changed_workspace.analysis_id != first.analysis_id
    assert first.analysis_dir.is_relative_to(tmp_path / "analytics")
    assert "/calculations/" in first.feature_coverage_tsvs[0].as_posix()
    assert len(resolve_variant_aggregation_source(first.variant_annotation_sources).paths) == 2
    assert all(not (run / "analytics").exists() for run in (run_a, run_b))
    assert {run: _snapshot(run) for run in (run_a, run_b)} == before
    manifest = json.loads(first.analysis_manifest_json.read_text())
    assert manifest["status"] == "ready"
    assert manifest["software"]["code"] == TEST_CODE_PROVENANCE
    assert len(manifest["sources"]) == 2
    assert first.annotation_manifest["gnomad_observation_window"] == {
        "started_at_utc": "2026-03-01T00:00:00+00:00",
        "finished_at_utc": "2026-03-02T00:00:01+00:00",
    }


def test_analysis_input_preparation_is_profiled_before_cache_builds(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=clinvar)
    _stub_derived_builders(monkeypatch)
    sources = resolve_source_runs([run], clinvar_vcf=clinvar)
    workspace = resolve_analysis_workspace(
        sources,
        analytics_root=tmp_path / "analytics",
        scientific_config={"test": True},
        calculation_identity=TEST_CALCULATION_IDENTITY,
    )
    assert not workspace.analytics_root.exists()
    report_path = resolve_report_html(workspace, "report")
    profile_path = workspace.analysis_dir / "performance" / "report.json"
    profile = PerformanceProfile(
        profile_path,
        analysis_dir=workspace.analysis_dir,
        analysis_id=workspace.analysis_id,
        report_path=report_path,
        source_run_dirs=[run],
    )
    assert profile_path.is_file()

    with profile.stage("Prepare analysis inputs"):
        build_analysis_inputs(
            sources,
            analytics_root=tmp_path / "analytics",
            scientific_config={"test": True},
            calculation_identity=TEST_CALCULATION_IDENTITY,
            annotation_support_workers=2,
            workspace=workspace,
            performance_profile=profile,
        )

    payload = json.loads(profile_path.read_text())
    annotation_stage = next(
        stage for stage in payload["stages"] if stage["name"].startswith("Annotation support")
    )
    assert annotation_stage["parent_id"] == payload["stages"][0]["id"]
    assert annotation_stage["metrics"]["partition_completed"] == 2


def test_analysis_preserves_targets_without_orthologs_and_counts_only_aligned_genes(
    tmp_path: Path,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run_a = _make_source_run(
        tmp_path / "run-a", gene_id="1", unaligned_gene_id="3", clinvar_vcf=clinvar,
    )
    run_b = _make_source_run(tmp_path / "run-b", gene_id="2", clinvar_vcf=clinvar)
    before = {run: _snapshot(run) for run in (run_a, run_b)}

    sources = resolve_source_runs([run_a, run_b], clinvar_vcf=clinvar)
    source_a = next(source for source in sources if source.run_dir == run_a)
    assert source_a.target_gene_ids == {"1", "3"}
    assert source_a.requested_gene_ids == {"1", "3"}
    assert source_a.alignment_manifest["gene_ids"] == ["1"]
    combined = run_inputs_module._combined_alignment_manifest(sources)
    assert combined["gene_ids"] == ["1", "2"]
    assert combined["gene_count"] == 2
    assert run_inputs_module._combined_fetch_manifest(sources)["target_gene_count"] == 3
    assert {run: _snapshot(run) for run in (run_a, run_b)} == before


@pytest.mark.parametrize("alignment_gene_ids", [[], ["1", "2"]])
def test_analysis_rejects_missing_or_unexpected_eligible_alignment_genes(
    tmp_path: Path, alignment_gene_ids: list[str],
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(
        tmp_path / "run", gene_id="1", unaligned_gene_id="2",
        clinvar_vcf=clinvar,
    )
    manifest = run / "alignment" / "manifest.json"
    payload = json.loads(manifest.read_text())
    payload["gene_ids"] = alignment_gene_ids
    _json(manifest, payload)
    with pytest.raises(ValueError, match="do not match selected-ortholog genes"):
        run_inputs_module._resolve_source_run(run)


@pytest.mark.parametrize(
    "query_gene_id, message",
    [("2", "unknown target Gene IDs"), ("", "empty query_gene_id")],
)
def test_analysis_rejects_invalid_selected_ortholog_targets(
    tmp_path: Path, query_gene_id: str, message: str,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(
        tmp_path / "run", gene_id="1", clinvar_vcf=clinvar,
    )
    _table(
        run / "fetch" / "orthologs.selected.tsv.gz",
        ["query_gene_id", "ortholog_gene_id", "tax_id"],
        [{"query_gene_id": query_gene_id, "ortholog_gene_id": "o1", "tax_id": "9598"}],
    )
    with pytest.raises(ValueError, match=message):
        run_inputs_module._resolve_source_run(run)


def test_analysis_rejects_overlapping_source_genes(tmp_path: Path) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run_a = _make_source_run(tmp_path / "run-a", gene_id="1", clinvar_vcf=clinvar)
    run_b = _make_source_run(tmp_path / "run-b", gene_id="1", clinvar_vcf=clinvar)

    with pytest.raises(ValueError, match="overlapping accepted Gene IDs"):
        resolve_source_runs([run_a, run_b], clinvar_vcf=clinvar)


def test_analysis_rejects_incompatible_source_contracts(tmp_path: Path) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run_a = _make_source_run(tmp_path / "run-a", gene_id="1", clinvar_vcf=clinvar)
    run_b = _make_source_run(tmp_path / "run-b", gene_id="2", clinvar_vcf=clinvar)
    manifest_path = run_b / "alignment" / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["strategies"] = ["s1", "s2"]
    manifest["strategy_parameters"] = {"s1": {}, "s2": {}}
    _json(manifest_path, manifest)

    with pytest.raises(ValueError, match="contracts differ: strategies"):
        resolve_source_runs([run_a, run_b], clinvar_vcf=clinvar)


def test_analysis_accepts_moved_clinvar_with_identical_contents(tmp_path: Path) -> None:
    original = tmp_path / "original" / "clinvar.vcf.gz"
    original.parent.mkdir()
    original.write_bytes(b"clinvar")
    Path(f"{original}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=original)

    moved = tmp_path / "moved" / "clinvar.vcf.gz"
    moved.parent.mkdir()
    moved.write_bytes(original.read_bytes())
    Path(f"{moved}.tbi").write_bytes(Path(f"{original}.tbi").read_bytes())
    original.unlink()
    Path(f"{original}.tbi").unlink()

    assert resolve_source_runs([run], clinvar_vcf=moved)[0].run_dir == run


def test_analysis_rejects_different_clinvar_contents(tmp_path: Path) -> None:
    original = tmp_path / "original.vcf.gz"
    original.write_bytes(b"clinvar")
    Path(f"{original}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=original)
    different = tmp_path / "different.vcf.gz"
    different.write_bytes(b"different")
    Path(f"{different}.tbi").write_bytes(b"index")

    with pytest.raises(ValueError, match="different ClinVar contents"):
        resolve_source_runs([run], clinvar_vcf=different)


def test_analysis_rejects_previous_annotation_schema(tmp_path: Path) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=clinvar)
    manifest_path = run / "annotation" / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["schema"] = "normalized_annotation_evidence_v4"
    _json(manifest_path, manifest)

    with pytest.raises(ValueError, match="Unsupported pipeline annotation contract"):
        resolve_source_runs([run], clinvar_vcf=clinvar)


def test_analysis_rejects_previous_root_manifest_schema(tmp_path: Path) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=clinvar)
    manifest_path = run / "run_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["schema_version"] = 2
    _json(manifest_path, manifest)

    with pytest.raises(ValueError, match="Unsupported run manifest schema"):
        resolve_source_runs([run], clinvar_vcf=clinvar)


@pytest.mark.parametrize("af_a,af_b", [
    ("0.01", "0.02"),
    ("1.2218068079075337e-05", "1.221807e-05"),
    ("1.22181e-05", "1.22182e-05"),
])
def test_analysis_rejects_conflicting_shared_allele_evidence(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    af_a: str,
    af_b: str,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run_a = _make_source_run(
        tmp_path / "run-a",
        gene_id="1",
        clinvar_vcf=clinvar,
        variant_key="1:100:A>G",
        gnomad_af=af_a,
    )
    run_b = _make_source_run(
        tmp_path / "run-b",
        gene_id="2",
        clinvar_vcf=clinvar,
        variant_key="1:100:A>G",
        gnomad_af=af_b,
    )
    _stub_derived_builders(monkeypatch)
    sources = resolve_source_runs([run_a, run_b], clinvar_vcf=clinvar)

    with pytest.raises(ValueError, match="disagree on successful allele-level"):
        build_analysis_inputs(
            sources,
            analytics_root=tmp_path / "analytics",
            scientific_config={"test": True},
            calculation_identity=TEST_CALCULATION_IDENTITY,
        )


@pytest.mark.parametrize("precise,rounded", [
    ("1.2218068079075337e-05", "1.22181e-05"),
    ("5.110841372260908e-05", "5.11084e-05"),
    ("6.36634495403499e-06", "6.36634e-06"),
    ("6.388878240758487e-06", "6.38888e-06"),
])
@pytest.mark.parametrize("reverse", [False, True])
def test_analysis_reconciles_pipeline_af_rounding(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
    precise: str, rounded: str, reverse: bool,
) -> None:
    import duckdb
    from analytics.io.allele_evidence import materialize_allele_evidence
    from analytics.io.variant_source import resolve_variant_table_source, variant_source_sql

    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    values = [precise, rounded, ""]
    if reverse:
        values.reverse()
    runs = [
        _make_source_run(tmp_path / f"run-{i}", gene_id=str(i),
                         clinvar_vcf=clinvar, variant_key="1:100:A>G", gnomad_af=af)
        for i, af in enumerate(values, 1)
    ]
    before = {run: _snapshot(run) for run in runs}
    _stub_derived_builders(monkeypatch)
    inputs = build_analysis_inputs(
        resolve_source_runs(runs, clinvar_vcf=clinvar),
        analytics_root=tmp_path / "analytics", scientific_config={"test": True},
        calculation_identity=TEST_CALCULATION_IDENTITY,
    )
    source = resolve_variant_table_source(
        inputs.variant_annotation_sources, required_columns={"variant_key", "gnomad_af"},
    )
    with duckdb.connect() as connection:
        connection.execute(f"CREATE VIEW source_rows AS SELECT * FROM {variant_source_sql(source)}")
        materialize_allele_evidence(connection, relation="source_rows", key="variant_key",
                                    fields=("gnomad_af",))
        assert connection.execute(
            "SELECT gnomad_af, gnomad_af_value FROM allele_evidence"
        ).fetchone() == (precise, float(precise))
    assert {run: _snapshot(run) for run in runs} == before


def test_analysis_root_must_be_outside_source_run(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=clinvar)
    _stub_derived_builders(monkeypatch)
    sources = resolve_source_runs([run], clinvar_vcf=clinvar)

    with pytest.raises(ValueError, match="outside every immutable source run"):
        build_analysis_inputs(
            sources,
            analytics_root=run / "analytics",
            scientific_config={"test": True},
            calculation_identity=TEST_CALCULATION_IDENTITY,
        )

    assert not (run / "analytics").exists()


def test_analysis_has_no_legacy_variant_fallback(tmp_path: Path) -> None:
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"clinvar")
    Path(f"{clinvar}.tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "run", gene_id="1", clinvar_vcf=clinvar)
    (run / "annotation" / "variant_annotations" / "manifest.json").unlink()
    legacy = run / "analytics" / "variant_annotations.tsv.gz"
    _table(legacy, VARIANT_FIELDS, [])

    with pytest.raises(FileNotFoundError, match="dataset manifest"):
        resolve_source_runs([run], clinvar_vcf=clinvar)
