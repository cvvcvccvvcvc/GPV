from __future__ import annotations

import copy
import gzip
import json
from dataclasses import replace
from pathlib import Path

import duckdb
import pytest

from analytics.io.reannotation import prepare_repaired_source
from analytics.io.run_inputs import resolve_source_runs
from analytics.io.variant_source import resolve_variant_table_source, variant_source_sql, variant_sources_by_partition
from genomics.gnomad_cache import GnomadRegionCache
from provenance.evidence_inventory import EVIDENCE_SCOPES, inventory_file_descriptor, write_evidence_inventory
from reannotation.archive import INPUT_FILES, download_snapshot, source_from_archive, upload_snapshot
from reannotation.runner import run_reannotation
from reannotation.store import digest, empty_state, load_snapshot, publish, write_fragment
from run_archiving.archive import archive_run
from test_analysis_inputs import _make_source_run, _table
from test_run_archiving import LocalRemote

WINDOW = {"started_at_utc": "2026-10-16T00:00:00+00:00", "finished_at_utc": "2026-10-16T00:00:01+00:00"}
PROVENANCE = {"git_commit": "b" * 40, "git_dirty": False}


def record(pos=2, af=0.01):
    return {"chrom": "1", "pos": pos, "ref": "A", "alt": "G", "variant_id": f"1-{pos}-A-G",
            "exome": {"af": af}, "genome": None, "joint": None, "consequence": "missense_variant"}


class TrackingRemote(LocalRemote):
    def __init__(self, root):
        super().__init__(root)
        self.downloads = []
        self.uploads = []

    def download_file(self, source, destination):
        self.downloads.append(source)
        return super().download_file(source, destination)

    def copy_file(self, source, destination):
        self.uploads.append(destination)
        return super().copy_file(source, destination)


@pytest.fixture
def archived(tmp_path):
    clinvar = tmp_path / "clinvar.vcf.gz"
    clinvar.write_bytes(b"reference")
    Path(str(clinvar) + ".tbi").write_bytes(b"index")
    run = _make_source_run(tmp_path / "batch_001", gene_id="1", clinvar_vcf=clinvar, variant_key="1:2:A>G")
    with gzip.open(run / "fetch/sequences/targets/1.fa.gz", "wt") as handle:
        handle.write(">1\nAAAAAAAAAA\n")
    _table(run / "annotation/failures.tsv.gz", ["source", "scope", "chrom", "start", "end"],
           [{"source": "gnomad", "scope": "region", "chrom": "1", "start": 1, "end": 50000}])
    inventory = run / "evidence_inventory.json"
    write_evidence_inventory(inventory, {scope: run / scope for scope in EVIDENCE_SCOPES})
    root = json.loads((run / "run_manifest.json").read_text())
    root.update(exit_status=0, completed_at="2026-10-16T00:00:00Z")
    root["evidence_inventory"] = inventory_file_descriptor(inventory)
    (run / "run_manifest.json").write_text(json.dumps(root))
    remote = TrackingRemote(tmp_path / "remote")
    archive_run(remote, run_dir=run, remote_root="drive:GAPH")
    remote.uploads.clear()
    workspace = tmp_path / "metadata"
    workspace.mkdir()
    binding = source_from_archive(remote, "drive:GAPH", "batch_001", workspace / "batch_001", 1024**3)
    source = resolve_source_runs([run], clinvar_vcf=clinvar)[0]
    return remote, binding, source


def make_snapshot(root, binding, observations):
    state = empty_state()
    state["sources"]["batch_001"] = binding
    if observations:
        write_fragment(root, observations, state)
    return state, publish(root, state, PROVENANCE)


def repaired_row(source, snapshot, tmp_path):
    repaired = prepare_repaired_source(source, snapshot, tmp_path / "analytics")
    variants = resolve_variant_table_source(repaired.variant_annotations_source, required_columns={"variant_key"})
    with duckdb.connect() as con:
        row = con.sql(f"SELECT gnomad_af,gnomad_lookup_status FROM {variant_source_sql(variants)}").fetchone()
    return row, variants


def test_archive_planning_downloads_only_small_inputs(archived):
    remote, binding, source = archived
    assert {x.split('/data/')[1] for x in remote.downloads if '/data/' in x} == set(INPUT_FILES)
    assert binding["tiles"] == ["1:1:25000", "1:25001:50000", "1:50001:75000"]
    assert source.run_dir.exists()


def test_three_versions_overlay_without_copying_or_changing_sources(tmp_path, archived):
    remote, binding, source = archived
    before = {str(p): digest(p) for p in source.run_dir.rglob('*') if p.is_file()}
    root = tmp_path / "supplement"
    state, v1 = make_snapshot(root, binding, {})
    assert repaired_row(source, v1, tmp_path)[0] == ("", "")
    write_fragment(root, {binding["tiles"][0]: ([record()], WINDOW)}, state)
    v2 = publish(root, state, PROVENANCE)
    row, table2 = repaired_row(source, v2, tmp_path)
    assert row == ("0.01", "found")
    first_objects = set(load_snapshot(v2)["objects"])
    write_fragment(root, {key: ([], WINDOW) for key in binding["tiles"][1:]}, state)
    v3 = publish(root, state, PROVENANCE)
    assert load_snapshot(v3)["complete"]
    assert first_objects <= load_snapshot(v3)["objects"].keys()
    assert len(list((root / "objects").glob('*.parquet'))) == 2
    assert repaired_row(source, v1, tmp_path)[0] == ("", "")
    assert repaired_row(source, v2, tmp_path)[0] == ("0.01", "found")
    assert repaired_row(source, v3, tmp_path)[0] == ("0.01", "found")
    assert variant_sources_by_partition(table2, ["partition_000001"])["partition_000001"].identity["supplement"] == v2.stem
    assert before == {str(p): digest(p) for p in source.run_dir.rglob('*') if p.is_file()}
    for snap in (v1, v2, v3):
        upload_snapshot(remote, snap, "drive:GAPH/reannotation")
    assert len([x for x in remote.uploads if '/objects/' in x]) == 2
    assert '/snapshots/' in remote.uploads[-1]
    downloaded = download_snapshot(remote, "drive:GAPH/reannotation", v3.stem, tmp_path / 'download')
    assert load_snapshot(downloaded) == load_snapshot(v3)


def test_empty_response_only_resolves_fully_covered_region(tmp_path, archived):
    _, binding, source = archived
    state, partial = make_snapshot(tmp_path / 'store', binding, {binding['tiles'][0]: ([], WINDOW)})
    assert repaired_row(source, partial, tmp_path)[0] == ('', '')
    write_fragment(tmp_path / 'store', {key: ([], WINDOW) for key in binding['tiles'][1:]}, state)
    complete = publish(tmp_path / 'store', state, PROVENANCE)
    assert repaired_row(source, complete, tmp_path)[0] == ('', 'not_found')


@pytest.mark.parametrize('reverse', [False, True])
def test_real_equivalent_deletions_retain_presence_without_choosing_af(tmp_path, archived, reverse):
    from analytics.io.reannotation import CONFLICTS_FILENAME
    from genomics.variants import normalize_vcf_key_for_context

    _, binding, source = archived
    case = json.loads((Path(__file__).parent / 'fixtures/gnomad_af_conflict.json').read_text())
    context = {'begin': case['begin'], 'seq': case['sequence']}
    records = [{**r, 'joint': {'an': r['an'], 'ac': r['ac']}, 'consequence': 'intron_variant'}
               for r in case['records']]
    keys = [f"{r['chrom']}:{r['pos']}:{r['ref']}>{r['alt']}" for r in records]
    normalized = [normalize_vcf_key_for_context(context, r['chrom'], r['pos'], r['ref'], r['alt']) for r in records]
    assert normalized[0] == normalized[1] and normalized[0][1] == 'ok'
    genes = tmp_path / 'genes.tsv.gz'
    targets = tmp_path / 'targets'
    targets.mkdir()
    _table(genes, ['gene_id', 'genomic_accession', 'chromosome', 'begin', 'end'],
           [{'gene_id': '1', 'genomic_accession': 'NC_000021.9', 'chromosome': '21',
             'begin': case['begin'], 'end': case['begin'] + len(case['sequence']) - 1}])
    with gzip.open(targets / '1.fa.gz', 'wt') as handle:
        handle.write('>1\n' + case['sequence'] + '\n')
    base = tmp_path / 'variants.tsv.gz'
    fields = ['variant_key', 'lookup_status', 'gnomad_af', 'gnomad_af_source', 'gnomad_csq']
    _table(base, fields, [dict(zip(fields, [key, 'ok', '', '', ''])) for key in keys] +
           [dict(zip(fields, [keys[0], 'ok', '0.3', 'original', 'original']))])
    source = replace(source, genes_tsv=genes, target_sequences_dir=targets, variant_annotations_source=base)
    binding = {**binding, 'regions': [['21', case['begin'], case['begin'] + len(case['sequence'])]],
               'tiles': ['21:45900001:45925000']}
    _, snapshot = make_snapshot(tmp_path / 'store', binding,
                               {binding['tiles'][0]: (records[::-1] if reverse else records, WINDOW)})
    before = digest(base)
    repaired = prepare_repaired_source(source, snapshot, tmp_path / 'views')
    variants = resolve_variant_table_source(repaired.variant_annotations_source, required_columns={'variant_key'})
    with duckdb.connect() as con:
        rows = con.sql(f'SELECT gnomad_af,gnomad_af_source,gnomad_lookup_status FROM {variant_source_sql(variants)}').fetchall()
        assert sorted(rows) == [('', '', 'found'), ('', '', 'found'), ('0.3', 'original', '')]
        evidence = con.read_parquet(str(repaired.variant_annotations_source.parent / CONFLICTS_FILENAME)).df()
        assert set(evidence.source_variant_key) == set(keys)
        assert set(evidence.gnomad_af.astype(float)) == {227 / 153504, 84 / 105556}
        assert set(evidence.reason) == {'af_conflict'}
    assert digest(base) == before
    assert prepare_repaired_source(source, snapshot, tmp_path / 'views') == repaired


def test_conflict_evidence_survives_preparation_and_discard(tmp_path, archived, monkeypatch):
    import shutil
    from analytics.io import archive_sources
    from analytics.io.artifacts import content_identity
    from analytics.io.prepared_dataset import preserve_prepared_dataset, load_prepared_dataset
    from analytics.io.reannotation import CONFLICTS_FILENAME, preserve_supplement_conflicts

    _, binding, source = archived
    _, snapshot = make_snapshot(tmp_path / 'store', binding,
                               {binding['tiles'][0]: ([record(), record(af=0.02)], WINDOW)})
    monkeypatch.setattr(archive_sources, 'resolve_alignment_aggregate_paths', lambda *a, **kw: None)
    monkeypatch.setattr(archive_sources, 'resolve_taxonomy_summary_path', lambda *a, **kw: None)
    def support(*args, analytics_dir, **kwargs):
        _table(analytics_dir / 'annotation_support/variant_strategy_support.tsv.gz',
               ['variant_key'], [{'variant_key': '1:2:A>G'}])
        (analytics_dir / 'annotation_support/manifest.json').write_text(
            json.dumps({'variant_strategy_support': {'row_count': 1}})
        )
    monkeypatch.setattr(archive_sources, 'resolve_annotation_support_paths', support)
    analytics_root = tmp_path / 'report'
    source_root = analytics_root / 'work/gdrive/calculation'
    pack = source_root / binding['archive_tree_sha256'] / 'prepared/batch_001'
    archive_sources.prepare_source_pack(source, pack, workers=1, gnomad_reannotation=snapshot)
    assert not (pack / 'repair').exists()
    diagnostic = pack / 'derived' / CONFLICTS_FILENAME
    before = digest(diagnostic)
    prepared = replace(source, run_dir=pack, prepared_cache_dir=pack / 'derived',
                       variant_annotations_source=pack / 'variant_rows/manifest.json')
    summaries = preserve_supplement_conflicts([prepared], tmp_path / 'analysis')
    assert summaries[0]['Conflicting lookup keys'] == 1
    assert summaries[0]['Observations'] == 2
    receipt = archive_sources.source_payload(source)
    receipt.update(schema=archive_sources.PACK_SCHEMA, preparation_version=archive_sources.PREPARATION_VERSION,
                   archive_tree_sha256=binding['archive_tree_sha256'], archive_uri='drive:GAPH/runs/batch_001',
                   outputs={str(p.relative_to(pack)): {**content_identity(p), 'mtime_ns': p.stat().st_mtime_ns}
                            for p in pack.rglob('*') if p.is_file()})
    (pack / 'prepared_source.json').write_text(json.dumps(receipt))
    profile = tmp_path / 'profile.json'
    profile.write_text(json.dumps({'command': ['--analytics-root', str(analytics_root), '--cache-policy', 'discard',
                                               '--gdrive-root', 'drive:GAPH', '--gdrive-run-id', 'batch_001',
                                               '--gnomad-reannotation', str(snapshot)]}))
    dataset = preserve_prepared_dataset(source_root, tmp_path / 'dataset', profile, 'a' * 40)
    shutil.rmtree(pack)
    assert digest(Path(summaries[0]['Evidence'])) == before
    loaded, supplement_id = load_prepared_dataset(dataset)
    assert supplement_id == snapshot.stem
    assert loaded[0].source_id == source.source_id
    assert digest(loaded[0].prepared_cache_dir / CONFLICTS_FILENAME) == before


@pytest.mark.parametrize('observations,expected', [({}, 'lookup_failed'),
    ({'1:1:25000': ([record()], WINDOW)}, 'found'),
    ({'1:1:25000': ([record(), record(af=0.02)], WINDOW)}, 'found'),
    ({'1:1:25000': ([record(), record(5), record(5, af=0.02)], WINDOW)}, 'found'),
    ({key: ([], WINDOW) for key in ['1:1:25000', '1:25001:50000', '1:50001:75000']}, 'not_found')])
def test_summary_and_filtering_match_raw_and_materialized_supplements(tmp_path, archived, observations, expected):
    from analytics.analyses.variant_summary_aggregation import aggregate_variant_groups, resolve_variant_aggregation_source
    from analytics.analyses.basic_filtering import build_or_load_filter_score_store
    from analytics.io.archive_sources import prepare_variant_parquet
    _, binding, source = archived
    _, snap = make_snapshot(tmp_path / 'store', binding, observations)
    repaired = prepare_repaired_source(source, snap, tmp_path / 'views')
    prepared = tmp_path / 'prepared'
    prepare_variant_parquet(repaired, prepared)
    support = tmp_path / 'support.tsv.gz'
    _table(support, ['variant_key', 'gene_id', 'strategy', 'alt_support_ortholog_count', 'human_lineage_depth', 'snv_indel_clearance_bp', 'ortholog_support_profile'],
           [{'variant_key': '1:2:A>G', 'gene_id':'1', 'strategy': 's1', 'alt_support_ortholog_count': 2, 'human_lineage_depth': 0, 'snv_indel_clearance_bp': 500, 'ortholog_support_profile': '0:500:2'}])
    for index, path in enumerate([source.variant_annotations_source, repaired.variant_annotations_source, prepared / 'manifest.json']):
        status = 'lookup_failed' if index == 0 else expected
        result = aggregate_variant_groups(resolve_variant_aggregation_source(path),
                    annotation_failures_path=source.annotation_failures_tsv, threads=1)
        assert result.global_groups['gnomad_status'].tolist() == [status]
        records = observations.get('1:1:25000', ([],))[0]
        if len([r for r in records if r['pos'] == 2]) > 1:
            assert result.gnomad_af_summary.empty
        scores, _, _ = build_or_load_filter_score_store(variant_annotations_source=path,
            variant_strategy_support_source=support, annotation_failures_tsv=source.annotation_failures_tsv,
            analytics_dir=tmp_path / f'filter{index}', strategies=['s1'],
            genes_tsv=source.genes_tsv, target_features_tsv=source.target_features_tsv)
        with duckdb.connect() as con:
            assert set(con.read_parquet(str(scores)).df()['gnomad_status']) == {status}
        from analytics.analyses.candidate_conservation_aggregation import build_candidate_allele_store
        store = build_candidate_allele_store(variant_annotations_source=path, strategies=['s1'],
                    annotation_failures_path=source.annotation_failures_tsv, temp_dir=tmp_path / 'candidate')
        try:
            groups = store.group_counts()
            assert groups['gnomad_status'].tolist() == ([] if status == 'lookup_failed' else [status])
        finally:
            store.close()


def test_failed_upload_does_not_publish_snapshot_and_resume_reuses_objects(tmp_path, archived, monkeypatch):
    remote, binding, _ = archived
    _, snap = make_snapshot(tmp_path / 'store', binding, {binding['tiles'][0]: ([record()], WINDOW)})
    original = remote.verify_checksum
    def fail(*args, **kwargs):
        raise RuntimeError('Drive temporarily unavailable')
    monkeypatch.setattr(remote, 'verify_checksum', fail)
    with pytest.raises(RuntimeError, match='Drive'):
        upload_snapshot(remote, snap, 'drive:GAPH/supplement')
    assert not any('/snapshots/' in x for x in remote.uploads)
    monkeypatch.setattr(remote, 'verify_checksum', original)
    upload_snapshot(remote, snap, 'drive:GAPH/supplement')
    assert remote.uploads[-1].endswith(snap.name)


def test_snapshot_corruption_and_wrong_binding_are_rejected(tmp_path, archived):
    _, binding, source = archived
    wrong = copy.deepcopy(binding)
    wrong['root_manifest_sha256'] = '0' * 64
    _, bad = make_snapshot(tmp_path / 'wrong', wrong, {})
    with pytest.raises(ValueError, match='bind source'):
        prepare_repaired_source(source, bad, tmp_path / 'analytics')
    _, good = make_snapshot(tmp_path / 'store', binding, {binding['tiles'][0]: ([record()], WINDOW)})
    value = load_snapshot(good)
    obj = good.parent.parent / next(iter(value['objects'].values()))['path']
    obj.write_bytes(b'broken')
    with pytest.raises(ValueError, match='changed'):
        load_snapshot(good)


def test_resume_fetches_only_remaining_tiles_and_refresh_replaces_one(tmp_path, archived, monkeypatch):
    remote, binding, _ = archived
    calls = []
    def fetch(chrom, start, end, **kwargs):
        calls.append(start)
        return [record()] if start == 1 else []
    cache = GnomadRegionCache(tmp_path / 'cache', fetcher=fetch)
    options = dict(root=tmp_path / 'store', archive_root='drive:GAPH', output_remote='drive:GAPH/supplement',
                   run_ids=['batch_001'], client=remote, cache=cache, provenance=PROVENANCE)
    first = run_reannotation(**options, max_fetch_tiles=1)
    assert not load_snapshot(first)['complete']
    second = run_reannotation(**options)
    assert load_snapshot(second)['complete']
    assert calls == [1, 25001, 50001]
    run_reannotation(**options)
    assert calls == [1, 25001, 50001]
    from reannotation import runner
    monkeypatch.setattr(runner, 'GnomadRegionCache', lambda path: GnomadRegionCache(path, fetcher=fetch))
    third = run_reannotation(**options, parent=second, refresh=['1:1-10'])
    assert calls == [1, 25001, 50001, 1]
    assert load_snapshot(third)['complete']
    assert load_snapshot(second)['complete']


def test_pipeline_retries_pending_tile_without_refetching_success(tmp_path, monkeypatch):
    from genomics import gnomad_cache
    calls = []
    def fetch(chrom, start, end, **kwargs):
        calls.append(start)
        if start == 25001 and calls.count(start) == 1:
            raise TimeoutError('temporary')
        return []
    monkeypatch.setattr(gnomad_cache.time, 'sleep', lambda _: None)
    cache = GnomadRegionCache(tmp_path / 'cache', fetcher=fetch, group_attempts=1, max_attempts=1)
    assert cache.fetch_region_complete('1', 1, 50000) == []
    assert calls == [1, 25001, 25001]


def test_focused_resume_preserves_complete_unselected_batches(tmp_path, archived):
    remote, binding, _ = archived
    root = tmp_path / 'store'
    state, _ = make_snapshot(root, binding, {binding['tiles'][0]:([record()],WINDOW)})
    state['sources']['batch_002'] = {**binding, 'run_id':'batch_002', 'tiles':[binding['tiles'][0]]}
    parent = publish(root,state,PROVENANCE)
    calls = []
    def fetch(chrom,start,end,**kwargs):
        calls.append(start)
        return []
    remote.downloads.clear()
    result = run_reannotation(root=root,archive_root='drive:GAPH',output_remote=None,
        run_ids=['batch_001'],client=remote,cache=GnomadRegionCache(tmp_path/'cache',fetcher=fetch),
        provenance=PROVENANCE,parent=parent)
    value = load_snapshot(result)
    assert value['complete'] and len(value['sources']) == 2
    assert value['tiles'][binding['tiles'][0]] == state['tiles'][binding['tiles'][0]]
    assert calls == [25001,50001]
    assert all('/batch_001/' in name for name in remote.downloads)
    state['sources']['batch_002']['tiles'] = ['1:75001:100000']
    missing = publish(root,state,PROVENANCE)
    with pytest.raises(ValueError,match='every pending tile'):
        run_reannotation(root=root,archive_root='drive:GAPH',output_remote=None,
            run_ids=['batch_001'],client=remote,cache=GnomadRegionCache(tmp_path/'cache',fetcher=fetch),
            provenance=PROVENANCE,parent=missing)


def test_shared_pacing_and_retry_after(tmp_path, monkeypatch):
    from genomics import gnomad_transport as transport
    monkeypatch.setenv('GAPH_GNOMAD_RATE_STATE', str(tmp_path / 'pacing.json'))
    clock = [1000.0]
    monkeypatch.setattr(transport.time, 'time', lambda: clock[0])
    monkeypatch.setattr(transport.time, 'sleep', lambda delay: clock.__setitem__(0, clock[0] + delay))
    transport.wait_for_request_slot()
    transport.wait_for_request_slot()
    assert clock[0] == 1007.5
    transport.defer_requests('120')
    transport.wait_for_request_slot()
    assert clock[0] == 1127.5
