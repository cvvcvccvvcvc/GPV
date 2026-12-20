from __future__ import annotations

import base64
import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import pytest

from analytics.analyses.basic_filtering import (
    _filter_score_connection,
    _filter_score_histograms,
    _resolve_filter_sources,
    _stream_filter_data,
    build_or_load_filter_score_store,
    candidate_curves_from_histograms,
    read_filter_score_histograms,
)
from analytics.analyses.joint_filters import JointFilterGrid
from analytics.reporting.clinical_filter_data import union_filter_data


def test_joint_filters_keep_support_within_one_gene_and_strategy():
    # Each row represents one strategy's exact supporters of the allele in its target gene.
    strong, weak = "2:500:3", "2:500:1"
    profiles = [
        [["2:0:3;1:500:3", strong]],  # Clade and distance would match different supporters.
        [[strong, weak, weak]],  # Only one strategy qualifies.
        [[strong], [None, strong]],  # Each strategy qualifies in a different gene.
        [[strong, strong]],
        [[strong, strong], [strong, strong]],  # Both genes pass; one allele.
    ]
    calls = pd.DataFrame([
        (f"1:{allele}:A>G", str(gene), str(strategy), "snv", "all", "all", "found", profile)
        for allele, allele_profiles in enumerate(profiles, start=1)
        for gene, gene_profiles in enumerate(allele_profiles, start=1)
        for strategy, profile in enumerate(gene_profiles, start=1) if profile is not None
    ], columns=["variant_key", "gene_id", "strategy", "variant_type", "target_context", "consequence",
                "gnomad_status", "ortholog_support_profile"])
    grid = JointFilterGrid(3)
    with duckdb.connect() as db:
        db.register("calls_by_gene", calls)
        grid.add(db, "calls_by_gene", excluded_strategy="'excluded'")
    payload = grid.payload()
    raw = gzip.decompress(base64.b64decode(payload["cohorts"]["union|snv|all|all"]))
    counts = np.frombuffer(raw, "<f8").reshape(*map(len, payload["axes"]), 3)
    thresholds = [[3, 2, 2, 5], [3, 2, 2, 0], [3, 2, 1, 5], [3, 1, 2, 5]]
    expected = [2, 3, 3, 5]
    for selected, retained in zip(thresholds, expected, strict=True):
        assert counts[tuple(axis.index(value) for axis, value in zip(payload["axes"], selected))].tolist() == [retained, 0, 0]

    if not shutil.which("node"):
        return
    keys = calls.variant_key.drop_duplicates()
    background = pd.DataFrame(dict(variant_key=keys, gene_ids="1|2", variant_subtype="snv",
                                   target_context="all", consequence_mask=0, label_class="pathogenic", phyloP100way=0.0))
    packed = union_filter_data(background, calls.assign(vep_status="missing", vep_consequence_terms=""), {"1", "2"}, set(keys))
    rows = gzip.decompress(base64.b64decode(packed)).decode()
    js = (Path("analytics/reporting/support_filters.js").read_text() + "\n"
          + Path("analytics/reporting/clinical_models.js").read_text())
    output = subprocess.run(["node", "-e", js + f"\nconst rows = {rows}; const thresholds = {json.dumps(thresholds)};\n" +
                            "console.log(JSON.stringify(thresholds.map(t => ClinicalModels.calculate(rows, "
                            "{type:'snv', context:'all', mask:0, thresholds:t, mode:'unadjusted'}).row.pathogenic_observed)));"],
                            check=True, text=True, capture_output=True)
    assert json.loads(output.stdout) == expected
    config = {"variants": [{"key": key, "type": "snv"} for key in keys],
              "calls": [[r.variant_key, r.gene_id, r.strategy,
                         [[int(value) for value in bucket.split(":")] for bucket in r.ortholog_support_profile.split(";")]]
                        for r in calls.itertuples(index=False)], "excludedStrategy": "excluded"}
    script = Path("analytics/reporting/pathogenic_variants.js").read_text()
    output = subprocess.run(["node", "-e", js + "\nconst document={addEventListener(){}};\n" + script +
                            f"\nconst config = {json.dumps(config)}; const thresholds = {json.dumps(thresholds)};\n" +
                            "console.log(JSON.stringify(thresholds.map(([orthologMin,strategyMin,depth,radius]) => "
                            "PathogenicView.select(config,{view:'union',type:'snv',orthologMin,strategyMin,depth,radius}).length)));"],
                            check=True, text=True, capture_output=True)
    assert json.loads(output.stdout) == expected


def _write_gzip(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    if "alt_support_ortholog_count" in fields and "ortholog_support_profile" not in fields:
        fields = [*fields, "ortholog_support_profile"]
        rows = [
            {**row, "ortholog_support_profile": (
                f"{row['human_lineage_depth']}:{row['snv_indel_clearance_bp'] or 0}:{row['alt_support_ortholog_count']}"
            )}
            for row in rows
        ]
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_filter_score_store_and_candidate_curves_are_allele_level(tmp_path: Path, references) -> None:
    annotations = tmp_path / "variant_annotations.tsv.gz"
    annotation_fields = [
        "variant_key",
        "gene_id",
        "event_type",
        "lookup_status",
        "strategies",
        "gnomad_af",
        "vep_status",
        "vep_primary_consequence",
        "vep_consequence_terms",
    ]
    _write_gzip(
        annotations,
        [
            {
                "variant_key": "1:10:A>G",
                "gene_id": "1",
                "event_type": "snv",
                "lookup_status": "ok",
                "strategies": "s1,s2",
                "gnomad_af": "0.01",
                "vep_status": "ok",
                "vep_primary_consequence": "missense_variant",
                "vep_consequence_terms": "missense_variant",
            },
            {
                "variant_key": "1:10000020:C>T",
                "gene_id": "1",
                "event_type": "snv",
                "lookup_status": "ok",
                "strategies": "s1",
                "gnomad_af": "",
                "vep_status": "ok",
                "vep_primary_consequence": "missense_variant",
                "vep_consequence_terms": "missense_variant",
            },
        ],
        annotation_fields,
    )
    with gzip.open(annotations, "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    rows.append({**rows[0], "gene_id": "2"})
    _write_gzip(annotations, rows, annotation_fields)
    support = tmp_path / "variant_strategy_support.tsv.gz"
    support_fields = [
        "variant_key",
        "gene_id",
        "strategy",
        "alt_support_ortholog_count",
        "human_lineage_depth",
        "snv_indel_clearance_bp",
    ]
    _write_gzip(
        support,
        [
            {
                "variant_key": "1:10:A>G",
                "gene_id": "1",
                "strategy": "s1",
                "alt_support_ortholog_count": 3,
                "human_lineage_depth": 0,
                "snv_indel_clearance_bp": 500,

            },
            {
                "variant_key": "1:10:A>G",
                "gene_id": "1",
                "strategy": "s2",
                "alt_support_ortholog_count": 2,
                "human_lineage_depth": 0,
                "snv_indel_clearance_bp": 500,

            },
            {
                "variant_key": "1:10:A>G",
                "gene_id": "2",
                "strategy": "s1",
                "alt_support_ortholog_count": 2,
                "human_lineage_depth": 0,
                "snv_indel_clearance_bp": 500,

            },
            {
                "variant_key": "1:10000020:C>T",
                "gene_id": "1",
                "strategy": "s1",
                "alt_support_ortholog_count": 1,
                "human_lineage_depth": 0,
                "snv_indel_clearance_bp": 500,

            },
        ],
        support_fields,
    )
    failures = tmp_path / "failures.tsv.gz"
    _write_gzip(
        failures,
        [],
        ["source", "scope", "chrom", "start", "end", "failure_type", "message"],
    )

    score_path, _manifest, cache_hit = build_or_load_filter_score_store(
        variant_annotations_source=annotations,
        variant_strategy_support_source=support,
        annotation_failures_tsv=failures,
        analytics_dir=tmp_path / "analytics",
        strategies=["s1", "s2"],
        **references,
    )
    all_curves = candidate_curves_from_histograms(read_filter_score_histograms(score_path))
    curves = all_curves[all_curves.target_context.eq("all") & all_curves.consequence.eq("all")]

    assert cache_hit is False
    strategy_curve = curves[
        curves["strategy"].eq("s1")
        & curves["variant_type"].eq("snv")
        & curves["filter_key"].eq("strategy")
    ].set_index("threshold")
    assert strategy_curve.loc[1, "retained_variant_count"] == 2
    assert strategy_curve.loc[2, "retained_variant_count"] == 1
    assert strategy_curve.loc[2, "gnomad_found_fraction"] == 1.0
    union = curves[curves["strategy"].eq("union") & curves["filter_key"].eq("ortholog")]
    assert union.set_index("threshold").loc[1, "total_variant_count"] == 2
    assert union.set_index("threshold").loc[3, "retained_variant_count"] == 1
    assert union.set_index("threshold").loc[4, "retained_variant_count"] == 0
    source, support_source = _resolve_filter_sources(annotations, support)
    with _filter_score_connection(
        source=source, support=support_source,
        annotation_failures_tsv=failures, temp_dir=tmp_path, **references,
    ) as connection:
        streamed_curves = candidate_curves_from_histograms(
            _filter_score_histograms(connection, "filter_scores")
        )
    pd.testing.assert_frame_equal(streamed_curves, all_curves)
    from analytics.io.variant_blocks import prepare_parquet_dataset
    from analytics.io.variant_source import resolve_variant_table_source
    annotation_pack, support_pack = tmp_path / "annotation_pack", tmp_path / "support_pack"
    for input_path, output in ((annotations, annotation_pack), (support, support_pack)):
        prepare_parquet_dataset(
            resolve_variant_table_source(input_path, required_columns={"variant_key"}), output, input_path.name,
        )
    histograms = _stream_filter_data(
        variant_annotations_source=annotation_pack / "manifest.json",
        variant_strategy_support_source=support_pack / "manifest.json",
        annotation_failures_tsv=failures, analytics_dir=tmp_path / "streamed", **references,
    )
    pd.testing.assert_frame_equal(candidate_curves_from_histograms(histograms), all_curves)
    local_histograms = _stream_filter_data(
        variant_annotations_source=annotations, variant_strategy_support_source=support,
        annotation_failures_tsv=failures,
        analytics_dir=tmp_path / "streamed_local", **references,
    )
    pd.testing.assert_frame_equal(local_histograms, histograms)


@pytest.fixture
def references(tmp_path):
    genes, features = tmp_path / "genes.tsv.gz", tmp_path / "features.tsv.gz"
    _write_gzip(genes, [{"gene_id": str(gene), "begin": 1} for gene in (1, 2)], ["gene_id", "begin"])
    _write_gzip(features, [
        {"gene_id": str(gene), "feature_type": kind, "target_start0": start, "target_end0": end}
        for gene in (1, 2)
        for kind, start, end in [("gene", 0, 20000000),
                                 ("cds", 0 if gene == 1 else 100, 100 if gene == 1 else 300),
                                 ("intron", 100 if gene == 1 else 0, 20000000 if gene == 1 else 100)]
    ], ["gene_id", "feature_type", "target_start0", "target_end0"])
    return dict(genes_tsv=genes, target_features_tsv=features)


def test_scoped_support_does_not_borrow_other_gene_or_consequence(tmp_path, references):
    annotations, support, failures = [tmp_path / name for name in ("annotations.tsv.gz", "support.tsv.gz", "failures.tsv.gz")]
    _write_gzip(annotations, [
        dict(variant_key=key, gene_id=gene, event_type="snv", lookup_status="ok", gnomad_af=af,
             vep_status=status, vep_consequence_terms=terms)
        for key, gene, af, status, terms in [
            ("1:10:A>G", "1", "0.01", "ok", "synonymous_variant|splice_region_variant"),
            ("1:10:A>G", "2", "0.01", "ok", "missense_variant"),
            ("1:200:A>G", "1", "", "ok", "synonymous_variant"),
            ("1:20:A>G", "1", "", "failed", "synonymous_variant"),
        ]
    ], ["variant_key", "gene_id", "event_type", "lookup_status", "gnomad_af", "vep_status", "vep_consequence_terms"])
    _write_gzip(support, [
        dict(variant_key=key, gene_id=gene, strategy=strategy, alt_support_ortholog_count=score,
             human_lineage_depth=0, snv_indel_clearance_bp=500)
        for key, gene, strategy, score in [
            ("1:10:A>G", "1", "s1", 2), ("1:10:A>G", "2", "s1", 50),
            ("1:10:A>G", "1", "s2", 4), ("1:200:A>G", "1", "s1", 10),
            ("1:20:A>G", "1", "s1", 1),
        ]
    ], ["variant_key", "gene_id", "strategy", "alt_support_ortholog_count", "human_lineage_depth", "snv_indel_clearance_bp"])
    _write_gzip(failures, [{"source": "gnomad", "scope": "region", "chrom": "1", "start": 20, "end": 20}],
                ["source", "scope", "chrom", "start", "end"])
    from analytics.analyses.basic_filtering import build_basic_filtering_analysis
    kwargs = dict(variant_annotations_source=annotations, variant_strategy_support_source=support,
                  annotation_failures_tsv=failures, analytics_dir=tmp_path / "analytics", strategies=["s1", "s2"], **references)
    analysis = build_basic_filtering_analysis(**kwargs)
    assert not analysis.cache_hit
    assert build_basic_filtering_analysis(**kwargs).cache_hit
    discarded = build_basic_filtering_analysis(**kwargs, cache_policy="discard")
    pd.testing.assert_frame_equal(discarded.candidate_curves, analysis.candidate_curves)
    assert not list((tmp_path / "analytics").rglob("*clinvar*"))
    curves = analysis.candidate_curves
    def curve(strategy="s1", context="all", consequence="synonymous", metric="ortholog"):
        return curves[curves.strategy.eq(strategy) & curves.target_context.eq(context)
                      & curves.consequence.eq(consequence) & curves.filter_key.eq(metric)].set_index("threshold")
    assert curve().loc[1, "total_variant_count"] == 2
    assert curve().loc[3, "gnomad_found_fraction"] == 0
    assert curve().loc[3, "retained_variant_count"] == 1
    assert curve(context="cds").loc[3, "retained_variant_count"] == 0
    assert curve(context="intron").loc[3, "retained_variant_count"] == 1
    assert curve(strategy="union", context="cds").loc[4, "retained_variant_count"] == 1
    assert curve(strategy="union", context="cds").loc[5, "retained_variant_count"] == 0
    assert curve(consequence="splice_region").loc[3, "retained_variant_count"] == 0
    assert curve(context="cds", consequence="missense").empty
    assert curve(context="intron", consequence="missense").loc[50, "retained_variant_count"] == 1
    assert curve(consequence="all").loc[50, "retained_variant_count"] == 1
    assert curve(consequence="all").loc[1, "total_variant_count"] == 3
    assert curve(consequence="all").loc[1, "gnomad_eligible_count"] == 2
    assert curve(consequence="not_annotated").loc[1, "gnomad_lookup_failed_count"] == 1
    # VEP failure must not leak its stale consequence into the synonymous cohort.
    assert curve(consequence="not_annotated").loc[1, "total_variant_count"] == 1
    assert pd.isna(curve(consequence="not_annotated").loc[1, "gnomad_found_fraction"])


def test_indel_context_uses_normalized_first_affected_base(tmp_path, references):
    from analytics.analyses.basic_filtering import build_basic_filtering_analysis
    annotations, support, failures = [tmp_path / name for name in ("a.tsv.gz", "s.tsv.gz", "f.tsv.gz")]
    keys = ["1:100:A>AT", "1:100:AT>A"]
    _write_gzip(annotations, [dict(variant_key=key, gene_id="1", event_type=kind,
                lookup_status="ok", gnomad_af="", vep_status="ok", vep_consequence_terms="intron_variant")
                for key, kind in zip(keys, ["ins", "del"])],
                ["variant_key", "gene_id", "event_type", "lookup_status", "gnomad_af", "vep_status", "vep_consequence_terms"])
    _write_gzip(support, [dict(variant_key=key, gene_id="1", strategy="s1", alt_support_ortholog_count=2,
                human_lineage_depth=0, snv_indel_clearance_bp=500) for key in keys],
                ["variant_key", "gene_id", "strategy", "alt_support_ortholog_count", "human_lineage_depth", "snv_indel_clearance_bp"])
    _write_gzip(failures, [], ["source", "scope", "chrom", "start", "end"])
    result = build_basic_filtering_analysis(variant_annotations_source=annotations,
                variant_strategy_support_source=support, annotation_failures_tsv=failures,
                analytics_dir=tmp_path / "analytics", strategies=["s1"], **references)
    curves = result.candidate_curves
    selected = curves[curves.strategy.eq("s1") & curves.consequence.eq("intronic")
                      & curves.filter_key.eq("ortholog") & curves.threshold.eq(1)]
    assert set(selected.variant_type) == {"indel"}
    assert set(selected.target_context) == {"all", "intron"}
    assert set(selected.retained_variant_count) == {2}


def test_taxonomy_and_union_exclude_long_reads_before_reducing_support(tmp_path, references):
    from analytics.analyses.basic_filtering import build_basic_filtering_analysis, LONG_READ_STRATEGY
    from analytics.derivations.taxonomy import HUMAN_LINEAGE
    depth = {label: i for i, (_, label) in enumerate(HUMAN_LINEAGE)}
    annotations, support, failures = [tmp_path / name for name in ('a.tsv.gz', 's.tsv.gz', 'f.tsv.gz')]
    keys = ['1:10:A>G', '1:20:A>G', '1:30:A>AT', '1:50:A>G']
    annotation_rows = [dict(variant_key=key, gene_id='1', event_type='ins' if i == 2 else 'snv',
        lookup_status='ok', gnomad_af='0.01' if i == 0 else '', vep_status='ok',
        vep_consequence_terms='synonymous_variant') for i, key in enumerate(keys)]
    annotation_rows.append({**annotation_rows[2], 'gene_id': '2', 'vep_consequence_terms': 'missense_variant'})
    _write_gzip(annotations, annotation_rows, list(annotation_rows[0]))
    support_rows = [dict(variant_key=keys[i], gene_id=gene, strategy=strategy,
        alt_support_ortholog_count=count, human_lineage_depth=level, snv_indel_clearance_bp=500) for i,gene,strategy,count,level in [
        (0,'1','s1',2,depth['Mammalia']), (0,'1',LONG_READ_STRATEGY,100,depth['Homininae']),
        (1,'1',LONG_READ_STRATEGY,100,depth['Homininae']),
        (2,'1','s1',3,depth['Primates']), (2,'1','s2',2,depth['Mammalia']),
        (2,'2','s1',20,depth['Homininae']), (3,'1','s1',1,0),
    ]]
    _write_gzip(support, support_rows, list(support_rows[0]))
    _write_gzip(failures, [dict(source='gnomad',scope='region',chrom='1',start=50,end=50)],
                ['source','scope','chrom','start','end'])
    kwargs = dict(variant_annotations_source=annotations, variant_strategy_support_source=support,
        annotation_failures_tsv=failures, analytics_dir=tmp_path/'analytics',
        strategies=['s1','s2',LONG_READ_STRATEGY], **references)
    result = build_basic_filtering_analysis(**kwargs)
    streamed = build_basic_filtering_analysis(**kwargs, cache_policy='discard')
    pd.testing.assert_frame_equal(result.candidate_curves, streamed.candidate_curves)
    import base64
    import numpy as np
    assert streamed.joint == result.joint
    axes = result.joint["axes"]
    def cube(kind):
        packed = result.joint["cohorts"][f"union|{kind}|all|all"]
        shape = [len(axis) for axis in axes]
        if kind == "indel":
            shape[3] = 1
        return np.frombuffer(gzip.decompress(base64.b64decode(packed)), "<f8").reshape(*shape, 3)
    snvs = cube("snv")
    assert snvs[0, 0, 0, 0].tolist() == [1, 0, 1]
    assert snvs[2, 1, depth["Mammalia"], -1].tolist() == [1, 0, 0]
    assert not snvs[:, 2].any()
    assert cube("indel")[axes[0].index(20), 1, depth["Homininae"], 0].tolist() == [0, 1, 0]
    assert cube("indel")[axes[0].index(20), 2, depth["Homininae"], 0].tolist() == [0, 0, 0]
    assert cube("indel")[axes[0].index(2), 2, depth["Mammalia"], 0].tolist() == [0, 1, 0]
    curves = result.candidate_curves
    assert set(curves.filter_key) == {'ortholog','strategy','taxonomy','indel_clearance'}
    def curve(metric='taxonomy', strategy='union', kind='snv', consequence='all'):
        return curves[curves.filter_key.eq(metric) & curves.strategy.eq(strategy)
            & curves.variant_type.eq(kind) & curves.target_context.eq('all')
            & curves.consequence.eq(consequence)].set_index('threshold')
    union = curve()
    assert union.index.tolist() == list(range(len(HUMAN_LINEAGE)))
    assert union.loc[0,'total_variant_count'] == 2  # The long-read-only allele is absent.
    assert union.loc[0,'retained_variant_count'] == 2
    assert union.loc[1,'retained_variant_count'] == 1  # Unknown taxonomy is not imputed.
    assert union.loc[depth['Primates'],'retained_variant_count'] == 0
    assert union.loc[0,'gnomad_lookup_failed_count'] == 1
    assert union.loc[0,'gnomad_found_fraction'] == 1
    assert pd.isna(union.loc[depth['Homo'],'gnomad_found_fraction'])
    assert curve('ortholog').loc[3,'retained_variant_count'] == 0
    assert curve('strategy').loc[2,'retained_variant_count'] == 0
    assert curve('strategy', strategy='s1').loc[2,'retained_variant_count'] == 1
    assert curve('strategy', kind='indel').loc[2,'retained_variant_count'] == 1
    assert curve(kind='indel').loc[depth['Homininae'],'retained_variant_count'] == 1
    assert curve(kind='indel', consequence='synonymous').loc[depth['Homininae'],'retained_variant_count'] == 0


def test_indel_radius_curve_scopes_support_and_keeps_zero_baseline(tmp_path, references):
    from analytics.analyses.basic_filtering import build_basic_filtering_analysis, LONG_READ_STRATEGY
    annotations, support, failures = [tmp_path / name for name in ('a.tsv.gz', 's.tsv.gz', 'f.tsv.gz')]
    rows = [dict(variant_key=key, gene_id='1', event_type=kind, lookup_status='ok', gnomad_af=af,
                 vep_status='ok', vep_consequence_terms='synonymous_variant') for key, kind, af in [
        ('1:10:A>G','snv','0.01'), ('1:20:A>G','snv',''), ('1:30:A>G','snv',''),
        ('1:40:A>G','snv','0.01'), ('1:50:A>AT','ins',''),
    ]]
    rows.append({**rows[0], 'gene_id':'2', 'vep_consequence_terms':'missense_variant'})
    _write_gzip(annotations, rows, list(rows[0]))
    support_rows = [dict(variant_key=key, gene_id=gene, strategy=strategy,
                        alt_support_ortholog_count=1, human_lineage_depth=0,
                        snv_indel_clearance_bp=clearance) for key, gene, strategy, clearance in [
        ('1:10:A>G','1','s1',4), ('1:10:A>G','2','s1',500), ('1:10:A>G','1','s2',9),
        ('1:20:A>G','1','s1',0), ('1:20:A>G','1',LONG_READ_STRATEGY,500),
        ('1:30:A>G','1','s1',500), ('1:40:A>G','1',LONG_READ_STRATEGY,500),
        ('1:50:A>AT','1','s1',''),
    ]]
    _write_gzip(support, support_rows, list(support_rows[0]))
    _write_gzip(failures, [dict(source='gnomad',scope='region',chrom='1',start=30,end=30)],
                ['source','scope','chrom','start','end'])
    kwargs = dict(variant_annotations_source=annotations, variant_strategy_support_source=support,
                  annotation_failures_tsv=failures, analytics_dir=tmp_path/'analytics',
                  strategies=['s1','s2',LONG_READ_STRATEGY], **references)
    curves = build_basic_filtering_analysis(**kwargs).candidate_curves
    pd.testing.assert_frame_equal(curves, build_basic_filtering_analysis(**kwargs, cache_policy='discard').candidate_curves)
    radius = curves[curves.filter_key.eq('indel_clearance')]
    assert set(radius.variant_type) == {'snv'}
    def curve(strategy='s1', context='cds', consequence='synonymous'):
        return radius[radius.strategy.eq(strategy) & radius.target_context.eq(context)
                      & radius.consequence.eq(consequence)].set_index('threshold')
    selected = curve()
    assert selected.index.tolist() == list(range(501))
    assert selected.loc[0,'retained_variant_count'] == selected.loc[0,'total_variant_count'] == 3
    assert selected.loc[0,'gnomad_found_fraction'] == 0.5
    assert selected.loc[1,'retained_variant_count'] == 2
    assert selected.loc[4,'retained_variant_count'] == 2
    assert selected.loc[5,'retained_variant_count'] == 1
    assert selected.loc[500,'retained_variant_count'] == 1
    assert selected.loc[5,'gnomad_lookup_failed_count'] == 1
    assert pd.isna(selected.loc[5,'gnomad_found_fraction'])
    assert curve('union').loc[5,'retained_variant_count'] == 2
    assert curve('union').loc[10,'retained_variant_count'] == 1
    assert curve(context='all',consequence='all').loc[500,'retained_variant_count'] == 2
    assert curve(context='all').loc[500,'retained_variant_count'] == 1

    support_rows[0]['snv_indel_clearance_bp'] = ''
    _write_gzip(support, support_rows, list(support_rows[0]))
    with pytest.raises(ValueError, match='invalid filter scores'):
        build_basic_filtering_analysis(**kwargs, cache_policy='discard')


def test_clinical_support_csv_preserves_gene_strategy_evidence(tmp_path, references):
    from types import SimpleNamespace
    from analytics.analyses.basic_filtering import LONG_READ_STRATEGY
    from analytics.analyses.clinical_support import clinical_support_rows, write_pathogenic_csv

    annotations, support, failures = [tmp_path / name for name in ("a.gz", "s.gz", "f.gz")]
    keys = ["1:10:A>G", "1:15:C>T"]
    rows = [dict(variant_key=k, gene_id="1", event_type="snv", lookup_status="ok", gnomad_af="",
                 vep_status="ok", vep_consequence_terms="missense_variant", vep_primary_consequence="missense_variant",
                 vep_transcript_id="t1", vep_mane_select="yes") for k in keys]
    _write_gzip(annotations, rows, list(rows[0]))
    rows = [dict(variant_key=k, gene_id="1", strategy=s, alt_support_ortholog_count=o, alt_support_row_count=o,
                 human_lineage_depth=2, snv_indel_clearance_bp=500, nearest_indel_distance_bp=4,
                 nearest_indel_target_start0=7, nearest_indel_target_end0=7, nearest_indel_ortholog_gene_id="o")
            for k, s, o in [(keys[0],"s1",3), (keys[0],"s2",1), (keys[1], LONG_READ_STRATEGY,12)]]
    _write_gzip(support, rows, list(rows[0]))
    _write_gzip(failures, [], ["source","scope","chrom","start","end"])
    inputs = SimpleNamespace(derived_dir=tmp_path, variant_annotation_sources=[annotations], variant_strategy_support_sources=[support],
                             source_runs=[SimpleNamespace(prepared_cache_dir=None)], genes_tsvs=[references["genes_tsv"]],
                             target_features_tsvs=[references["target_features_tsv"]], annotation_failure_tsvs=[failures])
    variants = pd.DataFrame({"variant_key":keys,"pathogenic_subtype":["P","LP"]})
    evidence = clinical_support_rows(inputs, variants.variant_key)
    output = tmp_path / "cases.csv"
    write_pathogenic_csv(variants, evidence, output)
    data = pd.read_csv(output)
    assert "union_pass_3_2" not in data
    assert data.ortholog_support_profile.tolist() == ["2:500:3", "2:500:1", "2:500:12"]
    assert data.nearest_indel_type.tolist() == ["insertion"] * 3
    assert data.target_context.tolist() == ["cds"] * 3
    assert data.gnomad_status.tolist() == ["not_found"] * 3
    assert data.groupby("variant_key").strategy.nunique().tolist() == [2,1]
