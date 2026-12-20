import base64
import gzip

import duckdb
import numpy as np
import pytest

from analytics.analyses.joint_filters import JointFilterGrid
from experiments.pareto_gene_transfer.counts import GeneCounts, grid_axes
from experiments.pareto_gene_transfer.evaluation import Objectives, evaluate_gene


def _report_grid(connection, relation, strategy_count=2):
    grid = JointFilterGrid(strategy_count)
    grid.add(connection, relation, excluded_strategy="'excluded'")
    payload = grid.payload()
    axes = payload["axes"]
    shape = tuple(map(len, axes)) + (3,)
    encoded = payload["cohorts"].get("union|snv|all|all")
    result = np.zeros(tuple(map(len, grid_axes(strategy_count))) + (3,), dtype=np.int64)
    if encoded:
        result[:shape[0]] = np.frombuffer(gzip.decompress(base64.b64decode(encoded)), dtype="<f8").reshape(shape)
    return result


def test_gene_grids_and_held_out_alleles_match_existing_report(tmp_path):
    calls = [
        ("shared", "a", "one", "found", "2:500:3"),
        ("shared", "a", "two", "found", "2:500:2"),
        ("shared", "b", "one", "found", "2:500:1"),
        ("only_a", "a", "one", "not_found", "2:0:2;1:500:3"),
        ("only_b", "b", "one", "found", "2:500:3"),
        ("only_b", "b", "two", "found", "1:500:5"),
        ("unavailable", "b", "one", "lookup_failed", "2:500:1"),
        ("gene_c", "c", "one", "not_found", "1:500:1"),
    ]
    with duckdb.connect() as connection:
        connection.execute("""
            CREATE TABLE calls (variant_key VARCHAR, gene_id VARCHAR, strategy VARCHAR,
                gnomad_status VARCHAR, ortholog_support_profile VARCHAR)
        """)
        connection.executemany("INSERT INTO calls VALUES (?,?,?,?,?)", calls)
        connection.execute("""
            CREATE VIEW report_calls AS SELECT *, 'snv' AS variant_type,
                'all' AS target_context, 'all' AS consequence FROM calls
        """)
        block = GeneCounts(2)
        block.add_calls(connection, "calls")
        checkpoint = tmp_path / "block.npz"
        block.save(checkpoint)
        counts = GeneCounts(2)
        counts.merge(GeneCounts.load(checkpoint))
        global_grid = counts.global_counts()
        np.testing.assert_array_equal(global_grid, _report_grid(connection, "report_calls"))
        assert global_grid[0, 0, 0, 0].tolist() == [2, 2, 1]
        for gene in ("a", "b", "c"):
            local, excluded = counts.gene_counts(gene)
            query = f"(SELECT * FROM report_calls WHERE gene_id = '{gene}')"
            np.testing.assert_array_equal(local, _report_grid(connection, query))
            training = ("(SELECT * FROM report_calls WHERE variant_key NOT IN "
                        f"(SELECT variant_key FROM calls WHERE gene_id = '{gene}'))")
            np.testing.assert_array_equal(global_grid - excluded, _report_grid(connection, training))
        local, excluded = counts.gene_counts("b")
        best = Objectives.from_counts(global_grid).constrained_best(0.8)
        result = evaluate_gene("b", local, excluded, global_grid, best, 0.8, grid_axes(2))
        assert result["training_candidate_count"] == 2
        assert result["status"] == "estimated"
        assert result["overlap_loss"] >= 0


def test_pareto_preserves_duplicate_nondominated_points_and_ignores_missing_overlap():
    counts = np.asarray([[5, 5, 0], [5, 5, 0], [3, 1, 0], [2, 2, 0], [0, 0, 3]])
    objectives = Objectives.from_counts(counts)
    assert objectives.pareto_mask().tolist() == [True, True, True, False, False]
    assert objectives.constrained_best(0.8) == 0
    assert objectives.constrained_best(0.4) == 2
    assert objectives.best(11) is None


def test_local_efficiency_compares_compromise_at_realized_retention():
    counts = np.asarray([[2, 8, 0], [3, 3, 0], [4, 2, 0], [2, 0, 0]])
    objectives = Objectives.from_counts(counts)
    oracle = objectives.best(int(objectives.retained[1]))
    assert oracle == 2
    assert objectives.overlap[oracle] - objectives.overlap[1] == pytest.approx(1/6)


def test_prepare_calls_reconciles_alleles_and_uses_primary_snv_strategies(tmp_path):
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing

    from analytics.io.gnomad_status import bind_gnomad_status
    from experiments.pareto_gene_transfer.counts import process_block
    from analytics.io.variant_source import VariantTableSource
    from experiments.pareto_gene_transfer.inputs import Block, prepare_calls

    def parquet(connection, name, query):
        path = tmp_path / f"{name}.parquet"
        connection.execute(f"COPY ({query}) TO '{path}' (FORMAT PARQUET)")
        columns = tuple(row[0] for row in connection.execute(f"DESCRIBE SELECT * FROM read_parquet('{path}')").fetchall())
        return VariantTableSource(paths=(path,), columns=columns, row_count=None, header=True,
                                  mode="prepared_block", identity={}, format="parquet")

    with duckdb.connect() as connection:
        annotations = parquet(connection, "annotations", """
            SELECT * FROM (VALUES
                ('1:1:A>G', 'a', 'snv', 'ok', '', 'lookup_failed'),
                ('1:1:A>G', 'b', 'snv', 'ok', '', 'found'),
                ('1:2:C>T', 'a', 'snv', 'ok', '', 'not_found'),
                ('1:3:A>AT', 'a', 'insertion', 'ok', '', 'found')
            ) a(variant_key, gene_id, event_type, lookup_status, gnomad_af, gnomad_lookup_status)
        """)
        support = parquet(connection, "support", """
            SELECT * FROM (VALUES
                ('1:1:A>G', 'a', 'one', '2:500:3'),
                ('1:1:A>G', 'b', 'excluded', '2:500:3'),
                ('1:2:C>T', 'a', 'one', '1:500:1'),
                ('1:3:A>AT', 'a', 'one', '2:500:3')
            ) s(variant_key, gene_id, strategy, ortholog_support_profile)
        """)
        block = Block("1_0", bind_gnomad_status(annotations, None), support)
        prepare_calls(connection, block, ("one",))
        actual = connection.execute("SELECT variant_key, gene_id, gnomad_status FROM study_calls ORDER BY variant_key").fetchall()
        assert actual == [("1:1:A>G", "a", "found"), ("1:2:C>T", "a", "not_found")]
    checkpoint = tmp_path / "worker.npz"
    with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as executor:
        gene_count, elapsed = executor.submit(process_block, block, ("one",), checkpoint, 1,
                                               "512MiB", tmp_path / "work" / "duckdb").result()
    assert gene_count == 1 and elapsed >= 0
    assert GeneCounts.load(checkpoint).global_counts()[0, 0, 0, 0].tolist() == [1, 1, 0]
