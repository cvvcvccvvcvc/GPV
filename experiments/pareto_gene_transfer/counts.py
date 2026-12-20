"""Exact per-gene counts on GAPH's four-dimensional joint-filter grid."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import time

import duckdb
import numpy as np

from analytics.analyses.joint_filters import (
    CLEARANCE_THRESHOLDS,
    ORTHOLOG_THRESHOLDS,
    STATUSES,
    signature_offsets,
)
from analytics.derivations.taxonomy import HUMAN_LINEAGE
from analytics.io.duckdb import set_duckdb_temp_directory
from analytics.io.variant_source import sql_string
from .inputs import Block, prepare_calls


def grid_axes(strategy_count: int) -> tuple[tuple, ...]:
    return (ORTHOLOG_THRESHOLDS, tuple(range(strategy_count + 1)),
            tuple(range(len(HUMAN_LINEAGE))), CLEARANCE_THRESHOLDS)


@lru_cache(maxsize=4096)
def _offsets(signature: str, strategy_count: int) -> np.ndarray:
    return signature_offsets(signature, True, strategy_count + 1)[1]


def cumulative(histogram: np.ndarray) -> np.ndarray:
    """The histogram bins hold the largest passing ortholog threshold."""
    return np.cumsum(histogram[::-1], axis=0, dtype=np.int64)[::-1]


class GeneCounts:
    """Additive histograms over allele-disjoint genomic blocks.

    Local counts use only supporters of the named target gene. A shared allele
    can pass in several genes; corrections account for its single membership
    in the global grid and its complete exclusion from a held-out training set.
    """

    def __init__(self, strategy_count: int):
        self.strategy_count = strategy_count
        self.shape = tuple(len(axis) for axis in grid_axes(strategy_count)) + (len(STATUSES),)
        self.local: dict[str, np.ndarray] = {}
        self.exclusion_delta: dict[str, np.ndarray] = {}
        self.global_delta = np.zeros(self.shape, dtype=np.int64)

    def _gene(self, grids: dict[str, np.ndarray], gene: str) -> np.ndarray:
        if gene not in grids:
            grids[gene] = np.zeros(self.shape, dtype=np.int64)
        return grids[gene]

    def add_calls(self, connection, relation: str) -> None:
        # One exact signature per allele/gene, and one any-gene signature for a
        # shared allele. Most alleles occur in one gene and need no correction.
        connection.execute(f"""
            CREATE OR REPLACE TEMP TABLE gene_signatures AS
            SELECT variant_key, gene_id, gnomad_status,
                   string_agg(ortholog_support_profile, '|' ORDER BY ortholog_support_profile) AS signature
            FROM {relation}
            GROUP BY ALL
        """)
        cursor = connection.execute("""
            WITH shared AS MATERIALIZED (
                SELECT variant_key, gnomad_status,
                       string_agg(DISTINCT signature, '/' ORDER BY signature) AS signature
                FROM gene_signatures
                GROUP BY variant_key, gnomad_status
                HAVING count(*) > 1
            )
            SELECT 'local' AS role, gene_id, gnomad_status, signature, count(*) AS weight
            FROM gene_signatures GROUP BY ALL
            UNION ALL
            SELECT 'shared_local', g.gene_id, g.gnomad_status, g.signature, count(*)
            FROM gene_signatures g JOIN shared s USING (variant_key, gnomad_status)
            GROUP BY ALL
            UNION ALL
            SELECT 'shared_global', NULL, gnomad_status, signature, count(*)
            FROM shared GROUP BY ALL
            UNION ALL
            SELECT 'shared_exclusion', g.gene_id, s.gnomad_status, s.signature, count(*)
            FROM shared s JOIN gene_signatures g USING (variant_key, gnomad_status)
            GROUP BY ALL
            ORDER BY signature, role, gene_id, gnomad_status
        """)
        previous = None
        offsets = None
        while rows := cursor.fetchmany(8192):
            for role, gene, status, signature, weight in rows:
                if not signature or status not in STATUSES:
                    raise ValueError(f"Invalid support signature or gnomAD status: {gene}, {status}")
                if signature != previous:
                    offsets = _offsets(signature, self.strategy_count)
                    previous = signature
                indices = offsets + STATUSES.index(status)
                if role == "local":
                    self._gene(self.local, gene).ravel()[indices] += weight
                elif role == "shared_local":
                    self.global_delta.ravel()[indices] -= weight
                    self._gene(self.exclusion_delta, gene).ravel()[indices] -= weight
                elif role == "shared_global":
                    self.global_delta.ravel()[indices] += weight
                elif role == "shared_exclusion":
                    self._gene(self.exclusion_delta, gene).ravel()[indices] += weight

    def merge(self, block: GeneCounts) -> None:
        if block.shape != self.shape:
            raise ValueError("Incompatible threshold grids")
        for gene, counts in block.local.items():
            self._gene(self.local, gene)[:] += counts
        for gene, counts in block.exclusion_delta.items():
            self._gene(self.exclusion_delta, gene)[:] += counts
        self.global_delta += block.global_delta

    def global_counts(self) -> np.ndarray:
        histogram = self.global_delta.copy()
        for local in self.local.values():
            histogram += local
        counts = cumulative(histogram)
        if counts.min() < 0:
            raise ValueError("Negative global counts")
        return counts

    def gene_counts(self, gene: str) -> tuple[np.ndarray, np.ndarray]:
        """Local counts and counts of globally qualifying alleles to hold out."""
        local = self.local.get(gene)
        if local is None:
            empty = np.zeros(self.shape, dtype=np.int64)
            return empty, empty
        counts = cumulative(local)
        delta = self.exclusion_delta.get(gene)
        excluded = counts if delta is None else counts + cumulative(delta)
        if counts.min() < 0 or np.any(excluded < counts):
            raise ValueError(f"Invalid allele exclusion counts for Gene ID {gene}")
        return counts, excluded

    def save(self, path: Path) -> None:
        def stack(grids):
            return np.stack(list(grids.values())) if grids else np.empty((0, *self.shape), dtype=np.int64)

        temporary = path.with_suffix(".tmp")
        with temporary.open("wb") as handle:
            np.savez_compressed(handle, strategy_count=self.strategy_count,
                                gene_ids=np.asarray(list(self.local), dtype=str),
                                local=stack(self.local), global_delta=self.global_delta,
                                delta_gene_ids=np.asarray(list(self.exclusion_delta), dtype=str),
                                exclusion_delta=stack(self.exclusion_delta))
        temporary.replace(path)

    @classmethod
    def load(cls, path: Path) -> GeneCounts:
        with np.load(path, allow_pickle=False) as arrays:
            result = cls(int(arrays["strategy_count"]))
            result.local = dict(zip(arrays["gene_ids"].tolist(), arrays["local"]))
            result.exclusion_delta = dict(zip(arrays["delta_gene_ids"].tolist(), arrays["exclusion_delta"]))
            result.global_delta = arrays["global_delta"]
        return result


def process_block(block: Block, strategies: tuple[str, ...], checkpoint: Path,
                  threads: int, memory_limit: str, temp_dir: Path) -> tuple[int, float]:
    """Compute one allele-disjoint block in an independent DuckDB worker."""
    started = time.monotonic()
    temp_dir.parent.mkdir(parents=True, exist_ok=True)
    with duckdb.connect() as connection:
        connection.execute(f"SET threads={threads}")
        connection.execute("SET preserve_insertion_order=false")
        connection.execute(f"SET memory_limit={sql_string(memory_limit)}")
        set_duckdb_temp_directory(connection, temp_dir)
        prepare_calls(connection, block, strategies)
        result = GeneCounts(len(strategies))
        result.add_calls(connection, "study_calls")
        result.save(checkpoint)
    return len(result.local), time.monotonic() - started
