"""Exact counts for the combined ortholog and strategy thresholds."""

import base64
import gzip
from bisect import bisect_right
from functools import lru_cache

import numpy as np

from analytics.derivations.support import INDEL_CLEARANCE_MAX_BP
from analytics.derivations.taxonomy import HUMAN_LINEAGE


ORTHOLOG_THRESHOLDS = (*range(11), 12, 15, 20, 25, 30, 40, 50, 60, 75, 100,
                      125, 150, 200, 250, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 5000)
CLEARANCE_THRESHOLDS = tuple(v for v in (*range(11), 12, 15, 20, 25, 30, 40, 50,
                             75, 100, 150, 200, 300, 400) if v < INDEL_CLEARANCE_MAX_BP) + (INDEL_CLEARANCE_MAX_BP,)
COHORT = "strategy, variant_type, target_context, consequence"
STATUSES = ("found", "not_found", "lookup_failed")
ORTHOLOG_BINS = np.asarray(ORTHOLOG_THRESHOLDS)


class JointFilterGrid:
    def __init__(self, strategies):
        self.axes = [ORTHOLOG_THRESHOLDS, range(strategies + 1), range(len(HUMAN_LINEAGE)), CLEARANCE_THRESHOLDS]
        self.histograms = {}
        self.max_orthologs = 0

    def add(self, connection, relation, *, excluded_strategy):
        # Compress alleles with identical gene/strategy support before visiting
        # any thresholds. Blocks are allele-disjoint, including across sources.
        # Ordering the aggregate lets one projection serve every matching row.
        query = f"""
            WITH calls AS NOT MATERIALIZED (SELECT variant_key, gene_id, {COHORT}, gnomad_status,
                                                   ortholog_support_profile FROM {relation}),
            views AS (
                SELECT * FROM calls
                UNION ALL
                SELECT * REPLACE ('union' AS strategy) FROM calls WHERE strategy <> {excluded_strategy}
            ), genes AS (
                SELECT variant_key, gene_id, {COHORT}, gnomad_status,
                    string_agg(ortholog_support_profile, '|' ORDER BY ortholog_support_profile) AS signature
                FROM views GROUP BY ALL
            ), alleles AS (
                SELECT variant_key, {COHORT}, gnomad_status,
                    string_agg(DISTINCT signature, '/' ORDER BY signature) AS signature
                FROM genes GROUP BY ALL
            )
            SELECT {COHORT}, gnomad_status, signature, count(*) AS variant_count
            FROM alleles GROUP BY ALL
            ORDER BY variant_type, signature
        """
        cursor = connection.execute(query)
        previous = None
        while rows := cursor.fetchmany(8192):
            for strategy, kind, context, consequence, status, signature, weight in rows:
                key = (kind, signature)
                if key != previous:
                    peak, offsets = _signature_offsets(signature, kind == "snv", len(self.axes[1]))
                    self.max_orthologs = max(self.max_orthologs, peak)
                    previous = key
                self._add_counts((strategy, kind, context, consequence), status, offsets, int(weight))

    def _add_counts(self, cohort, status, offsets, weight):
        if cohort not in self.histograms:
            radii = self.axes[3] if cohort[1] == "snv" else (0,)
            shape = (len(self.axes[1]), len(self.axes[2]), len(radii))
            self.histograms[cohort] = np.zeros((len(self.axes[0]), *shape, len(STATUSES)), dtype=np.int64)
        self.histograms[cohort].ravel()[offsets + STATUSES.index(status)] += weight

    def payload(self):
        axes = [list(axis) for axis in self.axes]
        axes[0] = [v for v in axes[0] if v <= self.max_orthologs]
        cohorts = {}
        for key, counts in self.histograms.items():
            histogram = np.cumsum(counts[::-1], axis=0)[::-1][:len(axes[0])]
            if histogram.max() >= 2**53:
                raise ValueError("Joint filter counts exceed the browser's exact integer range")
            raw = histogram.astype("<f8").tobytes()
            cohorts["|".join(key)] = base64.b64encode(gzip.compress(raw, compresslevel=3, mtime=0)).decode()
        return {"axes": axes, "cohorts": cohorts}


def _signature_offsets(signature, is_snv, strategy_slots):
    # A signature maps to the same threshold bins in every cohort and gnomAD status.
    radii = CLEARANCE_THRESHOLDS if is_snv else (0,)
    if "/" not in signature and "|" not in signature:
        counts = _passing_counts(signature, is_snv)
        flat = counts.ravel()
        cells = np.flatnonzero(flat)
        bins = np.searchsorted(ORTHOLOG_BINS, flat[cells], side="right") - 1
        offsets = (bins * flat.size * strategy_slots + cells) * len(STATUSES)
        return int(flat[0]), np.concatenate((offsets, offsets + flat.size * len(STATUSES)))
    support = np.zeros((strategy_slots, len(HUMAN_LINEAGE), len(radii)), dtype=np.int32)
    for gene in signature.split("/"):
        matrices = [_passing_counts(profile, is_snv) for profile in gene.split("|")]
        if len(matrices) == 1:
            np.maximum(support[1], matrices[0], out=support[1])
        else:
            ranked = np.sort(np.stack(matrices), axis=0)[::-1]
            qualifying = support[1:len(ranked) + 1]
            np.maximum(qualifying, ranked, out=qualifying)
    support[0] = support[1]
    peak = int(support[0, 0, 0])
    flat = support.ravel()
    cells = np.flatnonzero(flat)
    bins = np.searchsorted(ORTHOLOG_BINS, flat[cells], side="right") - 1
    return peak, (bins * flat.size + cells) * len(STATUSES)


@lru_cache(maxsize=16384)
def _passing_counts(profile, is_snv):
    radii = CLEARANCE_THRESHOLDS if is_snv else (0,)
    counts = np.zeros((len(HUMAN_LINEAGE), len(radii)), dtype=np.int32)
    for bucket in profile.split(";"):
        lineage, clearance, count = map(int, bucket.split(":"))
        radius_index = bisect_right(radii, clearance)
        counts[lineage, radius_index - 1] += count
    return np.cumsum(np.cumsum(counts[::-1, ::-1], axis=0, dtype=np.int32),
                     axis=1, dtype=np.int32)[::-1, ::-1]
