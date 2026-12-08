"""Exact counts on the filter explorer's finite threshold grid."""

import base64
import gzip

import numpy as np

from analytics.derivations.support import INDEL_CLEARANCE_MAX_BP
from analytics.derivations.taxonomy import HUMAN_LINEAGE


ORTHOLOG_THRESHOLDS = (*range(11), 12, 15, 20, 25, 30, 40, 50, 60, 75, 100,
                      125, 150, 200, 250, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 5000)
CLEARANCE_THRESHOLDS = tuple(v for v in (*range(11), 12, 15, 20, 25, 30, 40, 50,
                             75, 100, 150, 200, 300, 400) if v < INDEL_CLEARANCE_MAX_BP) + (INDEL_CLEARANCE_MAX_BP,)
COHORT = ["strategy", "variant_type", "target_context", "consequence"]
STATUSES = ("found", "not_found", "lookup_failed")


class JointFilterGrid:
    def __init__(self, strategies):
        self.axes = [ORTHOLOG_THRESHOLDS, range(strategies + 1), range(len(HUMAN_LINEAGE)), CLEARANCE_THRESHOLDS]
        self.histograms = {}
        self.max_orthologs = 0

    def add(self, connection):
        # Sparse bins aggregate across disjoint genomic blocks without retaining allele IDs.
        frame = connection.execute(
            "SELECT *, coalesce(snv_indel_clearance_bp, 0) AS clearance FROM score_histogram"
        ).fetchdf()
        if frame.empty:
            return
        self.max_orthologs = max(self.max_orthologs, int(frame.ortholog_support.max()))
        for key, group in frame.groupby(COHORT, sort=False):
            scores = (group.strategy_support, group.taxonomy_depth, group.clearance)
            indices = [np.searchsorted(axis, values, side="right") - 1
                       for axis, values in zip(self.axes[1:], scores)]
            shape = (self.max_orthologs + 1, *map(len, self.axes[1:]), len(STATUSES))
            status = group.gnomad_status.map(STATUSES.index)
            bins = np.ravel_multi_index((group.ortholog_support, *indices, status), shape)
            counts = group.variant_count.groupby(bins).sum()
            previous = self.histograms.get(key)
            self.histograms[key] = counts if previous is None else previous.add(counts, fill_value=0).astype("int64")

    def payload(self):
        axes = [list(axis) for axis in self.axes]
        axes[0] = sorted({v for v in axes[0] if v <= self.max_orthologs} | {self.max_orthologs})
        raw_shape = (self.max_orthologs + 1, *map(len, axes[1:]), len(STATUSES))
        cohorts = {}
        for key, counts in self.histograms.items():
            shape = [*map(len, axes), len(STATUSES)]
            if key[1] == "indel":
                shape[3] = 1
            orthologs, strategies, depths, radii, statuses = np.unravel_index(counts.index, raw_shape)
            ortholog_bins = np.searchsorted(axes[0], orthologs, side="right") - 1
            histogram = np.zeros(shape, dtype=np.int64)
            np.add.at(histogram, (ortholog_bins, strategies, depths, np.minimum(radii, shape[3] - 1), statuses),
                      counts.to_numpy())
            for axis in range(4):
                histogram = np.flip(np.cumsum(np.flip(histogram, axis), axis=axis), axis)
            # Float64 represents every integer count up to 2**53 exactly in the browser.
            if histogram.max() >= 2**53:
                raise ValueError("Joint filter counts exceed the browser's exact integer range")
            raw = histogram.astype("<f8").tobytes()
            cohorts["|".join(key)] = base64.b64encode(gzip.compress(raw, compresslevel=3, mtime=0)).decode()
        return {"axes": axes, "cohorts": cohorts}
