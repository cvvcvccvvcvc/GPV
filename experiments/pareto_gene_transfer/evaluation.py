"""Exact grid optimization and leave-one-gene-out evaluation."""

from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING
from pathlib import Path

import numpy as np

from analytics.derivations.taxonomy import HUMAN_LINEAGE
from .counts import GeneCounts, grid_axes


@dataclass(frozen=True)
class Objectives:
    counts: np.ndarray
    retained: np.ndarray
    overlap: np.ndarray
    baseline: int

    @classmethod
    def from_counts(cls, counts: np.ndarray) -> Objectives:
        flat = counts.reshape(-1, 3)
        retained = flat.sum(axis=1)
        eligible = flat[:, 0] + flat[:, 1]
        overlap = np.divide(flat[:, 0], eligible, out=np.full(len(flat), np.nan), where=eligible > 0)
        baseline = int(retained[0])
        return cls(flat, retained, overlap, baseline)

    def retention(self, index: int) -> float | None:
        return float(self.retained[index] / self.baseline) if self.baseline else None

    def best(self, minimum_count: int) -> int | None:
        possible = np.flatnonzero((self.retained >= minimum_count) & np.isfinite(self.overlap))
        if not len(possible):
            return None
        # Maximize overlap, then retention; ties use the original grid order.
        best_overlap = self.overlap[possible].max()
        possible = possible[self.overlap[possible] == best_overlap]
        return int(possible[np.argmax(self.retained[possible])])

    def constrained_best(self, retention: float) -> int | None:
        minimum = int((Decimal(str(retention)) * self.baseline).to_integral_value(rounding=ROUND_CEILING))
        return self.best(minimum)

    def pareto_mask(self) -> np.ndarray:
        valid = np.isfinite(self.overlap)
        coordinates = np.column_stack((self.retained[valid], self.overlap[valid]))
        unique, inverse = np.unique(coordinates, axis=0, return_inverse=True)
        mask = np.zeros(len(self.retained), dtype=bool)
        if not len(unique):
            return mask
        order = np.lexsort((-unique[:, 1], -unique[:, 0]))
        values = unique[order, 1]
        records = np.r_[True, values[1:] > np.maximum.accumulate(values[:-1])]
        non_dominated = np.zeros(len(unique), dtype=bool)
        non_dominated[order[records]] = True
        mask[valid] = non_dominated[inverse]
        return mask


def parameters(index: int, axes: tuple[tuple, ...]) -> dict[str, int | str]:
    k, s, t, d = (axis[i] for axis, i in zip(axes, np.unravel_index(index, tuple(map(len, axes)))))
    return {"ortholog_min": int(k), "strategy_min": int(s),
            "lineage": HUMAN_LINEAGE[t][1], "lineage_index": int(t), "indel_radius_bp": int(d)}


def point(objectives: Objectives, index: int) -> dict:
    found, absent, failed = (int(value) for value in objectives.counts[index])
    overlap = objectives.overlap[index]
    return {"retained": int(objectives.retained[index]), "found": found, "not_found": absent,
            "lookup_failed": failed, "retention": objectives.retention(index),
            "overlap": float(overlap) if np.isfinite(overlap) else None}


def evaluate_gene(gene: str, local_counts: np.ndarray, excluded_counts: np.ndarray,
                  global_counts: np.ndarray, global_best: int, retention_target: float,
                  axes: tuple[tuple, ...]) -> dict:
    local = Objectives.from_counts(local_counts)
    row = {"gene_id": gene, "candidate_count": local.baseline,
           "gnomad_eligible": int(local.counts[0, :2].sum()),
           "baseline_overlap": point(local, 0)["overlap"]}
    for key, value in point(local, global_best).items():
        row[f"global_{key}"] = value
    if not local.baseline:
        return {**row, "status": "no_candidates"}
    if np.any(excluded_counts > global_counts):
        raise ValueError(f"Held-out counts exceed global counts: {gene}")
    training = Objectives.from_counts(global_counts - excluded_counts)
    row["training_candidate_count"] = training.baseline
    selected = training.constrained_best(retention_target)
    if selected is None:
        return {**row, "status": "no_training_solution"}
    row["same_as_global_rule"] = selected == global_best
    row.update({f"selected_{key}": value for key, value in parameters(selected, axes).items()})
    row.update({f"transfer_{key}": value for key, value in point(local, selected).items()})
    row["target_met"] = bool(local.retention(selected) >= retention_target)
    if not np.isfinite(local.overlap[selected]):
        return {**row, "status": "no_successful_lookups"}
    # Best overlap with at least the transferred number of retained variants.
    # This measures local efficiency independently of the global retention floor.
    oracle = local.best(int(local.retained[selected]))
    if oracle is None:
        raise ValueError(f"The transferred rule should itself be feasible for gene {gene}")
    row.update({f"oracle_{key}": value for key, value in point(local, oracle).items()})
    row.update({f"oracle_{key}": value for key, value in parameters(oracle, axes).items()})
    row["overlap_loss"] = float(local.overlap[oracle] - local.overlap[selected])
    row["locally_nondominated"] = bool(row["overlap_loss"] == 0 and local.retained[oracle] == local.retained[selected])
    return {**row, "status": "estimated"}


def _write_rows(path: Path, rows, fields: list[str]) -> None:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def evaluate(counts: GeneCounts, gene_ids: tuple[str, ...], retention_target: float,
             tables: Path) -> dict:
    if not 0 < retention_target <= 1:
        raise ValueError("Retention target must lie in (0, 1]")
    unknown = counts.local.keys() - set(gene_ids)
    if unknown:
        raise ValueError(f"Unexpected target Gene IDs in support: {sorted(unknown)[:5]}")
    axes = grid_axes(counts.strategy_count)
    global_counts = counts.global_counts()
    global_objectives = Objectives.from_counts(global_counts)
    best = global_objectives.constrained_best(retention_target)
    if best is None:
        raise ValueError("No global solution with defined overlap and requested retention")
    frontier = global_objectives.pareto_mask()
    tables.mkdir(parents=True, exist_ok=True)
    grid_rows = (
        {**parameters(index, axes), **point(global_objectives, index),
         "nondominated": bool(frontier[index]), "selected": index == best}
        for index in range(len(frontier))
    )
    grid_fields = [*parameters(best, axes), *point(global_objectives, best), "nondominated", "selected"]
    _write_rows(tables / "global_grid.tsv.gz", grid_rows, grid_fields)
    rows = [evaluate_gene(gene, *counts.gene_counts(gene), global_counts, best, retention_target, axes)
            for gene in gene_ids]
    fields = list(dict.fromkeys(key for row in rows for key in row))
    _write_rows(tables / "gene_transfer.tsv", rows, fields)
    estimated = [row for row in rows if row["status"] == "estimated"]
    tested = [row for row in rows if "target_met" in row]
    losses = np.asarray([row["overlap_loss"] for row in estimated])
    retentions = np.asarray([row["transfer_retention"] for row in tested])
    return {
        "retention_target": retention_target,
        "gene_count": len(rows), "candidate_alleles": global_objectives.baseline,
        "grid_settings": len(frontier), "defined_settings": int(np.isfinite(global_objectives.overlap).sum()),
        "nondominated_settings": int(frontier.sum()),
        "nondominated_coordinates": len(np.unique(np.column_stack((global_objectives.retained[frontier], global_objectives.overlap[frontier])), axis=0)),
        "global_rule": {**parameters(best, axes), **point(global_objectives, best)},
        "status_counts": {status: sum(row["status"] == status for row in rows)
                          for status in sorted({row["status"] for row in rows})},
        "tested_genes": len(tested), "estimated_genes": len(estimated),
        "target_met_genes": sum(row["target_met"] for row in tested),
        "same_as_global_rule_genes": sum(row["same_as_global_rule"] for row in tested),
        "locally_nondominated_genes": sum(row["locally_nondominated"] for row in estimated),
        "median_transfer_retention": float(np.median(retentions)) if len(retentions) else None,
        "overlap_loss_quantiles": {str(q): float(np.quantile(losses, q)) for q in (0, .25, .5, .75, .9, .95, 1)} if len(losses) else {},
    }
