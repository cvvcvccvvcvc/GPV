"""Render the finished experiment's compact result tables with Matplotlib."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _rows(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _save(figure, output: Path, name: str) -> None:
    figure.savefig(output / f"{name}.png", dpi=220, bbox_inches="tight")
    figure.savefig(output / f"{name}.pdf", bbox_inches="tight")
    plt.close(figure)


def render(tables: Path, output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    summary = json.loads((tables / "summary.json").read_text())
    grid = [row for row in _rows(tables / "global_grid.tsv.gz") if row["overlap"]]
    feasible = np.unique([[float(r["retention"]), float(r["overlap"])] for r in grid], axis=0) * 100
    frontier = np.unique([[float(r["retention"]), float(r["overlap"])] for r in grid
                          if r["nondominated"] == "True"], axis=0) * 100
    target = float(summary["retention_target"]) * 100
    chosen = summary["global_rule"]
    teal, blue, rust = "#167C74", "#526F86", "#B65030"
    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlepad": 12, "axes.labelpad": 6, "figure.facecolor": "white"})

    fig, ax = plt.subplots(figsize=(7.1, 4.1), layout="constrained")
    ax.scatter(*feasible.T, s=6, c="#A0ADB6", alpha=.48, linewidths=0, label="Feasible settings", rasterized=True)
    ax.plot(*frontier.T, "o-", ms=3, c=teal, lw=1.5, label="Pareto frontier")
    ax.axvline(target, c=blue, ls="--", lw=1, label=f"Retention target ({target:g}%)")
    ax.scatter(chosen["retention"] * 100, chosen["overlap"] * 100, s=70, marker="D",
               c=rust, edgecolors="white", linewidths=.7, zorder=5, label="Selected global rule")
    ax.set(xlabel="Candidate SNVs retained (%)", ylabel="Found in gnomAD (%)",
           title="A  |  Cohort-level trade-off")
    ax.grid(alpha=.14)
    ax.legend(loc="best", fontsize=8.5, frameon=False)
    _save(fig, output, "global_pareto")

    genes = _rows(tables / "gene_transfer.tsv")
    tested = [row for row in genes if row.get("transfer_retention")]
    estimated = [row for row in genes if row["status"] == "estimated"]
    retained = np.asarray([float(r["transfer_retention"]) * 100 for r in tested])
    actual = np.asarray([float(r["transfer_overlap"]) * 100 for r in estimated])
    best = np.asarray([float(r["oracle_overlap"]) * 100 for r in estimated])
    loss = np.sort(np.maximum(best - actual, 0))
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.5, 3.8), layout="constrained")
    left.hist(retained, bins=np.linspace(0, 100, 21), color=blue, edgecolor="white")
    left.axvline(target, color=rust, lw=1.3, ls="--", label=f"Target {target:g}%")
    left.set(xlabel="Retention on held-out gene (%)", ylabel="Genes", title="B  |  Transfer retention", xlim=(0, 100))
    left.legend(frameon=False, fontsize=8.5)
    if len(loss):
        right.step(np.r_[0, loss], np.r_[0, np.arange(1, len(loss) + 1) / len(loss) * 100],
                   where="post", color=teal, lw=1.8)
        median = np.median(loss)
        right.axvline(median, c=rust, ls="--", lw=1.2, label=f"Median {median:.1f} pp")
        right.legend(frameon=False, fontsize=8.5, loc="lower right")
    right.set(xlabel="Overlap loss versus local optimum (pp)", ylabel="Estimable genes (%)",
              title="C  |  Local efficiency", ylim=(0, 101), xlim=(0, max(1, loss.max() * 1.06) if len(loss) else 1))
    for ax in (left, right):
        ax.grid(axis="y", alpha=.16)
        ax.set_axisbelow(True)
    _save(fig, output, "gene_transfer")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    render(args.tables, args.outdir)


if __name__ == "__main__":
    main()
