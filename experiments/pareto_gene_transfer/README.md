# Gene-level transfer of OPV filter thresholds

This standalone optimization study compares a cohort-level GAPH filtering rule with the achievable trade-off in each held-out gene. It uses primary Union SNVs, with the long-pseudoread map-ont strategy excluded according to Basic Filtering. The current four threshold axes and the exact joint supporter rule come from `analytics/analyses/joint_filters.py`.

## Data and method

Read one or more named batches of a verified permanent prepared dataset. Batches must have disjoint target Gene IDs and the same primary strategies. Candidate and support tables are processed in allele-disjoint genomic blocks. All gnomAD status rules come from the report. Retention includes failed lookups, while overlap uses successful lookups only.

For each gene, select the maximum overlap at a specified minimum retention on the remaining genes, breaking ties by higher retention and then grid order. The held-out gene contributes no variant keys to the selection, including alleles shared with another gene. Evaluation uses the held-out gene's own support. The local comparison maximizes overlap at or above the actual retention of the transferred rule. The resulting loss is a descriptive achievable improvement on that gene's observed data. Unavailable outcomes are explicit.

`inputs.py` resolves verified inputs. `counts.py` computes block-local integer histograms using the shared signature projection. `evaluation.py` performs exact enumeration, Pareto sorting, and leave-one-gene-out evaluation. Checkpoints are atomic, bound to the source IDs, commit and grid evaluation settings in `manifest.json`, and reusable after an interrupted job.

## Pilot

On the ITMO controller, after synchronizing the clean checkout to the intended `origin/main` revision:

```bash
source "$HOME/.gaph_v2_cluster_env.sh"
cd "$GAPH_CODE"

bash experiments/pareto_gene_transfer/slurm/submit.sh \
  "$GAPH_ROOT/prepared_datasets/all39_grch38_c4a3c290" batch_001 \
  "$GAPH_ROOT/experiments/pareto_gene_transfer/batch_001" \
  "$(git rev-parse HEAD)" --retention-target 0.8 --workers 8
```

Resource overrides are `GAPH_PARETO_CPUS`, `GAPH_PARETO_MEMORY` and `GAPH_PARETO_TIME`.
Genomic blocks are independent; `--workers` partitions the allocated CPUs and DuckDB memory among processes. Use a separate output directory and `--limit-blocks 1` for a smoke run; its manifest marks the result as partial. Retrying the identical run reuses completed checkpoints. Source evidence stays immutable. No provider requests or pipeline computation occur.

Results are `tables/global_grid.tsv.gz`, `tables/gene_transfer.tsv`, `tables/summary.json`, `performance.json` and `manifest.json`. Losses in the table are proportions; multiply by 100 for percentage points. `figures.py` renders the completed tables locally with Matplotlib and the standard library.

For multiple compatible batches, repeat `--batch` in the Python command; the Slurm wrapper accepts additional CLI arguments. Run the focused `tests/test_pareto_gene_transfer.py` and the existing Basic Filtering and prepared-dataset checks before submitting a changed implementation.
