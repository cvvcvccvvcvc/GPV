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

Resource overrides are `GAPH_PARETO_CPUS`, `GAPH_PARETO_MEMORY`, `GAPH_PARETO_TIME` and an optional `GAPH_PARETO_NODELIST`.
On nodes with verified local space, `--local-scratch /tmp --duckdb-temp-limit-gb 24` puts temporary DuckDB spills in a private node-local directory and caps each worker at 24 GiB. The free-space check covers the combined configured spill limits. Checkpoints and tables remain in the output directory.
Genomic blocks are independent; `--workers` partitions the allocated CPUs and DuckDB memory among processes. Use a separate output directory and `--limit-blocks 1` for a smoke run; its manifest marks the result as partial. Retrying the identical run reuses completed checkpoints. Source evidence stays immutable. No provider requests or pipeline computation occur.

Results are `tables/global_grid.tsv.gz`, `tables/gene_transfer.tsv`, `tables/summary.json`, `performance.json` and `manifest.json`. Losses in the table are proportions; multiply by 100 for percentage points. `figures.py` renders the completed tables locally with Matplotlib and the standard library.

For multiple compatible batches, repeat `--batch` in the Python command; the Slurm wrapper accepts additional CLI arguments. Run the focused `tests/test_pareto_gene_transfer.py` and the existing Basic Filtering and prepared-dataset checks before submitting a changed implementation.

## Completed pilot

Batch `batch_001` of `all39_grch38_c4a3c290` (prepared source `3ae22f3d88319fa8bd340757`) was evaluated at revision `6637d65` by ITMO job 13480 with 10 block workers. The immutable result directory is `$GAPH_ROOT/experiments/pareto_gene_transfer/batch_001_pilot_6637d65`. All 213 blocks completed in 315.9 s of analysis (6 min 3 s Slurm wall time). The cohort contained 490 target genes and 17,379,324 distinct primary-Union SNVs.

At the 80% minimum cohort retention, the selected rule restricted supporting orthologs to Euarchontoglires with no extra numeric thresholds. It retained 80.43% of candidates with 18.79% gnomAD overlap (18.01% unfiltered). All 490 leave-one-gene-out selections returned this rule, but only 252 genes (51.4%) met the retention target. A transferred rule was locally nondominated in 146 genes; the median and 90th-percentile local overlap losses were 0.30 and 1.32 percentage points. These are pilot-cohort results; use the complete tables and manifest for further analysis.
