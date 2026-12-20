# Report Generation

Use this runbook to build an analytics report from one or more compatible,
completed GAPH runs. Candidate VEP annotation is already part of the pipeline;
there is no separate candidate-annotation step.

For source compatibility, cache identity, and scientific interpretation, read
`analytics_contract.md`.

## Required Inputs

Identify:

- one or more completed, immutable source-run directories;
- one external analytics root on shared storage;
- a report name;
- the intended full Git commit captured from the authoritative local checkout;
- any explicitly requested scientific or resource options.

The analytics root must be outside every source run. Source runs must be
complete, compatible, and non-overlapping as defined by
`analytics_contract.md`.

The report still needs an indexed ClinVar VCF for validation. `--clinvar-vcf`
defaults to `CLINVAR_VCF`, then
`assets/reference/clinvar/clinvar.vcf.gz`. Its content identity must match
every source run; the current file path may differ from the pipeline path.

Production reports use the cluster's pinned local VEP and local phyloP
configuration from `itmo_cluster.md`. Startup validates the VEP executable,
release, cache, and source evidence before creating analysis output.

## Pass The Revision Gate

Before every report submission, complete the local-to-cluster revision gate in
`pipeline_launch.md`. This applies even when the source pipeline run already
finished.

On the cluster, the clean checkout's `HEAD` and freshly fetched
`origin/main` must both equal `INTENDED_COMMIT`. If the launcher does not
accept the arguments documented below, stop and synchronize the checkout.
Never adapt a current report request to a historical cohort interface.

## Submit One Run

On the ITMO controller:

```bash
cd "$GAPH_CODE"
source "$HOME/.gaph_v2_cluster_env.sh"

RUN="$GAPH_ROOT/results/<run-name>"
ANALYTICS_ROOT="$GAPH_ROOT/analytics"

bash analytics/slurm/submit_strategy_report.sh \
  --analytics-root "$ANALYTICS_ROOT" \
  --run-dir "$RUN" \
  --report-name strategy_compare \
  --expected-commit "$INTENDED_COMMIT"
```

The launcher requires absolute paths, a report name containing only letters,
digits, dot, underscore, or hyphen, and a full 40-character commit. It verifies
the submitted revision and clean tree. The Slurm worker repeats the revision
check when the job starts, so a queued job cannot silently run changed code.

Use the launcher help for current resource flags and defaults:

```bash
bash analytics/slurm/submit_strategy_report.sh --help
```

## Submit Several Runs

Repeat `--run-dir`; there is no cohort manifest or combined source run:

```bash
bash analytics/slurm/submit_strategy_report.sh \
  --analytics-root "$ANALYTICS_ROOT" \
  --run-dir "$GAPH_ROOT/results/panel_a" \
  --run-dir "$GAPH_ROOT/results/panel_b" \
  --report-name combined_panel \
  --expected-commit "$INTENDED_COMMIT"
```

Compatibility and accepted-Gene-ID overlap are checked before scientific work.
Analytics never silently deduplicates source runs.

## Google Drive Archives And Cache Retention

Local `--run-dir` inputs remain immutable and are never removal targets. To
read completed archives from the configured Google Drive remote, replace all
`--run-dir` arguments with repeated `--gdrive-run-id` values:

```bash
bash analytics/slurm/submit_strategy_report.sh \
  --analytics-root "$GAPH_ROOT/analytics" \
  --gdrive-run-id batch_001 --gdrive-run-id batch_002 \
  --report-name archived_panel --expected-commit "$INTENDED_COMMIT" \
  --slurm-cpus 64 --slurm-memory 512G --slurm-time 7-00:00:00 \
  -- --gdrive-root gdrive:GAPH --cache-policy discard
```

The archive mode requires a direct Google Drive rclone backend and completed,
checksum-bound archive markers. Startup validates each marker and pins its
tree checksum. Each downloaded tree must match that checksum. The report
restores and verifies one run at a time,
prepares analytics-owned source inputs, then deletes only its own restored
copy. Raw alignment and event lineage do not accumulate across restored runs.
Prepared variant rows use compressed Parquet genomic blocks; repeated alleles
from different runs remain in the same block for global evidence checks and
candidate conservation calculations. Scientific source identity is preserved.
Prepared packs retain one Parquet copy of variant-strategy support. To resume
an existing v3 workspace, pass `--compact-legacy-prepared-support` once. The
migration compares row counts and order-independent SHA-256 fingerprints of all
support fields before removing the TSV and publishing the v4 receipt.
In discard mode, support-filter calculations operate on genomic blocks without
writing the large all-allele filter-score table. Local runs prepare this block
layout in the discard workspace when an archive source pack is unavailable.

Prepared source packs accumulate for the entire selected cohort and are released
only after a successful report. Size the allocation for all packs, the current
restored source, preparation and calculation spill, the selected supplement,
and a reserve. Before each restore the loader requires room in its workspace
budget for twice that archive's bytes in addition to everything already staged;
this admission check is not a measurement of peak disk use or user quota.

`--cache-policy keep` is the default for all source modes. `discard` uses a
separate owned workspace for newly calculated caches and large intermediate
tables, releases it after a successful report, and preserves checkpoints after
failure. It does not delete existing persistent caches or local source runs.
HTML, scientific output tables, provenance, and performance profiles remain.

`--gdrive-disk-budget-gb` limits the owned restore/preparation workspace. It is
not the quota of the whole shared filesystem: select it from the remaining
user allocation after references, environments, existing caches, and reports.
`--duckdb-temp-limit-gb` bounds per-calculation spill; archive mode defaults to
16 GiB. A budget error preserves completed source checkpoints for resume.

### Permanent prepared datasets

To retain an already prepared archive cohort, publish its current v4 packs
outside the report workspace using hardlinks on the same filesystem. The
preparation profile identifies the archived runs and the selected gnomAD
snapshot. The producer revision is recorded in the permanent manifest. This
can run while a report reads complete packs and before its discard cleanup.

```bash
python -m analytics.io.prepared_dataset \
  --source-root "$PREPARED_WORKSPACE_ROOT" \
  --destination "$DATASET_ROOT" \
  --preparation-profile "$REPORT_PREPARATION_PROFILE" \
  --producer-commit "$PREPARATION_COMMIT"
```

The prepared-dataset Python loader may also select explicit batch IDs while keeping
manifest membership and selected receipt verification. This supports standalone
experiments on the same immutable dataset.

The command verifies each receipt and publishes the manifest atomically.
Interrupted publication keeps hardlinks in a `.partial` directory for retry.
It reuses the existing files, including materialized supplement observations.
The permanent dataset is an immutable report input. A complete run in discard
mode releases its calculation workspace but retains the input dataset.

```bash
bash analytics/slurm/submit_strategy_report.sh \
  --analytics-root "$ANALYTICS_ROOT" \
  --prepared-dataset "$DATASET_ROOT" \
  --report-name strategy_compare \
  --expected-commit "$INTENDED_COMMIT" \
  -- --cache-policy discard --local-scratch /tmp --duckdb-temp-limit-gb 64
```

The prepared-data reader verifies the dataset manifest, receipts and the
pinned supplement identity without contacting the archive provider. Use the
same local ClinVar, phyloP, and VEP references required for ordinary reports.
The prepared-source contract is in [Analytics Contract](analytics_contract.md#immutability-and-verification).

### Capacity check for a large archived cohort

1. Verify the archive completion receipts and the pinned local VEP cache.
   A Drive root lookup timeout is a transport error. Let rclone retry, then
   check the marker again if needed. Run the VEP probe on a compute node as
   described in [ITMO Cluster](itmo_cluster.md#local-vep).
2. Use `discard`. Check personal NFS quota as well as filesystem free space.
   `Disk quota exceeded` can occur with space still visible in `df`. Confirm
   the assigned allocation if the quota command returns no figures. Budget
   all prepared packs, the largest restore, the gnomAD supplement, concurrent
   preparation scratch, calculation spill and output. Set the workspace budget
   (`--gdrive-disk-budget-gb`) and per-calculation spill cap
   (`--duckdb-temp-limit-gb`) separately.
3. If the node has verified local space, `--local-scratch` places temporary
   support spools and DuckDB spill there. Checkpoints and final artifacts stay
   in the analytics root. A quota error while writing a support spool occurs
   outside DuckDB's spill limit. Reduce simultaneous support workers if local
   space is tight.
4. Budget Slurm RAM for the main DuckDB queries and for simultaneous support
   workers. For a worker OOM, raise `GAPH_ANALYTICS_DUCKDB_MEMORY_LIMIT` or
   reduce `--annotation-support-workers`. The worker cap is independent of
   Slurm RAM and the main DuckDB cap.
5. After a substantial analytics change, run one representative large batch
   through HTML rendering. Queue the full run with `--slurm-afterok` on the same
   revision. If Slurm reports `DependencyNeverSatisfied`, replace the blocked
   submission with a dependency on the retry.

## Pass Report Options

Arguments after `--` are passed unchanged to
`python -m analytics.strategy_report`:

```bash
bash analytics/slurm/submit_strategy_report.sh \
  --analytics-root "$ANALYTICS_ROOT" \
  --run-dir "$RUN" \
  --report-name strategy_compare_with_target_null \
  --expected-commit "$INTENDED_COMMIT" \
  -- \
  --target-space-null \
  --target-space-null-sample-size 5000 \
  --target-space-null-resamples 500
```

The target-space null is opt-in because it may perform additional VEP and
gnomAD work. To include the optional gnomAD Stratification plots, pass
`--gnomad-stratification` after the launcher's `--` separator.
The report CLI is the source of truth for scientific and
calculation-worker options:

```bash
micromamba run -p "$GAPH_ROOT/envs/analytics" \
  python -m analytics.strategy_report --help
```

`--annotation-support-workers` and `--firth-workers` are operational
parallelism controls; they do not change scientific meaning. Keep both within
the CPUs requested from the launcher. Each annotation-support worker may use up
to `GAPH_ANALYTICS_DUCKDB_MEMORY_LIMIT` (default 2 GB per worker).
The main-process DuckDB calculations use `GAPH_DUCKDB_MEMORY_LIMIT` when set;
otherwise they reserve half the Slurm memory allocation, or half DuckDB's
default limit outside Slurm. These are DuckDB budgets, not total process limits:
leave room for Python/R objects, external tools, and concurrent support workers.

## Monitor And Verify

The launcher prints the Slurm job ID, analytics workspace, and log paths:

```bash
JOB_ID=<printed-job-id>
squeue -j "$JOB_ID"
tail -n 40 "$ANALYTICS_ROOT/slurm/<report-name>.$JOB_ID.out"
tail -n 40 "$ANALYTICS_ROOT/slurm/<report-name>.$JOB_ID.err"
sacct -j "$JOB_ID" --format=JobID,State,Elapsed,MaxRSS,ExitCode
```

As soon as the worker starts, confirm that the `Git commit:` line in stdout
equals `INTENDED_COMMIT`.

A successful analysis contains:

```text
<analytics-root>/analyses/<analysis-id>/manifest.json
<analytics-root>/analyses/<analysis-id>/reports/<report-name>.html
<analytics-root>/analyses/<analysis-id>/performance/<report-name>.json
<analytics-root>/analyses/<analysis-id>/derived/pathogenic_clinvar_support.csv
```

Verify `COMPLETED` with exit code `0:0` before delivering the HTML and CSV from
the same analysis. The CSV can exist before HTML rendering. Preserve the
`reports/` and `derived/` layout so the HTML can link to the CSV. During a long
run or after failure, inspect the performance profile for the latest stage.
Retry the same calculation in the same analytics root to reuse valid source
caches, run-set artifacts, and complete partition checkpoints.

The completed source runs must have the same file membership and metadata
before and after report generation.

## Common Failures

- `Repository commit changed after submission`: the checkout changed while
  the job waited; restore the intended clean revision and resubmit.
- Launcher rejects `--analytics-root` or repeated `--run-dir`: the cluster
  checkout is obsolete; fetch and fast-forward it.
- Source compatibility or overlap error: use runs with one current scientific
  contract and disjoint accepted Gene IDs.
- Missing or changed evidence: restore the exact completed run; do not patch it
  or substitute an old aggregate.
- Node-specific VEP timeout: retry on a node where the cache probe passes,
  using `--slurm-nodelist`.
- DuckDB disk or memory error: use the performance profile and Slurm `MaxRSS`
  to identify the failed stage, then apply the capacity check above.
- `Rscript was not found`: run through the launcher so the declared analytics
  environment is active.
