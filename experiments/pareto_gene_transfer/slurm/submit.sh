#!/usr/bin/env bash
set -euo pipefail

if (( $# < 4 )); then
  echo 'Usage: submit.sh PREPARED_DATASET BATCH OUTDIR EXPECTED_COMMIT [study options]' >&2
  exit 2
fi
dataset=$1
batch=$2
outdir=$3
expected_commit=$4
shift 4
project_root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
[[ "$dataset" = /* && "$outdir" = /* ]] || { echo 'Absolute dataset and output paths required' >&2; exit 2; }
[[ "$expected_commit" =~ ^[0-9a-f]{40}$ ]] || { echo 'Expected a full Git commit' >&2; exit 2; }
git -C "$project_root" fetch origin main
[[ "$(git -C "$project_root" rev-parse HEAD)" == "$expected_commit" && \
   "$(git -C "$project_root" rev-parse origin/main)" == "$expected_commit" ]] || {
  echo 'Expected the checked-out revision to equal freshly fetched origin/main' >&2; exit 1;
}
[[ -z "$(git -C "$project_root" status --porcelain)" ]] || {
  echo 'Experiment checkout must be clean' >&2; exit 1;
}
mkdir -p "$outdir"
node_options=()
if [[ -n "${GAPH_PARETO_NODELIST:-}" ]]; then
  node_options+=(--nodelist="$GAPH_PARETO_NODELIST")
fi
sbatch --parsable --job-name=pareto_gene_transfer "${node_options[@]}" \
  --partition=main --cpus-per-task="${GAPH_PARETO_CPUS:-16}" \
  --mem="${GAPH_PARETO_MEMORY:-96G}" --time="${GAPH_PARETO_TIME:-08:00:00}" \
  --output="$outdir/slurm-%j.out" --error="$outdir/slurm-%j.err" \
  "$project_root/experiments/pareto_gene_transfer/slurm/run.sbatch" \
  "$project_root" "$expected_commit" "$dataset" "$batch" "$outdir" "$@"
