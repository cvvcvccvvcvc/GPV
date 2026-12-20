#!/usr/bin/env bash
set -euo pipefail

project_root=$1
expected_commit=$2
dataset=$3
batch=$4
outdir=$5
shift 5
source "$HOME/.gaph_v2_cluster_env.sh"
: "${GAPH_ROOT:?Missing GAPH_ROOT}"
[[ "$(git -C "$project_root" rev-parse HEAD)" == "$expected_commit" ]] || {
  echo 'Experiment revision changed after submission' >&2; exit 1;
}
[[ -z "$(git -C "$project_root" status --porcelain)" ]] || {
  echo 'Experiment checkout became dirty' >&2; exit 1;
}
cd "$project_root"
export PATH="$GAPH_ROOT/envs/analytics/bin:$PATH"
export OPENBLAS_NUM_THREADS=1
exec "$GAPH_ROOT/envs/analytics/bin/python" -m experiments.pareto_gene_transfer \
  --prepared-dataset "$dataset" --batch "$batch" --outdir "$outdir" "$@"
