#!/usr/bin/env bash
# Fixed-partition comparison on Nova (m = 30): on the highest-weight tree of each TVGP fit,
# leaves with separate parameters or with one shared parameter set, and the global Vecchia GP.
#
#   BASE=<m-study run>/base bash experiments/nova/partition_study.sh check|full
#     ablation example (n = 2,000); BASE must come from an m-study run of the same mode, and
#     check uses replication 1 with reduced sizes.
#   EXPERIMENT=<experiment> BASE_TEMPLATE=<fit folder with %03d> \
#   DATA_TEMPLATE=<dataset .rds with %03d> bash experiments/nova/partition_study.sh check|full
#     stored fits and datasets of another experiment, e.g. the smooth example (smooth2d) of
#     the paper's runs; check uses replication 1 at full size.
#
# BASE_TEMPLATE names each replication's folder of fitted_population.rds (default
# $BASE/rep%03d). METHODS lists the arms (default: global_vecchia shared_leaves
# separate_leaves; shared_cov_leaves shares the covariance parameters but not the means and
# variances). Run from an unmodified snapshot of this repository; RUN_DIR may be set to
# choose the output, and WALLTIME and MEM the resources of each task.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: partition_study.sh check|full}"
case "$MODE" in check) reps=1; n_reps=1; walltime=00:20:00;; full) reps=1-10; n_reps=10; walltime=01:00:00;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
EXPERIMENT="${EXPERIMENT:-ablation_n2000}"
if [[ -z "${BASE_TEMPLATE:-}" ]]; then
  : "${BASE:?Set BASE to the base/ folder of an m-study run, or set BASE_TEMPLATE.}"
  BASE_TEMPLATE="$BASE/rep%03d"
fi
DATA_TEMPLATE="${DATA_TEMPLATE:-}"
for r in $(seq 1 "$n_reps"); do
  f="$(printf "$BASE_TEMPLATE" "$r")/fitted_population.rds"
  [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
  if [[ -n "$DATA_TEMPLATE" ]]; then
    f="$(printf "$DATA_TEMPLATE" "$r")"
    [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
  fi
done
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
tag=""; [[ "$EXPERIMENT" == ablation_n2000 ]] || tag="${EXPERIMENT}_"
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/partition_study_${tag}${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE EXPERIMENT BASE_TEMPLATE DATA_TEMPLATE
common=(--parsable --export=ALL --no-requeue --cpus-per-task=4 --mem="${MEM:-6G}" --time="${WALLTIME:-$walltime}")
task="$SNAP/experiments/nova/partition_task.sh"
printf 'method,job_id\n' > "$RUN_DIR/jobs.csv"
for method in ${METHODS:-global_vecchia shared_leaves separate_leaves}; do
  id=$(sbatch "${common[@]}" --array="$reps" --job-name="pstudy-$method" \
    --output="$RUN_DIR/logs/${method}_%A_%a.out" "$task" "$method")
  printf '%s,%s\n' "$method" "${id%%;*}" >> "$RUN_DIR/jobs.csv"
done
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
printf 'experiment=%s\nbase=%s\ndata=%s\n' "$EXPERIMENT" "$BASE_TEMPLATE" "$DATA_TEMPLATE" > "$RUN_DIR/templates.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
