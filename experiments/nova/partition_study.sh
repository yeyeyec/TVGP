#!/usr/bin/env bash
# Fixed-partition comparison on Nova (ablation example, n = 2,000, m = 30): on the
# highest-weight tree of each m = 30 fit of the conditioning-set study, leaves with separate
# parameters or with one shared parameter set, and the global Vecchia GP.
#
#   BASE=<m-study run>/base bash experiments/nova/partition_study.sh check   # replication 1, reduced sizes
#   BASE=<m-study run>/base bash experiments/nova/partition_study.sh full    # replications 1-10
#
# BASE must come from an m-study run of the same mode. Run from an unmodified snapshot of
# this repository; RUN_DIR may be set to choose the output.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: partition_study.sh check|full}"
case "$MODE" in check) reps=1; n_reps=1; walltime=00:20:00;; full) reps=1-10; n_reps=10; walltime=01:00:00;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
: "${BASE:?Set BASE to the base/ folder of an m-study run.}"
for r in $(seq 1 "$n_reps"); do
  f=$(printf '%s/rep%03d/fitted_population.rds' "$BASE" "$r")
  [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
done
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/partition_study_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE BASE
common=(--parsable --export=ALL --no-requeue --cpus-per-task=4 --mem=6G --time="$walltime")
task="$SNAP/experiments/nova/partition_task.sh"
printf 'method,job_id\n' > "$RUN_DIR/jobs.csv"
for method in global_vecchia shared_leaves separate_leaves; do
  id=$(sbatch "${common[@]}" --array="$reps" --job-name="pstudy-$method" \
    --output="$RUN_DIR/logs/${method}_%A_%a.out" "$task" "$method")
  printf '%s,%s\n' "$method" "${id%%;*}" >> "$RUN_DIR/jobs.csv"
done
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
echo "$BASE" > "$RUN_DIR/base.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
