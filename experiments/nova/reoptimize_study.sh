#!/usr/bin/env bash
# Leaf scores from different starting values on Nova (experiments/reoptimize_leaves.R): for
# saved fitted populations, every leaf of the final trees is optimized again from its parent's
# fitted parameters and from the default starting values, and compared with the stored score.
#
#   EXPERIMENT=storm_full BASE_TEMPLATE=<dir>/rep%03d DATA_TEMPLATE=<file with %03d> \
#     bash experiments/nova/reoptimize_study.sh check|full
#
# BASE_TEMPLATE gives each replication's folder holding fitted_population.rds and
# DATA_TEMPLATE its stored dataset, both with %03d for the replication. check: replication 1;
# full: replications 1-10. Run from an unmodified snapshot of this repository; RUN_DIR,
# WALLTIME, MEM and CPUS may be set.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: reoptimize_study.sh check|full}"
: "${EXPERIMENT:?Set EXPERIMENT.}" "${BASE_TEMPLATE:?Set BASE_TEMPLATE.}" "${DATA_TEMPLATE:?Set DATA_TEMPLATE.}"
case "$MODE" in check) reps=1; n_reps=1;; full) reps=1-10; n_reps=10;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
for r in $(seq 1 "$n_reps"); do
  f="$(printf "$BASE_TEMPLATE" "$r")/fitted_population.rds"; [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
  g="$(printf "$DATA_TEMPLATE" "$r")"; [[ -f "$g" ]] || { echo "Missing $g" >&2; exit 1; }
done
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/reoptimize_${EXPERIMENT}_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE EXPERIMENT BASE_TEMPLATE DATA_TEMPLATE
id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task="${CPUS:-8}" --mem="${MEM:-12G}" \
  --time="${WALLTIME:-06:00:00}" --array="$reps" --job-name="reopt-$EXPERIMENT" \
  --output="$RUN_DIR/logs/reoptimize_%A_%a.out" "$SNAP/experiments/nova/reoptimize_task.sh")
printf 'job_id\n%s\n' "${id%%;*}" > "$RUN_DIR/jobs.csv"
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
printf '%s\n%s\n' "$BASE_TEMPLATE" "$DATA_TEMPLATE" > "$RUN_DIR/templates.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
