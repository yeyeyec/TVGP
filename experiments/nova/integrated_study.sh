#!/usr/bin/env bash
# Integrated leaf parameters at prediction on Nova: for saved fitted populations, pointwise
# predictions with plug-in leaf parameters and with the parameters integrated over their
# Laplace approximation (method "integrated" of experiments/run.R).
#
#   EXPERIMENT=ns10_axis BASE_TEMPLATE=<dir>/rep%03d bash experiments/nova/integrated_study.sh check|full
#
# BASE_TEMPLATE gives each replication's folder holding fitted_population.rds, with %03d for
# the replication. check: replication 1 with 5 draws per leaf; full: replications 1-10 with
# 50. Run from an unmodified snapshot of this repository; RUN_DIR may be set.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: integrated_study.sh check|full}"
: "${EXPERIMENT:?Set EXPERIMENT.}" "${BASE_TEMPLATE:?Set BASE_TEMPLATE.}"
case "$MODE" in check) reps=1; n_reps=1; DRAWS=5; walltime=00:30:00;;
  full) reps=1-10; n_reps=10; DRAWS=50; walltime=02:00:00;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
for r in $(seq 1 "$n_reps"); do
  f="$(printf "$BASE_TEMPLATE" "$r")/fitted_population.rds"
  [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
done
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/integrated_${EXPERIMENT}_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE EXPERIMENT BASE_TEMPLATE DRAWS
id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task=8 --mem=12G --time="$walltime" \
  --array="$reps" --job-name="integ-$EXPERIMENT" --output="$RUN_DIR/logs/integrated_%A_%a.out" \
  "$SNAP/experiments/nova/integrated_task.sh")
printf 'job_id\n%s\n' "${id%%;*}" > "$RUN_DIR/jobs.csv"
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
echo "$BASE_TEMPLATE" > "$RUN_DIR/base_template.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
