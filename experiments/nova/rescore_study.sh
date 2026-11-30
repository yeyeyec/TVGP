#!/usr/bin/env bash
# Predictions after rescoring the leaves of saved fits with their default-start fits
# (experiments/rescore_predict.R), using the leaves.csv files of a reoptimize_study.sh run.
#
#   EXPERIMENT=storm_full BASE_TEMPLATE=<dir>/rep%03d DATA_TEMPLATE=<file with %03d> \
#     LEAVES_TEMPLATE=<reoptimize run>/rep%03d/leaves.csv bash experiments/nova/rescore_study.sh check|full
#
# check: replication 1; full: replications 1-10. Run from an unmodified snapshot of this
# repository; RUN_DIR, WALLTIME, MEM and CPUS may be set.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: rescore_study.sh check|full}"
: "${EXPERIMENT:?Set EXPERIMENT.}" "${BASE_TEMPLATE:?Set BASE_TEMPLATE.}" "${DATA_TEMPLATE:?Set DATA_TEMPLATE.}" \
  "${LEAVES_TEMPLATE:?Set LEAVES_TEMPLATE.}"
case "$MODE" in check) reps=1; n_reps=1;; full) reps=1-10; n_reps=10;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
for r in $(seq 1 "$n_reps"); do
  for f in "$(printf "$BASE_TEMPLATE" "$r")/fitted_population.rds" "$(printf "$DATA_TEMPLATE" "$r")" \
    "$(printf "$LEAVES_TEMPLATE" "$r")"; do [[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }; done
done
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/rescore_${EXPERIMENT}_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE EXPERIMENT BASE_TEMPLATE DATA_TEMPLATE LEAVES_TEMPLATE
id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task="${CPUS:-8}" --mem="${MEM:-12G}" \
  --time="${WALLTIME:-01:00:00}" --array="$reps" --job-name="rescore-$EXPERIMENT" \
  --output="$RUN_DIR/logs/rescore_%A_%a.out" "$SNAP/experiments/nova/rescore_task.sh")
printf 'job_id\n%s\n' "${id%%;*}" > "$RUN_DIR/jobs.csv"
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
printf '%s\n%s\n%s\n' "$BASE_TEMPLATE" "$DATA_TEMPLATE" "$LEAVES_TEMPLATE" > "$RUN_DIR/templates.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
