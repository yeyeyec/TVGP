#!/usr/bin/env bash
# Conditioning sets and prediction errors near tree boundaries (experiments/boundary.R) on Nova.
#
#   EXPERIMENT=<experiment> TVGP_TEMPLATE=<TVGP fit folder with %03d> \
#   ARMS=<name=folder with %03d,...> [DATA_TEMPLATE=<dataset .rds with %03d>] \
#     bash experiments/nova/boundary_study.sh check|full
#
# check analyses replication 1 and full replications 1-10, in one task. The inputs may still be
# running when SBATCH_DEPENDENCY names their jobs. Run from an unmodified snapshot of this
# repository; RUN_DIR may be set to choose the output.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: boundary_study.sh check|full}"
case "$MODE" in check) REPS=1-1; walltime=00:30:00;; full) REPS=1-10; walltime=01:00:00;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
: "${EXPERIMENT:?Set EXPERIMENT.}" "${TVGP_TEMPLATE:?Set TVGP_TEMPLATE.}"
ARMS="${ARMS:-}"; DATA_TEMPLATE="${DATA_TEMPLATE:-}"
f="$(printf "$TVGP_TEMPLATE" 1)/fitted_population.rds"
[[ -f "$f" ]] || { echo "Missing $f" >&2; exit 1; }
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/boundary_${EXPERIMENT}_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR EXPERIMENT TVGP_TEMPLATE ARMS DATA_TEMPLATE REPS
id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task=2 --mem="${MEM:-4G}" \
  --time="${WALLTIME:-$walltime}" --job-name="boundary-$EXPERIMENT" \
  --output="$RUN_DIR/logs/boundary_%j.out" "$SNAP/experiments/nova/boundary_task.sh")
printf 'job_id\n%s\n' "${id%%;*}" > "$RUN_DIR/jobs.csv"
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
printf 'experiment=%s\ntvgp=%s\narms=%s\ndata=%s\nreps=%s\n' "$EXPERIMENT" "$TVGP_TEMPLATE" \
  "$ARMS" "$DATA_TEMPLATE" "$REPS" > "$RUN_DIR/templates.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
