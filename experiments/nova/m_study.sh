#!/usr/bin/env bash
# Conditioning-set study on Nova (ablation example, n = 2,000): m = 15, 30, 60 with the minimum
# leaf size held at 30, first on the trees of the m = 30 fits (fixed partition), then with the
# trees learned again.
#
#   bash experiments/nova/m_study.sh check   # reduced sizes, replication 1 of every arm
#   bash experiments/nova/m_study.sh full    # replications 1-10
#
# Run from an unmodified snapshot of this repository; RUN_DIR may be set to choose the output.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: m_study.sh check|full}"
case "$MODE" in check) reps=1; walltime=00:30:00;; full) reps=1-10; walltime=04:00:00;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/m_study_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE
common=(--parsable --export=ALL --no-requeue --cpus-per-task=4 --mem=6G --time="$walltime")
task="$SNAP/experiments/nova/m_task.sh"
submit() { local id; id=$(sbatch "${common[@]}" "$@"); echo "${id%%;*}"; }

base=$(submit --array="$reps" --job-name=mstudy-base --output="$RUN_DIR/logs/base_%A_%a.out" "$task" base 30)
printf 'arm,m,job_id\nbase,30,%s\n' "$base" > "$RUN_DIR/jobs.csv"
for m in 15 30 60; do
  id=$(submit --dependency="afterok:$base" --array="$reps" --job-name="mstudy-fixed$m" \
    --output="$RUN_DIR/logs/fixed${m}_%A_%a.out" "$task" fixed "$m")
  printf 'fixed,%s,%s\n' "$m" "$id" >> "$RUN_DIR/jobs.csv"
done
for m in 15 60; do
  id=$(submit --array="$reps" --job-name="mstudy-relearn$m" \
    --output="$RUN_DIR/logs/relearn${m}_%A_%a.out" "$task" relearn "$m")
  printf 'relearn,%s,%s\n' "$m" "$id" >> "$RUN_DIR/jobs.csv"
done
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
