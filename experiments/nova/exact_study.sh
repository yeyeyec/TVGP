#!/usr/bin/env bash
# Exact posterior on the tree space of the sampler comparison (2-dimensional example),
# compared with the saved SMC and RJ-MCMC runs behind Figure 1 (sampler_comparison/exact.R).
#
#   bash experiments/nova/exact_study.sh check                                 # 300 inputs, one new SMC run
#   RUNS=<sampler-comparison run folder> bash experiments/nova/exact_study.sh full
#
# RUNS holds sim1/rep001..rep010/<smc|rjmcmc>/sampler_result.rds. Run from an unmodified
# snapshot of this repository; RUN_DIR may be set to choose the output.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: exact_study.sh check|full}"
case "$MODE" in
  check) walltime=00:30:00; cpus=8; RUNS="";;
  full) walltime=06:00:00; cpus=16; : "${RUNS:?Set RUNS to the sampler-comparison run folder.}"
        [[ -f "$RUNS/sim1/rep001/smc/sampler_result.rds" ]] || { echo "No sampler results in $RUNS" >&2; exit 1; };;
  *) echo "Mode must be check or full." >&2; exit 2;;
esac
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/exact_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR MODE RUNS
id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task="$cpus" --mem=8G --time="$walltime" \
  --job-name="exact-$MODE" --output="$RUN_DIR/logs/exact_%j.out" "$SNAP/experiments/nova/exact_task.sh")
printf 'job_id\n%s\n' "${id%%;*}" > "$RUN_DIR/jobs.csv"
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
echo "$RUNS" > "$RUN_DIR/runs.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
