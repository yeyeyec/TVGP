#!/usr/bin/env bash
# CPU time of the SMC and RJ-MCMC fits of the sampler comparison (Section 4.2, Figure 1) on
# Nova. Each fit (sampler_comparison/run.R fit) is its own task; its fit_summary.csv records
# the wall-clock and CPU time of the fit, and /usr/bin/time that of the whole task. SMC is
# allocated 16 cores, as in the paper. An RJ-MCMC chain scores only the few new leaves of one
# proposal at a time and is allocated RJ_CPUS cores (default 4); its results do not depend on
# the number of cores.
#
#   bash experiments/nova/sampler_cpu_study.sh check   # two-dimensional example, run 1
#   bash experiments/nova/sampler_cpu_study.sh full    # both examples, runs 1-10
#
# Run from an unmodified snapshot of this repository; RUN_DIR may be set to choose the output.
set -euo pipefail
SNAP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MODE="${1:?Usage: sampler_cpu_study.sh check|full}"
case "$MODE" in check) examples="sim1"; runs=1;; full) examples="sim1 ns10_axis"; runs=1-10;;
  *) echo "Mode must be check or full." >&2; exit 2;; esac
command -v sbatch >/dev/null || { echo "sbatch is unavailable." >&2; exit 1; }
[[ -z "$(git -C "$SNAP" status --porcelain)" ]] || { echo "The snapshot has uncommitted changes." >&2; exit 1; }
RUN_DIR="${RUN_DIR:-/lustre/hdd/LAS/plma-lab/cye/tvgp_revision2/runs/sampler_cpu_${MODE}_$(date +%Y%m%d_%H%M%S)}"
[[ ! -e "$RUN_DIR" ]] || { echo "Run already exists: $RUN_DIR" >&2; exit 1; }
mkdir -p "$RUN_DIR/logs"
export SNAP RUN_DIR
task="$SNAP/experiments/nova/sampler_cpu_task.sh"
printf 'example,method,cpus,job_id\n' > "$RUN_DIR/jobs.csv"
for example in $examples; do
  for method in smc rjmcmc; do
    if [[ "$method" == smc ]]; then cpus=16; else cpus="${RJ_CPUS:-4}"; fi
    if [[ "$example" == sim1 ]]; then walltime=01:00:00; else walltime=05:00:00; fi
    id=$(sbatch --parsable --export=ALL --no-requeue --cpus-per-task="$cpus" --mem=8G \
      --time="$walltime" --array="$runs" --job-name="cpu-$example-$method" \
      --output="$RUN_DIR/logs/${example}_${method}_%A_%a.out" "$task" "$example" "$method")
    printf '%s,%s,%s,%s\n' "$example" "$method" "$cpus" "${id%%;*}" >> "$RUN_DIR/jobs.csv"
  done
done
git -C "$SNAP" rev-parse HEAD > "$RUN_DIR/commit.txt"
env | grep '^SBATCH_' > "$RUN_DIR/sbatch_env.txt" || true
cat "$RUN_DIR/jobs.csv"
echo "Results: $RUN_DIR"
