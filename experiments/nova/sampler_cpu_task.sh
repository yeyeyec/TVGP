#!/usr/bin/env bash
# One fit of the sampler CPU-time study (see sampler_cpu_study.sh).
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}"
example="${1:?example}"; method="${2:?method}"; run="${SLURM_ARRAY_TASK_ID:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache/${example}_${method}_${run}"
mkdir -p "$TVGP_CPP_CACHE"
out="$RUN_DIR/$example/$(printf 'run%03d' "$run")/$method"
mkdir -p "$(dirname "$out")"
{ hostname; grep -m1 'model name' /proc/cpuinfo; nproc; } > "$RUN_DIR/logs/host_${example}_${method}_${run}.txt"
cd "$SNAP"
/usr/bin/time -v -o "$RUN_DIR/logs/resource_${example}_${method}_${run}.txt" \
  Rscript sampler_comparison/run.R fit "$example" "$run" "$method" \
  --cores "${SLURM_CPUS_PER_TASK:?}" --out "$out"
