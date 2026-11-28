#!/usr/bin/env bash
# The exact-posterior task of exact_study.sh.
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}" "${MODE:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache"
mkdir -p "$TVGP_CPP_CACHE"
out="$RUN_DIR/exact"
extra=()
if [[ "$MODE" == check ]]; then extra+=(--toy --smc 5000); else extra+=(--runs "${RUNS:?}"); fi
mkdir -p "$out"
{ hostname; grep -m1 'model name' /proc/cpuinfo; } > "$out/host.txt"
cd "$SNAP"
/usr/bin/time -v -o "$out/resource_usage.txt" \
  Rscript sampler_comparison/exact.R sim1 --cores "${SLURM_CPUS_PER_TASK:-8}" --out "$out" "${extra[@]}"
