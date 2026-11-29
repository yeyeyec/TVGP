#!/usr/bin/env bash
# The task of boundary_study.sh.
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}" "${EXPERIMENT:?}" "${TVGP_TEMPLATE:?}" "${REPS:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache"
mkdir -p "$TVGP_CPP_CACHE"
extra=()
if [[ -n "${ARMS:-}" ]]; then extra+=(--arms "$ARMS"); fi
if [[ -n "${DATA_TEMPLATE:-}" ]]; then extra+=(--data-template "$DATA_TEMPLATE"); fi
{ hostname; grep -m1 'model name' /proc/cpuinfo; } > "$RUN_DIR/host.txt"
cd "$SNAP"
/usr/bin/time -v -o "$RUN_DIR/resource_usage.txt" \
  Rscript experiments/boundary.R "$EXPERIMENT" --tvgp "$TVGP_TEMPLATE" --reps "$REPS" \
  --out "$RUN_DIR/results" ${extra[@]+"${extra[@]}"}
