#!/usr/bin/env bash
# One task of integrated_study.sh.
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}" "${MODE:?}" "${EXPERIMENT:?}" "${BASE_TEMPLATE:?}" "${DRAWS:?}"
rep="${SLURM_ARRAY_TASK_ID:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache/rep${rep}"
mkdir -p "$TVGP_CPP_CACHE"
out="$RUN_DIR/rep$(printf '%03d' "$rep")"
extra=()
[[ -n "${DATA_TEMPLATE:-}" ]] && extra+=(--data-file "$(printf "$DATA_TEMPLATE" "$rep")")
mkdir -p "$out"
{ hostname; grep -m1 'model name' /proc/cpuinfo; } > "$out/host.txt"
cd "$SNAP"
/usr/bin/time -v -o "$out/resource_usage.txt" \
  Rscript experiments/run.R "$EXPERIMENT" integrated "$rep" --fixed-tree "$(printf "$BASE_TEMPLATE" "$rep")" \
  --draws "$DRAWS" --cores "${SLURM_CPUS_PER_TASK:-8}" --out "$out" ${extra[@]+"${extra[@]}"}
