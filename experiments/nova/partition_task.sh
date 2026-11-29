#!/usr/bin/env bash
# One task of the fixed-partition comparison (see partition_study.sh).
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}" "${MODE:?}" "${EXPERIMENT:?}" "${BASE_TEMPLATE:?}"
method="${1:?method}"; rep="${SLURM_ARRAY_TASK_ID:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache/${method}_rep${rep}"
mkdir -p "$TVGP_CPP_CACHE"
r=$(printf '%03d' "$rep")
out="$RUN_DIR/$method/rep$r"
extra=()
if [[ -n "${DATA_TEMPLATE:-}" ]]; then extra+=(--data-file "$(printf "$DATA_TEMPLATE" "$rep")")
elif [[ "$MODE" == check ]]; then extra+=(--size 400,200); fi
if [[ "$method" != global_vecchia ]]; then extra+=(--fixed-tree "$(printf "$BASE_TEMPLATE" "$rep")"); fi
mkdir -p "$out"
{ hostname; grep -m1 'model name' /proc/cpuinfo; } > "$out/host.txt"
cd "$SNAP"
/usr/bin/time -v -o "$out/resource_usage.txt" \
  Rscript experiments/run.R "$EXPERIMENT" "$method" "$rep" --m 30 --min-leaf 30 \
  --cores "${SLURM_CPUS_PER_TASK:-4}" --out "$out" ${extra[@]+"${extra[@]}"}
