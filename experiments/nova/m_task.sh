#!/usr/bin/env bash
# One task of the conditioning-set study (see m_study.sh): arm = base | fixed | relearn.
set -euo pipefail
: "${SNAP:?}" "${RUN_DIR:?}" "${MODE:?}"
arm="${1:?arm}"; m="${2:?m}"; rep="${SLURM_ARRAY_TASK_ID:?}"
for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
  [[ -r "$init" ]] && { source "$init"; break; }
done
module load gsl/2.7 >/dev/null 2>&1 || module load gsl >/dev/null 2>&1 || true
module load r/4.5.1 >/dev/null 2>&1 || module load r >/dev/null 2>&1 || true
export R_LIBS_USER=/lustre/hdd/LAS/plma-lab/cye/Rlibs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export TVGP_CPP_CACHE="$RUN_DIR/.cpp_cache/${arm}_m${m}_rep${rep}"
mkdir -p "$TVGP_CPP_CACHE"
r=$(printf '%03d' "$rep")
extra=()
[[ "$MODE" == check ]] && extra+=(--size 400,200 --particles 200)
case "$arm" in
  base) out="$RUN_DIR/base/rep$r" ;;
  fixed) out="$RUN_DIR/fixed_m$m/rep$r"; extra+=(--fixed-tree "$RUN_DIR/base/rep$r") ;;
  relearn) out="$RUN_DIR/relearn_m$m/rep$r" ;;
  *) echo "Unknown arm: $arm" >&2; exit 2 ;;
esac
mkdir -p "$out"
{ hostname; grep -m1 'model name' /proc/cpuinfo; } > "$out/host.txt"
cd "$SNAP"
/usr/bin/time -v -o "$out/resource_usage.txt" \
  Rscript experiments/run.R ablation_n2000 tvgp "$rep" --m "$m" --min-leaf 30 \
  --cores "${SLURM_CPUS_PER_TASK:-4}" --out "$out" ${extra[@]+"${extra[@]}"}
