#!/bin/bash
#SBATCH --job-name=bc1_hmm
#SBATCH --output=logs/bc1_4_hmm.%A_%a.out
#SBATCH --error=logs/bc1_4_hmm.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=10:00:00
#SBATCH --mem=12G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1 / 4 — the fix1 HMM (with_levels settings, unchanged) plus the BC1 teosinte-allele term, on the pilot pools.
#   Same call as new_model/fix1/fx1_4_run_hmm.sh under fx1_submit_levels.sh, with --bc1_windows and --bc1_prev_dir
#   (the with_levels calls, to set each pool's BC1 background and full rate). BC1_HMM_POOLS_PER_TASK pools per task.
#   Output: ${BC1_HMM_DIR}/<SAMPLE>.npz. Env: python with numpy, scipy, pandas (machine_learning).
#   Submitted by: bash bc1_submit.sh hmm
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"
export FX_RUN=with_levels FX_LEVEL_DIR=${KMER_DIR}/new_model/levels
source "${HERE}/../fix1/fx1_config.sh"; source "${HERE}/bc1_config.sh"
FINAL_DIR=$(cd "${HERE}/../../final_script" && pwd); MAP_DIR=${FINAL_DIR}/genetic_maps
python -c "import numpy, scipy, pandas" 2> /dev/null || die "python here lacks numpy/scipy/pandas: activate machine_learning before submitting"
BW=${BC1_DIR}/bc1_hmm_windows.tsv.gz; PREV=${FXR}/hmm
[[ -s $BW ]] || die "missing ${BW} (rerun: bash bc1_submit.sh windows)"
[[ -n $(ls "${PREV}"/*.npz 2> /dev/null) ]] || die "no with_levels calls in ${PREV}"
IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>}}
OUT=${BC1_HMM_DIR}; mkdir -p "$OUT"
mapfile -t POOLS < <(awk -F'\t' 'NR > 1 && $2 == "donor" {print $1}' "${BC1_DIR}/pilot_pools.tsv")
FIRST=$(( (IDX - 1) * BC1_HMM_POOLS_PER_TASK ))
(( FIRST < ${#POOLS[@]} )) || { echo "task ${IDX}: no pools"; exit 0; }
TODO=()
for (( i = FIRST; i < FIRST + BC1_HMM_POOLS_PER_TASK && i < ${#POOLS[@]}; i++ )); do
  [[ -s ${OUT}/${POOLS[$i]}.npz ]] || TODO+=("${POOLS[$i]}")
done
(( ${#TODO[@]} )) || { echo "task ${IDX}: all done already"; exit 0; }
ASMS=$(for a in "${DONOR_ASSEMBLIES[@]}"; do IFS=: read -r n t _ <<< "$a"; echo "${n}:${t}"; done | paste -sd,)
python "${HERE}/../fix1/fx1_kmer_hmm.py" --d_spread --level_dir "$FX_LEVEL_DIR" --fix_dir "${FX}/choice" --new_win_dir "${FX}/windows" --new_ref_dir "${FX}/sets" \
  --min_new "$FX_MIN_NEW" --samples "$(IFS=,; echo "${TODO[*]}")" --pools_tsv "${D11}/pools.tsv" --win_dir "$D16" --ref_dir "$D19" \
  --assemblies "$ASMS" --map_dir "$MAP_DIR" --out_dir "$OUT" --plants "$KMER_PLANTS" \
  --bc1_windows "$BW" --bc1_prev_dir "$PREV" --bc1_prev_rho "$BC1_PREV_RHO"
