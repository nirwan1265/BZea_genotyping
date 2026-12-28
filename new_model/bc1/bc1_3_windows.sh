#!/bin/bash
#SBATCH --job-name=bc1_windows
#SBATCH --output=logs/bc1_3_windows.%A_%a.out
#SBATCH --error=logs/bc1_3_windows.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --mem=24G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# bc1 / 3 — runs bc1_3_windows.py (see its header): pilot in one job; full = one plant per array task, then 'merge'. Env: python with numpy and pandas (machine_learning).
# Our calls: the committed fix1 tracts (data/introgression_fix1/tracts_all.tsv.gz).
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
TRACTS=${TRACTS:-${HERE}/../../data/introgression_fix1/tracts_all.tsv.gz}
[[ -s $TRACTS ]] || die "missing ${TRACTS} (git pull)"
if [[ $BC1_SCOPE != full ]]; then
  python "${HERE}/bc1_3_windows.py" --bc1_dir "$BC1_DIR" --tracts "$TRACTS" \
    --plants "$(IFS=,; echo "${BC1_PLANTS[*]}")" --window "$KMER_WINDOW" --hmm_windows "${D19}/B73.tsv.gz"
elif [[ ${1:-} == merge ]]; then                 # full: join the per-plant tables (after the array)
  python "${HERE}/bc1_3_windows.py" --bc1_dir "$BC1_DIR" --tracts "$TRACTS" --plants - --merge
else                                             # full: one teosinte plant per array task
  IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>|merge}}
  (( IDX <= ${#BC1_PLANTS[@]} )) || { echo "task ${IDX}: no plant"; exit 0; }
  P=${BC1_PLANTS[$((IDX - 1))]}
  [[ -s ${BC1_DIR}/hmm_windows/${P}.tsv.gz && -s ${BC1_DIR}/summary/${P}.txt ]] && { echo "${P}: done already"; exit 0; }
  [[ -s ${BC1_DIR}/sets/${P}.ALT.txt.gz ]] || { echo "${P}: no k-mer set (left out in bc1_2_prep); skipped"; exit 0; }
  python "${HERE}/bc1_3_windows.py" --bc1_dir "$BC1_DIR" --tracts "$TRACTS" --plants - --plant "$P" --pools_name pools.tsv \
    --window "$KMER_WINDOW" --hmm_windows "${D19}/B73.tsv.gz"
fi
