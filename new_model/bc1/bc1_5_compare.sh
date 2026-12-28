#!/bin/bash
#SBATCH --job-name=bc1_compare
#SBATCH --output=logs/bc1_5_compare.%j.out
#SBATCH --error=logs/bc1_5_compare.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --mem=48G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# bc1 / 5 — runs bc1_5_compare.py (see its header). Env: python with numpy and pandas (machine_learning).
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"
export FX_RUN=with_levels
source "${HERE}/../fix1/fx1_config.sh"; source "${HERE}/bc1_config.sh"
python "${HERE}/bc1_5_compare.py" --bc1_dir "$BC1_DIR" --old_dir "${FXR}/hmm" --ref_b73 "${D19}/B73.tsv.gz" --rho "$BC1_PREV_RHO" --new_dir "$BC1_HMM_DIR" \
  --pools_name "$(basename "$BC1_POOLS")"
