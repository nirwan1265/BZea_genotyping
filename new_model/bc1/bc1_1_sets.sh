#!/bin/bash
#SBATCH --job-name=bc1_sets
#SBATCH --output=logs/bc1_1_sets.%j.out
#SBATCH --error=logs/bc1_1_sets.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --mem=12G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# bc1 / 1 — runs bc1_1_sets.py (see its header). Env: python with numpy and pandas (machine_learning).
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
mkdir -p "$BC1_DIR"
python "${HERE}/bc1_1_sets.py" --disc "$BC1_DISC" --table "$BC1_TABLE" --pools "${D11}/pools.tsv" --ref "$REF" \
  --plants "$(IFS=,; echo "${BC1_PLANTS[*]}")" --tier "$BC1_TIER" --flank "$BC1_FLANK" --ok_labels "$BC1_OK_LABELS" \
  --out "$BC1_DIR"
