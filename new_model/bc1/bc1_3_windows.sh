#!/bin/bash
#SBATCH --job-name=bc1_windows
#SBATCH --output=logs/bc1_3_windows.%j.out
#SBATCH --error=logs/bc1_3_windows.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --mem=24G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# bc1 / 3 — runs bc1_3_windows.py (see its header). Env: python with numpy and pandas (machine_learning).
# Our calls: the committed fix1 tracts (data/introgression_fix1/tracts_all.tsv.gz).
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
TRACTS=${TRACTS:-${HERE}/../../data/introgression_fix1/tracts_all.tsv.gz}
[[ -s $TRACTS ]] || die "missing ${TRACTS} (git pull)"
python "${HERE}/bc1_3_windows.py" --bc1_dir "$BC1_DIR" --tracts "$TRACTS" \
  --plants "$(IFS=,; echo "${BC1_PLANTS[*]}")" --window "$KMER_WINDOW" --hmm_windows "${D19}/B73.tsv.gz"
