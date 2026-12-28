#!/bin/bash
#SBATCH --job-name=bc1_sets
#SBATCH --output=logs/bc1_1_sets.%A_%a.out
#SBATCH --error=logs/bc1_1_sets.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --mem=12G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# bc1 / 1 — runs bc1_1_sets.py (see its header): all pilot plants in one job, or one plant per array task (full). Env: python with numpy and pandas (machine_learning).
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
mkdir -p "$BC1_DIR"
if [[ $BC1_SCOPE == full ]]; then   # one teosinte plant per array task (plants.txt from bc1_1 --list_only)
  IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>}}
  (( ${#BC1_PLANTS[@]} )) || die "no ${BC1_DIR}/plants.txt: run 'bash bc1_submit.sh sets full'"
  (( IDX <= ${#BC1_PLANTS[@]} )) || { echo "task ${IDX}: no plant"; exit 0; }
  P=${BC1_PLANTS[$((IDX - 1))]}
  [[ -s ${BC1_DIR}/sets/${P}.alt.fa && -s ${BC1_DIR}/sets/${P}.summary.tsv ]] && { echo "${P}: done already"; exit 0; }
  python "${HERE}/bc1_1_sets.py" --disc "$BC1_DISC" --table "$BC1_TABLE" --pools "${D11}/pools.tsv" --ref "$REF" \
    --plants "$P" --no_pools --tier "$BC1_TIER" --flank "$BC1_FLANK" --out "$BC1_DIR"
else
  python "${HERE}/bc1_1_sets.py" --disc "$BC1_DISC" --table "$BC1_TABLE" --pools "${D11}/pools.tsv" --ref "$REF" \
    --plants "$(IFS=,; echo "${BC1_PLANTS[*]}")" --tier "$BC1_TIER" --flank "$BC1_FLANK" --ok_labels "$BC1_OK_LABELS" \
    --skip_groups "$BC1_SKIP_GROUPS" --out "$BC1_DIR"
fi
