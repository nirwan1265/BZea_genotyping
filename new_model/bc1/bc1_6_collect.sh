#!/bin/bash
#SBATCH --job-name=bc1_collect
#SBATCH --output=logs/bc1_6_collect.%j.out
#SBATCH --error=logs/bc1_6_collect.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --mem=16G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1 / 6 — full run only: the calls for every pool, as fix1 step 5 writes them.
#   ${BC1_DIR}/hmm_all/ holds one link per pool: the BC1 run's .npz where there is one (bc1_4), otherwise the
#   with_levels .npz (pools with no usable BC1 pool, and the B73 controls). Then final_script/21_kmer_collect.py,
#   unchanged except --rho: rho stays at BC1_PREV_RHO (1.5), so only the BC1 term changes the calls.
#   Output: ${BC1_DIR}/introgression/ (rho_loglik.tsv, pool_summary.tsv, tracts_all.tsv.gz, block figures)
# Env: python with numpy (machine_learning). Submitted by: bash bc1_submit.sh hmm full (after bc1_5)
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"
export FX_RUN=with_levels
source "${HERE}/../fix1/fx1_config.sh"; source "${HERE}/bc1_config.sh"
[[ $BC1_SCOPE == full ]] || die "bc1_6 is for the full run (BC1_SCOPE=full)"
FINAL_DIR=$(cd "${HERE}/../../final_script" && pwd)
ALL=${BC1_DIR}/hmm_all; rm -rf "$ALL"; mkdir -p "$ALL"
nb=0; no=0
for f in "${FXR}"/hmm/*.npz; do
  S=$(basename "$f" .npz)
  if [[ -s ${BC1_HMM_DIR}/${S}.npz ]]; then ln -s "${BC1_HMM_DIR}/${S}.npz" "${ALL}/${S}.npz"; nb=$((nb + 1))
  else ln -s "$f" "${ALL}/${S}.npz"; no=$((no + 1)); fi
done
echo "hmm_all: ${nb} pools from the BC1 run, ${no} from with_levels"
python "${FINAL_DIR}/21_kmer_collect.py" --hmm_dir "$ALL" --ref_dir "$D19" --out_dir "${BC1_DIR}/introgression" \
  --window "$KMER_WINDOW" --noisy_sigma "$KMER_NOISY_SIGMA" --rho "$BC1_PREV_RHO"
