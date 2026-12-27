#!/bin/bash
# =============================================================================
# bc1 pilot — submit one part at a time, each with its env active (run on the login node, from new_model/bc1/):
#     cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1
#     bash bc1_submit.sh sets      # python env (machine_learning): k-mer lists from the BC1 SNP sites (bc1_1)
#     bash bc1_submit.sh count     # k-mer env (kmer_env): one KMC set (bc1_2_prep), then every pilot pool (bc1_2, %100)
#     bash bc1_submit.sh windows   # python env again: windows, our calls, donor-plant test (bc1_3)
#     bash bc1_submit.sh hmm       # python env: the fix1 HMM + BC1 term on the pilot pools (bc1_4), then the comparison (bc1_5)
#   count waits for sets, and windows waits for count, if they are still queued or running.
#   Safe to rerun: finished pieces are skipped. Outputs in ${BC1_DIR} (new_model/bc1 under KMER_DIR).
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
source ../../final_script/config.sh; source ./bc1_config.sh
mkdir -p logs "$BC1_DIR"
PART=${1:-}
dep_on() {  # afterok on a saved job id, only if that job is still in the queue
  local f=logs/bc1_${1}_jobs.txt j
  [[ -s $f ]] || return 0
  j=$(tail -1 "$f")
  squeue -h -j "$j" 2> /dev/null | grep -q . && echo "--dependency=afterok:${j}" || true
}
case $PART in
  sets)
    J=$(sbatch --parsable bc1_1_sets.sh); echo "$J" > logs/bc1_sets_jobs.txt
    echo "submitted sets: ${J}. When it ends: activate kmer_env and run: bash bc1_submit.sh count" ;;
  count)
    D=$(dep_on sets)
    if [[ -z $D ]]; then [[ -s ${BC1_DIR}/pilot_pools.tsv ]] || die "no ${BC1_DIR}/pilot_pools.tsv: run 'bash bc1_submit.sh sets' first"; fi
    JP=$(sbatch --parsable ${D} bc1_2_prep.sh)
    if [[ -s ${BC1_DIR}/pilot_pools.tsv ]]; then NP=$(( $(wc -l < "${BC1_DIR}/pilot_pools.tsv") - 1 )); else NP=220; fi
    NT=$(( (NP + BC1_POOLS_PER_TASK - 1) / BC1_POOLS_PER_TASK ))
    JC=$(sbatch --parsable --dependency=afterok:${JP} --array=1-${NT}%100 bc1_2_count.sh)
    echo "$JC" > logs/bc1_count_jobs.txt
    echo "submitted prep ${JP} -> count ${JC} (${NP} pools, ${NT} tasks). When it ends: activate machine_learning and run: bash bc1_submit.sh windows" ;;
  windows)
    D=$(dep_on count); D=${D/afterok/afterany}
    J=$(sbatch --parsable ${D} bc1_3_windows.sh)
    echo "submitted windows: ${J}. Output: ${BC1_DIR}/bc1_3_summary.txt" ;;
  hmm)
    [[ -s ${BC1_DIR}/bc1_pilot_windows.tsv.gz ]] || die "no ${BC1_DIR}/bc1_pilot_windows.tsv.gz: run 'bash bc1_submit.sh windows' first"
    NP=$(awk -F'\t' 'NR > 1 && $2 == "donor"' "${BC1_DIR}/pilot_pools.tsv" | wc -l)
    NT=$(( (NP + BC1_HMM_POOLS_PER_TASK - 1) / BC1_HMM_POOLS_PER_TASK ))
    JH=$(sbatch --parsable --array=1-${NT}%100 bc1_4_hmm.sh)
    JC=$(sbatch --parsable --dependency=afterok:${JH} bc1_5_compare.sh)
    echo "submitted hmm ${JH} (${NP} pools, ${NT} tasks) -> compare ${JC}. Output: ${BC1_DIR}/bc1_5_summary.txt" ;;
  *) die "usage: bash bc1_submit.sh sets|count|windows|hmm" ;;
esac
