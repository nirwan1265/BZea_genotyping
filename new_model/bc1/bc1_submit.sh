#!/bin/bash
# =============================================================================
# bc1 — submit one part at a time, each with its env active (run on the login node, from new_model/bc1/).
# Second argument: pilot (default; 6 plants, done) or full (every teosinte plant with usable lines).
#     cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1
#     bash bc1_submit.sh sets full      # python env (machine_learning): pools + plant list here (seconds), then
#                                       #   k-mer lists from the BC1 SNP sites, one array task per plant (bc1_1)
#     bash bc1_submit.sh count full     # k-mer env (kmer_env): KMC sets (bc1_2_prep; full: one per plant + ALT_ALL),
#                                       #   then every pool (bc1_2, %100)
#     bash bc1_submit.sh windows full   # python env again: BC1 counts per window (bc1_3; full: one task per plant, then merge)
#     bash bc1_submit.sh hmm full       # python env: the fix1 HMM + BC1 term (bc1_4), the comparison (bc1_5),
#                                       #   full: then the calls for all pools (bc1_6)
#   count waits for sets, and windows waits for count, if they are still queued or running.
#   Safe to rerun: finished pieces are skipped. Outputs in ${BC1_DIR} (pilot: new_model/bc1, full: new_model/bc1_full
#   under KMER_DIR).
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
PART=${1:-}
export BC1_SCOPE=${2:-${BC1_SCOPE:-pilot}}
[[ $BC1_SCOPE == pilot || $BC1_SCOPE == full ]] || { echo "ERROR: scope must be pilot or full" >&2; exit 1; }
source ../../final_script/config.sh; source ./bc1_config.sh
mkdir -p logs "$BC1_DIR"
TAG=bc1; [[ $BC1_SCOPE == full ]] && TAG=bc1_full
dep_on() {  # afterok on a saved job id, only if that job is still in the queue
  local f=logs/${TAG}_${1}_jobs.txt j
  [[ -s $f ]] || return 0
  j=$(tail -1 "$f")
  squeue -h -j "$j" 2> /dev/null | grep -q . && echo "--dependency=afterok:${j}" || true
}
array_of_plants() { (( ${#BC1_PLANTS[@]} )) || die "no plants in ${BC1_DIR}/plants.txt: run 'bash bc1_submit.sh sets full' first"; echo "1-${#BC1_PLANTS[@]}%100"; }
case $PART in
  sets)
    if [[ $BC1_SCOPE == full ]]; then
      python -c "import numpy, pandas" 2> /dev/null || die "python here lacks numpy/pandas: activate machine_learning first"
      python bc1_1_sets.py --disc "$BC1_DISC" --table "$BC1_TABLE" --pools "${D11}/pools.tsv" --ref "$REF" --plants all \
        --list_only --pools_name pools.tsv --ok_labels "$BC1_OK_LABELS" --skip_groups "$BC1_SKIP_GROUPS" --out "$BC1_DIR"
      source ./bc1_config.sh   # reads plants.txt
      J=$(sbatch --parsable --array="$(array_of_plants)" bc1_1_sets.sh)
    else
      J=$(sbatch --parsable bc1_1_sets.sh)
    fi
    echo "$J" > "logs/${TAG}_sets_jobs.txt"
    echo "submitted sets: ${J}. When it ends: activate kmer_env and run: bash bc1_submit.sh count ${BC1_SCOPE}" ;;
  count)
    D=$(dep_on sets)
    if [[ -z $D ]]; then [[ -s $BC1_POOLS ]] || die "no ${BC1_POOLS}: run 'bash bc1_submit.sh sets ${BC1_SCOPE}' first"; fi
    if [[ $BC1_SCOPE == full ]]; then
      JP=$(sbatch --parsable ${D} --array="0-${#BC1_PLANTS[@]}%100" bc1_2_prep.sh)   # 0 = ALT_ALL for the controls
    else
      JP=$(sbatch --parsable ${D} bc1_2_prep.sh)
    fi
    NP=$(( $(wc -l < "$BC1_POOLS") - 1 ))
    NT=$(( (NP + BC1_POOLS_PER_TASK - 1) / BC1_POOLS_PER_TASK ))
    JC=$(sbatch --parsable --dependency=afterok:${JP} --array=1-${NT}%100 bc1_2_count.sh)
    echo "$JC" > "logs/${TAG}_count_jobs.txt"
    echo "submitted prep ${JP} -> count ${JC} (${NP} pools, ${NT} tasks). When it ends: activate machine_learning and run: bash bc1_submit.sh windows ${BC1_SCOPE}" ;;
  windows)
    D=$(dep_on count)
    if [[ $BC1_SCOPE == full ]]; then
      JW=$(sbatch --parsable ${D} --array="$(array_of_plants)" bc1_3_windows.sh)
      J=$(sbatch --parsable --dependency=afterok:${JW} bc1_3_windows.sh merge)
      echo "submitted windows ${JW} (${#BC1_PLANTS[@]} plants) -> merge ${J}. Output: ${BC1_DIR}/bc1_3_summary.txt"
    else
      J=$(sbatch --parsable ${D} bc1_3_windows.sh)
      echo "submitted windows: ${J}. Output: ${BC1_DIR}/bc1_3_summary.txt"
    fi
    echo "$J" > "logs/${TAG}_windows_jobs.txt" ;;
  hmm)
    D=$(dep_on windows)
    if [[ -z $D ]]; then
      if [[ $BC1_SCOPE == full ]]; then
        [[ -n $(ls "${BC1_DIR}"/hmm_windows/*.tsv.gz 2> /dev/null) ]] || die "no ${BC1_DIR}/hmm_windows/: run 'bash bc1_submit.sh windows full' first"
      else
        [[ -s ${BC1_DIR}/bc1_hmm_windows.tsv.gz ]] || die "no ${BC1_DIR}/bc1_hmm_windows.tsv.gz: run 'bash bc1_submit.sh windows' first"
      fi
    fi
    NP=$(awk -F'\t' 'NR > 1 && $2 == "donor"' "$BC1_POOLS" | wc -l)
    NT=$(( (NP + BC1_HMM_POOLS_PER_TASK - 1) / BC1_HMM_POOLS_PER_TASK ))
    NQ=$(squeue -u "$USER" -h -r 2> /dev/null | wc -l)
    (( NQ + NT + 2 <= ${BC1_MAX_JOBS:-1000} )) || die "${NQ} of your jobs are queued and hmm needs $((NT + 2)) more (limit ${BC1_MAX_JOBS:-1000}): submit hmm once count has finished"
    JH=$(sbatch --parsable ${D} --array=1-${NT}%100 bc1_4_hmm.sh)
    JC=$(sbatch --parsable --dependency=afterok:${JH} bc1_5_compare.sh)
    if [[ $BC1_SCOPE == full ]]; then
      JA=$(sbatch --parsable --dependency=afterok:${JC} bc1_6_collect.sh)
      echo "submitted hmm ${JH} (${NP} pools, ${NT} tasks) -> compare ${JC} -> calls ${JA}. Output: ${BC1_DIR}/bc1_5_summary.txt, ${BC1_DIR}/introgression/"
    else
      echo "submitted hmm ${JH} (${NP} pools, ${NT} tasks) -> compare ${JC}. Output: ${BC1_DIR}/bc1_5_summary.txt"
    fi ;;
  *) die "usage: bash bc1_submit.sh sets|count|windows|hmm [pilot|full]" ;;
esac
