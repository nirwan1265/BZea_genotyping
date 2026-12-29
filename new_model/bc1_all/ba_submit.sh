#!/bin/bash
# =============================================================================
# bc1_all — submit one part at a time with its env active (login node, from new_model/bc1_all/).
#   bash ba_submit.sh list      # any env with awk: pilot pools and BC1 pools (seconds, no job)
#   bash ba_submit.sh align     # k-mer env with minimap2 + bowtie2: 8 assembly alignments, indexes, KMC sets (ba_1)
#   bash ba_submit.sh lift      # python env (machine_learning): assembly bins -> B73 windows (ba_1b; waits for align)
#   bash ba_submit.sh bc1       # k-mer env with samtools: controls' k-mers, then every pilot BC1 pool (ba_2)
#   bash ba_submit.sh place     # k-mer env with bowtie2: place each plant's k-mers, then ALT_ALL (ba_3; waits for lift, bc1)
#   bash ba_submit.sh count     # k-mer env: count each line against its own BC1 pool's placed k-mers (bc1/bc1_2_count.sh)
#   bash ba_submit.sh windows   # python env: per line and window, placed and found (ba_5; waits for count)
#   Outputs in ${KMER_DIR}/new_model/bc1_all. Finished pieces are skipped on reruns.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
source ../../final_script/config.sh; source ./ba_config.sh
mkdir -p logs "$BA_DIR"
dep_on() { local f=logs/ba_${1}_jobs.txt j; [[ -s $f ]] || return 0; j=$(tail -1 "$f")
  squeue -h -j "$j" 2> /dev/null | grep -q . && echo "--dependency=afterok:${j}" || true; }
deps() { local d="" x; for p in "$@"; do x=$(dep_on "$p"); [[ -n $x ]] && d=${d:+${d},}${x#--dependency=afterok:}; done; [[ -n $d ]] && echo "--dependency=afterok:${d}" || true; }
case ${1:-} in
  list)    bash ba_0_list.sh ;;
  align)   J=$(sbatch --parsable --array=1-${#DONOR_ASSEMBLIES[@]}%100 ba_1_align.sh); echo "$J" > logs/ba_align_jobs.txt
           echo "submitted align ${J}. Then (python env): bash ba_submit.sh lift" ;;
  lift)    J=$(sbatch --parsable $(deps align) ba_1b_lift.sh); echo "$J" > logs/ba_lift_jobs.txt; echo "submitted lift ${J}" ;;
  bc1)     [[ -s ${BA_DIR}/bc1_pools.txt ]] || die "run 'bash ba_submit.sh list' first"
           NB=$(wc -l < "${BA_DIR}/bc1_pools.txt")
           J0=$(sbatch --parsable --array=0 ba_2_bc1.sh)
           J=$(sbatch --parsable --dependency=afterok:${J0} --array=1-${NB}%100 ba_2_bc1.sh); echo "$J" > logs/ba_bc1_jobs.txt
           echo "submitted controls ${J0} -> ${NB} BC1 pools ${J}" ;;
  place)   J=$(sbatch --parsable $(deps lift bc1 align) --array=1-${#BA_PLANTS[@]}%100 ba_3_place.sh)
           JA=$(sbatch --parsable --dependency=afterok:${J} --job-name=ba_alt ba_3_place.sh all); echo "$JA" > logs/ba_place_jobs.txt
           echo "submitted place ${J} -> ALT_ALL ${JA}. Then: bash ba_submit.sh count" ;;
  count)   NP=$(( $(wc -l < "$BA_POOLS") - 1 )); NT=$(( (NP + 1) / 2 ))
           D=$(deps place)
           J=$( cd ../bc1 && BC1_SCOPE=full BC1_FULL_DIR="$BA_DIR" sbatch --parsable ${D} --job-name=ba_count --array=1-${NT}%100 \
                --output="${HERE}/logs/ba_4_count.%A_%a.out" --error="${HERE}/logs/ba_4_count.%A_%a.err" bc1_2_count.sh )
           echo "$J" > logs/ba_count_jobs.txt; echo "submitted count ${J} (${NP} pools, ${NT} tasks). Then (python env): bash ba_submit.sh windows" ;;
  windows) J=$(sbatch --parsable $(deps count) ba_5_windows.sh); echo "submitted windows ${J}. Send: ba_windows.tsv.gz, ba_summary.tsv, placed/*.summary.tsv" ;;
  *) die "usage: bash ba_submit.sh list|align|lift|bc1|place|count|windows" ;;
esac
