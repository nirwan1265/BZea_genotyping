#!/bin/bash
#SBATCH --job-name=bc1_count
#SBATCH --output=logs/bc1_2_count.%A_%a.out
#SBATCH --error=logs/bc1_2_count.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00   # 2 pools at ~20-30 min each with 4 CPUs
#SBATCH --mem=24G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1 / 2 — count the pilot k-mers (QUERY of bc1_2_prep) in each pilot pool, BC1_POOLS_PER_TASK pools per task.
#   Same per-pool pattern as new_model/fix1/fx1_2_pool_windows.sh: the pool's KMC read database (kept one, or
#   counted from its FASTQ), then kmc_tools intersect with QUERY and dump.
#   Output: ${BC1_DIR}/counts/<SAMPLE>.txt.gz (k-mer, count in the pool's reads). Pools done are skipped.
#   Temporary disk ~25 GB per running pool (${BC1_DIR}/tmp, deleted after each pool).
#   Full run: a donor pool is counted against its own teosinte plant's QUERY (sets/<plant>.QUERY), a B73 control
#   against ALT_ALL (every plant's alt k-mers).
# Env: kmc and kmc_tools (kmer_env). Submitted by: bash bc1_submit.sh count
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
need kmc kmc_tools awk gzip
CPUS=${SLURM_CPUS_PER_TASK:-4}
KMC_MEM=$(( ${SLURM_MEM_PER_NODE:-24576} / 1024 - 8 )); (( KMC_MEM >= 4 )) || KMC_MEM=4
IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>}}
mapfile -t POOLS < <(awk -F'\t' 'NR > 1 {print $1}' "$BC1_POOLS")
mapfile -t PLANT < <(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "teosinte_plant") c = i} NR > 1 {print $c}' "$BC1_POOLS")
mapfile -t ROLES < <(awk -F'\t' 'NR > 1 {print $2}' "$BC1_POOLS")
query_for() {   # pilot: one QUERY for all; full: own plant's QUERY, or ALT_ALL for a control
  if [[ $BC1_SCOPE != full ]]; then echo "${BC1_DIR}/sets/QUERY"
  elif [[ ${ROLES[$1]} == control ]]; then echo "${BC1_DIR}/sets/ALT_ALL"
  else echo "${BC1_DIR}/sets/${PLANT[$1]}.QUERY"; fi
}
FIRST=$(( (IDX - 1) * BC1_POOLS_PER_TASK ))
(( FIRST < ${#POOLS[@]} )) || { echo "task ${IDX}: no pools (only ${#POOLS[@]})"; exit 0; }
mkdir -p "${BC1_DIR}/counts"

one_pool() {
  local S=$1 Q=$2 TMP=${BC1_DIR}/tmp/pool_${1} reads plate R1 R2 out=${BC1_DIR}/counts/${1}.txt.gz
  [[ -s $out ]] && { echo "${S}: done already"; return 0; }
  [[ -s ${Q}.kmc_pre ]] || { echo "${S}: no ${Q} (plant left out in bc1_2_prep); skipped"; return 0; }
  rm -rf "$TMP"; mkdir -p "$TMP" || return 1
  if   [[ -s ${KMER_DIR}/kmc/${S}.kmc_pre ]]; then reads=${KMER_DIR}/kmc/${S}
  elif [[ -s ${KMER_DIR}/${S}.kmc_pre ]];     then reads=${KMER_DIR}/${S}
  else
    plate=${S%%_*}; plate=${plate#PN}
    R1=${FASTQ_DIR}/filtered_S${plate}/${S}/${S}_paired_R1.fq.gz; R2=${R1/_R1/_R2}
    if [[ ! -s $R1 || ! -s $R2 ]]; then echo "${S}: MISSING FASTQ ${R1}"; rm -rf "$TMP"; return 0; fi
    printf '%s\n%s\n' "$R1" "$R2" > "${TMP}/fqlist"
    kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci1 -p9 -fq @"${TMP}/fqlist" "${TMP}/reads" "$TMP" > "${TMP}/kmc_reads.log" 2>&1 || return 1
    reads=${TMP}/reads
  fi
  kmc_tools simple "$reads" "$Q" intersect "${TMP}/u" -ocleft || return 1
  kmc_tools transform "${TMP}/u" dump "${TMP}/u.txt" || return 1
  gzip -c "${TMP}/u.txt" > "${out}.tmp" && mv "${out}.tmp" "$out" || return 1
  echo "${S}: $(zcat "$out" | wc -l) BC1 k-mers found"
  rm -rf "$TMP"
}

for (( i = FIRST; i < FIRST + BC1_POOLS_PER_TASK && i < ${#POOLS[@]}; i++ )); do
  one_pool "${POOLS[$i]}" "$(query_for "$i")" || echo "${POOLS[$i]}: FAILED (see ${BC1_DIR}/tmp/pool_${POOLS[$i]})"
done
