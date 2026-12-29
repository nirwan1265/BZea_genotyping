#!/bin/bash
#SBATCH --job-name=ba_bc1
#SBATCH --output=logs/ba_2_bc1.%A_%a.out
#SBATCH --error=logs/ba_2_bc1.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mem=48G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1_all / 2 — all k-mers of each pilot BC1 pool that B73 does not have.
#   task 0: CTRL = k-mers in the reads of the 10 B73 control pools (from their FASTQs)
#   task i: BC1 pool i of bc1_pools.txt: every read of its CRAM (mapped or not; no secondary or supplementary)
#           -> KMC, kept if seen >= BA_MIN_COUNT times -> minus B73 v5 -> minus CTRL -> bc1/<pool>.teo
#   Tasks >= 1 need CTRL: submit task 0 first and the rest with afterok (ba_submit.sh does).
# Env: samtools, kmc, kmc_tools.
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
need samtools kmc kmc_tools gzip
CPUS=${SLURM_CPUS_PER_TASK:-8}
KMC_MEM=$(( ${SLURM_MEM_PER_NODE:-49152} / 1024 - 8 )); (( KMC_MEM >= 8 )) || KMC_MEM=8
IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>}}
O=${BA_DIR}/bc1; mkdir -p "$O"
if (( IDX == 0 )); then
  [[ -s ${O}/CTRL.kmc_pre ]] && { echo "CTRL: done already"; exit 0; }
  TMP=${BA_DIR}/tmp/ctrl; rm -rf "$TMP"; mkdir -p "$TMP"
  awk -F'\t' 'NR > 1 && $2 == "control" {print $1}' "$BA_POOLS" | while read -r S; do
    plate=${S%%_*}; plate=${plate#PN}; R1=${FASTQ_DIR}/filtered_S${plate}/${S}/${S}_paired_R1.fq.gz
    [[ -s $R1 ]] || die "missing ${R1}"; echo "$R1"; echo "${R1/_R1/_R2}"
  done > "${TMP}/fqlist"
  kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci1 -fq @"${TMP}/fqlist" "${O}/CTRL" "$TMP" > "${TMP}/kmc.log" 2>&1
  echo "CTRL: $(kmc_tools info "${O}/CTRL" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}') k-mers in the B73 controls"
  rm -rf "$TMP"; exit 0
fi
mapfile -t BP < <(cut -f1 "${BA_DIR}/bc1_pools.txt")
(( IDX <= ${#BP[@]} )) || { echo "task ${IDX}: no BC1 pool"; exit 0; }
B=${BP[$((IDX - 1))]}
[[ -s ${O}/${B}.teo.kmc_pre ]] && { echo "${B}: done already"; exit 0; }
[[ -s ${O}/CTRL.kmc_pre ]] || die "no ${O}/CTRL (task 0)"
CR=${BA_CRAM}/${B}.cram; [[ -s $CR ]] || die "missing ${CR}"
TMP=${BA_DIR}/tmp/bc1_${B}; rm -rf "$TMP"; mkdir -p "$TMP"
samtools fastq -@ "$CPUS" --reference "$BA_CRAM_REF" -F 0x900 -n "$CR" 2> "${TMP}/samtools.log" | gzip -1 > "${TMP}/reads.fq.gz"
kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci"$BA_MIN_COUNT" -fq "${TMP}/reads.fq.gz" "${TMP}/all" "$TMP" > "${TMP}/kmc.log" 2>&1
kmc_tools simple "${TMP}/all" "${KMER_DIR}/B73" kmers_subtract "${TMP}/noB73"
kmc_tools simple "${TMP}/noB73" "${O}/CTRL" kmers_subtract "${O}/${B}.teo"
n() { kmc_tools info "$1" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}'; }
printf '%s\t%s\t%s\t%s\n' "$B" "$(n "${TMP}/all")" "$(n "${TMP}/noB73")" "$(n "${O}/${B}.teo")" > "${O}/${B}.counts.tsv"
echo "${B}: seen >= ${BA_MIN_COUNT}x $(n "${TMP}/all"); not in B73 v5 $(n "${TMP}/noB73"); not in controls $(n "${O}/${B}.teo")"
rm -rf "$TMP"
