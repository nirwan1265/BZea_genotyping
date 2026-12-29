#!/bin/bash
#SBATCH --job-name=ba_lift
#SBATCH --output=logs/ba_1b_lift.%j.out
#SBATCH --error=logs/ba_1b_lift.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --mem=16G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1_all / 1b — ba_lift.py for every assembly aligned by ba_1: asm/<NAME>.bins.tsv.gz (assembly bin -> B73 window).
# Env: python with numpy + pandas (machine_learning).
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
for a in "${DONOR_ASSEMBLIES[@]}"; do
  IFS=: read -r NAME TAXON FA <<< "$a"; A=${BA_DIR}/asm
  [[ -s ${A}/${NAME}.bins.tsv.gz ]] && { echo "${NAME}: done already"; continue; }
  [[ -s ${A}/${NAME}.paf.gz ]] || { echo "${NAME}: no alignment yet"; continue; }
  echo "${NAME}:"; python "${HERE}/ba_lift.py" --paf "${A}/${NAME}.paf.gz" --windows "${D19}/B73.tsv.gz" \
    --mapq "$BA_MAPQ" --bin "$BA_BIN" --out "${A}/${NAME}.bins.tsv.gz"
done
