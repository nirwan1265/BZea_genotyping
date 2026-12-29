#!/bin/bash
#SBATCH --job-name=ba_windows
#SBATCH --output=logs/ba_5_windows.%j.out
#SBATCH --error=logs/ba_5_windows.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
#SBATCH --mem=32G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1_all / 5 — per line and HMM window: placed k-mers of its own BC1 pool (famwin/<pool>.tsv.gz) and how many of
#   them its reads contain (counts/<SAMPLE>.txt.gz from bc1/bc1_2_count.sh). Next to them, the SNP-site k-mers of
#   the BC1 run in the same window (new_model/bc1_full/hmm_windows/<plant>.tsv.gz), for the comparison.
#   Output: ${BA_DIR}/ba_windows.tsv.gz (SAMPLE plant bc1_pool chrom start placed found snp_sites snp_found)
#           ${BA_DIR}/ba_summary.tsv (per plant: k-mers, placed, per window medians) — send both, plus placed/*.summary.tsv
# Env: python with pandas (machine_learning).
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
need join sort awk gzip python
export LC_ALL=C
F=${BA_DIR}/found; T=${BA_DIR}/famtot; mkdir -p "$F" "$T"
for fw in "${BA_DIR}"/famwin/*.tsv.gz; do
  B=$(basename "$fw" .tsv.gz)
  [[ -s ${T}/${B}.tsv ]] || zcat "$fw" | awk -F'\t' -v OFS='\t' '{n[$2 OFS $3]++} END {for (w in n) print w, n[w]}' > "${T}/${B}.tsv"
done
awk -F'\t' 'NR > 1 && $2 == "donor" {print $1 "\t" $3}' "$BA_POOLS" | while read -r S B; do
  [[ -s ${F}/${S}.tsv ]] && continue
  c=${BA_DIR}/counts/${S}.txt.gz; fw=${BA_DIR}/famwin/${B}.tsv.gz
  [[ -s $c && -s $fw ]] || { echo "${S}: no counts or no placed k-mers for ${B}; skipped"; continue; }
  join -t $'\t' <(zcat "$c" | cut -f1 | sort -S 4G) <(zcat "$fw") |
    awk -F'\t' -v OFS='\t' '{n[$2 OFS $3]++} END {for (w in n) print w, n[w]}' > "${F}/${S}.tsv.tmp"
  mv "${F}/${S}.tsv.tmp" "${F}/${S}.tsv"
done
python "${HERE}/ba_5_merge.py" --ba_dir "$BA_DIR" --snp_dir "${KMER_DIR}/new_model/bc1_full/hmm_windows"
