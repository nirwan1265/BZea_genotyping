#!/bin/bash
#SBATCH --job-name=bc1_prep
#SBATCH --output=logs/bc1_2_prep.%j.out
#SBATCH --error=logs/bc1_2_prep.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH --mem=24G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1 / 2a — turn the k-mer lists of bc1_1 into the one KMC database that bc1_2 counts in every pool.
#   ALT  = alt k-mers of all pilot plants, minus every k-mer of the B73 v5 reference (${KMER_DIR}/B73, step 16)
#   REFU = their B73 k-mers that are single-copy in B73 (${KMER_DIR}/B73_uniq): the depth check
#   QUERY = ALT + REFU. ALT and REFU are also dumped as text, so bc1_3 knows which k-mers were kept.
#   (k-mers also seen in the B73 control pools are removed in bc1_3, from the controls' counts.)
#   Output: ${BC1_DIR}/sets/{ALT,REFU,QUERY}.kmc_*, ALT.txt.gz, REFU.txt.gz
# Env: kmc and kmc_tools (kmer_env). Submitted by: bash bc1_submit.sh count
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/bc1_config.sh"
need kmc kmc_tools gzip
CPUS=${SLURM_CPUS_PER_TASK:-4}
KMC_MEM=$(( ${SLURM_MEM_PER_NODE:-24576} / 1024 - 8 )); (( KMC_MEM >= 4 )) || KMC_MEM=4
S=${BC1_DIR}/sets
[[ -s ${KMER_DIR}/B73.kmc_pre && -s ${KMER_DIR}/B73_uniq.kmc_pre ]] || die "missing ${KMER_DIR}/B73 or B73_uniq (step 16)"
for P in "${BC1_PLANTS[@]}"; do [[ -s ${S}/${P}.alt.fa ]] || die "missing ${S}/${P}.alt.fa (bc1_1)"; done
[[ -s ${S}/QUERY.kmc_pre && -s ${S}/ALT.txt.gz && -s ${S}/REFU.txt.gz ]] && { echo "done already"; exit 0; }
TMP=${BC1_DIR}/tmp/prep; rm -rf "$TMP"; mkdir -p "$TMP"
for K in alt ref; do
  for P in "${BC1_PLANTS[@]}"; do echo "${S}/${P}.${K}.fa"; done > "${TMP}/${K}.list"
  kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci1 -cs65535 -fm @"${TMP}/${K}.list" "${TMP}/${K}" "$TMP" > "${TMP}/kmc_${K}.log" 2>&1
done
kmc_tools simple "${TMP}/alt" "${KMER_DIR}/B73" kmers_subtract "${S}/ALT"
kmc_tools simple "${TMP}/ref" "${KMER_DIR}/B73_uniq" intersect "${S}/REFU" -ocleft
kmc_tools simple "${S}/ALT" "${S}/REFU" union "${S}/QUERY"
for K in ALT REFU; do
  kmc_tools transform "${S}/${K}" dump "${TMP}/${K}.txt"
  cut -f1 "${TMP}/${K}.txt" | gzip -c > "${S}/${K}.txt.gz"
done
for K in alt ref; do echo "${K} k-mers (all plants): $(kmc_tools info "${TMP}/${K}" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}')"; done
echo "ALT (not in B73 v5): $(zcat "${S}/ALT.txt.gz" | wc -l); REFU (single-copy B73): $(zcat "${S}/REFU.txt.gz" | wc -l)"
rm -rf "$TMP"
echo "WROTE: ${S}/ALT, REFU, QUERY (KMC) and ALT.txt.gz, REFU.txt.gz"
