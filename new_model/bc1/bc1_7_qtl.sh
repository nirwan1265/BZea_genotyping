#!/bin/bash
# =============================================================================
# bc1 / 7 — the QTL scans on the BC1 calls (MODEL=bc1), with the scripts used for fix1 (fx1_7b_gwas.sh):
#   25 inputs -> 26 GridLMM scan + 1,000 permutations -> 26/27 finish -> 29.2 joint QTL, fixed effect TAXON
#   (the set behind the "QTL by trait" table). About 115 jobs. Outputs next to the calls:
#   ${KMER_DIR}/new_model/bc1_full/introgression/{assoc,assoc_gridlmm_spats,joint_qtl/noperm}
# Then, when all are done, step 39 (QTL carried by many families, both years), on the login node:
#   bash bc1_7_qtl.sh families
# Env: the GWAS env (R with GridLMM, qtl2, data.table), active when you run this; jobs inherit it.
# Run on the login node:  cd new_model/bc1 && bash bc1_7_qtl.sh
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
cd "${HERE}/../../final_script"
export MODEL=bc1
source config.sh
mkdir -p logs
[[ -s ${D21}/tracts_all.tsv.gz ]] || die "no calls in ${D21} (bash bc1_submit.sh hmm full first)"
if [[ ${1:-} == families ]]; then
  [[ -d ${D29}/noperm ]] || die "no ${D29}/noperm yet: wait for the joint QTL jobs"
  mkdir -p "${D21}/checks"
  Rscript 39_qtl_families_years.R "$D25" "$D21" "DTS DTA ASI NBR SPAD2 PH EH EN Prolif SL BL BW" \
    "${D21}/checks/qtl_families_years.tsv" ../data/phenotypes f1
  exit 0
fi
FIXEDS="TAXON" bash submit_assoc_all.sh
echo "when squeue is empty: bash ${HERE}/bc1_7_qtl.sh families"
