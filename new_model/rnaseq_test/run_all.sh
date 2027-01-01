#!/bin/bash
# =============================================================================
# rnaseq_test - all steps in order (about 10 minutes on one core; run it on a compute node, not on a login node).
#   bash run_all.sh <snps_pass.vcf.gz> <zeal_introgression_finder checkout> <work folder>
# Env: python with numpy, pandas, scipy (machine_learning), active when you run this.
# =============================================================================
set -euo pipefail
[[ $# -eq 3 ]] || { echo "usage: bash run_all.sh <snps_pass.vcf.gz> <zeal_introgression_finder> <work folder>" >&2; exit 1; }
VCF=$(realpath "$1"); ZEAL=$(realpath "$2"); mkdir -p "$3"; WORK=$(realpath "$3")
cd "$(dirname "$0")"
python rt_1_read_vcf.py "$VCF" "$WORK"
for S in rt_2_match_samples rt_3_region_test rt_4_whole_genome rt_5_same_scan_qtl rt_6_other_checks; do
  echo "== $S"; python $S.py --zeal "$ZEAL" --work "$WORK"
done
