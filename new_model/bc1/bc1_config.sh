#!/bin/bash
# new_model/bc1 — settings shared by the bc1_* scripts (sourced AFTER final_script/config.sh).
# Pilot: does a k-mer carrying the teosinte base at a BC1 SNP site show teosinte in a BC2S3 line?
# Two scopes (BC1_SCOPE, set by the 2nd argument of bc1_submit.sh): pilot (6 plants, done; outputs in new_model/bc1)
#   and full (every teosinte plant with usable lines; outputs in new_model/bc1_full, pilot files untouched).
# Nothing here changes final_script/ or new_model/fix1/; all outputs go to ${BC1_DIR}.
# No env is set by these scripts: jobs use the env active when you submit
#   bc1_1 and bc1_3: python with numpy and pandas (machine_learning); bc1_2: kmc and kmc_tools (kmer_env).
BC1_SCOPE=${BC1_SCOPE:-pilot}
BC1_PILOT_DIR=${KMER_DIR}/new_model/bc1
# BC1 SNP sites, one file per teosinte plant and chromosome: <plant>.chrN.sites.tsv.gz
BC1_DISC=${BC1_DISC:-/rsstu/users/r/rrellan/BZea/ZEAL/variant_calling/variant_calling/discovery}
# BC1 pool -> F1 plant table (ZEAL, 2026-12-26); bc2s3_lines lists our pool IDs (PN.._SID..)
BC1_TABLE=${BC1_TABLE:-/rsstu/users/r/rrellan/BZea/ZeaL_share_BC1/bc1_sample_to_family.csv}
BC1_TIER=${BC1_TIER:-A}                  # site tier kept (pilot: A only)
BC1_FLANK=15                             # no other BC1 site within 15 bp on either side, so the 31-mer holds one SNP
# pilot teosinte plants: the ones with the most usable lines in each taxon (two for parviglumis, whose plants have few)
BC1_PLANTS=(Zd.0030_P2 Zh.0030_P4 Zl.0020_P3 Zx.0580_P2 Zv.0300_P1 Zv.0470_P2)
BC1_OK_LABELS="no problem found;check"   # BC1 pools whose lines are used; "label doubtful" and "mixed DNA" are left out
BC1_POOLS_PER_TASK=${BC1_POOLS_PER_TASK:-2}
BC1_HMM_POOLS_PER_TASK=${BC1_HMM_POOLS_PER_TASK:-2}   # bc1_4: HMM pools per array task
BC1_PREV_RHO=1.5                         # rho picked by the with_levels run (data/introgression_fix1/rho_loglik.tsv)
BC1_SKIP_GROUPS=${KMER_SKIP_GROUPS:-Zm}   # taxa the HMM does not run (no assembly): their lines are left out
if [[ $BC1_SCOPE == full ]]; then
  BC1_DIR=${BC1_FULL_DIR:-${KMER_DIR}/new_model/bc1_full}
  BC1_POOLS=${BC1_DIR}/pools.tsv                   # 10 B73 controls + every usable donor pool (bc1_1 --list_only)
  BC1_PLANTS=()                                    # every teosinte plant with usable lines and BC1 sites (bc1_1 --list_only)
  [[ -s ${BC1_DIR}/plants.txt ]] && mapfile -t BC1_PLANTS < "${BC1_DIR}/plants.txt"
  BC1_HMM_DIR=${BC1_DIR}/hmm                       # bc1_4 output (presence-only BC1 term, dose scale from the r-only run)
else
  BC1_DIR=${BC1_PILOT_DIR}
  BC1_POOLS=${BC1_DIR}/pilot_pools.tsv
  BC1_HMM_DIR=${BC1_DIR}/hmm6   # bc1_4 output. hmm/ 100 kb bins; hmm2/ DONOR = full rate; hmm3/ DONOR = top SEG fraction; hmm4/ SEG = best fraction; hmm5/ presence only; hmm6/ presence only + dose scale fixed from the r-only run
fi
