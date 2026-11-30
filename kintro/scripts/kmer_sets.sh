#!/bin/bash
# kintro input step 1 (run once): the reference's single-copy k-mers, and optionally a taxon's informative k-mers.
#   bash kmer_sets.sh reference <REF.fa> <OUT_DIR> <THREADS> <CHROM> [<CHROM> ...]
#        -> OUT_DIR/ref_windows.fa (the chromosomes the windows are made on), OUT_DIR/ref_uniq.kmc_* (31-mers that
#           occur exactly once in the whole reference)
#   bash kmer_sets.sh informative <OUT_DIR> <TAXON> <THREADS> <ASSEMBLY.fa> [<ASSEMBLY.fa> ...]
#        -> OUT_DIR/inf_<TAXON>.kmc_* (reference single-copy k-mers found in none of the taxon's assemblies)
# Needs: kmc, kmc_tools (KMC 3), samtools. K-mer length: K (default 31). Adapted from BZea steps 16 and fix1_1.
set -euo pipefail
K=${K:-31}
mode=$1; shift
case $mode in
  reference)
    REF=$1; OUT=$2; CPUS=$3; shift 3
    mkdir -p "$OUT/tmp"
    [[ -s $REF.fai ]] || samtools faidx "$REF"
    [[ -s $OUT/ref_windows.fa ]] || samtools faidx "$REF" "$@" > "$OUT/ref_windows.fa"
    [[ -s $OUT/ref_all.kmc_pre ]] || kmc -k"$K" -m40 -t"$CPUS" -ci1 -fm "$REF" "$OUT/ref_all" "$OUT/tmp"
    [[ -s $OUT/ref_uniq.kmc_pre ]] || kmc_tools transform "$OUT/ref_all" -ci1 -cx1 reduce "$OUT/ref_uniq"
    kmc_tools info "$OUT/ref_uniq"; rm -rf "$OUT/tmp" ;;
  informative)
    OUT=$1; TAX=$2; CPUS=$3; shift 3
    TMP=$OUT/tmp_inf_$TAX; mkdir -p "$TMP"; cur=$OUT/ref_uniq; i=0
    for FA in "$@"; do
      i=$((i + 1))
      kmc -k"$K" -m40 -t"$CPUS" -ci1 -fm "$FA" "$TMP/asm$i" "$TMP" > "$TMP/kmc_asm_$i.log" 2>&1
      kmc_tools simple "$cur" "$TMP/asm$i" kmers_subtract "$TMP/s$i"
      rm -f "$TMP"/asm$i.kmc_*; cur=$TMP/s$i
    done
    mv "$cur.kmc_pre" "$OUT/inf_$TAX.kmc_pre"; mv "$cur.kmc_suf" "$OUT/inf_$TAX.kmc_suf"; rm -rf "$TMP"
    kmc_tools info "$OUT/inf_$TAX" ;;
  *) echo "usage: see the top of $0"; exit 1 ;;
esac
