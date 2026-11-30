#!/bin/bash
# kintro input step 2: per window, how many k-mers of a set an input contains (the files kintro reads).
#   bash count_windows.sh <SET> <REF_WINDOWS.fa> <NAME> <OUT.tsv.gz> <THREADS> reads <R1.fq.gz> [<R2.fq.gz> ...]
#   bash count_windows.sh <SET> <REF_WINDOWS.fa> <NAME> <OUT.tsv.gz> <THREADS> fasta <ASSEMBLY.fa>
#   bash count_windows.sh <SET> <REF_WINDOWS.fa> <NAME> <OUT.tsv.gz> <THREADS> set
# SET = a KMC database from kmer_sets.sh (ref_uniq, or inf_<TAXON>); REF_WINDOWS.fa from kmer_sets.sh.
#   reads : a pool or control sample           -> windows/<SAMPLE>.tsv.gz  (or informative/windows/<TAXON>/<SAMPLE>.tsv.gz)
#   fasta : a donor assembly                   -> reference/<ASSEMBLY>.tsv.gz
#   set   : the set itself (the reference)     -> reference/B73.tsv.gz  (or informative/sets/B73_inf_<TAXON>.tsv.gz)
# Window size: WINDOW (default 100000). Needs: kmc, kmc_tools, kcftools. Adapted from BZea steps 17 and 19.
# kcftools reads KMC2-format databases and kmc_tools writes KMC1, so the kept k-mers are dumped and re-counted.
set -euo pipefail
K=${K:-31}; WINDOW=${WINDOW:-100000}
SET=$1; FA=$2; NAME=$3; OUT=$4; CPUS=$5; KIND=$6; shift 6
T=$(mktemp -d "${TMPDIR:-/tmp}/kintro_${NAME}.XXXXXX"); trap 'rm -rf "$T"' EXIT
case $KIND in
  reads) printf '%s\n' "$@" > "$T/list"
         kmc -k"$K" -m40 -t"$CPUS" -ci1 -fq @"$T/list" "$T/in" "$T" > "$T/kmc_in.log" 2>&1
         kmc_tools simple "$T/in" "$SET" intersect "$T/u" -ocleft ;;
  fasta) kmc -k"$K" -m40 -t"$CPUS" -ci1 -fm "$1" "$T/in" "$T" > "$T/kmc_in.log" 2>&1
         kmc_tools simple "$T/in" "$SET" intersect "$T/u" -ocleft ;;
  set)   cp "$SET.kmc_pre" "$T/u.kmc_pre"; cp "$SET.kmc_suf" "$T/u.kmc_suf" ;;
  *)     echo "KIND must be reads, fasta or set"; exit 1 ;;
esac
kmc_tools transform "$T/u" dump "$T/u.txt"
awk '{print ">k\n" $1}' "$T/u.txt" > "$T/u.fa"; rm -f "$T/u.txt" "$T"/u.kmc_* "$T"/in.kmc_*
kmc -k"$K" -m40 -t"$CPUS" -ci1 -fm "$T/u.fa" "$T/u2" "$T" > "$T/kmc_u2.log" 2>&1; rm -f "$T/u.fa"
kcftools getVariations -r "$FA" -k "$T/u2" -o "$T/$NAME.kcf" -s "$NAME" -f window -w "$WINDOW" -t "$CPUS" > "$T/kcftools.log" 2>&1
kcftools kcf2tsv -i "$T/$NAME.kcf" -o "$T/$NAME" -s "$NAME" > /dev/null 2>&1
[[ -s $T/$NAME.$NAME.tsv ]] || { cat "$T/kcftools.log"; echo "kcftools wrote nothing for $NAME"; exit 1; }
mkdir -p "$(dirname "$OUT")"; gzip -c "$T/$NAME.$NAME.tsv" > "$OUT"
echo "$NAME: $(( $(zcat "$OUT" | wc -l) - 1 )) windows -> $OUT"
