#!/bin/bash
#SBATCH --job-name=ba_align
#SBATCH --output=logs/ba_1_align.%A_%a.out
#SBATCH --error=logs/ba_1_align.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --mem=96G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1_all / 1 — one array task per teosinte assembly (DONOR_ASSEMBLIES in final_script/config.sh, 8 tasks):
#   a. minimap2 -x asm20 of the assembly, cut in BA_PIECE pieces, to B73 v5 (primary alignments, MAPQ >= BA_MAPQ) -> asm/<NAME>.paf.gz
#   b. (ba_1b_lift.sh, python env) each BA_BIN bin of the assembly -> B73 chromosome and HMM window
#   c. bowtie2 index of the assembly (asm/<NAME>.bt2/), for placing the BC1 k-mers (ba_3)
#   d. KMC sets of the assembly: k-mers seen once (asm/<NAME>.uniq) and more than once (asm/<NAME>.rep)
#   Finished parts are skipped. The bins tables are also what the simulations need (B73 <-> assembly).
# Env: minimap2, bowtie2, kmc, kmc_tools in one env (kmer_env + minimap2 + bowtie2; no env is set here).
# Run: cd new_model/bc1_all && sbatch --array=1-8%100 ba_1_align.sh
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
need minimap2 bowtie2-build kmc kmc_tools gzip
CPUS=${SLURM_CPUS_PER_TASK:-32}
KMC_MEM=$(( ${SLURM_MEM_PER_NODE:-98304} / 1024 - 16 )); (( KMC_MEM >= 8 )) || KMC_MEM=8
IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>}}
(( IDX <= ${#DONOR_ASSEMBLIES[@]} )) || { echo "task ${IDX}: no assembly"; exit 0; }
IFS=: read -r NAME TAXON FA <<< "${DONOR_ASSEMBLIES[$((IDX - 1))]}"
[[ -s $FA ]] || die "missing ${FA}"
A=${BA_DIR}/asm; TMP=${BA_DIR}/tmp/asm_${NAME}; mkdir -p "$A" "$TMP"
echo "${NAME} (${TAXON}): ${FA}"
if [[ ! -s ${A}/${NAME}.paf.gz ]]; then
  # the assemblies are chromosome-scale: whole chromosomes as queries ran out of memory, so map BA_PIECE-bp pieces
  # (named <contig>__<offset>; ba_lift.py adds the offset back)
  awk -v L="$BA_PIECE" 'function out() { for (i = 0; i < length(s); i += L) print ">" n "__" i "\n" substr(s, i + 1, L) }
    /^>/ { if (n != "") out(); n = substr($1, 2); s = ""; next } { s = s $0 } END { if (n != "") out() }' "$FA" > "${TMP}/pieces.fa"
  minimap2 -x asm20 -t "$CPUS" --secondary=no "$REF" "${TMP}/pieces.fa" 2> "${TMP}/minimap2.log" | gzip -c > "${A}/${NAME}.paf.gz.tmp"
  rm -f "${TMP}/pieces.fa"
  mv "${A}/${NAME}.paf.gz.tmp" "${A}/${NAME}.paf.gz"
fi
if [[ ! -s ${A}/${NAME}.bt2/done ]]; then
  mkdir -p "${A}/${NAME}.bt2"
  bowtie2-build --threads "$CPUS" "$FA" "${A}/${NAME}.bt2/idx" > "${TMP}/bowtie2-build.log" 2>&1
  touch "${A}/${NAME}.bt2/done"
fi
if [[ ! -s ${A}/${NAME}.uniq.kmc_pre ]]; then
  kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci1 -cs3 -fm "$FA" "${TMP}/all" "$TMP" > "${TMP}/kmc.log" 2>&1
  kmc_tools transform "${TMP}/all" -cx1 reduce "${A}/${NAME}.uniq"
  kmc_tools transform "${TMP}/all" -ci2 reduce "${A}/${NAME}.rep"
fi
echo "${NAME}: done"; rm -rf "$TMP"
