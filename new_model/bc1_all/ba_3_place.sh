#!/bin/bash
#SBATCH --job-name=ba_place
#SBATCH --output=logs/ba_3_place.%A_%a.out
#SBATCH --error=logs/ba_3_place.%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --mem=96G
##SBATCH --partition=compute   # uncomment and set if your account needs a partition
# =============================================================================
# bc1_all / 3 — place each pilot plant's BC1 k-mers on B73 through its taxon's assemblies (one array task per plant).
#   1. U = union of the plant's BC1 pools (bc1/<pool>.teo). Split by the taxon's assemblies (asm/<NAME>.uniq/.rep):
#      found once in an assembly / only repeated / in none (reported, then only the first group is used).
#   2. Those found once: mapped as 31-bp reads to each assembly with bowtie2, exact matches only; a k-mer with two hits
#      in an assembly is dropped. Its assembly bin gives a B73 window (asm/<NAME>.bins.tsv.gz). If the assemblies of
#      the taxon put a k-mer in different windows it is dropped.
#   3. placed/<plant>.tsv.gz (k-mer, chrom, window start; sorted by k-mer), sets/<plant>.PLACED (KMC), and for each of
#      the plant's BC1 pools: sets/<pool>.QUERY (its k-mers that are placed: what its lines are counted against)
#      and famwin/<pool>.tsv.gz (k-mer, chrom, window start).
#   Summary: placed/<plant>.summary.tsv.
#   'bash ba_3_place.sh all' (after the array): sets/ALT_ALL = every plant's placed k-mers, for the B73 controls.
# Env: bowtie2, kmc, kmc_tools.
# =============================================================================
set -euo pipefail
HERE=$(cd "${SLURM_SUBMIT_DIR:-$PWD}" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
need bowtie2 kmc kmc_tools gzip join sort awk
CPUS=${SLURM_CPUS_PER_TASK:-16}
KMC_MEM=$(( ${SLURM_MEM_PER_NODE:-98304} / 1024 - 16 )); (( KMC_MEM >= 8 )) || KMC_MEM=8
export LC_ALL=C
S=${BA_DIR}/sets; PL=${BA_DIR}/placed; FW=${BA_DIR}/famwin; mkdir -p "$S" "$PL" "$FW"
n() { kmc_tools info "$1" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}'; }
union() {   # union of KMC databases $2.. into $1
  local out=$1; shift; local cur=$1; shift; local i=0
  if (( $# == 0 )); then kmc_tools transform "$cur" reduce "$out"; return; fi
  for d in "$@"; do i=$((i + 1)); kmc_tools simple "$cur" "$d" union "${out}.u${i}" -ocsum; cur=${out}.u${i}; done
  kmc_tools transform "$cur" reduce "$out"; rm -f "${out}".u*.kmc_*
}
if [[ ${1:-} == all ]]; then
  dbs=(); for P in "${BA_PLANTS[@]}"; do [[ -s ${S}/${P}.PLACED.kmc_pre ]] && dbs+=("${S}/${P}.PLACED"); done
  (( ${#dbs[@]} )) || die "no placed sets yet"
  union "${S}/ALT_ALL" "${dbs[@]}"; echo "ALT_ALL: $(n "${S}/ALT_ALL") placed k-mers of ${#dbs[@]} plants"; exit 0
fi
IDX=${SLURM_ARRAY_TASK_ID:-${1:?usage: bash $0 <task index>|all}}
(( IDX <= ${#BA_PLANTS[@]} )) || { echo "task ${IDX}: no plant"; exit 0; }
P=${BA_PLANTS[$((IDX - 1))]}; T=${P:0:2}
[[ -s ${PL}/${P}.summary.tsv ]] && { echo "${P}: done already"; exit 0; }
mapfile -t FAM < <(awk -v p="$P" '$2 == p {print $1}' "${BA_DIR}/bc1_pools.txt")
mapfile -t ASM < <(taxon_assemblies "$T")
(( ${#FAM[@]} && ${#ASM[@]} )) || die "${P}: no BC1 pools or no assemblies for ${T}"
TMP=${BA_DIR}/tmp/place_${P}; rm -rf "$TMP"; mkdir -p "$TMP"
for B in "${FAM[@]}"; do [[ -s ${BA_DIR}/bc1/${B}.teo.kmc_pre ]] || die "missing bc1/${B}.teo (ba_2)"; done
union "${TMP}/U" $(for B in "${FAM[@]}"; do echo "${BA_DIR}/bc1/${B}.teo"; done)
uq=(); rp=(); for a in "${ASM[@]}"; do N=${a%%:*}; [[ -s ${BA_DIR}/asm/${N}.uniq.kmc_pre ]] || die "missing asm/${N}.uniq (ba_1)"
  uq+=("${BA_DIR}/asm/${N}.uniq"); rp+=("${BA_DIR}/asm/${N}.rep"); done
union "${TMP}/AU" "${uq[@]}"; union "${TMP}/AR" "${rp[@]}"
kmc_tools simple "${TMP}/U" "${TMP}/AU" intersect "${TMP}/Uonce" -ocleft
kmc_tools simple "${TMP}/U" "${TMP}/AR" intersect "${TMP}/Ur" -ocleft
kmc_tools simple "${TMP}/Ur" "${TMP}/AU" kmers_subtract "${TMP}/Urep"
kmc_tools transform "${TMP}/Uonce" dump -s "${TMP}/once.txt"
cut -f1 "${TMP}/once.txt" | awk '{print ">" $1 "\n" $1}' | gzip -1 > "${TMP}/once.fa.gz"
: > "${TMP}/hits.tsv"
for a in "${ASM[@]}"; do
  N=${a%%:*}
  bowtie2 -p "$CPUS" -f -x "${BA_DIR}/asm/${N}.bt2/idx" -U "${TMP}/once.fa.gz" --end-to-end --score-min C,0,0 -N 0 -L 31 \
    -k 2 --no-unal --no-hd 2> "${TMP}/bowtie2_${N}.log" |
  awk -F'\t' -v OFS='\t' -v bin="$BA_BIN" -v bins="${BA_DIR}/asm/${N}.bins.tsv.gz" '
    BEGIN { cmd = "zcat " bins; while ((cmd | getline l) > 0) { split(l, x, "\t"); if (x[1] != "contig") W[x[1] SUBSEP x[2]] = x[3] OFS x[5] }; close(cmd) }
    function flush() { if (q != "" && nh == 1 && (c SUBSEP int((p - 1) / bin)) in W) print q, W[c SUBSEP int((p - 1) / bin)] }
    $1 != q { flush(); q = $1; nh = 0 }
    { nh++; c = $3; p = $4 }
    END { flush() }' >> "${TMP}/hits.tsv"
done
sort -S 40G --parallel="$CPUS" -T "$TMP" -k1,1 "${TMP}/hits.tsv" |
  awk -F'\t' -v OFS='\t' '$1 != k { if (k != "" && ok) print k, w; k = $1; w = $2 OFS $3; ok = 1; next } ($2 OFS $3) != w { ok = 0 }
    END { if (k != "" && ok) print k, w }' | gzip -c > "${PL}/${P}.tsv.gz"
zcat "${PL}/${P}.tsv.gz" | awk '{print ">" $1 "\n" $1}' > "${TMP}/placed.fa"
kmc -k"$KMER_K" -m"$KMC_MEM" -t"$CPUS" -ci1 -fm "${TMP}/placed.fa" "${S}/${P}.PLACED" "$TMP" > "${TMP}/kmc_placed.log" 2>&1
for B in "${FAM[@]}"; do
  kmc_tools simple "${BA_DIR}/bc1/${B}.teo" "${S}/${P}.PLACED" intersect "${S}/${B}.QUERY" -ocleft
  kmc_tools transform "${S}/${B}.QUERY" dump -s "${TMP}/${B}.txt"
  cut -f1 "${TMP}/${B}.txt" | join -t $'\t' - <(zcat "${PL}/${P}.tsv.gz") | gzip -c > "${FW}/${B}.tsv.gz"
  echo "${B}: $(n "${S}/${B}.QUERY") placed k-mers"
done
printf 'plant\tbc1_kmers\tin_assembly_once\tonly_repeated\tin_no_assembly\tplaced\n%s\t%s\t%s\t%s\t%s\t%s\n' "$P" \
  "$(n "${TMP}/U")" "$(n "${TMP}/Uonce")" "$(n "${TMP}/Urep")" \
  "$(( $(n "${TMP}/U") - $(n "${TMP}/Uonce") - $(n "${TMP}/Urep") ))" "$(zcat "${PL}/${P}.tsv.gz" | wc -l)" > "${PL}/${P}.summary.tsv"
cat "${PL}/${P}.summary.tsv"; rm -rf "$TMP"
