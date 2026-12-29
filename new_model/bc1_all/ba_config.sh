# =============================================================================
# bc1_all — all k-mers of the BC1 pools (not only SNP sites), placed on B73 through the teosinte assemblies.
# Pilot: 6 teosinte plants with targeted-sequencing plots. Sourced after final_script/config.sh.
# =============================================================================
BA_DIR=${BA_DIR:-${KMER_DIR}/new_model/bc1_all}
BA_PLANTS=(Zx.0540_P3 Zx.0550_P4 Zd.0010_P3 Zh.0030_P4 Zl.0020_P3 Zv.0220_P3)
BA_BC1_POOLS_FROM=${BA_BC1_POOLS_FROM:-${KMER_DIR}/new_model/bc1_full/pools.tsv}       # BC1 table already matched to our pools (bc1_1)
BA_CRAM=${BA_CRAM:-/rsstu/users/r/rrellan/BZea/ZEAL/alignment/cram}  # BC1 pool reads: <bc1_sample>.cram
BA_CRAM_REF=${BA_CRAM_REF:-/rsstu/users/r/rrellan/BZea/ZEAL/reference/Zm-B73-REFERENCE-NAM-5.0.fa}
BA_MIN_COUNT=2            # a BC1 k-mer must be seen this often in its pool
BA_MAPQ=30                # minimap2 alignments of an assembly to B73 v5 kept from this MAPQ
BA_BIN=10000              # assembly positions are put on B73 in bins of this size
BA_PIECE=100000           # assemblies are cut in pieces of this size before minimap2 (memory)
BA_POOLS=${BA_DIR}/pools.tsv   # SAMPLE ROLE teosinte_plant(= the line's BC1 pool) plant bc1_family label_check
taxon_assemblies() {      # NAME:FASTA of the assemblies of a taxon (Zd, Zh, Zl, Zv, Zx), from DONOR_ASSEMBLIES
  local t=$1 a
  for a in "${DONOR_ASSEMBLIES[@]}"; do IFS=: read -r n tx f <<< "$a"; [[ $tx == "$t" ]] && echo "${n}:${f}"; done
}
