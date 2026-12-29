#!/bin/bash
# =============================================================================
# bc1_all / 0 — the pilot pools, on the login node (seconds): the 10 B73 controls and every line of the pilot plants
#   from new_model/bc1_full/pools.tsv. Column 3 is set to the line's own BC1 pool, so bc1/bc1_2_count.sh counts each
#   line against its own F1 plant's placed k-mers (sets/<bc1 pool>.QUERY) without changes.
#   Output: ${BA_DIR}/pools.tsv, ${BA_DIR}/bc1_pools.txt (BC1 pools of the pilot plants), ${BA_DIR}/plants.txt
# Run: cd new_model/bc1_all && bash ba_0_list.sh
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "${HERE}/../../final_script/config.sh"; source "${HERE}/ba_config.sh"
[[ -s $BA_BC1_POOLS_FROM ]] || die "no ${BA_BC1_POOLS_FROM} (bc1 full run, sets step)"
mkdir -p "$BA_DIR"
printf '%s\n' "${BA_PLANTS[@]}" > "${BA_DIR}/plants.txt"
awk -F'\t' -v OFS='\t' -v pl="$(IFS=,; echo "${BA_PLANTS[*]}")" '
  BEGIN { n = split(pl, a, ","); for (i = 1; i <= n; i++) want[a[i]] = 1 }
  NR == 1 { print "SAMPLE", "ROLE", "teosinte_plant", "plant", "bc1_family", "label_check"; next }
  $2 == "control" { print $1, $2, "-", "-", "-", "-"; next }
  ($3 in want) { print $1, $2, $4, $3, $5, $6 }' "$BA_BC1_POOLS_FROM" > "$BA_POOLS"
awk -F'\t' 'NR > 1 && $2 == "donor" {print $3 "\t" $4}' "$BA_POOLS" | sort -u > "${BA_DIR}/bc1_pools.txt"
echo "pools: $(awk -F'\t' 'NR > 1 && $2 == "control"' "$BA_POOLS" | wc -l) controls + $(awk -F'\t' 'NR > 1 && $2 == "donor"' "$BA_POOLS" | wc -l) lines; BC1 pools: $(wc -l < "${BA_DIR}/bc1_pools.txt")"
for P in "${BA_PLANTS[@]}"; do [[ -s ${BA_CRAM}/$(awk -v p=$P '$2 == p {print $1; exit}' "${BA_DIR}/bc1_pools.txt").cram ]] || echo "WARNING: no CRAM for a BC1 pool of ${P} in ${BA_CRAM}"; done
