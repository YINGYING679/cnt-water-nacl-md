#!/bin/bash
for pass in {1..100}; do
 for d in cnt_{12_12,22_22,30_30}_NaCl_*8nm; do
  [[ -f $d/setup.json && ! -f $d/NVT_pme09/nvt.tpr && ! -f $d/failed_preparation ]] || continue
  if bash prepare_em.sh "$d"; then echo "$d ready"; else touch "$d/failed_preparation"; echo "$d failed"; fi
 done
 [[ $(find cnt_{12_12,22_22,30_30}_NaCl_*8nm -name nvt.tpr 2>/dev/null |wc -l) == 18 ]] && break
 sleep 6
done
