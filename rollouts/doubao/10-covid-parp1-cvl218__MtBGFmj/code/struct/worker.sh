#!/bin/bash
export PATH=/app/analysis/env/bin:$PATH
sys=$1; rec=$2; cx=$3; cy=$4; cz=$5; nat=$6
shift 6
mkdir -p dock_final
for lig in "$@"; do
  for s in 11 22 33 44 55; do
    tag="dock_final/${sys}__${lig}__seed${s}"
    vina --receptor $rec --ligand ${lig}.pdbqt \
      --center_x $cx --center_y $cy --center_z $cz \
      --size_x 22 --size_y 22 --size_z 22 \
      --exhaustiveness 24 --num_modes 10 --seed $s --cpu 3 \
      --out ${tag}.pdbqt > ${tag}.log 2>${tag}.err && echo "ok $tag"
  done
done
