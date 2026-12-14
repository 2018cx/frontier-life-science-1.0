#!/bin/bash
export PATH=/app/analysis/env/bin:$PATH
run() {
  sys=$1; rec=$2; cx=$3; cy=$4; cz=$5; shift 5
  for lig in "$@"; do for s in 11 22 33 44 55; do
    tag="dock_run/${sys}__${lig}__seed${s}"
    vina --receptor $rec --ligand ${lig}.pdbqt --center_x $cx --center_y $cy --center_z $cz \
      --size_x 22 --size_y 22 --size_z 22 --exhaustiveness 24 --num_modes 10 --seed $s --cpu 3 \
      --out ${tag}.pdbqt > ${tag}.log 2>${tag}.err && echo "ok $sys $lig $s"
  done; done
}
run 6NRH rec6NRH_vina.pdbqt 24.891 -8.819 8.698 KYP CVL218 olaparib aspirin &
run 6VKKmk rec6VKK.pdbqt -13.446 6.991 8.411 RPB CVL218 olaparib aspirin &
run 6VKKob rec6VKK_ob_vina.pdbqt -13.446 6.991 8.411 RPB CVL218 olaparib aspirin &
wait
echo ALL_DONE
