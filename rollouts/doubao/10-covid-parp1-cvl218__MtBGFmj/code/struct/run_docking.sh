#!/bin/bash
export PATH=/app/analysis/env/bin:$PATH
mkdir -p dock_v2
SEEDS="11 22 33 44 55"
declare -A CX=( [6NRH]="24.891 -8.819 8.698" [6VKK]="-13.446 6.991 8.411" )
declare -A REC=( [6NRH]="rec6NRH_ob.pdbqt" [6VKK_mk]="rec6VKK.pdbqt" [6VKK_ob]="rec6VKK_ob.pdbqt" )
declare -A BOXSYS=( [6NRH]="6NRH" [6VKK_mk]="6VKK" [6VKK_ob]="6VKK" )
LIGS_6NRH="KYP CVL218 olaparib aspirin"
LIGS_6VKK="RPB CVL218 olaparib aspirin"
for sys in 6NRH 6VKK_mk 6VKK_ob; do
  bsys=${BOXSYS[$sys]}; set -- ${CX[$bsys]}; cx=$1; cy=$2; cz=$3
  if [[ $sys == 6NRH ]]; then LIGS=$LIGS_6NRH; else LIGS=$LIGS_6VKK; fi
  for lig in $LIGS; do
    for s in $SEEDS; do
      tag="dock_v2/${sys}__${lig}__seed${s}"
      vina --receptor ${REC[$sys]} --ligand ${lig}.pdbqt \
        --center_x $cx --center_y $cy --center_z $cz \
        --size_x 22 --size_y 22 --size_z 22 \
        --exhaustiveness 24 --num_modes 10 --seed $s --cpu 3 \
        --out ${tag}.pdbqt > ${tag}.log 2>${tag}.err
      echo "done $tag rc=$?"
    done
  done
done
