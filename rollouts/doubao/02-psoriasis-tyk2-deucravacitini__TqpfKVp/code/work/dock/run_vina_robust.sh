#!/bin/sh
V=../../work/bin/vina
CX=14.16; CY=-3.51; CZ=28.73
for cfg in "seed7 7 vina" "vinardo 42 vinardo"; do
  set -- $cfg; tag=$1; seed=$2; score=$3
  for r in tyk2_jh2 jak1_jh2 jak2_jh2 jak3_jh2_af; do
    $V --receptor $r.pdbqt --ligand LB7.pdbqt --center_x $CX --center_y $CY --center_z $CZ \
       --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 8 --num_modes 10 --seed $seed \
       --scoring $score --cpu 8 --out out/$r.$tag.pdbqt > out/$r.$tag.log 2>&1
  done
done
echo DONE
