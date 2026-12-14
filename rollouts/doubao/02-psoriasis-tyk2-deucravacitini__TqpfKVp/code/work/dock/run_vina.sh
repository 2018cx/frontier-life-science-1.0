#!/bin/sh
V=../../work/bin/vina
CX=14.16; CY=-3.51; CZ=28.73
for r in tyk2_jh2 jak1_jh2 jak2_jh2 jak3_jh2_af; do
  $V --receptor $r.pdbqt --ligand LB7.pdbqt --center_x $CX --center_y $CY --center_z $CZ \
     --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 16 --num_modes 20 --seed 42 --cpu 8 \
     --out out/$r.dock.pdbqt > out/$r.log 2>&1
done
$V --receptor tyk2_jh1.pdbqt --ligand LB7.pdbqt --center_x 6.82 --center_y 7.20 --center_z -15.28 \
   --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 16 --num_modes 20 --seed 42 --cpu 8 \
   --out out/tyk2_jh1.dock.pdbqt > out/tyk2_jh1.log 2>&1
echo ALL_DONE
