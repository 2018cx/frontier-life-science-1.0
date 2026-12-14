#!/bin/sh
for spec in "1EQG 26.828 33.484 200.848" "4PH9 13.008 23.487 25.256" "4RS0 5.948 -21.425 -72.674" "8ET0 182.316 -38.525 1.375"; do
  set -- $spec
  p=$1; shift
  echo "=== redock $p ==="
  ./vina --receptor inputs/$p.pdbqt --ligand inputs/ibuprofen.pdbqt \
    --center_x $1 --center_y $2 --center_z $3 --size_x 22 --size_y 22 --size_z 22 \
    --exhaustiveness 16 --num_modes 10 --seed 42 \
    --out redock_$p.pdbqt > redock_$p.log 2>&1
  grep -E "Affinity|^\s+1\s|^\s+2\s" redock_$p.log | head -4
done
