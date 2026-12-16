#!/bin/sh
# Vina 1.2.5 docking. Usage: receptor box_center(x y z) box_size ligand out
V=/tmp/menv/bin/vina
dock(){ # name receptor cx cy cz size ligand
  out=out/$1__$7.pdbqt
  $V --receptor rec/$2.pdbqt --center_x $3 --center_y $4 --center_z $5 --size_x $6 --size_y $6 --size_z $6 --ligand lig/$7.pdbqt --out $out --exhaustiveness 16 --seed 20261214 --cpu 6 > out/$1__$7.log 2>&1
  echo "$1 $7 $($V --score_only --receptor rec/$2.pdbqt --ligand $out 2>/dev/null | grep 'Estimated Free Energy' | awk '{print $4}')"
}
mkdir -p out
for L in crizotinib BPTES telaglenastat 6-diazo-5-oxo-L-norleucine compound_968 ceritinib capmatinib; do
  dock GLS_bptes glsA 2.35 -9.27 -0.89 22 $L
  dock GLS_cat glsA 19.16 -7.01 -13.51 20 $L
  dock ALK_2XP2 2XP2_A 29.92 47.07 8.54 22 $L
  dock MET_2WGJ 2WGJ_A 21.70 83.73 4.28 22 $L
done
echo DONE
