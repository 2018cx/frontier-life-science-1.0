#!/bin/sh
D=$HOME/miniforge3/envs/dock/bin
cd /app/analysis/link2_struct
mkdir -p dock_results scores
LIGS="657 GNF O64 Q1H AIN IBP CFF NPX"
for REC in 2F1G 6YYP 3OVX; do
  BOX=${REC}_box.txt; R=${REC}_A.pdbqt
  for L in $LIGS; do
    OUT=dock_results/${REC}_${L}.pdbqt
    [ -f "$OUT" ] && continue
    $D/vina --receptor $R --ligand pdbqt/$L.pdbqt --config $BOX \
      --exhaustiveness 32 --num_modes 10 --seed 42 --cpu 6 --out $OUT \
      > scores/${REC}_${L}.log 2>&1
    echo "done $REC $L $(grep -m1 '   1 ' scores/${REC}_${L}.log | awk '{print $2}')"
  done
done
# riluzole multi-seed stability per receptor
for REC in 2F1G 6YYP 3OVX; do
  for S in 7 123 2024 99; do
    OUT=dock_results/${REC}_657_seed${S}.pdbqt
    [ -f "$OUT" ] && continue
    $D/vina --receptor ${REC}_A.pdbqt --ligand pdbqt/657.pdbqt --config ${REC}_box.txt \
      --exhaustiveness 32 --num_modes 10 --seed $S --cpu 6 --out $OUT \
      > scores/${REC}_657_seed${S}.log 2>&1
    echo "done riluzole $REC seed$S $(grep -m1 '   1 ' scores/${REC}_657_seed${S}.log | awk '{print $2}')"
  done
done
