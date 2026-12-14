#!/bin/sh
D=$HOME/miniforge3/envs/dock/bin
cd /app/analysis/link2_struct
for REC in 2F1G 6YYP 3OVX; do
  OUT=dock_results/${REC}_657_7bnj.pdbqt
  [ -f "$OUT" ] || $D/vina --receptor ${REC}_A.pdbqt --ligand 657_7bnj_pose.pdbqt --config ${REC}_box.txt \
     --exhaustiveness 32 --num_modes 10 --seed 42 --cpu 6 --out $OUT > scores/${REC}_657_7bnj.log 2>&1
  echo "done 7bnj-conformer $REC $(grep -m1 '   1 ' scores/${REC}_657_7bnj.log | awk '{print $2}')"
done
