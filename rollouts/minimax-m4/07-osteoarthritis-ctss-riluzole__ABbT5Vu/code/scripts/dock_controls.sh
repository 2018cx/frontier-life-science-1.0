#!/bin/sh
set -eu
cd /app/analysis/docking
for f in control_pdbqt/*.pdbqt; do
  b=$(basename "$f" .pdbqt)
  if [ ! -s "control_poses/$b.pdbqt" ]; then
    /app/analysis/vina-env/bin/vina --receptor receptors/4P6G_chainA_receptor.pdbqt --ligand "$f" --config receptors/4P6G_chainA.box.txt --exhaustiveness 16 --num_modes 9 --energy_range 4 --seed 20251215 --cpu 2 --out "control_poses/$b.pdbqt" > "control_logs/dock_$b.log" 2>&1
  fi
done
