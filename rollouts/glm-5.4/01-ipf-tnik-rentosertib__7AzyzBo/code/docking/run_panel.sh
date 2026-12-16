#!/bin/sh
# usage: run_panel.sh PDBID ...
for p in "$@"; do
  cx=$(python3 -c "import json;b=json.load(open('panel_boxes.json'))['$p'];print('--center_x %.3f --center_y %.3f --center_z %.3f --size_x 24 --size_y 24 --size_z 24'%tuple(b['center']))")
  /app/analysis/vina --receptor rec_$p.pdbqt --ligand rentosertib.pdbqt $cx --exhaustiveness 4 --num_modes 3 --cpu 3 --seed 1 --out out_$p.pdbqt > log_$p.txt 2>&1
  echo "$p done"
done
