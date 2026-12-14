#!/bin/bash
cd /app/analysis/link2
for lig in BPTES crizotinib; do
  out=docking/${lig}__5HL1_ABCD__allo5HL1.pdbqt
  [ -s "$out" ] && { echo "skip $out"; continue; }
  ./bin/vina --receptor receptors/5HL1_ABCD_prot.pdbqt --ligand ligands/${lig}.pdbqt \
    --center_x -18.29 --center_y -42.66 --center_z 2.11 --size_x 24 --size_y 24 --size_z 24 \
    --exhaustiveness 16 --seed 12345 --num_modes 8 --out "$out" > docking/log_${lig}__5HL1_ABCD__allo5HL1.txt 2>&1
  echo "done $out $(grep -m1 '   1 ' docking/log_${lig}__5HL1_ABCD__allo5HL1.txt)"
done
echo TET_DONE
