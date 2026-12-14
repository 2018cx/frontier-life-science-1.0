#!/bin/bash
cd /app/analysis/link2
run() { # rec lig cx cy cz sx sy sz tag
  local rec=$1 lig=$2 cx=$3 cy=$4 cz=$5 sx=$6 sy=$7 sz=$8 tag=$9
  local out=docking/${lig}__${rec%%_prot*}__${tag}.pdbqt
  [ -s "$out" ] && { echo "skip $out"; return; }
  ./bin/vina --receptor receptors/${rec}.pdbqt --ligand ligands/${lig}.pdbqt \
     --center_x $cx --center_y $cy --center_z $cz --size_x $sx --size_y $sy --size_z $sz \
     --exhaustiveness 16 --seed 12345 --num_modes 8 --out "$out" > docking/log_${lig}__${rec%%_prot*}__${tag}.txt 2>&1
  echo "done $out"
}
run 5HL1_ABCD_prot BPTES      -18.29 -42.66 2.11 24 24 24 allo5HL1
run 5HL1_ABCD_prot crizotinib -18.29 -42.66 2.11 24 24 24 allo5HL1
run 3VOZ_A_prot BPTES       2.346 -9.275 -0.888 24 24 24 allo3VOZ
run 3VOZ_A_prot CB839       2.346 -9.275 -0.888 24 24 24 allo3VOZ
run 3VOZ_A_prot crizotinib  2.346 -9.275 -0.888 24 24 24 allo3VOZ
run 4O7D_A_prot DON        18.906 -6.791 64.085 22 22 22 cat4O7D
run 4O7D_A_prot BPTES      18.906 -6.791 64.085 22 22 22 cat4O7D
run 4O7D_A_prot CB839      18.906 -6.791 64.085 22 22 22 cat4O7D
run 4O7D_A_prot crizotinib 18.906 -6.791 64.085 22 22 22 cat4O7D
echo ALL_DONE
