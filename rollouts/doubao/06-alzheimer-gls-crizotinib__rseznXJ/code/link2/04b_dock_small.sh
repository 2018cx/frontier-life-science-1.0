#!/bin/bash
cd /app/analysis/link2
run() { local lig=$1 cx=$2 cy=$3 cz=$4 sx=$5 sy=$6 sz=$7 tag=$8 rec=$9
  local out=docking/${lig}__${rec%%_prot*}__${tag}.pdbqt
  [ -s "$out" ] && { echo "skip $out"; return; }
  ./bin/vina --receptor receptors/${rec}.pdbqt --ligand ligands/${lig}.pdbqt \
     --center_x $cx --center_y $cy --center_z $cz --size_x $sx --size_y $sy --size_z $sz \
     --exhaustiveness 16 --seed 12345 --num_modes 8 --out "$out" > docking/log_${lig}__${rec%%_prot*}__${tag}.txt 2>&1
  echo "done $out $(grep -m1 '   1 ' docking/log_${lig}__${rec%%_prot*}__${tag}.txt)"
}
# 3VOZ allosteric (BPTES site)
run BPTES      2.346 -9.275 -0.888 24 24 24 allo3VOZ 3VOZ_A_prot
run CB839      2.346 -9.275 -0.888 24 24 24 allo3VOZ 3VOZ_A_prot
run crizotinib 2.346 -9.275 -0.888 24 24 24 allo3VOZ 3VOZ_A_prot
# 4O7D catalytic (DON site)
run DON        18.906 -6.791 64.085 22 22 22 cat4O7D 4O7D_A_prot
run BPTES      18.906 -6.791 64.085 22 22 22 cat4O7D 4O7D_A_prot
run CB839      18.906 -6.791 64.085 22 22 22 cat4O7D 4O7D_A_prot
run crizotinib 18.906 -6.791 64.085 22 22 22 cat4O7D 4O7D_A_prot
echo SMALL_DONE
