"""Compare the receptor footprint of a ligand in structure X with the antibody footprint in structure Y.
Superpose the CALCRL ECD chains of both structures (common CA atoms), then report
(a) residues of CALCRL/RAMP1 ECD contacting the ligand (cut 4.5 A) and the antibody,
(b) their overlap, (c) minimum distances from antibody atoms to ligand atoms after superposition
(-> would the antibody clash with a receptor-bound peptide?)."""
import sys, itertools
from Bio.PDB import MMCIFParser, Superimposer
from interface import contacts, res as resmap
cut=float(sys.argv[1]) if len(sys.argv)>1 else 4.5
P=MMCIFParser(QUIET=True)
# usage: footprint_overlap.py cutoff lig.cif CGRP_chain CALCRL_chain RAMP1_chain
lcfg=sys.argv[2] if len(sys.argv)>2 else "/app/data/raw/pdb/7KNU.cif"
LC,LR,LE=(sys.argv[3:6] if len(sys.argv)>5 else ["P","R","E"])
lig=P.get_structure("lig",lcfg)   # CGRP(LC)-CALCRL(LR)-RAMP1(LE)
ab =P.get_structure("ab","/app/data/raw/pdb/6UMG.cif")    # crystal: erenumab Fab (H,L)-CALCRL(C)-RAMP1(R)
common=[r for r in range(23,140) if (" ",r," ") in lig[0][LR] and (" ",r," ") in ab[0]["C"]]
si=Superimposer(); si.set_atoms([lig[0][LR][(" ",r," ")]["CA"] for r in common],[ab[0]["C"][(' ',r,' ')]["CA"] for r in common])
print(f"CALCRL ECD superposition: {len(common)} CA pairs, RMSD {si.rms:.2f} A")
# apply rotation+translation to the antibody complex copy
for chain in ("H","L","R","C"):
    si.apply(list(ab[0][chain].get_atoms()))   # rigid-body move of the rest of the 6UMG complex onto 7KNU
print(f"CALCRL RMSD check RAMP1 CA (common residues):")
cr=[r for r in range(60,100) if (" ",r," ") in lig[0][LE] and (" ",r," ") in ab[0]["R"]]
import numpy as np
d=[np.linalg.norm(lig[0][LE][(" ",r," ")]["CA"].coord-ab[0]["R"][(' ',r,' ')]["CA"].coord) for r in cr]
print(f"  n={len(d)} mean {np.mean(d):.2f} A max {np.max(d):.2f} A (after CALCRL superposition, RAMP1 was not fitted)")
def fp(st,a,b,cut):
    p=contacts(st,a,b,cut); return set(x[2] for x in p),p   # receptor-chain residue numbers
print("structure:",lcfg,"chains CGRP",LC,"CALCRL",LR,"RAMP1",LE)
for rec,rl,ra in (("CALCRL",LR,"C"),("RAMP1",LE,"R")):
    L,_=fp(lig,LC,rl,cut)
    H,_=fp(ab,"H",ra,cut); Lc,_=fp(ab,"L",ra,cut)
    A=H|Lc
    print(f"{rec}: CGRP footprint {len(L)} res; erenumab footprint {len(A)} res (VH {len(H)}, VL {len(Lc)}); shared {len(L&A)}")
    print("  CGRP :", " ".join(f"{resmap(lig[0][rl])[r].resname}{r}" for r in sorted(L)))
    print("  Fab  :", " ".join(f"{resmap(ab[0][ra])[r].resname}{r}" for r in sorted(A)))
    print("  both :", " ".join(str(r) for r in sorted(L&A)))
# steric check: min distance between antibody atoms and CGRP atoms after superposition
mind=(1e9,None)
for x in lig[0][LC].get_atoms():
    for ch in ("H","L"):
        for y in ab[0][ch].get_atoms():
            d=np.linalg.norm(x.coord-y.coord)
            if d<mind[0]: mind=(d,(x.get_parent().get_parent().id,x.get_parent().resname,x.get_parent().id[1],ch,y.get_parent().resname,y.get_parent().id[1],x.name,y.name))
print(f"Minimum atom distance CGRP(7KNU) vs erenumab Fab(6UMG, superposed): {mind[0]:.2f} A at {mind[1]}")
ncl=sum(1 for x in lig[0]["P"].get_atoms() for ch in ("H","L") for y in ab[0][ch].get_atoms() if np.linalg.norm(x.coord-y.coord)<3.0)
print(f"Atom pairs (CGRP, Fab) closer than 3.0 A: {ncl}")
