import sys, numpy as np
sys.path.insert(0,"/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues
from Bio.PDB.Superimposer import Superimposer

def chainA(model): return {r.id[1]: r for r in protein_residues(model["A"])}
ref = load_tetramer("1TTA"); mut = load_tetramer("1TTR")
ra, ma = chainA(ref), chainA(mut)
print("residue 122 identity: 1TTA(WT) =", ra[122].get_resname(), "| 1TTR(V122I) =", ma[122].get_resname())
common = sorted(set(ra)&set(ma))
sup = Superimposer(); sup.set_atoms([ra[p]["CA"] for p in common],[ma[p]["CA"] for p in common])
sup.apply([mut[c] for c in mut.child_dict])
local = [p for p in common if 115 <= p <= 125]
rms = np.sqrt(np.mean([(ra[p]["CA"].get_coord()-ma[p]["CA"].get_coord())**2 for p in local]))
print("local C-alpha RMSD residues 115-125: %.3f A" % rms)
# side-chain heavy atom count / volume proxy
for tag, m in (("WT 1TTA", ra[122]), ("V122I 1TTR", ma[122])):
    hs = [a for a in m.get_atoms() if a.element != "H" and a.name != "CA"]
    print(tag, "side-chain heavy atoms:", len(hs), [a.name for a in hs])
# nearest non-bonded side-chain contacts to residue 122 (<=4 A), excluding self and backbone
def neighbors(residue, model, cutoff=4.0):
    targets = [a for r in protein_residues(model) if r is not residue for a in r.get_atoms()
               if a.element != "H" and a.name not in ("N","CA","C","O")]
    out=[]
    for a in residue.get_atoms():
        if a.name in ("N","CA","C","O") or a.element=="H": continue
        for b in targets:
            d=float(np.linalg.norm(a.get_coord()-b.get_coord()))
            if d<=cutoff: out.append((d, f"{b.parent.parent.id}{b.parent.id[1]}{b.parent.get_resname()}.{b.name}"))
    return sorted(set(out))
print("\nWT 1TTA contacts <=4A:", neighbors(ra[122], ref)[:10])
print("\nV122I 1TTR contacts <=4A:", neighbors(ma[122], mut)[:12])
cl_wt = [x for x in neighbors(ra[122], ref, 3.0)]
cl_mut = [x for x in neighbors(ma[122], mut, 3.0)]
print("\ncontacts <=3.0A  WT:", len(cl_wt), cl_wt)
print("contacts <=3.0A  V122I:", len(cl_mut), cl_mut)
