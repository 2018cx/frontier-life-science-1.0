import gzip, json
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
p=PDBParser(QUIET=True)
def load(pdb):
    s=p.get_structure(pdb, gzip.open(f"{pdb}.pdb.gz","rt")); return s[0]["A"]
def ca_map(ch):
    return {r.id[1]:r["CA"] for r in ch.get_residues() if r.id[0]==" " and "CA" in r}
pdbs=["8HEZ","8HDH","7VSI","8HG7","8HIN","7YNJ","7YNK","7SLA","7WMV","7YNI"]
chs={x:load(x) for x in pdbs}
# pairwise RMSD on common C-alpha (SGLT2 set vs SGLT1 set separately; cross via intersection)
print("Pairwise C-alpha RMSD (A) after optimal superposition:")
mat={}
for i,a in enumerate(pdbs):
    row=[]
    ma=ca_map(chs[a])
    for b in pdbs:
        mb=ca_map(chs[b]); common=sorted(set(ma)&set(mb))
        if a==b: row.append(0.0); continue
        sup=Superimposer(); sup.set_atoms([ma[n] for n in common],[mb[n] for n in common])
        row.append(round(sup.rms,2))
    mat[a]=row
hdr="        "+" ".join(f"{x:>6s}" for x in pdbs); print(hdr)
for a in pdbs: print(f"{a:7s} "+" ".join(f"{v:6.2f}" for v in mat[a]))
# pore-radius profile along membrane axis (PCA on 7YNK CA), applied to each SGLT2 structure
ref=chs["7YNK"]; ca=np.array([r["CA"].coord for r in ref.get_residues() if r.id[0]==" " and "CA" in r])
c=ca.mean(0); w,v=np.linalg.eigh(np.cov((ca-c).T)); axis=v[:,-1]
# orient axis: extracellular side = side with ligand gliflozin in 8HEZ? determine via TM6b... use z of terminal: N-term intracellular
def profile(ch, lig3=None):
    coords=np.array([a.coord for r in ch.get_residues() if r.id[0]==" " for a in r if a.element!="H" and a.get_name() in ("N","CA","C","O","CB")])
    z=(coords-c)@axis
    rad=np.linalg.norm(coords-c - np.outer(z,axis), axis=1)
    bins=np.arange(z.min(), z.max(), 2.5)
    prof=[]
    for lo in bins:
        m=(z>=lo)&(z<lo+2.5)
        prof.append((round(lo+1.25,1), round(rad[m].min(),2) if m.any() else None, int(m.sum())))
    lz=None
    if lig3:
        lat=[a for r in ch.get_residues() if r.get_resname()==lig3 for a in r if a.element!="H"]
        lz=round(float((np.mean([a.coord for a in lat],0)-c)@axis),1)
    return prof,lz
print("\nPore constriction profiles (z-slice center, min radius A); L = ligand z")
for pdb,lig in [("7YNK",None),("7YNJ","GYP"),("8HEZ","LE6"),("8HIN","LN9")]:
    prof,lz=profile(chs[pdb],lig)
    print("="*70, pdb, "ligand z =", lz)
    print("  z:", [x[0] for x in prof])
    print("  r:", [x[1] for x in prof])
# ligand burial via SASA (Shrake-Rupley)
print("\nLigand SASA burial:")
for pdb,lig in [("8HEZ","LE6"),("8HDH","L3R"),("8HG7","LFL")]:
    st=p.get_structure(pdb+"x", gzip.open(f"{pdb}.pdb.gz","rt"))
    sr=ShrakeRupley(n_points=200); sr.compute(st[0], level="R")
    ligres=[r for r in st[0]["A"].get_residues() if r.get_resname()==lig][0]
    sasa_complex=sum(a.sasa for a in ligres)
    # free ligand: build isolated structure
    from Bio.PDB.Structure import Structure; from Bio.PDB.Model import Model; from Bio.PDB.Chain import Chain
    s2=Structure("f"); m=Model(0); ch2=Chain("L"); ch2.add(ligres.copy()); m.add(ch2); s2.add(m)
    sr2=ShrakeRupley(n_points=200); sr2.compute(s2, level="R")
    sasa_free=sum(a.sasa for a in ch2.get_residues().__next__() if True)
    print(f"  {pdb} {lig}: complex SASA {sasa_complex:.1f} A^2, free {sasa_free:.1f}, buried {100*(1-sasa_complex/sasa_free):.1f}%")
json.dump({"rmsd":mat,"pdbs":pdbs}, open("state_rmsd.json","w"), indent=1)
