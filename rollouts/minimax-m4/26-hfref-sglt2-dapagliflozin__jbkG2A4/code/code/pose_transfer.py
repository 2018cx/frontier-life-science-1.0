"""Transfer the crystallographic dapagliflozin pose from SGLT2 (8HEZ) into SGLT1 (7YNI)
by superposing the 18 shared pocket residues, and compare the two complexes."""
import sys; sys.path.insert(0,'/app/analysis/code')
import numpy as np, json
from struct_tools import load, atoms
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.PDB.SASA import ShrakeRupley
import copy
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model

pairs=[(75,78),(80,83),(83,86),(84,87),(87,90),(98,101),(99,102),(102,105),(157,160),(286,286),(287,287),
       (290,290),(291,291),(321,321),(453,453),(454,454),(457,457),(526,526)]
ref=load("8HEZ"); s1=load("7YNI")
def ca(s):
    return {r.id[1]: np.array(r["CA"].coord,float) for r in s[0]["A"] if r.id[0]==" " and "CA" in r}
cra, ca1 = ca(ref), ca(s1)
R=np.array([cra[a] for a,b in pairs]); M=np.array([ca1[b] for a,b in pairs])
sup=SVDSuperimposer(); sup.set(M,R); sup.run(); rot,tran=sup.get_rotran()  # maps SGLT2 frame -> SGLT1 frame
print("superposition RMSD over the 18 pocket residues: %.2f A" % sup.get_rms())
lig=[r for c in ref[0] for r in c.get_residues() if r.resname=="LE6"][0]
lcoords=np.array([a.coord for a in atoms(lig)])
lt=np.dot(lcoords,rot)+tran

def metrics(struct, lig_coords, prot_chain="A"):
    """clash counts and buried SASA of a ligand placed at lig_coords"""
    prot_atoms=[a for r in struct[0][prot_chain].get_residues() if r.id[0]==" " for a in r.get_atoms() if a.element!="H"]
    pc=np.array([a.coord for a in prot_atoms])
    d=np.linalg.norm(pc[:,None,:]-lig_coords[None,:,:],axis=-1)
    clashes25=int((d<2.5).sum()); clashes30=int((d<3.0).sum()); contacts40=int((d<4.0).sum())
    # which residues clash
    res_clash=set()
    for i,j in zip(*np.where(d<3.0)):
        res_clash.add((prot_atoms[i].get_parent().resname, prot_atoms[i].get_parent().id[1]))
    return dict(clash25=clashes25, clash30=clashes30, contacts40=contacts40, n_clash_res=len(res_clash),
                clash_residues=sorted([f"{a}{b}" for a,b in res_clash]))

# native SGLT2
m2 = metrics(ref, lcoords)
# transferred into SGLT1
m1 = metrics(s1, lt)
print("\nNative SGLT2 complex (8HEZ):", m2)
print("Pose transferred into SGLT1 (7YNI):", m1)

# buried SASA
def sasa_ligand(struct, lig_coords, lig_resname="LE6", chain="A"):
    s=copy.deepcopy(struct)
    # replace the ligand coords
    res=None
    for c in s[0]:
        for r in c.get_residues():
            if r.resname==lig_resname: res=r
    if res is None:
        # create a new residue by copying from the reference ligand
        res=copy.deepcopy(lig)
        for c in list(s[0]):
            if c.id==chain: c.add(res)
    for a,c in zip(res.get_atoms(), lig_coords): a.coord = c
    sr=ShrakeRupley(); sr.compute(s, level="A")
    comp=sum(a.sasa for a in res.get_atoms())
    return comp
sasa_complex_sglt2 = sasa_ligand(ref, lcoords)
# free ligand SASA
s2=Structure("x"); m=Model(0); s2.add(m)
ch=copy.deepcopy(list(ref[0])[0])
for r in list(ch.get_residues()):
    if r.resname!="LE6": ch.detach_child(r.id)
m.add(ch)
ShrakeRupley().compute(s2, level="A")
free=sum(a.sasa for r in s2.get_residues() for a in r.get_atoms())
print(f"\nligand SASA: free={free:.1f} A^2; in SGLT2 complex={sasa_complex_sglt2:.1f} A^2 (buried {100*(1-sasa_complex_sglt2/free):.1f}%)")
json.dump({"sglt2":m2,"sglt1_transfer":m1,"sasa_free":float(free),"sasa_sglt2_complex":float(sasa_complex_sglt2)}, open("/app/analysis/out/pose_transfer.json","w"), indent=1, default=str)
