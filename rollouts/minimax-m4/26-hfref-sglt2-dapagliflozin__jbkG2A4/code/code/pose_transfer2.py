"""Transfer the dapagliflozin pose into every available SGLT1 structure and count clashes."""
import sys; sys.path.insert(0,'/app/analysis/code')
import numpy as np, json
from struct_tools import load, atoms
from Bio.SVDSuperimposer import SVDSuperimposer
pairs=[(75,78),(80,83),(83,86),(84,87),(87,90),(98,101),(99,102),(102,105),(157,160),(286,286),(287,287),
       (290,290),(291,291),(321,321),(453,453),(454,454),(457,457),(526,526)]
ref=load("8HEZ")
def ca(s, ch="A"): return {r.id[1]: np.array(r["CA"].coord,float) for r in s[0][ch] if r.id[0]==" " and "CA" in r}
cra=ca(ref)
lig=[r for c in ref[0] for r in c.get_residues() if r.resname=="LE6"][0]
lc=np.array([a.coord for a in atoms(lig)])
R=np.array([cra[a] for a,b in pairs])
def clash(struct, coords, chain="A"):
    pa=[a for r in struct[0][chain].get_residues() if r.id[0]==" " for a in r.get_atoms() if a.element!="H"]
    pc=np.array([a.coord for a in pa])
    d=np.linalg.norm(pc[:,None,:]-coords[None,:,:],axis=-1)
    res=sorted({f"{pa[i].get_parent().resname}{pa[i].get_parent().id[1]}" for i,j in zip(*np.where(d<3.0))})
    return dict(clash25=int((d<2.5).sum()), clash30=int((d<3.0).sum()), contacts40=int((d<4.0).sum()), residues=res)
out={"SGLT2_8HEZ_native": clash(ref, lc)}
for pid, ch in [("7YNI","A"),("7WMV","A"),("7SL8","A"),("7SLA","A")]:
    s=load(pid); ca1=ca(s,ch)
    M=np.array([ca1[b] for a,b in pairs])
    sup=SVDSuperimposer(); sup.set(M,R); sup.run(); rot,tran=sup.get_rotran()
    lt=np.dot(lc,rot)+tran
    c=clash(s, lt, ch)
    c["pocket_rmsd"]=round(float(sup.get_rms()),2)
    # distance from the transferred dapagliflozin centroid to the native ligand centroid (if any)
    nat=[r for cc in s[0] for r in cc.get_residues() if r.id[0] not in (" ","W") and r.resname not in ("NAG","BMA","MAN")]
    if nat:
        nc=np.mean([a.coord for r in nat for a in atoms(r)],axis=0)
        c["dist_to_native_ligand_centroid"]=round(float(np.linalg.norm(lt.mean(0)-nc)),2)
        c["native_ligand"]=nat[0].resname
    out[f"SGLT1_{pid}"]=c
    print(f"{pid}: pocket RMSD={c['pocket_rmsd']} A | clashes<2.5A={c['clash25']} <3.0A={c['clash30']} <4.0A={c['contacts40']} | clashing residues={c['residues']} | native ligand={c.get('native_ligand')} dist={c.get('dist_to_native_ligand_centroid')}")
print("native SGLT2:", out["SGLT2_8HEZ_native"])
json.dump(out, open("/app/analysis/out/pose_transfer_all.json","w"), indent=1, default=str)
