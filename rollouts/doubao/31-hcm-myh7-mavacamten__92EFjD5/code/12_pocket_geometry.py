from Bio.PDB import FastMMCIFParser
import warnings, numpy as np, json
warnings.filterwarnings("ignore")
b2h={int(v):int(k) for k,v in json.load(open("/app/data/uniprot/human2bovine.json")).items()}
def load(p): return next(FastMMCIFParser(QUIET=True).get_structure(p,f"/app/data/rcsb/{p}.cif").get_models())
def ca_map(m,ch,bov=False):
    o={}
    for r in m[ch].get_residues():
        if r.id[0]==" " and "CA" in r:
            h=b2h.get(r.id[1]) if bov else r.id[1]
            if h: o[h]=r["CA"].get_coord()
    return o
def lig_centroid(m,ch,code):
    ats=[a.get_coord() for r in m[ch].get_residues() if r.resname==code for a in r if a.element!="H"]
    return np.mean(ats,axis=0)
def align(A,B,core=range(100,650)):
    common=[r for r in core if r in A and r in B]
    p=np.array([A[r] for r in common]); q=np.array([B[r] for r in common])
    pc,qc=p-p.mean(0),q-q.mean(0); U,S,Vt=np.linalg.svd(pc.T@qc)
    d=np.sign(np.linalg.det(Vt.T@U.T)); R=Vt.T@np.diag([1,1,d])@U.T
    t=q.mean(0)-R@p.mean(0)
    return lambda v: R@v+t
# frame: 9GZ2 (human mav). compare 4PA0 omecamtiv and 8QYR mav into it
ref=load("9GZ2"); Aref=ca_map(ref,"A")
for pdb,ch,code,bov in [("4PA0","A","2OW",False),("8QYR","B","XB2",True),("9GZ2","A","XB2",False)]:
    m=load(pdb); A=ca_map(m,ch,bov); f=align(A,Aref)
    c=f(lig_centroid(m,ch,code))
    np.save(f"/app/data/rcsb/centroid_{pdb}_{code}.npy",c)
    print(pdb,code,"centroid in 9GZ2 frame:",np.round(c,1))
cm=np.load("/app/data/rcsb/centroid_9GZ2_XB2.npy")
co=np.load("/app/data/rcsb/centroid_4PA0_2OW.npy")
cb=np.load("/app/data/rcsb/centroid_8QYR_XB2.npy")
print(f"\nmavacamten X-ray vs cryo-EM centroid distance: {np.linalg.norm(cb-cm):.2f} A")
print(f"omecamtiv vs mavacamten centroid distance: {np.linalg.norm(co-cm):.2f} A")
# cutoff sensitivity for overlap
def contacts(pdb,ch,lig,bov,cut):
    m=load(pdb); la=[a for r in m[ch].get_residues() if r.resname==lig for a in r if a.element!="H"]; out=set()
    for r in m[ch].get_residues():
        if r.id[0]!=" ": continue
        d=min((np.linalg.norm(pa.get_coord()-x.get_coord()) for pa in r if pa.element!="H" for x in la),default=99)
        if d<=cut: out.add(b2h.get(r.id[1]) if bov else r.id[1])
    return out
for cut in (4.0,4.5,5.0):
    om=contacts("4PA0","A","2OW",False,cut); mv=contacts("9GZ2","A","XB2",False,cut)
    print(f"cut={cut}: omecamtiv residues={len(om)} mav={len(mv)} shared={sorted(om&mv)} J={len(om&mv)/len(om|mv):.2f}")
