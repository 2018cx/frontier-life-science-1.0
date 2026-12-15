from Bio.PDB import FastMMCIFParser
import warnings, numpy as np, json
warnings.filterwarnings("ignore")
b2h={int(v):int(k) for k,v in json.load(open("/app/data/uniprot/human2bovine.json")).items()}
def load(p): return next(FastMMCIFParser(QUIET=True).get_structure(p,f"/app/data/rcsb/{p}.cif").get_models())
def camap(m,ch,bov=False):
    o={}
    for r in m[ch].get_residues():
        if r.id[0]==" " and "CA" in r:
            h=b2h.get(r.id[1]) if bov else r.id[1]
            if h:o[h]=r["CA"].get_coord()
    return o
def align_into(A,B,core=range(100,650)):
    common=[r for r in core if r in A and r in B]
    p=np.array([A[r] for r in common]); q=np.array([B[r] for r in common])
    pc,qc=p-p.mean(0),q-q.mean(0); U,S,Vt=np.linalg.svd(pc.T@qc)
    R=Vt.T@np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))])@U.T
    return {r:R@v+(q.mean(0)-R@p.mean(0)) for r,v in A.items()}
def lever_vector(M,anchor=(720,755),tip=(776,795)):
    a=np.mean([M[r] for r in range(*anchor) if r in M],0)
    t=np.mean([M[r] for r in range(*tip) if r in M],0)
    v=t-a; return v/np.linalg.norm(v)
def angle(A,B): return np.degrees(np.arccos(np.clip(np.dot(lever_vector(A),lever_vector(B)),-1,1)))
pairs=[("9GZ2","A",False,"31GZ","A",False,"human primed: mav vs drug-free"),
       ("8QYR","B",True,"9I8P","A",False,"pre-powerstroke: mav(bovine) vs drug-free(human)"),
       ("9I8P","A",False,"31GZ","A",False,"control: two drug-free structures")]
for p1,c1,b1,p2,c2,b2,lab in pairs:
    B=camap(load(p2),c2,b2); A=align_into(camap(load(p1),c1,b1),B)
    print(f"{lab:48} lever-axis angle = {angle(A,B):5.1f} deg")
