from Bio.PDB import FastMMCIFParser
import warnings, json, numpy as np
warnings.filterwarnings("ignore")
b2h={int(v):int(k) for k,v in json.load(open("/app/data/uniprot/human2bovine.json")).items()}
def load(pdb):
    s=FastMMCIFParser(QUIET=True).get_structure(pdb,f"/app/data/rcsb/{pdb}.cif")
    return next(s.get_models())
def ca_map(model, chain, bov=False):
    out={}
    for r in model[chain].get_residues():
        if r.id[0]!=" ": continue
        if "CA" in r:
            hum=b2h.get(r.id[1]) if bov else r.id[1]
            if hum: out[hum]=r["CA"].get_coord()
    return out
def rmsd(A,B,residues):
    p=np.array([A[r] for r in residues if r in A and r in B])
    q=np.array([B[r] for r in residues if r in A and r in B])
    return float(np.sqrt(((p-q)**2).sum(axis=1).mean())), len(p)
def kabsch_align(A,B,core):
    common=[r for r in core if r in A and r in B]
    p=np.array([A[r] for r in common]); q=np.array([B[r] for r in common])
    pc,qc=p-p.mean(0),q-q.mean(0)
    H=pc.T@qc; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    t=q.mean(0)-R@p.mean(0)
    Al={r:R@v+t for r,v in A.items()}
    return Al, common
core=list(range(100,650)); converter=list(range(720,776)); lever=list(range(776,808)); sh3=list(range(40,80))
pairs=[("9GZ2","A",False,"31GZ","A",False,"human primed: mavacamten vs drug-free"),
       ("8QYR","B",True,"9I8P","A",False,"pre-powerstroke: mavacamten(bovine) vs drug-free(human)")]
for p1,c1,b1,p2,c2,b2,label in pairs:
    A=ca_map(load(p1),c1,b1); B=ca_map(load(p2),c2,b2)
    Al,common=kabsch_align(A,B,core)
    r0,n0=rmsd(Al,B,common)
    rc,nc=rmsd(Al,B,converter); rl,nl=rmsd(Al,B,lever); rs,ns=rmsd(Al,B,sh3)
    print("="*95); print(label)
    print(f" aligned on core {common[0]}-{common[-1]} (n={n0}): core RMSD={r0:.2f} A")
    print(f" post-alignment RMSD: SH3({ns})={rs:.2f} A | converter(720-775,n={nc})={rc:.2f} A | lever(776-808,n={nl})={rl:.2f} A")
    # per-residue top displacements in converter/lever
    disp=sorted(((r,float(np.linalg.norm(Al[r]-B[r]))) for r in set(Al)&set(B) if r>=700),key=lambda x:-x[1])[:8]
    print(" largest displacements >=700:",[(r,round(d,1)) for r,d in disp])
# pocket overlap: omecamtiv (4PA0) vs mavacamten (9GZ2, human)
def contacts(pdb,chain,lig,bov=False,cut=4.5):
    m=load(pdb); ch=m[chain]
    la=[a for r in ch.get_residues() if r.resname==lig for a in r.get_atoms() if a.element!="H"]
    out={}
    for r in ch.get_residues():
        if r.id[0]!=" ": continue
        ds=[np.linalg.norm(pa.get_coord()-x.get_coord()) for pa in r.get_atoms() if pa.element!="H" for x in la]
        if ds and min(ds)<=cut:
            hum=b2h.get(r.id[1]) if bov else r.id[1]
            out[hum]=round(float(min(ds)),2)
    return out
om=contacts("4PA0","A","2OW"); mv=contacts("9GZ2","A","XB2")
print("="*95); print("omecamtiv(4PA0) pocket residues:",sorted(om))
print("mavacamten(9GZ2) pocket residues:",sorted(mv))
print("shared:",sorted(set(om)&set(mv)),"| Jaccard=",round(len(set(om)&set(mv))/len(set(om)|set(mv)),2))
