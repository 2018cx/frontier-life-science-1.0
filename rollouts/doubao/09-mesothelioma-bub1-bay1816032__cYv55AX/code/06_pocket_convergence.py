import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
S='/app/data/struct/'
pp=PDBParser(QUIET=True); mp=MMCIFParser(QUIET=True)
s6=pp.get_structure('6F7B', __import__('gzip').open(S+'6F7B.pdb.gz','rt'))
m6=s6[0]; ch6=list(m6.get_chains())[0]
ca6=[a for a in ch6.get_atoms() if a.get_name()=='CA']
cvq=[a for a in m6.get_atoms() if a.get_parent().get_resname()=='CVQ']
c6=np.mean([a.get_coord() for a in cvq],axis=0)
P=np.array([a.get_coord() for a in ca6]); Pc=P.mean(0)

def kabsch_apply(Q, lc):
    Qc=Q.mean(0); n=len(Q); Pn=P[:n]; Pcn=Pc; H=(Q-Qc).T@(Pn-Pn.mean(0)); U,S,Vt=np.linalg.svd(H); R=Vt.T@U.T
    if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
    Pcn=Pn.mean(0)
    return R@(lc-Qc)+Pcn

for pdb in ['9RJ4','9RJ2']:
    st=mp.get_structure(pdb, f'{S}{pdb}.cif'); m=st[0]
    ch=list(m.get_chains())[0]
    ca=[a for a in ch.get_atoms() if a.get_name()=='CA']
    n=min(len(ca),len(ca6))
    Q=np.array([a.get_coord() for a in ca[:n]])
    ligname='A1JG7' if pdb=='9RJ4' else 'A1JG6'
    lig=[a for a in m.get_atoms() if a.get_parent().get_resname()==ligname and a.element!='H']
    lc=np.mean([a.get_coord() for a in lig],axis=0)
    aligned=kabsch_apply(Q, lc)
    # also compare closest heavy-atom distance
    lat=np.array([kabsch_apply(Q, a.get_coord()) for a in lig])
    cv=np.array([a.get_coord() for a in cvq])
    dmin=np.linalg.norm(lat[:,None,:]-cv[None,:,:],axis=-1).min()
    print(f'{pdb} {ligname}: aligned on {n} CAs; centroid distance to CVQ = {np.linalg.norm(aligned-c6):.2f} A; closest ligand-ligand atom distance = {dmin:.2f} A')
