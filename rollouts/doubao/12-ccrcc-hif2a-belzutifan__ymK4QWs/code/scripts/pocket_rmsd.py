import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
import numpy as np
parser=MMCIFParser(QUIET=True)
def cas(pid,ch,lo,hi):
    m=next(parser.get_structure(pid,f"data/{pid}.cif").get_models())
    return {r.id[1]:r["CA"].get_coord().copy() for r in m[ch].get_residues()
            if r.id[0]==" " and lo<=r.id[1]<=hi and r.has_id("CA")}
def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    H=Pc.T@Qc
    U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return float(np.sqrt((((Pc@R.T)-Qc)**2).sum(1).mean()))
contacts=[244,246,248,252,254,277,280,281,289,292,293,296,302,304,307,309,319,321,323,337,339,341]
ref=cas("5tbm","A",239,348)
for pid,ch in [("7w80","B"),("5ufp","A"),("9i64","A")]:
    q=cas(pid,ch,239,348)
    common=sorted(set(ref)&set(q))
    X=np.array([ref[i] for i in common]); Y=np.array([q[i] for i in common])
    rmsd_all=kabsch(X,Y)
    cc=[i for i in contacts if i in set(common)]
    rmsd_pocket=kabsch(np.array([ref[i] for i in cc]), np.array([q[i] for i in cc]))
    print(f"{pid} vs 5TBM(human PT2385): common CA={len(common)} in 239-348 window RMSD={rmsd_all:.3f} A; {len(cc)} ligand-contact CA RMSD={rmsd_pocket:.3f} A")
