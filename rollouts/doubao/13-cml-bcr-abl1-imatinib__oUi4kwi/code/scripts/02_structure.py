"""Direct structural evidence: imatinib-bound ABL1 vs active ABL1.
All numbers below are computed from coordinates (RCSB PDB), not taken from papers."""
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.vectors import calc_dihedral
from rdkit import Chem
from rdkit.Chem import Descriptors

p=PDBParser(QUIET=True)
BASE="/app/analysis/data/pdb"
STRUCT={"1IEP":"imatinib (Schindler 2000)","2HYY":"imatinib (Nagar 2006)",
        "2GQG":"dasatinib, phosphorylated active","1FPU":"PD173955-type inhibitor"}
NATIVE={"1IEP","2HYY","2GQG","1FPU"}  # native ABL1a numbering (DFG Asp=381)

def atom(res,name):
    return res[name].get_vector().get_array() if name in res else None

rows=[]
for code,desc in STRUCT.items():
    s=p.get_structure(code,f"{BASE}/{code}.pdb")
    ch=next(s.get_chains())
    res={r.id[1]:r for r in ch if r.id[0]==" "}
    D,F,G,E,K,T,M = (res[381],res[382],res[383],res[286],res[271],res[315],res[318])
    # DFG-Phe chi1: N - CA - CB - CG
    chi1=np.degrees(calc_dihedral(F["N"].get_vector(),F["CA"].get_vector(),
                                  F["CB"].get_vector(),F["CG"].get_vector()))
    rows.append(dict(
        structure=code, what=desc,
        d_Asp381CA_Lys271CA=np.linalg.norm(atom(D,"CA")-atom(K,"CA")),
        d_Phe382CA_Glu286CA=np.linalg.norm(atom(F,"CA")-atom(E,"CA")),
        d_AspOD1_LysNZ=min(np.linalg.norm(atom(D,a)-atom(K,"NZ")) for a in ("OD1","OD2")),
        d_GluOE_LysNZ=min(np.linalg.norm(atom(E,a)-atom(K,"NZ")) for a in ("OE1","OE2")),
        Phe382_chi1=chi1,
        pTyr393=("PTR" in [r.resname for r in ch if r.id[0]!=" "]) or (393 in res and res[393].resname=="PTR")))
geom=pd.DataFrame(rows)
pd.set_option("display.width",250)
print("=== DFG / activation-loop geometry (native ABL1 numbering) ===")
print(geom.to_string(index=False,float_format=lambda v:f"{v:.2f}"))

# ---------------- imatinib contacts in 1IEP ----------------
s=p.get_structure("1IEP",f"{BASE}/1IEP.pdb"); ch=next(s.get_chains())
prot=[a for r in ch if r.id[0]==" " for a in r if a.element!="H"]
sti_res=[r for r in ch if r.id[0]!=" " and r.resname=="STI"][0]
sti=[a for a in sti_res if a.element!="H"]
def dist(a,b): return np.linalg.norm(a.get_vector().get_array()-b.get_vector().get_array())
contact={}
polar=[]
for la in sti:
    for pa in prot:
        d=dist(la,pa)
        if d<=4.0:
            key=(pa.get_parent().id[1],pa.get_parent().resname)
            contact[key]=min(contact.get(key,9),d)
        if d<=3.4 and la.element in ("N","O") and pa.element in ("N","O"):
            polar.append((la.get_name(),pa.get_parent().resname,pa.get_parent().id[1],pa.get_name(),round(d,2)))
print("\n=== 1IEP: protein residues within 4.0 A of imatinib (min heavy-atom distance) ===")
for (rn,rnme),d in sorted(contact.items(),key=lambda kv:kv[1]):
    print(f"{rnme:4s} {rn:4d}  {d:.2f} A")
print("\n=== polar (N/O-N/O) contacts <=3.4 A ===")
for x in polar: print(x)
for tgt in (315,318,286,381,382):
    rr={k:v for k,v in contact.items() if k[0]==tgt}
    print("gatekeeper/hinge/aC/DFG residue",tgt, rr)

# ---------------- ligand identity ----------------
m=Chem.MolFromMolFile(f"{BASE}/STI_ideal.sdf",removeHs=False)
print("\n=== RCSB ligand STI identity (RDKit) ===")
print("formula:",Chem.rdMolDescriptors.CalcMolFormula(m),"| MW:",round(Descriptors.MolWt(m),2),
      "| InChIKey:",Chem.MolToInchiKey(m))
print("heavy atoms in SDF:",sum(1 for a in m.GetAtoms() if a.GetAtomicNum()>1),
      "| heavy atoms in 1IEP STI:",len(sti))

# ---------------- pose reproducibility: 1IEP vs 2HYY ----------------
def get(code,ligres=None):
    ss=p.get_structure(code,f"{BASE}/{code}.pdb"); cc=next(ss.get_chains())
    rr={r.id[1]:r for r in cc if r.id[0]==" "}
    lig=[r for r in cc if r.id[0]!=" " and r.resname=="STI"][0]
    return cc,rr,lig
_,r1,l1=get("1IEP"); _,r2,l2=get("2HYY")
common=sorted(set(r1)&set(r2))
ref=np.array([r1[i]["CA"].get_vector().get_array() for i in common])
mov=np.array([r2[i]["CA"].get_vector().get_array() for i in common])
rc,mc=ref.mean(0),mov.mean(0)
H=(mov-mc).T@(ref-rc); U,S,Vt=np.linalg.svd(H)
D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]); rot=Vt.T@D@U.T; tran=rc-rot@mc
a1=np.array([a.get_vector().get_array() for a in l1 if a.element!="H"])
a2=np.array([(rot@a.get_vector().get_array()+tran) for a in l2 if a.element!="H"])
rmsd=np.sqrt(((a1-a2)**2).sum(1).mean())
print(f"\nCα superposition 1IEP vs 2HYY ({len(common)} residues), imatinib heavy-atom pose RMSD = {rmsd:.2f} A")

# ---------------- T315I steric-clash model (prediction) ----------------
# transplant an ideal Ile side chain from an existing ILE in 1IEP onto Thr315 via N-CA-CB frame alignment
def frame(res):
    return np.array([res["N"].get_vector().get_array(),res["CA"].get_vector().get_array(),res["CB"].get_vector().get_array()])
ile=next(r for r in ch if r.resname=="ILE" and all(k in r for k in ("CG1","CG2","CD1")))
def rigid_transform(A,B):  # map frame A -> frame B
    Ac,Bc=A.mean(0),B.mean(0)
    H=(A-Ac).T@(B-Bc); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return R, Bc-R@Ac
R,t=rigid_transform(frame(ile),frame(ch[315]))
print("\n=== T315I model (rotamer transplant; PREDICTION not measurement) ===")
for an in ("CG1","CG2","CD1"):
    pos=R@ile[an].get_vector().get_array()+t
    dmin=min(np.linalg.norm(pos-a.get_vector().get_array()) for a in sti)
    print(f"modeled Ile315 {an}: min distance to imatinib = {dmin:.2f} A")
print("observed Thr315 CG2 min distance to imatinib =",
      round(min(dist(ch[315]["CG2"],a) for a in sti),2),"A")
