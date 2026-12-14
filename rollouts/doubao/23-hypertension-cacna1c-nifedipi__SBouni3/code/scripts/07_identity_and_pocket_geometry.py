import gemmi, numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

# ---- identity control: deposited ligands vs PubChem nifedipine ----
print("=== ligand identity ===")
pc=Chem.MolFromMolFile("/app/analysis/pubchem/nifedipine_full.sdf",removeHs=False)
print("PubChem CID4485 formula:",Descriptors.rdMolDescriptors.CalcMolFormula(pc),
      "MW:",round(Descriptors.MolWt(pc),1),"heavy atoms:",pc.GetNumHeavyAtoms())
for pdb,cid in [("6jp5","C5U"),("8we8","6UB"),("8hmb","A1AC8")]:
    doc=gemmi.cif.read(f"/app/analysis/struct/{pdb}.cif.gz"); b=doc.sole_block()
    t=b.find(["_chem_comp.id","_chem_comp.formula","_chem_comp.name","_chem_comp.formula_weight"])
    for row in t:
        if row[0]==cid:
            st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz")
            n=sum(len(r) for ch in st[0] for r in ch if r.name==cid)
            print(f"{pdb} {cid}: formula={row[1]} weight={row[3]} atoms_in_coords={n} name={row[2][:70]}")

# geometric overlay of deposited C5U onto PubChem 3D nifedipine (heavy atoms, element-matched Kabsch)
st=gemmi.read_structure("/app/analysis/struct/6jp5.cif.gz")
lig=next(r for ch in st[0] for r in ch if r.name=="C5U")
A=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in lig if a.element.name not in ("H","D")])
eA=[a.element.name for a in lig if a.element.name not in ("H","D")]
conf=pc.GetConformer(); B=np.array([list(conf.GetAtomPosition(i)) for i in range(pc.GetNumAtoms())
                                    if pc.GetAtomWithIdx(i).GetAtomicNum()>1])
eB=[pc.GetAtomWithIdx(i).GetSymbol() for i in range(pc.GetNumAtoms()) if pc.GetAtomWithIdx(i).GetAtomicNum()>1]
print("element multiset equal:",sorted(eA)==sorted(eB))
# match by connectivity degree+element (all C in DHP/methyl groups may be ambiguous; use repeated best-of-permutations)
from itertools import permutations
def deg(mol,idx,heavy=True):
    return sum(1 for n in mol.GetAtomWithIdx(idx).GetNeighbors() if (not heavy or n.GetAtomicNum()>1))
# build geometric bond graph for A
def graph(xyz,tol=1.75):
    n=len(xyz); adj=[[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if np.linalg.norm(xyz[i]-xyz[j])<=tol: adj[i].append(j);adj[j].append(i)
    return adj
adjA=graph(A)
sigA=[(eA[i],len(adjA[i])) for i in range(len(A))]
sigB=[(eB[i],deg(pc,i)) for i in range(len(B))]
# greedy: assign unique anchors (N,O), then Kabsch on those, then nearest-neighbor C assignment
anchors=[i for i,s in enumerate(sigA) if s[0]!="C"]
mapA={}; used=set()
for i in anchors:
    cand=[j for j,s in enumerate(sigB) if s==sigA[i] and j not in used]
    mapA[i]=cand[0]; used.add(cand[0])
def kabsch(P,Q):
    Pc=P-P.mean(0);Qc=Q-Q.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc)
    d=np.sign(np.linalg.det(Vt.T@U.T));R=Vt.T@np.diag([1,1,d])@U.T
    return R,Q.mean(0)-R@P.mean(0)
idxA=list(mapA); idxB=[mapA[i] for i in idxA]
R,t=kabsch(A[idxA],B[idxB])
Ar=(R@A.T).T+t
# full nearest-element matching RMSD
pairs=[]; usedB=set()
for i in range(len(A)):
    cands=[j for j in range(len(B)) if eB[j]==eA[i] and j not in usedB]
    j=min(cands,key=lambda j:np.linalg.norm(Ar[i]-B[j])); usedB.add(j); pairs.append((i,j))
rms=np.sqrt(np.mean([np.linalg.norm(Ar[i]-B[j])**2 for i,j in pairs]))
print(f"C5U vs PubChem nifedipine heavy-atom RMSD after element-matched Kabsch: {rms:.2f} A (n={len(pairs)})")

# ---- ligand position relative to the bundle-crossing gate plane ----
print("\n=== ligand vs gate plane ===")
SPECS={"6jp5":("A","C5U",[330,657,1061,1377]),
       "8we8":("A","6UB",[401,749,1182,1520]),
       "8hmb":("D","A1AC8",[401,749,1182,1520])}
for pdb,(cid,ligname,gate_res) in SPECS.items():
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz"); ch=st[0][cid]
    gca=np.array([next(a for a in r if a.name=="CA").pos.tolist()
                  for r in ch if r.seqid.num in gate_res])
    axis=np.linalg.svd(gca-gca.mean(0))[2][-1]
    lr=next(r for r in ch if r.name==ligname)
    lc=np.mean([[a.pos.x,a.pos.y,a.pos.z] for a in lr if a.element.name not in ("H","D")],axis=0)
    d=lc-gca.mean(0)
    h=abs(d@axis); rad=np.sqrt((d**2).sum()-h**2)
    print(f"{pdb} {ligname}: height above gate plane={h:5.1f} A, radial offset from axis={rad:4.1f} A")
