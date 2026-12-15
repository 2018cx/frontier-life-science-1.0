import gemmi, json, numpy as np
st9=gemmi.read_structure("data/9R90.cif"); st7=gemmi.read_structure("data/7RMP.cif")
def camap(chain):
    m={}
    for r in chain:
        if gemmi.find_tabulated_residue(r.name).kind!=gemmi.ResidueKind.AA: continue
        a=r.find_atom("CA","\x00")
        if a is not None: m[r.seqid.num]=a.pos
    return m
m9=camap(st9[0]["A"]); m7=camap(st7[0]["A"]); common=sorted(set(m9)&set(m7))
P=np.array([[m9[s].x,m9[s].y,m9[s].z] for s in common])
Q=np.array([[m7[s].x,m7[s].y,m7[s].z] for s in common])
# Kabsch: align P -> Q
Pc,Qc=P.mean(0),Q.mean(0)
X=P-Pc; Y=Q-Qc
H=X.T@Y
U,S,Vt=np.linalg.svd(H)
D=np.eye(3); D[2,2]=np.sign(np.linalg.det(Vt.T@U.T))
R=Vt.T@D@U.T
t=Qc-R@Pc
rmsd_before=np.sqrt(((P-Q)**2).sum(1).mean())
aligned=(R@P.T).T+t
rmsd_after=np.sqrt(((aligned-Q)**2).sum(1).mean())
print("matched CA:",len(common),"RMSD before %.3f after %.3f"%(rmsd_before,rmsd_after))
def lig_pts(st,name,transform=False):
    out=[]
    for ch in st[0]:
        for r in ch:
            if r.name==name:
                for a in r:
                    if a.element.name!="H":
                        v=np.array([a.pos.x,a.pos.y,a.pos.z])
                        if transform: v=R@v+t
                        out.append((a.name,v))
    return out
w=lig_pts(st9,"W1K",True)
def mind(x,y):
    best=(1e9,None,None)
    for n1,p1 in x:
        for n2,p2 in y:
            d=float(np.linalg.norm(p1-p2))
            if d<best[0]: best=(d,n1,n2)
    return best
q=lig_pts(st7,"Q5B"); flc=lig_pts(st7,"FLC"); coa=lig_pts(st7,"COA")
r={"matched_ca":len(common),"rmsd_before":round(float(rmsd_before),3),"rmsd_after":round(float(rmsd_after),3),
   "W1K_to_Q5B_minA":round(mind(w,q)[0],2),"W1K_to_citrate_minA":round(mind(w,flc)[0],2),
   "W1K_to_COA_minA":round(mind(w,coa)[0],2)}
print(r)
json.dump(r, open("outputs/superposition.json","w"), indent=1)
