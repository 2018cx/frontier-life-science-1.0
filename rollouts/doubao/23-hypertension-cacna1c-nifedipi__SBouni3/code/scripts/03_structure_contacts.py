import gemmi, numpy as np, pandas as pd
from collections import defaultdict

SPECS={"6jp5":("A","C5U"),"8we8":("A","6UB"),"8hmb":("D","A1AC8"),"8we6":("A",None)}
CUTOFF=4.5

def load(pdb):
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz")
    chain_id,lig=SPECS[pdb]
    chain=st[0][chain_id]
    residues=[r for r in chain if r.entity_type==gemmi.EntityType.Polymer]
    return st,chain,residues,lig

def heavy_atoms(res):
    return [(a.name,a.element.name,np.array([a.pos.x,a.pos.y,a.pos.z])) for a in res
            if a.element.name not in ("H","D")]

def find_ring6_N(atoms):
    # geometric bond graph among heavy atoms
    n=len(atoms); coords=np.array([a[2] for a in atoms])
    adj=defaultdict(list)
    for i in range(n):
        for j in range(i+1,n):
            d=np.linalg.norm(coords[i]-coords[j])
            if 1.15<=d<=1.75: adj[i].append(j); adj[j].append(i)
    # shortest cycle through each N
    best=None
    for i,(nm,el,xyz) in enumerate(atoms):
        if el!="N": continue
        # BFS paths between neighbors of i
        for a in adj[i]:
            prev={a:(None,0)}
            q=[a]
            while q:
                u=q.pop(0)
                for v in adj[u]:
                    if v==i or v in prev: continue
                    prev[v]=(u,prev[u][1]+1); q.append(v)
            for b in adj[i]:
                if b==a or b not in prev: continue
                # reconstruct path a..b
                path=[]; u=b
                while u is not None:
                    path.append(u)
                    if u==a: break
                    u=prev[u][0]
                if path and path[-1]==a and len(path)==5:
                    ring=path+[i]
                    els=[atoms[k][1] for k in ring]
                    if sorted(els)==["C","C","C","C","C","N"]:
                        best=ring
    return best

rows=[]; ring_info={}; lig_coords={}
for pdb,(cid,lig) in SPECS.items():
    st,chain,residues,ligname=load(pdb)
    if ligname is None: continue
    ligres=next(r for r in chain if r.name==ligname)
    la=heavy_atoms(ligres)
    lig_coords[pdb]=np.array([a[2] for a in la])
    ring=find_ring6_N(la)
    ring_info[pdb]=ring
    ring_names=[la[k][0] for k in ring]
    print(f"{pdb} {ligname}: {len(la)} heavy atoms; DHP ring atoms {ring_names}")
    lc=np.array([a[2] for a in la])
    for res in residues:
        pc=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in res if a.element.name not in ("H","D")])
        if len(pc)==0: continue
        d=np.linalg.norm(pc[:,None,:]-lc[None,:,:],axis=2).min()
        if d<=CUTOFF:
            aa=gemmi.find_tabulated_residue(res.name).one_letter_code if gemmi.find_tabulated_residue(res.name) else "?"
            rows.append(dict(pdb=pdb,ligand=ligname,chain=cid,auth_seq=res.seqid.num,
                             residue=aa,res3=res.name,min_dist_A=round(float(d),2)))
ct=pd.DataFrame(rows).sort_values(["pdb","min_dist_A"])
ct.to_csv("/app/analysis/tables/structure_pocket_contacts.tsv",sep="\t",index=False)
print("\ncontacts <=4.5 A per structure:")
for pdb,g in ct.groupby("pdb"):
    print(f"-- {pdb} ({SPECS[pdb][1]}): {len(g)} residues")
    print(g[["auth_seq","residue","min_dist_A"]].to_string(index=False))
import pickle
pickle.dump({"ring_info":ring_info},open("/app/analysis/struct/_ring.pkl","wb"))
