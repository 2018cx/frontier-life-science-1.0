import gemmi, numpy as np, pandas as pd
from Bio import Align
from sklearn.cluster import KMeans
from collections import defaultdict

SPECS={"6jp5":("A","C5U"),"8we8":("A","6UB"),"8hmb":("D","A1AC8"),"8we6":("A",None)}

def chain_data(pdb):
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz")
    cid,lig=SPECS[pdb]; ch=st[0][cid]
    ca={}; seq={}
    for r in ch:
        if r.entity_type!=gemmi.EntityType.Polymer: continue
        a=next((x for x in r if x.name=="CA"),None)
        if a is None: continue
        ca[r.seqid.num]=np.array([a.pos.x,a.pos.y,a.pos.z])
        tr=gemmi.find_tabulated_residue(r.name)
        seq[r.seqid.num]=tr.one_letter_code if tr else "X"
    ligxyz=None; ring=None
    if lig:
        lr=next(r for r in ch if r.name==lig)
        atoms=[(a.name,a.element.name,np.array([a.pos.x,a.pos.y,a.pos.z])) for a in lr
               if a.element.name not in ("H","D")]
        ligxyz=np.array([a[2] for a in atoms])
        ring=ring6(atoms)
    return st,ca,seq,ligxyz,ring

def ring6(atoms):
    n=len(atoms); coords=np.array([a[2] for a in atoms]); adj=defaultdict(list)
    for i in range(n):
        for j in range(i+1,n):
            d=np.linalg.norm(coords[i]-coords[j])
            if 1.15<=d<=1.75: adj[i].append(j); adj[j].append(i)
    best=None
    for i,(nm,el,xyz) in enumerate(atoms):
        if el!="N": continue
        for a in adj[i]:
            prev={a:(None,0)}; q=[a]
            while q:
                u=q.pop(0)
                for v in adj[u]:
                    if v==i or v in prev: continue
                    prev[v]=(u,prev[u][1]+1); q.append(v)
            for b in adj[i]:
                if b==a or b not in prev: continue
                path=[]; u=b
                while u is not None:
                    path.append(u)
                    if u==a: break
                    u=prev[u][0]
                if path and path[-1]==a and len(path)==5:
                    ring=path+[i]
                    if sorted(atoms[k][1] for k in ring)==["C","C","C","C","C","N"]:
                        best=ring
    return best

def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
    t=Q.mean(0)-R@P.mean(0)
    return R,t

def align_maps(seqA,seqB):
    aligner=Align.PairwiseAligner()
    aligner.mode="global"; aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
    aligner.substitution_matrix=Align.substitution_matrices.load("BLOSUM62")
    ka=sorted(seqA); kb=sorted(seqB)
    sA="".join(seqA[k] for k in ka); sB="".join(seqB[k] for k in kb)
    al=aligner.align(sA,sB)[0]
    coords=al.aligned
    mapAB={}
    for (a0,a1),(b0,b1) in zip(coords[0],coords[1]):
        for u in range(a1-a0): mapAB[ka[a0+u]]=kb[b0+u]
    ident=sum(seqA[a]==seqB[b] for a,b in mapAB.items())/len(mapAB)
    return mapAB,ident

data={p:chain_data(p) for p in SPECS}
contacts=pd.read_csv("/app/analysis/tables/structure_pocket_contacts.tsv",sep="\t")

# ---- pairwise alignments
maps={}
for a,b in [("6jp5","8we8"),("8hmb","8we8"),("8we6","8we8")]:
    m,ident=align_maps(data[a][2],data[b][2])
    maps[(a,b)]=m
    print(f"sequence identity {a} vs {b}: {ident:.3f} over {len(m)} aligned residues")

# ---- pocket conservation: map 6jp5 contacts onto 8we8
c6=contacts[contacts.pdb=="6jp5"].auth_seq.tolist()
c8=set(contacts[contacts.pdb=="8we8"].auth_seq)
m68=maps[("6jp5","8we8")]
print("\nCav1.1 nifedipine-contact residues mapped to Cav1.2 (8we8 numbering):")
same=0; rows=[]
for k in c6:
    if k in m68:
        h=m68[k]; aa6=data["6jp5"][2][k]; aa8=data["8we8"][2][h]
        ins=aa6==aa8; same+=ins
        rows.append((k,aa6,h,aa8,ins,h in c8))
for r in rows: print("  Cav1.1 %5d %s -> Cav1.2 %5d %s  identical=%s pocket_contact=%s"%r)
print(f"pocket identity: {same}/{len(rows)} = {same/len(rows):.2f}")
pd.DataFrame(rows,columns=["cav11_seq","aa1","cav12_seq","aa2","identical","contact_in_8we8"]
            ).to_csv("/app/analysis/tables/pocket_mapping_6jp5_to_8we8.tsv",sep="\t",index=False)

# ---- superpose 6jp5 and 8hmb onto 8we8 using pocket Cα
def superpose(src,ref):
    m=maps[(src,ref)] if (src,ref) in maps else maps[(ref,src)]
    if (src,ref) not in m and False: pass
    refpocket=set(contacts[contacts.pdb==ref].auth_seq)
    pairs=[]
    for a,b in m.items():
        if b in refpocket and a in data[src][1] and b in data[ref][1]:
            pairs.append((a,b))
    P=np.array([data[src][1][a] for a,b in pairs]); Q=np.array([data[ref][1][b] for a,b in pairs])
    R,t=kabsch(P,Q); rms=np.sqrt((((R@P.T).T+t-Q)**2).sum(1).mean())
    return R,t,rms,len(pairs)

R68,t68,rms68,n68=superpose("6jp5","8we8")
Rh8,t8h,rmsh8,nh8=superpose("8hmb","8we8")
print(f"\npocket-Ca superposition onto 8we8: 6jp5 RMSD={rms68:.2f} A (n={n68}); 8hmb RMSD={rmsh8:.2f} A (n={nh8})")

# ---- DHP ring pose comparison in 8we8 frame
def ring_geom(pdb,R=None,t=None):
    _,_,_,lig,ring=data[pdb]
    rc=np.array([lig[i] for i in ring])
    if R is not None: rc=(R@rc.T).T+t
    cen=rc.mean(0)
    u,_,vt=np.linalg.svd(rc-cen); normal=vt[-1]
    return rc,cen,normal
g8=ring_geom("8we8"); g6=ring_geom("6jp5",R68,t68); gh=ring_geom("8hmb",Rh8,t8h)
def ring_rmsd(A,B):
    nA=next(i for i,r in enumerate(A) if False)
    # anchor N: find N indices
    return None
def ring_rms(A,B,pdbA,pdbB):
    # ring atom elements
    def els(pdb,ring):
        st,_,_,lig,_=data[pdb]
        # re-derive elements via ring order same as ring6 atoms list
        ch=st[0][SPECS[pdb][0]]
        lr=next(r for r in ch if r.name==SPECS[pdb][1])
        atoms=[a for a in lr if a.element.name not in ("H","D")]
        return [atoms[i].element.name for i in ring]
    eA=els(pdbA,data[pdbA][4]); eB=els(pdbB,data[pdbB][4])
    iA=eA.index("N"); iB=eB.index("N")
    best=1e9
    for direction in (1,-1):
        idxA=[(iA+k*direction)%6 for k in range(6)]
        AA=A[idxA]; BB=B[iB:]+B[:iB] if False else np.array([B[(iB+k)%6] for k in range(6)])
        R,t=kabsch(AA,BB)
        best=min(best,np.sqrt((((R@AA.T).T+t-BB)**2).sum(1).mean()))
    return best
print("\nDHP ring geometry in common 8we8 frame:")
for nm,g in [("nifedipine(Cav1.1)",g6),("amlodipine(Cav1.2)",g8),("benidipine(Cav1.2)",gh)]:
    print(f"  {nm:24s} centroid={np.round(g[1],1)}")
pairs=[("nif-amlo",g6,g8,"6jp5","8we8"),("nif-ben",g6,gh,"6jp5","8hmb"),("amlo-ben",g8,gh,"8we8","8hmb")]
pose_rows=[]
for nm,ga,gb,pa,pb in pairs:
    cd=np.linalg.norm(ga[1]-gb[1]); rr=ring_rms(ga[0],gb[0],pa,pb)
    nd=np.degrees(np.arccos(min(1,abs(np.dot(ga[2],gb[2])))))
    pose_rows.append((nm,round(cd,2),round(rr,2),round(nd,1)))
    print(f"  {nm:10s} ring centroid shift={cd:.2f} A  ring RMSD={rr:.2f} A  normal angle={nd:.1f} deg")
pd.DataFrame(pose_rows,columns=["pair","centroid_shift_A","ring_RMSD_A","normal_angle_deg"]
            ).to_csv("/app/analysis/tables/dhp_pose_comparison.tsv",sep="\t",index=False)

# ---- activation gate geometry
def gate(pdb):
    st,ca,seq,lig,_=data[pdb]
    ids=np.array(sorted(ca)); X=np.array([ca[i] for i in ids])
    cen=X.mean(0); Xc=X-cen
    u,s,vt=np.linalg.svd(Xc); axis=vt[0]
    z=Xc@axis; radial=np.sqrt(np.abs((Xc**2).sum(1)-z**2))
    zlo=np.quantile(z,0.18)
    sel=(radial<9.5)&(z<zlo)
    ang=np.arctan2(Xc[sel,1],Xc[sel,0]).reshape(-1,1)
    km=KMeans(n_clusters=4,n_init=10,random_state=0).fit(np.hstack([np.cos(ang),np.sin(ang)]))
    clusters=defaultdict(list)
    for i,lab in zip(np.where(sel)[0],km.labels_): clusters[lab].append(ids[i])
    for k in clusters: clusters[k]=sorted(clusters[k])
    # order clusters by mean angle, then align by rank, compute inter-cluster distances
    order=sorted(clusters,key=lambda k:np.mean(np.arctan2(Xc[[list(ca).index(j) for j in clusters[k]],1],
                                                            Xc[[list(ca).index(j) for j in clusters[k]],0])))
    L=min(len(clusters[k]) for k in order)
    best=(1e9,None)
    for idx in range(L):
        rs=[clusters[k][idx] for k in order]
        ds=[np.linalg.norm(ca[rs[i]]-ca[rs[j]]) for i in range(4) for j in range(i+1,4)]
        if np.mean(ds)<best[0]: best=(np.mean(ds),rs,np.min(ds))
    # ligand centroid position
    info=None
    if lig is not None:
        lz=(lig.mean(0)-cen)@axis; lr=np.sqrt(((lig.mean(0)-cen)**2).sum()-( (lig.mean(0)-cen)@axis)**2)
        gz=(np.array([ca[r] for r in best[1]]).mean(0)-cen)@axis
        info=(round(lr,1),round(lz-gz,1))
    return dict(pdb=pdb,gate_residues=";".join(map(str,best[1])),
                mean_Ca_dist_A=round(best[0],2),min_Ca_dist_A=round(best[2],2),
                ligand_radius_A=info[0] if info else None,
                ligand_z_above_gate_A=info[1] if info else None)
grows=[gate(p) for p in SPECS]
gd=pd.DataFrame(grows)
gd.to_csv("/app/analysis/tables/gate_geometry.tsv",sep="\t",index=False)
print("\nactivation-gate geometry:")
print(gd.to_string(index=False))
