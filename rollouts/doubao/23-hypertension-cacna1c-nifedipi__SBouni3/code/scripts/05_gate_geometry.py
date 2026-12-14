import gemmi, numpy as np, pandas as pd
from Bio import Align
from sklearn.cluster import KMeans
from collections import defaultdict

SPECS={"8we6":"A","8we8":"A","8hmb":"D","6jp5":"A"}

def chain_ca(pdb,cid):
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz"); ch=st[0][cid]
    ca={}; seq={}
    for r in ch:
        if r.entity_type!=gemmi.EntityType.Polymer: continue
        a=next((x for x in r if x.name=="CA"),None)
        if not a: continue
        ca[r.seqid.num]=np.array(a.pos.tolist())
        tr=gemmi.find_tabulated_residue(r.name); seq[r.seqid.num]=tr.one_letter_code if tr else "X"
    doc=gemmi.cif.read(f"/app/analysis/struct/{pdb}.cif.gz"); b=doc.sole_block()
    t=b.find(["_struct_conf.conf_type_id","_struct_conf.beg_auth_asym_id","_struct_conf.beg_auth_seq_id",
              "_struct_conf.end_auth_asym_id","_struct_conf.end_auth_seq_id"])
    hel=[]
    for row in t:
        if "HELX" not in row[0] or row[1]!=cid: continue
        hel.append((int(row[2]),int(row[4])))
    return ca,seq,hel

def frame(ca):
    ids=np.array(sorted(ca)); X=np.array([ca[i] for i in ids]); Xc=X-X.mean(0)
    axis=np.linalg.svd(Xc)[2][0]
    for _ in range(6):
        z=Xc@axis; r=np.sqrt(np.abs((Xc**2).sum(1)-z**2))
        axis=np.linalg.svd(Xc[r<np.quantile(r,0.12)])[2][0]
    z=Xc@axis; r=np.sqrt(np.abs((Xc**2).sum(1)-z**2))
    return ids,z,r

def s6_helices(ca,hel):
    ids,z,r=frame(ca); rdict=dict(zip(ids,r))
    sel=(r<12)&(np.abs(z)<40)
    km=KMeans(n_clusters=4,n_init=20,random_state=1).fit(ids[sel].reshape(-1,1).astype(float))
    wins=[]
    for k in range(4):
        v=ids[sel][km.labels_==k]; wins.append((v.min(),v.max()))
    s6=[]
    for lo,hi in sorted(wins):
        cands=[]
        for b,e in hel:
            if b<lo or e>hi: continue
            mid=[i for i in range(b,e+1) if i in rdict]
            if not mid: continue
            cands.append((np.mean([rdict[i] for i in mid]),b,e))
        cands.sort()
        s6.append(cands[0])  # smallest mean radial distance = pore-lining S6
    return s6

def gate_metrics(ca,s6):
    # residues present in each S6 helix
    runs=[[i for i in range(b,e+1) if i in ca] for _,b,e in s6]
    pairs=[]
    for a in range(4):
        for b in range(a+1,4):
            for i in runs[a]:
                for j in runs[b]:
                    pairs.append((np.linalg.norm(ca[i]-ca[j]),a,b,i,j))
    pairs.sort()
    dmin,a,b,ri,rj=pairs[0]
    rank_a=runs[a].index(ri); rank_b=runs[b].index(rj); rank=(rank_a+rank_b)//2
    level=[runs[k][min(rank,len(runs[k])-1)] for k in range(4)]
    ds=[np.linalg.norm(ca[level[i]]-ca[level[j]]) for i in range(4) for j in range(i+1,4)]
    return level,float(dmin),float(np.mean(ds))

rows=[]; detail={}
for pdb,cid in SPECS.items():
    ca,seq,hel=chain_ca(pdb,cid)
    s6=s6_helices(ca,hel)
    print(f"\n{pdb} S6 helices (mean_r, begin, end):",[(round(r,1),b,e) for r,b,e in s6])
    level,dmin,dmean=gate_metrics(ca,s6)
    detail[pdb]=level
    rows.append(dict(pdb=pdb,S6_helices=";".join(f"{b}-{e}" for _,b,e in s6),
                     gate_level_residues=";".join(map(str,level)),
                     min_cross_Ca_A=round(dmin,2),mean_level_cross_Ca_A=round(dmean,2)))
out=pd.DataFrame(rows)
out.to_csv("/app/analysis/tables/gate_geometry_helix.tsv",sep="\t",index=False)
print("\n",out.to_string(index=False))

# homologous-position check: map 8we6 gate level into each other structure
def align_map(seqA,seqB):
    al=Align.PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
    al.substitution_matrix=Align.substitution_matrices.load("BLOSUM62")
    ka=sorted(seqA); kb=sorted(seqB)
    a=al.align("".join(seqA[k] for k in ka),"".join(seqB[k] for k in kb))[0]
    m={}
    for (a0,a1),(b0,b1) in zip(a.aligned[0],a.aligned[1]):
        for u in range(a1-a0): m[ka[a0+u]]=kb[b0+u]
    return m
ref="8we6"; caR,seqR,helR=chain_ca(ref,SPECS[ref]); reflev=detail[ref]
print("\nhomologous gate-level cross distances (8we6 residue positions mapped):")
hrows=[]
for pdb,cid in SPECS.items():
    ca,seq,hel=chain_ca(pdb,cid)
    if pdb==ref: lev=reflev
    else:
        m=align_map(seqR,seq); lev=[m.get(x,np.nan) for x in reflev]
    if all(i in ca for i in lev):
        ds=[np.linalg.norm(ca[lev[i]]-ca[lev[j]]) for i in range(4) for j in range(i+1,4)]
        hrows.append(dict(pdb=pdb,residues=";".join(map(str,lev)),mean_cross_Ca_A=round(np.mean(ds),2),
                          min_cross_Ca_A=round(min(ds),2)))
    else:
        hrows.append(dict(pdb=pdb,residues=str(lev),mean_cross_Ca_A=None,min_cross_Ca_A=None))
h=pd.DataFrame(hrows); h.to_csv("/app/analysis/tables/gate_homologous_check.tsv",sep="\t",index=False)
print(h.to_string(index=False))
