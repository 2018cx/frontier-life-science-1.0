import gemmi, numpy as np, pandas as pd
from Bio import Align

SPECS={"8we8":"A","8we6":"A","8hmb":"D","6jp5":"A"}  # 8we8 = reference (clean helices)
# S6 ranges in reference 8we8 numbering: pore helices excluded; ranges from _struct_conf + DHP contacts
S6_REF={"I":(381,416),"II":(729,782),"III":(1162,1197),"IV":(1499,1526)}

def load(pdb,cid):
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz"); ch=st[0][cid]
    ca={}; seq={}
    for r in ch:
        if r.entity_type!=gemmi.EntityType.Polymer: continue
        a=next((x for x in r if x.name=="CA"),None)
        if not a: continue
        ca[r.seqid.num]=np.array(a.pos.tolist())
        tr=gemmi.find_tabulated_residue(r.name); seq[r.seqid.num]=tr.one_letter_code if tr else "X"
    return ca,seq

def align_maps(seqA,seqB):
    al=Align.PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
    al.substitution_matrix=Align.substitution_matrices.load("BLOSUM62")
    ka=sorted(seqA); kb=sorted(seqB)
    a=al.align("".join(seqA[k] for k in ka),"".join(seqB[k] for k in kb))[0]
    m={}
    for (a0,a1),(b0,b1) in zip(a.aligned[0],a.aligned[1]):
        for u in range(a1-a0): m[ka[a0+u]]=kb[b0+u]
    return m

ref_ca,ref_seq=load("8we8",SPECS["8we8"])
data={p:load(p,c) for p,c in SPECS.items()}
to_ref={p:align_maps(data[p][1],ref_seq) for p in SPECS}  # pdb residue -> 8we8 residue

# build S6 runs per structure, keyed by reference position
runs={p:{} for p in SPECS}
for p in SPECS:
    ca,seq=data[p]; m=to_ref[p]
    inv={v:k for k,v in m.items()}
    for dom,(lo,hi) in S6_REF.items():
        runs[p][dom]=[(rpos,inv[rpos]) for rpos in range(lo,hi+1) if rpos in inv and inv[rpos] in ca]

# align the four domains' reference positions into columns (S6-I as backbone, pairwise global on seqs)
def col_align(p):
    base=runs[p]["I"]; cols={d:{} for d in S6_REF}
    refpos_I=[r for r,_ in base]
    al=Align.PairwiseAligner(); al.mode="global"; al.open_gap_score=-8; al.extend_gap_score=-0.5
    al.substitution_matrix=Align.substitution_matrices.load("BLOSUM62")
    seqI="".join(data[p][1][q] for _,q in base)
    mapping={d:dict(runs[p][d]) for d in S6_REF}
    # walk columns using alignment of each domain to I, assign each I column a residue per domain
    col_res={d:[] for d in S6_REF}; col_res["I"]=list(base)
    for d in ("II","III","IV"):
        target=[(r,q) for r,q in runs[p][d]]
        a=al.align(seqI,"".join(data[p][1][q] for _,q in target))[0]
        ii=0; jj=0; out=[]
        for (s0,s1),(t0,t1) in zip(a.aligned[0],a.aligned[1]):
            while ii<s0: out.append((base[ii][0],None)); ii+=1
            for u in range(s1-s0):
                out.append((base[s0+u][0],target[t0+u][1])); ii=s0+u+1; jj=t1
        while ii<len(base): out.append((base[ii][0],None)); ii+=1
        col_res[d]=out
    return col_res

table=[]
for p in SPECS:
    ca,seq=data[p]
    cr=col_align(p)
    n=len(cr["I"])
    per_col=[]
    for k in range(n):
        rI,qI=cr["I"][k]
        q={"I":qI}
        ok=True
        for d in ("II","III","IV"):
            rr,qq=cr[d][k]
            if qq is None: ok=False; break
            q[d]=qq
        if not ok: continue
        ds=[np.linalg.norm(ca[q[a]]-ca[q[b]]) for a in ("I","II","III","IV")
            for b in ("I","II","III","IV") if a<b]
        per_col.append((np.mean(ds),min(ds),rI,q))
    per_col.sort()
    mean_d,min_d,rI,q=per_col[0]
    table.append(dict(pdb=p,tightest_col_refpos=rI,
                      residues=";".join(f"{d}:{q[d]}" for d in ("I","II","III","IV")),
                      mean_cross_Ca_A=round(mean_d,2),min_cross_Ca_A=round(min_d,2)))
    # report 3 tightest columns for robustness
    top3=per_col[:3]
    print(f"\n{p}: 3 tightest bundle-crossing columns:")
    for md,mn,rp,qq in top3:
        print("  refpos",rp,"res",qq,"mean",round(md,2),"min",round(mn,2))
out=pd.DataFrame(table)
out.to_csv("/app/analysis/tables/gate_s6_aligned.tsv",sep="\t",index=False)
print("\n",out.to_string(index=False))
