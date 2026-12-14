import gzip, json, numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner

UP=str(next(SeqIO.parse("IL4R_P24394.fasta","fasta")).seq)
def load(pdb):
    with gzip.open(f"pdb/{pdb}.cif.gz","rt") as fh: return MMCIFParser(QUIET=True).get_structure(pdb,fh)
def rows(st,cid): return [r for r in st[0][cid].get_residues() if r.get_id()[0]==" " and any(a.element!="H" for a in r)]
def pdb2up(pdb,cid):
    st=load(pdb); rs=rows(st,cid); seq="".join(seq1(r.get_resname()) for r in rs)
    al=PairwiseAligner(); al.mode="global"; al.open_gap_score=-2; al.extend_gap_score=-0.5
    a=al.align(seq,UP)[0]; mp={}
    for (a0,a1),(b0,b1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(a1-a0): mp[rs[a0+k].get_id()[1]]=b0+k+1
    return st,rs,mp

st_ref,rs_ref,mref=pdb2up("6WGL","C")
ref_by_up={mref[r.get_id()[1]]:r for r in rs_ref}
dup_atoms=[a for cid in ("A","B") for r in rows(st_ref,cid) for a in r if a.element!="H"]
dup_xyz=np.array([a.coord for a in dup_atoms])

for pdb,rc,cc in [("1IAR","B","A"),("3BPO","B","A"),("3BPN","B","A")]:
    st,rs,mp=pdb2up(pdb,rc)
    tgt_by_up={mp[r.get_id()[1]]:r for r in rs}
    common=sorted(set(ref_by_up)&set(tgt_by_up))
    sup=Superimposer()
    sup.set_atoms([ref_by_up[u]["CA"] for u in common],[tgt_by_up[u]["CA"] for u in common])
    # transform cytokine complex onto 6WGL frame
    for model in st: pass
    sup.apply(st.get_atoms())
    cy_atoms=[a for r in rows(st,cc) for a in r if a.element!="H"]
    cy_xyz=np.array([a.coord for a in cy_atoms])
    # min distance each cytokine atom to any dupilumab atom
    mins=[]
    for x in cy_xyz:
        d=np.sqrt(((dup_xyz-x)**2).sum(axis=1)); mins.append(d.min())
    mins=np.array(mins)
    n_clash=int((mins<2.0).sum()); n_contact=int((mins<3.0).sum())
    # which cytokine residues clash
    clash_res={}
    for a,m in zip(cy_atoms,mins):
        if m<3.0:
            r=a.get_parent(); clash_res.setdefault(f"{r.get_resname()}{r.get_id()[1]}",[]).append(float(m))
    print(f"{pdb} cytokine chain {cc} superposed onto 6WGL: min atom distance={mins.min():.2f} A; "
          f"atoms <2.0A (hard clash)={n_clash}; <3.0A={n_contact}; receptor Ca RMSD={sup.rms:.2f} A")
    print("  cytokine residues within 3A of dupilumab:", {k:round(min(v),2) for k,v in list(clash_res.items())[:12]})
