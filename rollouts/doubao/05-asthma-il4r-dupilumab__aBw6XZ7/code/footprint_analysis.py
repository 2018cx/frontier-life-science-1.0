import gzip, json, itertools
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from scipy.stats import hypergeom, fisher_exact

CUT=4.5
UP=str(next(SeqIO.parse("IL4R_P24394.fasta","fasta")).seq)

def load(pdb):
    with gzip.open(f"pdb/{pdb}.cif.gz","rt") as fh:
        return MMCIFParser(QUIET=True).get_structure(pdb,fh)

def chain_residues(structure,cid):
    rows=[]
    for r in structure[0][cid].get_residues():
        if r.get_id()[0]!=" ": continue
        if not any(a.element!="H" for a in r): continue
        rows.append(r)
    return rows

def seq_and_map(pdb,cid):
    s=load(pdb); rows=chain_residues(s,cid)
    seq="".join(seq1(r.get_resname()) for r in rows)
    al=PairwiseAligner(); al.mode="global"; al.open_gap_score=-2; al.extend_gap_score=-0.5
    a=al.align(seq,UP)[0]
    pdb2up={}
    for (a0,a1),(b0,b1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(a1-a0):
            pdb2up[rows[a0+k].get_id()[1]]=b0+k+1  # 1-based UniProt pos
    return s, rows, seq, pdb2up

def contact_up_positions(struct, recip_chain, partner_chain, pdb2up, cut=CUT):
    A=[a for r in chain_residues(struct,recip_chain) for a in r if a.element!="H"]
    B=[a for r in chain_residues(struct,partner_chain) for a in r if a.element!="H"]
    cb=np.array([a.coord for a in B]); hits=set()
    for a in A:
        d=np.sqrt(((cb-a.coord)**2).sum(axis=1))
        if d.min()<=cut:
            hits.add(pdb2up[a.get_parent().get_id()[1]])
    return hits

# dupilumab epitope in UniProt positions
s6,_,_,m6 = seq_and_map("6WGL","C")
ep_contacts=json.load(open("struct_6WGL_contacts.json"))["contacts"]
epi=set()
for key in ["C-A","C-B"]:
    for label in ep_contacts[key]:
        num=int("".join(ch for ch in label if ch.isdigit()))
        epi.add(m6[num])
print("Dupilumab epitope (UniProt positions):", sorted(epi), "n =", len(epi))

# receptor surface universe = residues observed in 6WGL receptor chain mapped to UP
universe=set(m6.values())
print("6WGL receptor covered UniProt residues:", min(universe), "-", max(universe), "n =", len(universe))

complexes={
 "1IAR":("B","A","IL-4/IL4Ra binary"),
 "3BPL":("B","A","IL-4 type-I ternary (IL4+IL4Ra+gammac)"),
 "3BPN":("B","A","IL-4 type-II ternary (IL4+IL4Ra+IL13Ra1)"),
 "3BPO":("B","A","IL-13 type-II ternary (IL13+IL13Ra1+IL4Ra)"),
 "8K4Q":("A","B","nanobody HuNb103/IL4Ra (control binder)"),
}
footprints={}
for pdb,(rc,cc,desc) in complexes.items():
    st,_,_,mp = seq_and_map(pdb,rc)
    fp = contact_up_positions(st, rc, cc, mp) & universe
    footprints[pdb]=sorted(fp)
    ov = epi & fp
    M=len(universe); n=len(epi); N=len(fp)
    p_hyper = hypergeom.sf(len(ov)-1, M, N, n)
    print(f"\n{pdb} {desc}")
    print(f"  footprint n={len(fp)}: {sorted(fp)}")
    print(f"  overlap with dupilumab epitope: {sorted(ov)} n={len(ov)}  hypergeom p={p_hyper:.3e}")

# geometric superposition check on 6WGL vs 1IAR and 3BPO (Ca RMSD)
ref=load("6WGL")[0]["C"]
for pdb,rc in [("1IAR","B"),("3BPO","B"),("8K4Q","A")]:
    st,_,_,mp=seq_and_map(pdb,rc)
    _,rows_ref,_,mref=seq_and_map("6WGL","C")
    ref_by_up={mref[r.get_id()[1]]:r for r in rows_ref}
    tgt_by_up={mp[r.get_id()[1]]:r for r in chain_residues(st,rc)}
    common=sorted(set(ref_by_up)&set(tgt_by_up))
    ref_atoms=[ref_by_up[u]["CA"] for u in common]
    tgt_atoms=[tgt_by_up[u]["CA"] for u in common]
    sup=Superimposer(); sup.set_atoms(ref_atoms,tgt_atoms)
    print(f"\nCa RMSD 6WGL vs {pdb} over {len(common)} shared receptor residues: {sup.rms:.2f} A")

json.dump({"epitope_up":[int(x) for x in sorted(epi)],"footprints":{k:[int(x) for x in v] for k,v in footprints.items()},"universe":[int(x) for x in sorted(universe)]},
          open("footprint_overlap.json","w"), indent=1)
