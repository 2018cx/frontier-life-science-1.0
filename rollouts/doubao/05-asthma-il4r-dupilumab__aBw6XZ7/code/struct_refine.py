import gzip, json, numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner
UP=str(next(SeqIO.parse("IL4R_P24394.fasta","fasta")).seq)
CUT=4.5
def load(p):
    with gzip.open(f"pdb/{p}.cif.gz","rt") as fh: return MMCIFParser(QUIET=True).get_structure(p,fh)
def residues_chain(ch): return [r for r in ch.get_residues() if r.get_id()[0]==" " and any(a.element!="H" for a in r)]
def sasa_per_residue(st):
    ShrakeRupley(n_points=200).compute(st[0], level="R")
    return {r.get_id()[1]:r.sasa for c in st[0].get_chains() for r in c.get_residues() if r.get_id()[0]==" "}
def contacts(a_chain,b_chain):
    A=[a for r in residues_chain(a_chain) for a in r if a.element!="H"]
    B=[a for r in residues_chain(b_chain) for a in r if a.element!="H"]
    cb=np.array([a.coord for a in B]); hit=set()
    for a in A:
        if np.sqrt(((cb-a.coord)**2).sum(axis=1)).min()<=CUT: hit.add(a.get_parent().get_id()[1])
    return hit
# 6WGL: receptor SASA in complex vs isolated
s=load("6WGL"); comp=sasa_per_residue(s)
s2=load("6WGL")
for c in list(s2[0].get_chains()):
    if c.id!="C": s2[0].detach_child(c.id)
iso=sasa_per_residue(s2)
buried={n: max(0,iso.get(n,0)-comp.get(n,0)) for n in iso}
epA=contacts(s[0]["C"],s[0]["A"]); epB=contacts(s[0]["C"],s[0]["B"]); epi=sorted(epA|epB)
print("6WGL receptor epitope residues (PDB numbering):", epi)
print("total receptor SASA buried by antibody (all residues):", round(sum(buried.values()),1), "A^2")
print("buried at epitope residues:", round(sum(buried[n] for n in epi),1), "A^2")
# map epitope to UniProt positions
rs=residues_chain(s[0]["C"]); seq="".join(seq1(r.get_resname()) for r in rs)
al=PairwiseAligner(); al.mode="global"; al.open_gap_score=-2; al.extend_gap_score=-0.5
a=al.align(seq,UP)[0]; pdb2up={}
for (a0,a1),(b0,b1) in zip(a.aligned[0],a.aligned[1]):
    for k in range(a1-a0): pdb2up[rs[a0+k].get_id()[1]]=b0+k+1
epi_up=sorted(pdb2up[n] for n in epi)
print("epitope UniProt positions:", epi_up)
print("all within ECD (26-232, TM 233-256):", all(26<=u<=232 for u in epi_up))

# permutation control: epitope vs cytokine footprints on receptor universe (UniProt-mapped, 178 residues)
fp=json.load(open("footprint_overlap.json"))
universe=set(fp["universe"]); epi_set=set(epi_up)
rng=np.random.default_rng(42)
for name in ["1IAR","3BPO","8K4Q"]:
    fset=set(fp["footprints"][name]); obs=len(epi_set&fset)
    perm=[len(rng.choice(list(universe), len(epi_set), replace=False).__iter__().__class__ and (set(rng.choice(list(universe),len(epi_set),replace=False))&fset)) for _ in range(20000)]
    p=(1+sum(x>=obs for x in perm))/(len(perm)+1)
    print(f"permutation overlap {name}: observed={obs}, mean random={np.mean(perm):.2f}, empirical p={p:.2e}")
