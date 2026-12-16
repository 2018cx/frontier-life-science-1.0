"""Pocket composition around the co-crystallised blockers, and the covalent-adduct placement test."""
import gzip, json, numpy as np
from Bio.PDB import PDBParser
from Bio import Align, SeqIO
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import AllChem

def load(pid): return PDBParser(QUIET=True).get_structure(pid, gzip.open(f"pdb/{pid}.pdb.gz","rt"))
def uni(acc):
    r = list(SeqIO.parse(f"uniprot/{acc}.fasta","fasta")); return str(r[0].seq) if r else ""
hA, pA = uni("P20648"), uni("P19156")
al = Align.PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1
al.open_gap_score=-10; al.extend_gap_score=-0.5
def amap(a,b):
    m={}
    for (a0,a1),(b0,b1) in zip(*al.align(a,b)[0].aligned):
        for k in range(a1-a0): m[a0+k+1]=b0+k+1
    return m
h2p = amap(hA,pA); p2h = {v:k for k,v in h2p.items()}
DRUG = {"HKT","8WX","8CK","PWI","8BN","8CE","8BZ","PXR","PZ0","UOU","J3C"}

def numbering_map(A):
    res = [r for r in A if r.id[0]==" "]
    seq = "".join(seq1(r.get_resname()) for r in res)
    idx2num = {i+1:r.id[1] for i,r in enumerate(res)}
    u2idx = amap(pA, seq)
    return {idx2num[i]:u for u,i in u2idx.items() if i in idx2num}

print("### pocket composition (residues with any heavy atom within 4.5 A of the bound blocker)")
for pid in ["5YLU","5YLV","7W4A","8IJV"]:
    S = load(pid); A = S[0]["A"]; num2u = numbering_map(A)
    lig = [r for r in A if r.get_resname() in DRUG][0]
    la = np.array([a.coord for a in lig])
    hit=[]
    for r in A:
        if r.id[0]!=" ": continue
        d = min(np.linalg.norm(a.coord-l) for a in r for l in la)
        if d < 4.5:
            u = num2u.get(r.id[1]); hit.append((r.id[1], p2h.get(u), seq1(r.get_resname()), d))
    hit.sort(key=lambda x:x[3])
    print(f"\n{pid} ({lig.get_resname()}): {len(hit)} residues")
    print("   " + ", ".join(f"{aa}{hnum}({d:.1f})" for _,hnum,aa,d in hit))
    print("   cysteines in pocket:", [(hnum,aa,round(d,2)) for _,hnum,aa,d in hit if aa=="C"])
