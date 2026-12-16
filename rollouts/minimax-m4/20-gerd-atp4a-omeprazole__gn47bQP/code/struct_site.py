"""Locate the luminal cavity and its cysteines in the gastric H,K-ATPase structures."""
import gzip, numpy as np, json
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio import Align
from Bio import SeqIO

def load(pid):
    p = PDBParser(QUIET=True)
    return p.get_structure(pid, gzip.open(f"pdb/{pid}.pdb.gz","rt"))

def seq_of_chain(chain):
    from Bio.SeqUtils import seq1
    return "".join(seq1(r.get_resname()) for r in chain if r.id[0]==" ")

# --- sequences ---
def uni(acc):
    recs = list(SeqIO.parse(f"uniprot/{acc}.fasta","fasta"))
    return str(recs[0].seq) if recs else ""
hA, pA, hNaK = uni("P20648"), uni("P19156"), uni("P05023")
print("human ATP4A len", len(hA), "pig ATP4A len", len(pA), "human ATP1A1 len", len(hNaK))
aligner = Align.PairwiseAligner()
aligner.mode = "global"; aligner.match_score = 2; aligner.mismatch_score = -1
aligner.open_gap_score = -10; aligner.extend_gap_score = -0.5
al = aligner.align(hA, pA)[0]
# map human->pig
h2p = {}
for (h0,h1),(p0,p1) in zip(*al.aligned):
    for k in range(h1-h0):
        h2p[h0+k+1] = p0+k+1
al2 = aligner.align(hA, hNaK)[0]
h2n = {}
for (h0,h1),(n0,n1) in zip(*al2.aligned):
    for k in range(h1-h0):
        h2n[h0+k+1] = n0+k+1
print("human->pig alignment covers", len(h2p), "residues; identity %.1f%%" % (100*sum(hA[i-1]==pA[h2p[i]-1] for i in h2p)/len(h2p)))
print("human ATP4A vs ATP1A1 identity %.1f%%" % (100*sum(hA[i-1]==hNaK[h2n[i]-1] for i in h2n)/len(h2n)))

# --- structure ---
S = load("5YLU")
for ch in S[0]:
    res = [r for r in ch if r.id[0]==" "]
    het = [r for r in ch if r.id[0]!=" " and r.get_resname()!="HOH"]
    print(f"chain {ch.id}: {len(res)} aa residues, hetero: {[(r.get_resname(), r.id[1]) for r in het][:8]}")
