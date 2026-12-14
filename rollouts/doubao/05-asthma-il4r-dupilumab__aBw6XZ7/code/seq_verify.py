import gzip, json
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner

def chain_seq(pdb, cid):
    with gzip.open(f"pdb/{pdb}.cif.gz","rt") as fh:
        s=MMCIFParser(QUIET=True).get_structure(pdb, fh)
    out=[]
    for r in s[0][cid].get_residues():
        if r.get_id()[0]!=" ": continue
        try: out.append(seq1(r.get_resname()))
        except Exception: out.append("X")
    return "".join(out), s

def fasta_seq(path):
    rec=next(SeqIO.parse(path,"fasta"))
    return str(rec.seq)

def identity(a,b):
    al=PairwiseAligner(); al.mode="global"; al.match_score=1; al.mismatch_score=0; al.open_gap_score=-2; al.extend_gap_score=-0.5
    top=al.align(a,b)[0]
    i=0;j=0;match=0;na=0;nb=0
    for col in zip(top.aligned[0], top.aligned[1]):
        (a0,a1),(b0,b1)=col
        match += sum(1 for k in range(a1-a0) if a[a0+k]==b[b0+k])
    return top, match

# 1. receptor chain vs UniProt
dup_seq,_=chain_seq("6WGL","C")
up=fasta_seq("IL4R_P24394.fasta")
al,match=identity(dup_seq, up)
print(f"6WGL chain C (IL4Ra) len={len(dup_seq)} vs UniProt P24394 len={len(up)}")
print(f"  aligned matches={match}; identity over PDB-covered residues={match/len(dup_seq):.4f}")
print(f"  alignment score region: {al.aligned}")

# 2. dupilumab chains 6WGL vs 6WGB (Fab-only)
for cid in ["A","B"]:
    s1,_=chain_seq("6WGL",cid)
    s2,_=chain_seq("6WGB",cid)
    al,match=identity(s1,s2)
    print(f"dupilumab chain {cid}: 6WGL len={len(s1)} vs 6WGB len={len(s2)} matches={match} cov-id={match/min(len(s1),len(s2)):.4f}")

# dump sequences for external reference comparison
seqs={}
for pdb,cids in [("6WGL",["A","B","C"]),("6WGB",["A","B"])]:
    for cid in cids:
        sq,_=chain_seq(pdb,cid); seqs[f"{pdb}_{cid}"]=sq
json.dump(seqs, open("pdb_chain_sequences.json","w"), indent=1)
print("wrote pdb_chain_sequences.json")
