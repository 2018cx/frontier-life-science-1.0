import warnings;warnings.filterwarnings("ignore")
import json
from Bio.PDB import MMCIFParser,Polypeptide
from Bio.Align import PairwiseAligner
from Bio.Data import IUPACData
OUT="/app/analysis/tables"
CFG={"1N8Z":("A","B"),"6BGT":("A","B"),"7MN8":("C","D"),"8PWH":("A","B"),"6OGE":("D","E"),"22GE":("D","E")}
p=MMCIFParser(QUIET=True); seqs={}
for pdb,(l,h) in CFG.items():
    m=p.get_structure(pdb,f"/app/data/raw/pdb/{pdb}.cif")[0]
    for tag,ch in (("L",l),("H",h)):
        seqs[(pdb,tag)]="".join(Polypeptide.protein_letters_3to1.get(r.resname.strip(),"X") for r in m[ch] if r.id[0]==" ")
# IMGT/Kabat numbering not used; report CDR-free whole-chain identity vs 1N8Z and CDR-like regions via sequence alone
al=PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
def ident(a,b):
    x=al.align(a,b)[0]; s=str(x); return round(sum(1 for u,v in zip(x[0],x[1]) if u==v)/max(len(a),len(b)),4)
rows=[]
for pdb in CFG:
    rows.append((pdb,len(seqs[(pdb,"L")]),ident(seqs[(pdb,"L")],seqs[("1N8Z","L")]),len(seqs[(pdb,"H")]),ident(seqs[(pdb,"H")],seqs[("1N8Z","H")])))
    print(pdb,"L len %d identity-to-1N8Z %.4f | H len %d identity-to-1N8Z %.4f"%rows[-1][1:])
print("1N8Z light chain:",seqs[("1N8Z","L")]); print("1N8Z heavy chain:",seqs[("1N8Z","H")])
json.dump({f"{k[0]}_{k[1]}":v for k,v in seqs.items()},open(OUT+"/antibody_chain_sequences.json","w"))
