import json
def load_cdna(sym):
    d=json.load(open(f"/app/analysis/{sym}_cdna.txt"))
    seq=d["seq"]
    meta=json.load(open(f"/app/analysis/{sym}_ensembl_canonical.json"))
    total=sum(e[1]-e[0]+1 for e in meta["exons"])
    assert len(seq)>=total, (len(seq),total)
    seq=seq[:total]          # drop Ensembl poly-A tail
    ex=[]
    pos=0
    for (s,e,eid) in meta["exons"]:
        L=e-s+1
        ex.append(seq[pos:pos+L]); pos+=L
    return seq, ex, meta
BCR_seq,BCR_ex,BCR_meta=load_cdna("BCR")
ABL_seq,ABL_ex,ABL_meta=load_cdna("ABL1")
print("BCR cDNA",len(BCR_seq),"exons",len(BCR_ex))
print("ABL1 cDNA",len(ABL_seq),"exons",len(ABL_ex))
# sanity: translate ABL1 cDNA and compare to UniProt P00519
from Bio.Seq import Seq
prot=str(Seq(ABL_seq).translate())
ref="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
i=prot.find(ref[:40])
print("ABL1 cDNA translation matches UniProt N-term at aa offset",i, "| first 40 aa of translation:",prot[:40])
print("UniProt first 40:",ref[:40])
# where is ABL1 residue 26 (fusion point) in the cDNA?
import re
codon_start=None
for fr in range(3):
    p=str(Seq(ABL_seq[fr:]).translate())
    if p.startswith("M") or p[:5]=="MGGGG":
        pass
print("ABL1 exon 2 first 60 nt:",ABL_ex[1][:60])
print("ABL1 exon 2 last  60 nt:",ABL_ex[1][-60:])
print("BCR exon 13 last 60 nt:",BCR_ex[12][-60:])
print("BCR exon 14 last 60 nt:",BCR_ex[13][-60:])
json.dump({"BCR_seq":BCR_seq,"BCR_ex":BCR_ex,"ABL_seq":ABL_seq,"ABL_ex":ABL_ex},
          open("/app/analysis/ref_exons.json","w"))
