from Bio import SeqIO, Align
import pandas as pd
def s(p): return str(next(SeqIO.parse(p,"fasta")).seq)
seqs={
 "AAK1":(s("data/aak1.fasta"),45,315),
 "BMP2K/BIKE":(s("data/bmp2k.fasta"),50,316),
 "GAK":(s("data/gak.fasta"),39,314),
 "STK16":(s("data/stk16.fasta"),19,293),
 "JAK2_JH1":(s("data/jak2.fasta"),848,1124),
}
kd={k:v[a:b] for k,(v,a,b) in seqs.items()}
def pid(q,t,mode):
    al=Align.PairwiseAligner()
    al.mode=mode; al.open_gap_score=-10; al.extend_gap_score=-0.5
    a=al.align(q,t)[0]
    pairs=a.aligned; m=0; n=0
    for (qs,qe),(ts,te) in zip(pairs[0],pairs[1]):
        n+=qe-qs; m+=sum(q[qs+k]==t[ts+k] for k in range(qe-qs))
    return 100*m/n, n
rows=[]
for name in ["BMP2K/BIKE","GAK","STK16","JAK2_JH1"]:
    g,ng=pid(kd["AAK1"],kd[name],"global")
    l,nl=pid(kd["AAK1"],kd[name],"local")
    rows.append([name,round(g,1),ng,round(l,1),nl])
df=pd.DataFrame(rows,columns="vs_AAK1 global_%identity aligned_cols local_%identity local_aligned".split())
df.to_csv("results/kd_identity.tsv",sep="\t",index=False)
print(df.to_string(index=False))
