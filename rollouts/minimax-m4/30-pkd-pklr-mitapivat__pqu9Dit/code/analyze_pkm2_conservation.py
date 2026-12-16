#!/usr/bin/env python3
from Bio import SeqIO
from Bio.Align import PairwiseAligner
p=str(SeqIO.read('/app/data/raw/uniprot_fasta.txt','fasta').seq); m=str(SeqIO.read('/app/data/raw/uniprot_P14618.fasta','fasta').seq)
a=PairwiseAligner(); a.mode='global'; a.match_score=2; a.mismatch_score=-1; a.open_gap_score=-5; a.extend_gap_score=-1
al=a.align(p,m)[0]; q2t={}
for (qs,qe),(ts,te) in zip(*al.aligned):
 for i in range(qe-qs): q2t[qs+i+1]=ts+i+1
ident=sum(1 for q,t in q2t.items() if p[q-1]==m[t-1]); print('ALIGNED',len(q2t),'IDENTICAL',ident,'IDENTITY',ident/len(q2t))
core=[69,70,73,354,357,358,396,397,431,432,433,436,437,440]
same=0
for x in core:
 t=q2t.get(x); aa=m[t-1] if t else None; print('POCKET',x,p[x-1],t,aa,'same',p[x-1]==aa); same+=p[x-1]==aa
print('POCKET_IDENTICAL',same,'OF',len(core))
