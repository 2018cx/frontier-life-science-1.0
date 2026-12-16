#!/usr/bin/env python3
from Bio import SeqIO,Align
import pandas as pd
pairs=[('GLA','P06280','NAGA','P17050'),('GLA','P06280','GLB1','P16278'),('GLA','P06280','MYORG','Q6NSJ0'),('GLA','P06280','GBA1','P04062')]
a=Align.PairwiseAligner();a.mode='global';a.match_score=1;a.mismatch_score=0;a.open_gap_score=-1;a.extend_gap_score=-0.1
rows=[]
for n1,a1,n2,a2 in pairs:
 s1=str(next(SeqIO.parse(f'/app/analysis/raw/uniprot/{a1}.fasta','fasta')).seq);s2=str(next(SeqIO.parse(f'/app/analysis/raw/uniprot/{a2}.fasta','fasta')).seq)
 al=a.align(s1,s2)[0]
 matches=sum(s1[u0+k]==s2[p0+k] for (u0,u1),(p0,p1) in zip(*al.aligned) for k in range(min(u1-u0,p1-p0)))
 aligned=sum(min(u1-u0,p1-p0) for (u0,u1),(p0,p1) in zip(*al.aligned))
 rows.append(dict(protein1=n1,protein2=n2,length1=len(s1),length2=len(s2),identical_aligned_positions=matches,identity_over_aligned= matches/aligned,identity_over_shorter=matches/min(len(s1),len(s2))))
print(pd.DataFrame(rows).to_string(index=False));pd.DataFrame(rows).to_csv('/app/analysis/results/glycosidase_sequence_similarity.tsv',sep='\t',index=False)
