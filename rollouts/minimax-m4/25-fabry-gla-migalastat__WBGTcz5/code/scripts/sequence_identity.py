#!/usr/bin/env python3
import json,re
from Bio import SeqIO,Align
uni=str(next(SeqIO.parse('/app/analysis/raw/uniprot/P06280.fasta','fasta')).seq)
aligner=Align.PairwiseAligner(); aligner.mode='local'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
rows=[]
for eid in ['3S5Y','3TV8','3HG2','3GXN']:
 d=json.load(open(f'/app/analysis/raw/rcsb_polymer/{eid}_1.json'))
 pdb=re.sub(r'[^A-Z]','',d['entity_poly']['pdbx_seq_one_letter_code_can'])
 al=aligner.align(uni,pdb)[0]
 mism=[]
 for (u0,u1),(p0,p1) in zip(*al.aligned):
  for k in range(min(u1-u0,p1-p0)):
   if uni[u0+k]!=pdb[p0+k]: mism.append((int(u0+k+1),uni[u0+k],int(p0+k+1),pdb[p0+k]))
 us=int(al.aligned[0][0][0])+1; ue=int(al.aligned[0][-1][1])
 rows.append(dict(entry=eid,pdb_construct_length=len(pdb),aligned_uniprot_start=us,aligned_uniprot_end=ue,n_mismatches=len(mism),mismatches=str(mism)))
print(*rows,sep='\n')
json.dump(rows,open('/app/analysis/results/GLA_structure_sequence_checks.json','w'),indent=1)
