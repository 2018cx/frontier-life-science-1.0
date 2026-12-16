#!/usr/bin/env python3
import json,re
from Bio import SeqIO,Align
aligner=Align.PairwiseAligner(); aligner.mode='local'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
rows=[]
for eid,acc in [('3THD','P16278'),('4DO5','P17050'),('7QQG','Q6NSJ0')]:
 d=json.load(open(f'/app/analysis/raw/rcsb_dgj_polymer/{eid}_1.json'))
 pdb=re.sub(r'[^A-Z]','',d['entity_poly']['pdbx_seq_one_letter_code_can'])
 uni=str(next(SeqIO.parse(f'/app/analysis/raw/uniprot/{acc}.fasta','fasta')).seq)
 al=aligner.align(uni,pdb)[0]; mism=[]
 for (u0,u1),(p0,p1) in zip(*al.aligned):
  for k in range(min(u1-u0,p1-p0)):
   if uni[u0+k]!=pdb[p0+k]: mism.append((int(u0+k+1),uni[u0+k],int(p0+k+1),pdb[p0+k]))
 rows.append(dict(entry=eid,uniprot=acc,pdb_construct_length=len(pdb),aligned_uniprot_start=int(al.aligned[0][0][0])+1,
                  aligned_uniprot_end=int(al.aligned[0][-1][1]),n_mismatches=len(mism),mismatches=str(mism)))
print(*rows,sep='\n'); json.dump(rows,open('/app/analysis/results/offtarget_structure_sequence_checks.json','w'),indent=1)
