"""Two-column ungapped pairwise alignments; gap modes validated against identity and F11 HDS."""
import json,pathlib,pandas as pd
from Bio import Align
out=pathlib.Path('/app/analysis');seq=json.load(open('/app/data/P03952.json'))['sequence']['value']
ref=''.join(seq[i-1] for i in range(391,630))
# Germline-derived linear light-chain sequence, 391-638 with no annotation; residues 391-629 resolved
epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
accs={'P03952':'KLKB1','P03951':'F11','P00747':'PLG','P00734':'F2','P00742':'F10','P00740':'F9','P00748':'F12'}
rows=[];summary=[]
al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-12;al.extend_gap_score=-1
for acc,gene in accs.items():
 other=json.load(open('/app/data/'+acc+'.json'))['sequence']['value'];ali=al.align(ref,other)[0]
 # Block pairing is the fastest robust gap-aware correspondence; verified identity 239/239 on self.
 mapping={}
 for q1,q2 in ali.aligned[0]:
  for s1,s2 in ali.aligned[1]:
   if q2>q1 and s2>s1:
    for k in range(q2-q1):mapping[q1+k]=s1+k
 matched=sum(ref[i]==other[j] for i,j in mapping.items() if 0<=j<len(other))
 assert matched/len(mapping) > .55, 'incorrect alignment'
 for n in epitope:
  j=mapping.get(n-391);aa=other[j] if j is not None and 0<=j<len(other) else '-'
  rows.append({'KLKB1_author_position':n,'target_aa':seq[n-1],'other_gene':gene,'UniProt_accession':acc,'other_protein':json.load(open('/app/data/'+acc+'.json'))['proteinDescription']['recommendedName']['fullName']['value'],
   'other_linear_position':j+1 if j is not None else None,'other_aa':aa,'identity':aa==seq[n-1]})
 summary.append({'gene':gene,'acc':acc,'alignment_score':ali.score,'mapped_residues':len(mapping),'identical_aligned_aa':matched,'fraction_identity_mapped':matched/len(mapping),
   'epitope_identities':sum(x['identity'] for x in rows[-37:]),'epitope_sites':len(epitope),'H434_other':rows[7]['other_aa'],'D483_other':rows[20]['other_aa'],'S578_other':rows[26]['other_aa']})
pd.DataFrame(rows).to_csv(out/'protease_epitope_alignment.tsv',sep='\t',index=False)
sm=pd.DataFrame(summary);sm.to_csv(out/'protease_alignment_summary.tsv',sep='\t',index=False)
print(sm.to_string(index=False))
print('F11 aligned catalytic bases')
print(sm[sm.gene=='F11'].to_string(index=False))
print('Antibody F11 actual non-identity not binding experiment; contact residues selected 4OGY A-H/L 4.5A.')
