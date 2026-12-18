"""Contact-residue conservation across human proteases: prediction/negative-control logic only."""
import json,pathlib,pandas as pd
from Bio import Align
out=pathlib.Path('/app/analysis');seq=json.load(open('/app/data/P03952.json'))['sequence']['value'];ref=''.join(seq[i-1] for i in range(391,630))
epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
accs={'P03952':'KLKB1','P03951':'F11','P00747':'PLG','P00734':'F2','P00742':'F10','P00740':'F9','P00748':'F12'}
al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-12;al.extend_gap_score=-1
rows=[];summary=[]
for acc,gene in accs.items():
 other=json.load(open('/app/data/'+acc+'.json'))['sequence']['value'];ali=al.align(ref,other)[0]
 mapping={}
 for (q1,q2),(s1,s2) in zip(ali.aligned[0],ali.aligned[1]):
  if q2>q1 and s2>s1:
   for k in range(q2-q1):mapping[int(q1)+k]=int(s1)+k
 matching=sum(ref[i]==other[j] for i,j in mapping.items() if 0<=i<len(ref) and 0<=j<len(other))
 # self test + closest F11 control canonical catalytic offset.
 if acc=='P03952':assert len(mapping)==239 and matching==239
 if acc=='P03951':assert [other[mapping[i-391]] for i in [434,483,578]]==['H','D','S']
 for n in epitope:
  i=n-391;j=mapping.get(i);aa=other[j] if j is not None and 0<=j<len(other) else '-'
  rows.append({'target':'KLKB1','target_residue':n,'target_aa':seq[n-1],'other_gene':gene,'other_acc':acc,'other_protein':json.load(open('/app/data/'+acc+'.json'))['proteinDescription']['recommendedName']['fullName']['value'],
     'other_position':j+1 if j is not None and 0<=j<len(other) else None,'other_aa':aa,'identical':aa==seq[n-1]})
 summary.append({'gene':gene,'accession':acc,'mapped_target_residues':len(mapping),'matching_aa':matching,'identity_over_aligned_target':matching/239,'epitope_conserved':sum(row['identical'] for row in rows[-37:]),'epitope_unique_ALLOxy37':37})
pd.DataFrame(rows).to_csv(out/'protease_epitope_alignment.tsv',sep='\t',index=False)
sm=pd.DataFrame(summary);sm.to_csv(out/'protease_alignment_summary.tsv',sep='\t',index=False)
print(sm.to_string(index=False))
print('Triad check')
print(pd.DataFrame(rows).query('target_residue in [434,483,578]').to_string(index=False))
print('Caveat: homologs do NOT have similar overall length; aligner may drop non-matching terminal segments. Epitope summary is sequence prediction, not affinity.')
