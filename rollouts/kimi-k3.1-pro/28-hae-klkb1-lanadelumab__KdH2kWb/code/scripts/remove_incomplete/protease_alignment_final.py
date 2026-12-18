"""Reference-anchored global alignment from UniProt primary sequences. Sequence prediction only."""
from Bio import Align
import json,pathlib,pandas as pd
out=pathlib.Path('/app/analysis');base=json.load(open('/app/data/P03952.json'))['sequence']['value']
ref=''.join(base[i-1] for i in range(391,630))
epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
accmap={'P03952':'KLKB1','P03951':'F11','P00747':'PLG','P00734':'F2','P00742':'F10','P00740':'F9','P00748':'F12'}
rows=[];saved=[]
for acc,gene in accmap.items():
 other=json.load(open('/app/data/'+acc+'.json'))['sequence']['value']
 al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-12;al.extend_gap_score=-1
 a=al.align(ref,other)[0];mapping={}
 for q1,q2 in a.aligned[0]:
  for s1,s2 in a.aligned[1]:
   if q2>q1 and s2>s1:
    for k in range(q2-q1):mapping[q1+k]=s1+k
 # reconstruction based on aligned segments explicitly
 ali_ref='';ali_other='';refcoord=0;coordmap={}
 lastq=0;lasts=0
 for q1,q2 in a.aligned[0]:
  for s1,s2 in a.aligned[1]:
   if q1>lastq:
    for k in range(lasts,min(s1,len(other))):ali_ref+='-';ali_other+=other[k]
   # gaps in target (minus) or query (minus added to target); ignore target-gap other corresponding positions
   if q2>q1 and s2>s1:
    for ref_i,other_i in zip(range(q1,q2),range(s1,s2)):
     ali_ref+=ref[ref_i];ali_other+=other[other_i];coordmap[ref_i]=other_i
    for k in range(q2-q1):mapping[q1+k]=s1+k
   if s2<s1:
    for ref_i in range(q1,q2):ali_ref+=ref[ref_i];ali_other+='-'
   elif q2<q1:
    for other_i in range(s1,s2):ali_ref+='-';ali_other+=other[other_i]
   lastq=q2;lasts=s2
 # Use generated string debug gap counts and mapping from alignment blocks, which are contiguous non-gap segments
 ident=sum(ref[i]==other[i] for i in range(239))/239 if acc=='P03952' else None
 for n in epitope:
  i=n-391;j=mapping.get(i);aa=other[j] if j is not None and j<len(other) else '-'
  rows.append({'target_acc':'P03952','other_acc':acc,'other_gene':gene,'other_protein':json.load(open('/app/data/'+acc+'.json'))['proteinDescription']['recommendedName']['fullName']['value'],
               'KLKB1_author_residue':n,'target_AA':ref[i],'other_coordinate':j+1 if j is not None and j<len(other) else None,'other_AA':aa,'identical':aa==ref[i]})
 assert len(a.aligned[0])<=1 or len(a.aligned[1])==len(a.aligned[0])
 saved += [(gene,str(a),f'mapped residues: {len(mapping)}')]
pd.DataFrame(rows).to_csv(out/'protease_epitope_alignment.tsv',sep='\t',index=False)
df=pd.DataFrame(rows)
print(df.groupby(['other_gene','other_acc']).identical.agg(['sum','count']).rename(columns={'identical':'identical epitope sites'}).to_string())
print('\nCatalytic control (all expected HDS):\n',df[df.KLKB1_author_residue.isin([434,483,578])].to_string(index=False))
print('\nFull coagulation FXI alternative residues:\n',df[df.other_acc=='P03951'].to_string(index=False))
print('ALIGNED EXAMPLE')
for x in saved[:2]:print(x[0],x[1][:500],x[2])
