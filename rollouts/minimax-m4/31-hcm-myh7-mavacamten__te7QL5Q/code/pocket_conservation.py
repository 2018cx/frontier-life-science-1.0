"""Check conservation of the mavacamten-contact residues in bovine MYH7."""
import json
from Bio import Align
import pandas as pd
h=json.load(open('/app/data/uniprot_P12883.json'))['sequence']['value']; b=json.load(open('/app/data/uniprot_Q9BE39.json'))['sequence']['value']
a=Align.PairwiseAligner(); a.mode='global'; a.match_score=1; a.mismatch_score=0; a.open_gap_score=-2; a.extend_gap_score=-.5
al=a.align(h,b)[0]; mp={}
for (x0,x1),(y0,y1) in zip(*al.aligned):
 for i,j in zip(range(x0,x1),range(y0,y1)): mp[i+1]=j+1
rows=[]
for p in [164,167,168,497,666,710,711,712,713,721,722,770,774]:
 rows.append({'human_position':p,'human_aa':h[p-1],'bovine_position':mp.get(p),'bovine_aa':b[mp[p]-1] if p in mp else None,'conserved':p in mp and h[p-1]==b[mp[p]-1]})
df=pd.DataFrame(rows); df.to_csv('/app/data/pocket_conservation.tsv',sep='\t',index=False); print(df.to_string(index=False)); print('all_conserved',df.conserved.all())
