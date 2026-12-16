import json
from Bio.Align import PairwiseAligner, substitution_matrices
kl=json.load(open('/app/analysis/uniprot_P03952.json'))['sequence']['value']
tr=json.load(open('/app/analysis/uniprot_P00760.json'))['sequence']['value']
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5
a=al.align(kl[390:638],tr[23:246])[0]
mp={}
for (ts,te),(qs,qe) in zip(*a.aligned):
 for k in range(te-ts):mp[391+ts+k]=24+qs+k
rows=[]
for p in [434,483,572,578]:
 rows.append({'KLKB1_pos':p,'KLKB1_aa':kl[p-1],'bovine_trypsin_pos':int(mp[p]) if p in mp else None,'bovine_trypsin_aa':tr[mp[p]-1] if p in mp else None})
print(a);print(rows)
json.dump({'alignment_score':float(a.score),'mapping':rows,'alignment_text':str(a)},open('/app/analysis/tables/klkb1_trypsin_s1_mapping.json','w'),indent=1)
