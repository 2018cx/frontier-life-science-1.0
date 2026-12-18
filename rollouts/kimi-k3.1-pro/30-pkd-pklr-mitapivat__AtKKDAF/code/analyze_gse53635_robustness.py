import pandas as pd,numpy as np
from pathlib import Path
root=Path('/app')
d=pd.read_csv(root/'analysis/tables/GSE53635_PKLR_bundle_transcripts.csv')
# Bundle counts are highly skewed across many tiny auxiliary transcripts; sum only genuine annotated locus transcripts from current Ensembl.
pklr_ids=['ENST00000342741','ENST00000392414','ENST00000434082']
# There was one noncanonical transcript represented under this locus in the old reference; derive from lookup for exact IDs.
import json
locus=json.loads((root/'data/raw/ensembl/lookup.json').read_text())
annotated={t['id'] for t in locus['Transcript']}
p=d[d.transcript_id.isin(annotated)]
print('PKLR CURRENT ANNOTATED TRANSCRIPTS',annotated)
g=p.groupby(['gsm','stage','batch'],as_index=False).agg(est_counts=('est_counts','sum'),fpkm=('fpkm','sum'))
print('AGGREGATE\n',g.groupby('stage').agg({'est_counts':'median','fpkm':'median'}).to_string())
pivot=g.pivot(index='batch',columns='stage',values='fpkm')
print(pivot.to_string())
for b,row in pivot.iterrows():print('relative',b, (row/row['ProE']).round(3).to_dict())
for tx in ['ENST00000342741','ENST00000392414']:
 s=d[d.transcript_id==tx]
 print(tx)
 print(s.groupby('stage').our_RPKM.median().reindex(['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic']).to_string())
 print('within donor last/first')
 for b,sb in s.groupby('batch'):print(b,'last/ProE', (sb[sb.stage=='Orthochromatic'].our_RPKM.iloc[0]+.00001)/(sb[sb.stage=='ProE'].our_RPKM.iloc[0]+.00001))
# Marker control mean values at same locus levels; the earlier transcript iteration is not a 1:1 donor marker test.
allpath=root/'analysis/tables/GSE53635_all_transcript_normalized.tsv.gz'
a=pd.read_csv(allpath,sep='\t')
for tid,label in [('ENST00000229239','GAPDH'),('ENST00000335295','HBB'),('ENST00000342741','PKLR_R')]:
 s=a[a.transcript_id==tid]
 print('CONTROL',label,s.groupby('stage').our_RPKM.median().reindex(['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic']).to_dict())
# Minmax donor effect estimate retained as explicit robust sensitivity; no null coefficient p-value with only 3 blocks.
t=d[d.transcript_id=='ENST00000342741'].copy()
t['mean_other_donor']=t.groupby('gsm').our_RPKM.transform(lambda s:s.mean())
# library size difference does not materially change values: replicate ratio FPKM/ourRPKM should be 1
print('normalization max abs ratio error',np.max(np.abs(t.fpkm/t.our_RPKM.replace(0,np.nan).fillna(1))-1))
t=t[['gsm','stage','batch','our_RPKM']]
t['within_donor_relative_to_donor_mean']=t.our_RPKM/t.groupby('batch').our_RPKM.transform('median')
print(t.groupby('stage').within_donor_relative_to_donor_mean.median().to_dict())
t.to_csv(root/'analysis/tables/GSE53635_PKLR_donor_robustness.csv',index=False)
g.to_csv(root/'analysis/tables/GSE53635_PKLR_current_isoform_aggregate.csv',index=False)
