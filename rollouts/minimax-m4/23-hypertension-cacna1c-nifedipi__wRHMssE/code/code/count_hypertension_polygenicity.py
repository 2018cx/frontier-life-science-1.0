#!/usr/bin/env python3
import pandas as pd,numpy as np,json
f='/app/analysis/data/GCST90038604_buildGRCh37.tsv'; n=0; chunks=[]
for ch in pd.read_csv(f,sep='\t',usecols=['chromosome','base_pair_location','p_value'],chunksize=1_000_000):
 n+=len(ch); chunks.append(ch[ch.p_value<5e-8])
s=pd.concat(chunks,ignore_index=True).sort_values(['chromosome','base_pair_location'])
new=s.chromosome.ne(s.chromosome.shift()) | (s.base_pair_location-s.base_pair_location.shift()).gt(1_000_000); s['cluster']=new.cumsum()
print('total variants',n,'p<5e-8',len(s),'operational 1Mb clusters',s.cluster.nunique())
print(s.groupby('cluster').size().sort_values(ascending=False).head(10).to_dict())
json.dump({'total_variants':n,'n_p5e8':len(s),'operational_1Mb_clusters':int(s.cluster.nunique())},open('/app/analysis/results/hypertension_polygenicity_counts.json','w'),indent=1)
