from pathlib import Path
from itertools import combinations
import re, json
import pandas as pd,numpy as np
from scipy import stats
P=Path('/app/data/raw'); Q=Path('/app/analysis/tables')
counts=pd.read_csv(P/'GSE113185_Study1_combined.counts.txt.gz.geo',sep=r'\s+',compression='gzip',index_col=0)
assert counts.shape[1]==12 and counts.index.is_unique and (counts>=0).to_numpy().all()
annotation={x['gene']['symbol']:x['gene']['ensembl_gene_ids'][0] for x in json.loads((P/'gene_ncbi').read_text())['reports'] if x['gene'].get('ensembl_gene_ids')}; print('gene identifiers',annotation)
nonzero=counts[(counts>0).all(axis=1)]; size_factors=nonzero.div(np.exp(np.log(nonzero).mean(axis=1)),axis=0).median(axis=0)
print('count matrix',counts.shape,'genes for size factors',len(nonzero),'size factors',size_factors.round(3).tolist()); labels=[re.match(r'Episign_(.+)_[ABC]_KT',x)[1] for x in counts.columns]; rows=[]
for g, ens in annotation.items():
 if ens not in counts.index:continue
 raw=counts.loc[ens]; logs=np.log2(raw/size_factors+0.5)
 for active in ['IL4IL13','IL6','IL6sIL6R']:
  a=logs[np.array(labels)==active].to_numpy(); b=logs[np.array(labels)=='NS'].to_numpy()
  effect=a.mean()-b.mean(); x=np.r_[a,b]; distribution=[]
  for take in combinations(range(6),3):
   i=np.isin(range(6),take); distribution.append(x[i].mean()-x[~i].mean())
  rows.append(dict(gene=g,treat=active,raw_treated=raw[np.array(labels)==active].to_list(),raw_control=raw[np.array(labels)=='NS'].to_list(),diff_log2=effect,p_exact=np.mean(np.abs(distribution)>=abs(effect)-1e-12)))
d=pd.DataFrame(rows); d.to_csv(Q/'cytokine_counts.tsv',sep='\t',index=False); print(d.to_string(index=False,float_format=lambda x:f'{x:.4f}'))
