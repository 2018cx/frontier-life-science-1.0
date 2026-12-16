from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
A=Path(__file__).parent
x=pd.read_csv(A/'BT474_counts.csv.gz',index_col=0); print('raw BT474 counts dimensions',x.shape,'library sizes',x.sum().min(),x.sum().max()); x.index=x.index.str.split('|',regex=False).str[0]; x=x.groupby(level=0).sum();
# Median ratio sizes from genes expressed in every sample (exclude zero geometric means).
z=x.loc[(x>0).all(axis=1)]; geo=np.exp(np.log(z).mean(axis=1)); sf=z.div(geo,axis=0).median(); print('median-ratio size factors',sf.min(),sf.max(),len(z)); nm=x.div(sf,axis=1)
g={k:[c for c in nm if c.rsplit('_',1)[0]=='Sample_'+k] for k in ['BT474','BT474_10T','BT474_10T10P','BT-TR1','BT-TR2','BT-TPR1','BT-TPR2']}
sel=['ERBB2','ERBB3','MKI67','PCNA','MCM2','MCM3','MCM4','MCM5','MCM6','MCM7','CCNB1','CDK1','TOP2A','BUB1','AURKB','PLK1','GAPDH','ACTB','TBP','PPIA']; assert all(len(v)==3 for v in g.values()); vals=pd.DataFrame({k:nm[v].mean(axis=1) for k,v in g.items()}); print(vals.reindex(sel).round(1).to_string()); fold=np.log2((vals+1).div(vals.BT474+1,axis=0)); print('Log2 fold change'); print(fold.reindex(sel).round(3).to_string());
cyc=sel[2:16]; ref=sel[-4:]; log=np.log2(nm+1); cent=log.sub(log[g['BT474']].mean(axis=1),axis=0)
for tag,panel in [('proliferation genes',cyc),('reference genes',ref)]:
 scores=cent.loc[panel].mean(); c=g['BT474']; t=g['BT474_10T']; a=scores[c+t].values; diff=a[3:].mean()-a[:3].mean(); null=[np.mean(a[list(ii)])-np.mean(np.delete(a,ii)) for ii in combinations(range(6),3)]; print(tag,'individual scores',a,'difference',diff,'exact two-sided label permutation p',sum(abs(n)>=abs(diff)-1e-10 for n in null)/len(null));
fold.reindex(sel).to_csv(A/'tables/bt474_rnaseq_log2fold.csv')
