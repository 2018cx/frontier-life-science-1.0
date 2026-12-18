import pandas as pd,gzip,numpy as np
from scipy import stats
m=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
with open('/app/analysis/out/sc_counts.txt.CTSS.txt') as f:
 hdr=f.readline().strip().split('\t'); vals=np.array([int(x) for x in f.readline().strip().split('\t')[1:]])
m=m.set_index('X')
hdr2=[x[:-2]+'-'+x[-1] for x in hdr]
assert len(hdr2)==len(vals)==len(m)
print('overlap',len(set(hdr2)&set(m.index)))
# use matching order
m=m.reindex(hdr2); m['CTSS_umi']=vals
m=m.dropna(subset=['nCount_RNA']).copy()
print('n matched cells',len(m),'n positive',(m.CTSS_umi>0).sum(),'pct',100*(m.CTSS_umi>0).mean(),'mean',m.CTSS_umi.mean())
# normalize by nCount_RNA
m['CTSS_logcp10k']=np.log1p(m.CTSS_umi/m.nCount_RNA*1e4)
print('\nCTSS by cell type: n pct_pos mean_positive_mean_log')
summ=[]
for c,d in m.groupby('celltype'):
 summ.append([c,len(d),100*(d.CTSS_umi>0).mean(),d.CTSS_umi.mean(),d.CTSS_logcp10k.mean()])
print(pd.DataFrame(summ,columns=['celltype','n','pct_pos','mean_umi','mean_logcp10k']).sort_values('mean_logcp10k',ascending=False).to_string(index=False))
print('\nby sample');print(m.groupby('sample').agg(n=('CTSS_umi','size'),pct_pos=('CTSS_umi',lambda x:100*(x>0).mean()),mean_umi=('CTSS_umi','mean'),mean_log=('CTSS_logcp10k','mean')).to_string())
print('\nCTSS by celltype among OA samples NWB only (exclude Control)')
# one Control sample; compare OA cell proportions to all cells of that sample only
print('NOTE: only one Control sample, comparisons OA vs Control are descriptive, not population-level')
oa=m[m.trait=='OA']
summ=[]
for c,d in oa.groupby('celltype'): summ.append([c,len(d),100*(d.CTSS_umi>0).mean(),d.CTSS_logcp10k.mean()])
print(pd.DataFrame(summ,columns=['celltype','n','pct_pos','mean_logcp10k']).sort_values('mean_logcp10k',ascending=False).to_string(index=False))
print('\nCTSS by celltype among Control sample only')
con=m[m.trait=='Control']
summ=[]
for c,d in con.groupby('celltype'): summ.append([c,len(d),100*(d.CTSS_umi>0).mean(),d.CTSS_logcp10k.mean()])
print(pd.DataFrame(summ,columns=['celltype','n','pct_pos','mean_logcp10k']).sort_values('mean_logcp10k',ascending=False).to_string(index=False))
# sample-level CTSS proportion per celltype, OA vs control one sample considered descriptive only
# Compare celltype logcp10k within cells via patient fixed effects OA
import statsmodels.formula.api as smf
m['pos']=m.CTSS_umi>0
mm=smf.ols('CTSS_logcp10k ~ C(celltype,Treatment(reference="HomC")) + C(sample)',data=oa).fit()
print('\npatient-adjusted cell-type model OA:')
for k,v in mm.params.items():
 print(k,round(v,3),f'p={mm.pvalues[k]:.3g}')
