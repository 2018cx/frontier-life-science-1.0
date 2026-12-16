import csv,gzip,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
r=Path('/app/data/raw'); t=Path('/app/analysis/tables');
with gzip.open(r/'GSE309506_series_matrix.txt.gz','rt') as g:
 for ln in g:
  if ln.startswith('!Sample_title'):s=next(csv.reader([ln],delimiter='\t'))[1:]
  if ln.startswith('!Sample_treatment_protocol_ch1'):print('treatment',next(csv.reader([ln],delimiter='\t'))[1]);break
meta=[re.search(r'(DMSO|riluzole) treated, donor (\d+)',v).groups() for v in s];cols=[f'{a.capitalize() if a=="riluzole" else a}_{b}' for a,b in meta]
f=pd.read_csv(r/'GSE309506_Riluzole_treatment_raw_counts.txt.gz',sep='\t',index_col=0); ctss=re.search(r'Ensembl; .*?; .*?; (ENSG\d+)\.\d+', '\n'.join(x for x in (r/'P25774.txt').read_text().splitlines() if x.startswith('DR   Ensembl;'))).group(1)
g=f.loc[f.index.str.startswith(ctss+'.')];assert len(g)==1
print('count shape',f.shape,'public GSM columns',cols,'unmatched columns',f.columns.difference(cols).tolist(),'CTSS',g.index[0]);
for label,f in [('GSM matched',f.loc[:,cols]),('all file columns sensitivity',f)]:
 raw=f.loc[g.index[0]]; lib=f.sum(); log=np.log2((raw+0.5)/(lib+1)*1e6); df=pd.DataFrame({'counts':raw,'library':lib,'log2cpm':log}); df[['drug','donor']]=df.index.to_series().str.split('_',expand=True).values; print(label,'\n',df.to_string());
 df.to_csv(t/f'GSE309506_{label.split()[0]}.tsv',sep='\t'); p=df.pivot(index='donor',columns='drug',values='log2cpm'); v=p.Riluzole-p.DMSO; a=stats.ttest_1samp(v,0); exact=stats.permutation_test((p.Riluzole,p.DMSO),lambda x,y:np.mean(x-y),permutation_type='samples',n_resamples=np.inf);print('differences',v.to_list(),'mean',v.mean(),'CI',a.confidence_interval(),'p',a.pvalue,'exact paired p',exact.pvalue)
