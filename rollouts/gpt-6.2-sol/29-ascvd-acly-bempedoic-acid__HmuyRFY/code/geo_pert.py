import pandas as pd,numpy as np
from scipy.stats import ttest_1samp,t,binomtest
from statsmodels.stats.multitest import multipletests
from pathlib import Path
import gzip,re
R=Path('data/raw'); T=Path('analysis/tables')
# Fixed biological marker panel: knockdown, LDL uptake, cholesterol synthesis/control, acetyl-CoA bypass and smooth muscle state.
markers={'ACLY':'ENSG00000131473','LDLR':'ENSG00000130164','HMGCR':'ENSG00000113161','HMGCS1':'ENSG00000112972','SREBF2':'ENSG00000198911','ACSS2':'ENSG00000131069','ACTA2':'ENSG00000107796','MYH11':'ENSG00000133392','TAGLN':'ENSG00000149591','GAPDH':'ENSG00000111640','ACTB':'ENSG00000075624'}
with gzip.open(R/'gse_matrix','rt') as f:
 lines=[a.strip() for a in f if a.startswith('!Sample_')]
titles=next(l.split('\t')[1:] for l in lines if l.startswith('!Sample_title')); titles=[a.strip('"') for a in titles]
for tag,n in [('CASMC',4),('PASMC',3)]:
 d=pd.read_csv(R/tag,compression='gzip',index_col=0,encoding='utf-8-sig'); assert list(d.columns)==[a for a in titles if a.startswith(tag)]
 assert d.index.is_unique
 kd=d.iloc[:,::2].to_numpy(); sc=d.iloc[:,1::2].to_numpy(); keep=(np.concatenate([kd,sc],axis=1)>=10).sum(axis=1)>=n;
 D=np.log2(kd+1)-np.log2(sc+1); de=D.mean(axis=1); se=D.std(axis=1,ddof=1)/np.sqrt(n); pv=ttest_1samp(D,0,axis=1).pvalue; fdr=np.full(len(d),np.nan); good=np.isfinite(pv)&keep; fdr[good]=multipletests(pv[good],method='fdr_bh')[1];
 out=pd.DataFrame({'mean_log2_fc':de,'ci_low':de-t.ppf(.975,n-1)*se,'ci_high':de+t.ppf(.975,n-1)*se,'p':pv,'BH_q':fdr,'mean_ctrl':sc.mean(1)},index=d.index);out=out.join(pd.DataFrame(D,columns=[f'pair{i+1}' for i in range(n)],index=d.index));out.to_csv(T/(tag+'_knockdown.tsv'),sep='\t');print(tag,'pairs',n,'tested',good.sum(),'q<.05',(fdr<.05).sum());
 print(out.reindex(list(markers.values())).assign(gene=list(markers)).round(5).to_string());
