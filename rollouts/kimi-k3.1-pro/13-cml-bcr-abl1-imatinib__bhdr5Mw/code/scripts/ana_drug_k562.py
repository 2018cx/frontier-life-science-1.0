import pandas as pd,numpy as np,io,re
from scipy.stats import ttest_ind,ttest_rel
from statsmodels.stats.multitest import multipletests
s=pd.read_csv('analysis/data/GSE19567_series_matrix.txt.gz',sep='\t',compression='gzip',comment='!',quotechar='"').set_index('ID_REF')
t=s[['GSM487687','GSM487688','GSM487689','GSM487690']].mean(axis=1)
c=s[['GSM487691','GSM487692','GSM487693','GSM487694']].mean(axis=1)
logfold=np.log2((t+.001)/(c+.001));lp=np.log2(s+.001);tr=lp[['GSM487687','GSM487688','GSM487689','GSM487690']];ctrl=lp[['GSM487691','GSM487692','GSM487693','GSM487694']]
p=ttest_ind(tr,ctrl,axis=1,equal_var=False).pvalue
res=pd.DataFrame({'probe':s.index,'log2M_ratio':logfold,'t_p':p,'fdr':multipletests(p,method='fdr_bh')[1],'mean_imatinib':t,'mean_control':c})
# Official GEO GPL571 annotation
lines=open('analysis/data/GPL571.soft').read().splitlines();st=next(i for i,x in enumerate(lines) if x.startswith('ID\t'));end=next(i for i,x in enumerate(lines,0) if x.startswith('!platform_table_end')) if '!platform_table_end' in lines else len(lines)
print('ANNOTATION_FIRST_AND_HEADERS',lines[st],lines[st+1])
header=lines[st].split('\t');print(header)
ann=pd.read_csv(io.StringIO('\n'.join(lines[st:end])),sep='\t',dtype=str).set_index('ID')
res=res.join(ann)
print('ANNOTATION_RESULT',res.shape)
print('ABL_BCR',res[res.index.astype(str).str.contains('ABL|BCR',case=False)].to_string(index=False))
print('CORRELATED_RESPONSE',res.sort_values('log2M_ratio').to_string(index=False))
res.to_csv('analysis/data/GSE19567_imatinib_vs_DMSO.csv')
