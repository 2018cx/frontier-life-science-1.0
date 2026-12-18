import gzip,numpy as np
from scipy import stats
p='/app/analysis/geo346/GSE34673_matrix.txt.gz'; lines=gzip.open(p,'rt',errors='ignore').read().splitlines()
titles=[v.strip('"') for v in next(l for l in lines if l.startswith('!Sample_title')).split('\t')[1:]]
i=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')); row=None
for l in lines[i+1:]:
 if l.startswith('10350516\t'): row=[float(x) for x in l.split('\t')[1:]]
y=np.array(row); lps=np.array([('LPS' in t) for t in titles]).astype(int); ko=np.array([('KO' in t) for t in titles]).astype(int)
X=np.column_stack([np.ones(len(y)),ko,lps,ko*lps]); bm=np.linalg.lstsq(X,y,rcond=None)[0]; resid=y-X@bm; df=len(y)-4; s2=resid@resid/df; se=np.sqrt(np.diag(np.linalg.inv(X.T@X))*s2); t=bm/se; p=2*stats.t.sf(abs(t),df)
print('GSE34673 Ptgs2 probe 10350516 n=',len(y),'group counts WT_SAL WT_LPS KO_SAL KO_LPS:',[(ko==a)[lps==b].sum() for a in [0,1] for b in [0,1]])
for n,b,s,tt,pp in zip(['intercept','KO','LPS','KO*LPS'],bm,se,t,p): print(n,round(b,3),round(s,3),round(tt,3),pp)
print('means WT_SAL WT_LPS KO_SAL KO_LPS',y[(ko==0)&(lps==0)].mean(),y[(ko==0)&(lps==1)].mean(),y[(ko==1)&(lps==0)].mean(),y[(ko==1)&(lps==1)].mean())
