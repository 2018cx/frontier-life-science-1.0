import gzip,numpy as np,pandas as pd,json,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE130715_tpm.txt.gz'
with gzip.open(p,'rt',errors='replace') as f:
 h=f.readline().rstrip('\n').split('\t');ids=[];arr=[]
 for l in f:
  v=l.rstrip('\n').split('\t');ids.append(v[0]);arr.append([float(x) for x in v[1:]])
a=np.array(arr);meta=json.load(open('/app/analysis/data/GSE130715_sample_meta.json'));mb={re.search(r'(4R117-P\d+)-',m['title']).group(1):m for m in meta};codes=[re.search(r'(4R117-P\d+)-',hx).group(1) for hx in h[1:]];conds=np.array([mb[c]['treatment condition'] for c in codes]);patients=np.array([mb[c]['subject id'] for c in codes])
print('shape',a.shape)
# paired t bud vs control per patient, Gs bud vs Gs ctrl
for post,base in [('Control budesonide treated','Control'),('GNAS-knockdown budesonide treated','GNAS-knockdown')]:
 P=[];B=[]
 for pt in sorted(set(patients)):
  ai=np.where((patients==pt)&(conds==post))[0];bi=np.where((patients==pt)&(conds==base))[0];P.append(a[:,ai[0]]);B.append(a[:,bi[0]])
 D=np.array(P).T-np.array(B).T;t=stats.ttest_1samp(D,0,axis=1);pv=np.nan_to_num(t.pvalue,nan=1);fdr=multipletests(pv,method='fdr_bh')[1];print(post,'N',len(pv),'FDR<.05',sum(fdr<.05),'FDR<.1',sum(fdr<.1));
 for gene in ['4843','2597','2819','2673']:
  if gene in ids:idx=ids.index(gene);print(gene,'mean',a[idx].mean(),'delta',D[idx].mean(),'p',pv[idx],'fdr',fdr[idx])
# variance and mean TPM for NOS2
idx=ids.index('4843');print('NOS2 quantiles',np.quantile(a[idx],[0,.25,.5,.75,1]))
