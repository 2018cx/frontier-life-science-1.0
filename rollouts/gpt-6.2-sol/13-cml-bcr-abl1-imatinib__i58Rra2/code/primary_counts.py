from pathlib import Path
from itertools import product,combinations
from scipy.stats import spearmanr,rankdata
import numpy as np,pandas as pd,re,gzip,tarfile
p=Path('analysis/raw'); k=pd.read_csv('analysis/tables/GSE321679_signatures.tsv',sep='\t',index_col=0); k.index=k.index.str.split('.').str[0]; k['genetic']=k.iloc[:,:2].mean(axis=1)
meta=[]
for s in (p/'GSE303378.design').read_text().split('^SAMPLE = ')[1:]:
 lib=re.search(r'Library name: (\w+)',s).group(1);title=re.search(r'!Sample_title = (.*)',s).group(1);treatment=re.search(r'treatment: (.*)',s).group(1); pat=re.search(r'Patient (\d+)',title); meta.append((lib,title,treatment,int(pat.group(1)) if pat else None))
m=pd.DataFrame(meta,columns=['lib','title','trt','pat']).set_index('lib');
def calc(x):
 # DESeq-style median-of-ratios size factors, using rows with nonzero counts in every analyzed library.
 print('library totals',int(x.sum().min()),int(x.sum().max()),'rows',len(x)); a=x[(x>0).all(axis=1)]; v=np.log(a); sf=np.exp(v.sub(v.mean(axis=1),axis='index').median(axis=0)); print('size factor range',sf.min(),sf.max()); return np.log2(x.div(sf,axis=1)+1)
h=pd.read_csv(p/'GSE303378_Human_raw_counts.tsv.gz',sep='\t',index_col=0); cols=m.index[m.pat.notna() & m.trt.isin(['BM','IMA','BI3406','IMA_BI3406'])]; assert set(cols)==set(h.columns[1:]); e=calc(h[cols]); z=pd.DataFrame(index=e.index); results={}
for trt in ['IMA','BI3406','IMA_BI3406']:
 frame=pd.DataFrame({int(pat):e[a.index[a.trt==trt][0]]-e[a.index[a.trt=='BM'][0]] for pat,a in m.loc[cols].groupby('pat')}); z[trt]=frame.mean(axis=1); g=z.join(k.genetic,how='inner'); g=g[g.index.isin(e.index[e.mean(axis=1)>=2])]; f=frame.loc[g.index].T.to_numpy(); sign=np.array(list(product([1,-1],repeat=len(frame.columns)))); y=sign@f/len(frame.columns); st=rankdata(g.genetic); r=spearmanr(y[0],st).statistic; null=np.array([spearmanr(a,st).statistic for a in y]); print('human',trt,'patients',frame.columns.tolist(),'genes',len(g),'rho pooled',r,'nominal within-donor sign-flip p',np.mean(null>=r-1e-12),'rho per patient',[round(spearmanr(col,st).statistic,3) for col in f]); results[trt]=frame
z.join(k.genetic).to_csv('analysis/tables/GSE303378_human_effects.csv');
t=pd.read_csv(p/'GSE303378_Mouse_raw_counts.tsv.gz',sep='\t',index_col=0); cols=m.index[m.pat.isna() & m.trt.isin(['CT','VH','IMA','BI3406'])]; q=calc(t[cols]); q=q[q.mean(axis=1)>=2]; groups={trt:m.loc[cols].index[m.loc[cols].trt==trt].tolist() for trt in ['CT','VH','IMA','BI3406']};print('mouse groups',groups); g0=q[groups['CT']].mean(axis=1); split={k:[] for k in ('IMA','BI3406')};
for fold in combinations(groups['VH'],2):
 other=list(set(groups['VH'])-set(fold)); on=q[list(fold)].mean(axis=1)-g0
 for trt in split:
  down=q[groups[trt]].mean(axis=1)-q[other].mean(axis=1); split[trt].append(spearmanr(on,down).statistic)
print('mouse genes',len(q),'disjoint vehicle split rho',split)
a=pd.DataFrame({k:q[v].mean(axis=1) for k,v in groups.items()}); a.to_csv('analysis/tables/GSE303378_mouse_group_means.csv');
# Check independent candidate design for identifiability (sex wholly confounded with switch).
a=[]
for s in (p/'GSE242036.samples').read_text().split('^SAMPLE = ')[1:]:a.append((re.search(r'treatment: (.*)',s).group(1),re.search(r'Sex: (.*)',s).group(1)))
print('GSE242036 sex vs tet (sample metadata)',pd.crosstab(*map(list,zip(*a))).to_string())
