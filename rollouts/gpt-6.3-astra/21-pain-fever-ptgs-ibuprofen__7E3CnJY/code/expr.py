import pandas as pd,numpy as np,gzip,glob,re
from scipy.stats import mannwhitneyu
G='Ptgs1 Ptgs2 Ptges Ptger3 Ptger4 Il6 Gapdh'.split()
def meta(id):return [[x.strip('"') for x in l.strip().split('\t')[1:]] for l in gzip.open('GSE'+id+'.gz','rt') if l.startswith(('!Sample_title','!Sample_characteristics'))]
def show(g,a,b):
 p=mannwhitneyu(a,b,method='exact').pvalue if len(set(list(a)+list(b)))==len(a)+len(b) else np.nan
 print(g,*np.round([np.mean(a),np.mean(b),np.mean(b)-np.mean(a),p],5))
d=pd.read_csv('GSE38072.gz',sep='\t',comment='!',index_col=0);print(meta('38072')[0]);print(d.shape)
for l in open('platform'):
 v=l.split('\t');
 if len(v)>2 and v[2] in G and v[0] in d.index:
  a=d.loc[v[0]].values;show(v[2]+':'+v[0],a[:5],a[5:]);print(a)
t,_,cell,gt,tr=meta('253438');print(list(zip(t,gt,tr))[:24]);
for k in ['trap','total']:
 df=pd.read_csv(glob.glob('*acute_'+k+'*gz')[0]);x=df.set_index('SYMBOL').iloc[:,3:];print(k,x.shape,x.columns[:2]);x=np.log2(0.5+1e6*x/x.sum());x.columns=[re.search('[0-9]+',i)[0] for i in x.columns];
 for genotype in ['wt','ko']:
  a,b=[[s.split('-')[0] for s,c,g,r in zip(t,cell,gt,tr) if c.endswith('endothelium') and g.endswith(genotype) and r.endswith(cond)] for cond in ['saline','LPS']];print(genotype,a,b)
  for g in G:
   if g in x.index:show(g,x.loc[g,a].values,x.loc[g,b].values)
