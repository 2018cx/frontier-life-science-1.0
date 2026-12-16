import pandas as pd,numpy as np,gzip,glob,sys,pathlib
from scipy.stats import rankdata
raw=pathlib.Path('data/raw'); tab=pathlib.Path('analysis/tables')
def read_head(file,maxn):
 f=gzip.open(file,'rt'); cols=f.readline().rstrip('\n').split('\t')[1:]; ids=[]; rows=[]
 for _ in range(maxn):
  try:line=f.readline()
  except EOFError:break
  if not line:break
  key,values=line.rstrip('\n').split('\t',1); a=np.fromstring(values,sep='\t',dtype=np.float32)
  if len(a)!=len(cols):break
  ids.append(key);rows.append(a)
 return pd.DataFrame(rows,index=ids,columns=cols)
def fname(n):
 p=raw/(n+'.gz'); return p if p.exists() else raw/(n+'.gz.tmp')
def align_score(ref,d):
 genes=ref.index.intersection(d.columns); x=rankdata(ref.loc[genes]); y=rankdata(d.loc[:,genes].to_numpy(),axis=1); x-=x.mean(); y-=y.mean(axis=1,keepdims=True)
 rho=(y@x)/np.sqrt((y*y).sum(1)*(x*x).sum()); return pd.Series(rho,index=d.index),len(genes)
if __name__=='__main__':
 lm=set(pd.read_csv(raw/'lincs2017_genes.gz',sep='\t').query('pr_is_lm == 1').pr_gene_symbol)
 drugs=read_head(fname('cpmeans'),int(sys.argv[1])); crispr=read_head(fname('xprmeans'),int(sys.argv[2])); print('shapes',drugs.shape,crispr.shape,'direct-landmark GLS', 'GLS' in lm,'GLS drug mean coeff',drugs.loc['crizotinib','GLS']);print('has GLS CRISPR', 'GLS' in crispr.index,'last',crispr.index[-1]); print('benchmark names',[s for s in drugs.index if 'bptes' in s.lower() or 'telaglen' in s.lower() or 'cabozantinib' in s.lower() or 'ceritinib' in s.lower() or 'alectinib' in s.lower()]);
 for mode in ('landmarks','all'):
  d=drugs.loc[:,drugs.columns.isin(lm)] if mode=='landmarks' else drugs
  for key in sorted(glob.glob(str(tab/'sig[0-9]*.tsv'))):
   if "_drugs_" in key: continue
   ref=pd.read_csv(key,sep='\t',index_col=0).iloc[:,0].dropna(); s,n=align_score(ref,d); q=s['crizotinib']; p=(s<=q).sum()/len(s); print(mode,pathlib.Path(key).stem,'genes',n,'drugs',len(s),'rho',q,'inverse rank',int((s<=q).sum()),'percentile fraction',p,'2-sided descriptive tail',min(1,2*min((s<=q).mean(),(s>=q).mean()))); s.rename('rho').to_csv(tab/(pathlib.Path(key).stem+'_drugs_'+mode+'.tsv'),sep='\t')
  if 'GLS' in crispr.index:
   a,n=align_score(crispr.loc['GLS'],d); b,_=align_score(drugs.loc['crizotinib'].reindex(d.columns),crispr); q=a['crizotinib']; print(mode,'GLS CRISPR vs drug genes',n,'rho',q,'bottom cross-drug rank',int((a<=q).sum()),'/',len(a),'high cross-gene rank',int((b>=q-1e-10).sum()),'/',len(b),'GLS self-coeff CRISPR',crispr.loc['GLS','GLS']); print('gene comparison control',{g:float(b[g]) for g in ['ALK','MET','ROS1','GLS2'] if g in b})
