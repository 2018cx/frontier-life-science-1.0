from meta import *
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
from scipy.stats import ttest_ind
import re
np.set_printoptions(precision=4)
def load(n,gpl=0):
 m=get('GSE'+n);info=pd.DataFrame(index=dict(m)['geo_accession']);info['label']=dict(m)['title']
 for k,v in m:
  if k=='characteristics_ch1':info[next(x for x in v if x).split(': ')[0]]=[x.split(': ')[-1] for x in v]
 if not gpl:return info
 with gzip.open(base/('GSE'+n+'.gz'),'rt') as h:
  for s in h:
   if s.startswith('!series_matrix_table_begin'):break
  a=pd.read_csv(h,sep='\t',index_col=0,comment='!',quoting=0);assert a.columns.tolist()==info.index.tolist()
 if n=='18010':a=np.log2(a.clip(lower=1))
 if n=='67472':
  g=pd.read_table(base/'hgnc.tsv',dtype=str,usecols=['entrez_id','symbol']).dropna().set_index('entrez_id').symbol.to_dict();a.index=[g.get(x.split('_')[0]) for x in a.index]
 else:
  g={}
  for s in gzip.open(base/('GPL'+gpl+'.annot.gz'),'rt'):
   if s.startswith(('!','#','^')):continue
   x=s.rstrip('\n').split('\t');
   if len(x)>2 and x[2] and '/' not in x[2]:g[x[0]]=x[2]
  a.index=[g.get(str(i)) for i in a.index]
 a=a.groupby(level=0).mean().T;print(n,'mapped',a.shape,'med',np.median(a.values));return a,info

def signature():
 a,m=load('19182','6244');pairs=[];D={};print('stimulation example',m.label.iloc[0]);
 for ligand,ind,ctr in [('IL4',[0,3,6],[2,5,8]),('IL13',[1,4,7],[2,5,8]),('IFNg',[11,15,19],[12,16,20])]:
  d=a.iloc[ind].reset_index(drop=True)-a.iloc[ctr].reset_index(drop=True);D[ligand]=d
 s=pd.DataFrame({k:v.mean() for k,v in D.items()});print(s.corr(method='spearman'));s['minimum']=np.minimum(s.IL4,s.IL13);s['maximum']=np.maximum(s.IL4,s.IL13);s['up']=(D['IL4'].min()>0)&(D['IL13'].min()>0);s['down']=(D['IL4'].max()<0)&(D['IL13'].max()<0)
 up=s[s.up].nlargest(40,'minimum').index;down=s[s.down].nsmallest(40,'maximum').index;IFN=s.nlargest(40,'IFNg').index;print('up',list(up));print('down',list(down));
 print('mean log changes',s.loc[up,['IL4','IL13','IFNg']].mean(),s.loc[down,['IL4','IL13','IFNg']].mean());s.to_csv('tables/stimulation.tsv',sep='\t');return dict(shared=(list(up),list(down)),IFNg=(list(IFN),[]))
def scores(a,sets):
 z=(a-a.mean())/a.std();out={};
 for k,(up,down) in sets.items():
  u=z.columns.intersection(up);d=z.columns.intersection(down);y=z[u].mean(axis=1)-(z[d].mean(axis=1) if len(d) else 0);out[k]=(y-y.mean())/y.std();print(k,len(u),len(d),end='; ')
 print();return pd.DataFrame(out)
def regress(y,x,extra=None):
 Z=pd.DataFrame(dict(x=np.asarray(x,dtype=float))); 
 if extra is not None:Z=pd.concat([Z,extra.reset_index(drop=True).astype(float)],axis=1)
 r=sm.OLS(y.values.astype(float),sm.add_constant(Z)).fit(cov_type='HC3',use_t=True);return np.array([r.params.x,*r.conf_int().loc['x'],r.pvalues.x])
def show(key,res):print(key,'b %.4f [%.4f,%.4f] P %.4g'%tuple(res))
def asthma(sets):
 for n,gpl in [('67472','16311'),('4302','570')]:
  a,m=load(n,gpl);e=None
  if n=='4302':
   m=m[m['sample type'].isin(['Healthy control','Asthmatic at baseline'])];a=a.loc[m.index];x=m['sample type'].str.startswith('Asthmatic')
  else:
   x=m['disease state']=='asthma';e=pd.DataFrame(dict(age=m.age.astype(float),sex=(m.gender=='male')))
  print(n,x.value_counts().to_dict());s=scores(a,sets);s['IL4R']=a['IL4R'];s['marker']=a[['POSTN','CLCA1','SERPINB2']].mean(axis=1)
  for k in s:show(n+' '+k,regress(s[k],x,e))
  if n=='67472':
   print(pd.concat([s,m['th2 group']],axis=1).groupby('th2 group').mean());show('within asthma high/low (descriptive)',regress(s.shared[x],m['th2 group'][x]=='high',e.loc[x]));
  s['case']=x;s.to_csv(f'tables/airway{n}.tsv',sep='\t')

def orthology(sets):
 o=pd.read_table(base/'mgi.rpt',dtype=str,usecols=[0,2,3,4]);o=o[~o.duplicated(['DB Class Key','NCBI Taxon ID'],keep=False)];h=o[o['NCBI Taxon ID']=='9606'];mo=o[o['NCBI Taxon ID']=='10090'];mp=h.merge(mo,on='DB Class Key');d=dict(zip(mp.Symbol_x,mp.Symbol_y));return {k:([d[x] for x in u if x in d],[d[x] for x in v if x in d]) for k,(u,v) in sets.items()},mo.set_index('EntrezGene ID').Symbol.to_dict()
def mice(sets):
 M,ids=orthology(sets);a,m=load('18010','1261');y=scores(a,M);R=m.strain.str.contains('R576').astype(int);L=m.strain.str.contains('IL-13tg').astype(int);print(pd.concat([m.strain,y],axis=1).groupby('strain').agg(['size','mean']));
 for k in y:
  show(k+' GxIL13',regress(y[k],R*L,pd.DataFrame({'R':R,'L':L})));show(k+' IL13tg in Q',regress(y[k][R==0],L[R==0]));show(k+' R effect with tg',regress(y[k][L==1],R[L==1]))
 for n,f in [('140900-GPL13112','140900_counts_1'),('282861','282861_counts_mm')]:
  m=load(n);a=pd.read_table(base/('GSE'+f+'.txt.gz'),index_col=0);a.columns=[x.split('.')[2] for x in a.columns];assert a.columns.is_unique
  keys=m.label.str.extract(r'^(\d+)')[0];print(n,'input',a.shape,'kept',len(keys));a=a[keys];a.columns=m.index;print('lib sizes',a.sum().min(),a.sum().max());
  # median ratios over abundant genes
  ref=a.loc[a.min(axis=1)>=10];gm=np.exp(np.log(ref).mean(axis=1));size=ref.divide(gm,axis=0).median();a=np.log2(a/size+1);a.index=[ids.get(str(i)) for i in a.index];a=a.groupby(level=0).mean().T;s=scores(a,M)
  if n.startswith('14'):
   b=m.antibody;batch=keys.str.startswith('901').astype(int);E=pd.DataFrame(dict(batch=batch));tests=[('no Ab','Saline (no HDM)'),('IL4Ra Ab','control hIgG'),('IL4 Ab','control hIgG'),('mIL13Ra2-Fc','control mIgG'),('IL4Ra Ab','IL4 Ab')];print(pd.crosstab(b,batch));
  else:
   b=m.treatment.mask(m.treatment.eq('None'),m.hdm);E=None;tests=[('HDM 19 weeks','Saline'),('anti-IL4Ra+isotype','isotype'),('anti-IL-33+isotype','isotype'),('anti-IL-33+anti-IL4Ra','isotype')];print(pd.crosstab(b,m.hdm))
  print(s.groupby(b).mean());
  for c,d in tests:
   i=b.isin([c,d]);
   for k in s:show(k+' '+c+' vs '+d,regress(s.loc[i,k],b[i]==c,E.loc[i] if E is not None else None))
   if c=='IL4Ra Ab' and d=='control hIgG':print('stratified means',s.loc[i].groupby([batch[i],b[i]]).mean())
  s['arm']=b;s.to_csv('tables/'+n+'_scores.tsv',sep='\t')
if __name__=='__main__':
 sig=signature();asthma(sig);mice(sig)
