from pathlib import Path
import csv,gzip,io,itertools,re
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
root=Path('/app'); raw=root/'data/raw'; tables=root/'analysis/tables'
matgenes=['MMP3','MMP13','ADAMTS4','ADAMTS5']; stable=['RPLP0','PPIA','TBP']; matrix=['ACAN','COL2A1','SOX9']; immune=['PTPRC','LST1','TYROBP','FCER1G','CD68']; lys=['CTSB','CTSK','CTSL']; genes=['CTSS']+matgenes+stable+matrix+immune+lys+['COL1A1','IL6','CXCL8','HLA-DRA']
def tsummary(v):
 v=pd.Series(v).dropna(); n=len(v)
 return dict(n=n,diff=v.mean(),lo=stats.t.interval(.95,n-1,loc=v.mean(),scale=stats.sem(v))[0],hi=stats.t.interval(.95,n-1,loc=v.mean(),scale=stats.sem(v))[1],n_positive=int((v>0).sum()),p=stats.ttest_1samp(v,0).pvalue,p_sign=stats.binomtest(int((v>0).sum()),int((v!=0).sum())).pvalue)
def series(i):
 meta={}
 with gzip.open(raw/f'{i}_series_matrix.txt.gz','rt') as f:
  for ln in f:
   if ln.startswith('!Sample_'):
    k,*vv=next(csv.reader([ln],delimiter='\t')); meta.setdefault(k,[]).append(vv)
   if ln.startswith('!series_matrix_table_begin'):break
  x=pd.read_csv(io.StringIO(f.read().split('!series_matrix_table_end')[0]),sep='\t',index_col=0)
 return x,meta

def platform(i):
 with gzip.open(raw/f'{i}.annot.gz','rt') as f:
  for ln in f:
   if ln.startswith('ID\t'):break
  return pd.read_csv(f,sep='\t',names=ln.strip().split('\t'),usecols=['ID','Gene symbol'],index_col=0,low_memory=False)
def getprobes(x,annot):return {g:x.loc[annot.index[annot['Gene symbol'].eq(g)].intersection(x.index)] for g in genes}
def associate(ct, expr, blocks=None):
 if blocks is not None:
  ct=ct-ct.groupby(blocks).transform('mean'); expr=expr-expr.groupby(blocks).transform('mean')
 for g in matgenes+matrix+immune:
  if g in expr and expr[g].nunique()>1:
   q=stats.spearmanr(ct,expr[g]);print(g,round(q.statistic,3),round(q.pvalue,5) if blocks is None else '',end='; ')
 print()

sheets=[pd.read_csv(raw/f'GSE114007_{k}_normalized.counts.txt.gz',sep='\t',index_col=0).iloc[:,:-2] for k in ['normal','OA']]
x=pd.concat(sheets,axis=1).T; print('GSE114007', [y.shape for y in sheets], 'duplicate symbols',x.columns.duplicated().sum()); x=x.loc[:,~x.columns.duplicated(keep=False)].copy()
meta=pd.read_csv(raw/'GSE114007_samples.txt',sep=' = ',engine='python',header=None); titles=[]; proj={}
for k,v in meta.itertuples(index=False,name=None):
 if k=='!Sample_title':title=v;proj[title]={}
 if k=='!Sample_characteristics_ch1':
  z,val=v.split(': ',1);proj[title][z.lower()]=val
m=pd.DataFrame(proj).T; m.index=m.index.str.lower(); m=m.reindex(x.index.str.lower()).set_axis(x.index);print('missing metadata',m.isna().sum().to_dict()); print(m.groupby(m.index.str.lower().str.startswith('oa')).agg({'age':['min','max'],'sex':'value_counts'}) if False else '')
x=x.join(m); x['age']=pd.to_numeric(x['age']);x['oa']=x.index.str.lower().str.startswith('oa').astype(int); x['batch']=np.where(x.index.str.contains('_Cart_'),'Cart','numbered'); print(x.groupby(['oa','batch']).age.agg(['count','min','median','max'])); print(x.groupby(['oa','batch']).CTSS.agg(['mean','std']));
for formula in ['CTSS ~ oa','CTSS ~ oa+C(batch)','CTSS ~ oa+age+C(sex)+C(batch)']:
 model=smf.ols(formula,x).fit(cov_type='HC3',use_t=True);print(formula,'n',model.nobs,'coef',model.params['oa'],'CI',model.conf_int().loc['oa'].tolist(),'p',model.pvalues['oa'])
for i,grp in x.groupby('oa'):print('GSE114007 correlations within',i);associate(grp.CTSS,grp)
x[['oa','batch','age','sex']+[g for g in genes if g in x]].to_csv(tables/'GSE114007.tsv',sep='\t')

x,m=series('GSE57218'); a=getprobes(x,platform('GPL6947')); print('GSE57218',x.shape,{k:v.index.tolist() for k,v in a.items()}); pp=pd.Series(m['!Sample_title'][0],index=x.columns).str.extract(r'cartilage_RAAK_(\d+)_(\w+)'); pp.columns=['donor','location'];print('locations',pp.location.value_counts().to_dict());
rows=[]; diff={}
for g,dd in a.items():
 for k,row in dd.iterrows():
  v=pp.assign(v=row).pivot(index='donor',columns='location',values='v'); z=(v.OA-v.Preserved).dropna(); diff[g,k]=z; rows.append(dict(gene=g,probe=k,**tsummary(z)))
test=pd.DataFrame(rows);test.to_csv(tables/'GSE57218_pairs.tsv',sep='\t',index=False);print(test.to_string(index=False,float_format='%.4g'))
allpair=pd.DataFrame(diff);allpair.to_csv(tables/'GSE57218_donor_deltas.tsv',sep='\t');
print('GSE57218 lesion-minus-preserved delta correlations by probe:'); pc=[]
for ct in a['CTSS'].index:
 for g in matgenes+matrix+immune+lys:
  for k in a[g].index:
   t=stats.spearmanr(allpair['CTSS',ct],allpair[g,k],nan_policy='omit');pc.append(dict(ctss=ct,gene=g,probe=k,rho=t.statistic,p=t.pvalue))
if pc:
 df=pd.DataFrame(pc);df['q']=multipletests(df.p,method='fdr_bh')[1];df.to_csv(tables/'GSE57218_delta_correlations.tsv',sep='\t',index=False);print(df.to_string(index=False,float_format='%.4g'))

for nm in ['GSE104782']:
 x=pd.read_csv(raw/f'{nm}_allcells_UMI_count.txt.gz',sep='\t',index_col=0);print(nm,'raw shape',x.shape,'genes', [g for g in genes if g in x.index]);print('index sample',x.index[:10].to_list());
 m=pd.read_excel(raw/f'{nm}_Table_Cell_quality_information_and_clustering_information.xlsx').set_index('Cell').dropna(subset=['Cluster']);m['donor']=m.index.str.split('_').str[0]; assert m.index.isin(x.columns).all(); m['lib']=x[m.index].sum(axis=0); x=x.reindex(genes)[m.index].T; m=m.rename(columns={'Cluster':'celltype'}).join(x); m['sample']=m['donor']; m['ID']=m['donor']; m['trait']='OA';m['group']='OA'
 from scstats import analyze
 analyze(m,nm)

x,m=series('GSE96653'); a=getprobes(x,platform('GPL10558')); print('GSE96653 sample titles',m['!Sample_title'][0]); print('GSE96653 processing',m['!Sample_data_processing'][0][0]); rows=[]
for gene,dd in a.items():
 for k,v in dd.iterrows():
  vals=np.log2(v); z=vals.iloc[3:]; u=vals.iloc[:3]; p=stats.ttest_ind(z,u,equal_var=False); diff=z.mean()-u.mean();
  rows.append(dict(gene=gene,probe=k,values=v.tolist(),log2diff=diff,p=p.pvalue,lo=p.confidence_interval().low,hi=p.confidence_interval().high,exact_p=stats.permutation_test((z,u),lambda a,b:np.mean(a)-np.mean(b),n_resamples=np.inf).pvalue))
test=pd.DataFrame(rows);test.to_csv(tables/'GSE96653_perturbation.tsv',sep='\t',index=False);print(test[test.gene.eq('CTSS')].to_string(index=False)); print('raw intensity quantiles',x.stack().quantile([.01,.5,.99]).to_dict())
