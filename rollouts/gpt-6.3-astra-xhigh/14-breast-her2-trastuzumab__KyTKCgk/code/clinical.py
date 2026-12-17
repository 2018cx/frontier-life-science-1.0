from pathlib import Path
import gzip,csv,os,numpy as np,pandas as pd,scipy.stats as st,statsmodels.formula.api as smf
from statsmodels.stats.proportion import confint_proportions_2indep as ci2
os.chdir(Path(__file__).resolve().parent)
rng=np.random.default_rng(12)
cycle='MKI67 PCNA MCM2 MCM4 MCM6 CDC20 CCNB1 CDK1 AURKA TOP2A BIRC5 UBE2C'.split()
epit='EPCAM KRT8 KRT18 KRT19'.split();house='RPLP0 PPIA TBP GUSB HPRT1'.split();immune='PTPRC CD3D CD8A NKG7 GZMB'.split();genes=set(cycle+epit+house+immune+['ERBB2','GRB7','ESR1','EGFR'])
def geo(code,platform):
 rows=[];protocol=[]
 with gzip.open('raw/GSE'+str(code)+'.gz','rt') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):break
   if line.startswith('!Sample_'):
    row=next(csv.reader([line],delimiter='\t'))
    if row[0].startswith('!Sample_characteristics'):rows.append(row[1:])
    if row[0]=='!Sample_title': titles=row[1:]
    if row[0]=='!Sample_geo_accession': ids=row[1:]
   if line.startswith('!Series_overall_design'):protocol.append(line)
  Path('out/GSE'+str(code)+'_design.txt').write_text(''.join(protocol))
  meta=pd.DataFrame([dict(l.split(': ',1) for l in row if ': ' in l) for row in zip(*rows)],index=ids);meta['label']=titles
  expr=pd.read_csv(f,sep='\t',index_col=0,comment='!',low_memory=False); assert expr.columns.tolist()==ids and meta.index.is_unique
 ann={}
 with gzip.open(next(Path('raw').glob('GPL'+str(platform)+'*.gz')),'rt',errors='replace') as f:
  for line in f:
   if line.startswith('ID\t'):break
  for l in f:
   if l.startswith('!'):break
   items=l.rstrip('\n').split('\t');sym=items[11 if platform==14951 else 2]
   if sym in genes and items[0] in expr.index and not items[0].endswith('_x_at'):ann[items[0]]=sym
 x=expr.loc[list(ann)].T.astype(float);print(code,'samples',len(meta),'ERBB2 probes',[k for k in ann if ann[k]=='ERBB2'],'missing',genes-set(ann.values()),'NA',x.isna().sum().sum())
 if platform==14951: x=np.log2(x.clip(lower=1))
 if platform==6480:x=x*np.log2(10)
 if platform==570:x=x-x.median()
 x=x.T.rename(index=ann).groupby(level=0).median().T
 for name,panel in [('cycle',cycle),('epit',epit),('immune',immune),('house',house)]:x[name]=x[x.columns.intersection(panel)].mean(axis=1)
 x['cycle_adj']=x.cycle-x.epit
 a=meta.join(x);a.to_csv('out/GSE'+str(code)+'.tsv',sep='\t');return a
def effect(t,name):
 e=t[t.H==1].Y;c=t[t.H==0].Y;counts=[int(e.sum()),len(e),int(c.sum()),len(c)];print(name,counts,'RD',e.mean()-c.mean(),'CI',ci2(*counts,method='newcomb'),'RR',e.mean()/c.mean() if c.mean()>0 else None,'fisher',st.fisher_exact([[e.sum(),len(e)-e.sum()],[c.sum(),len(c)-c.sum()]]))
def interact(t,name):
 t=t.copy(); t['Z']=(t.ERBB2-t.ERBB2.mean())/t.ERBB2.std();print(name,'n',len(t),'arm balance ERBB2',t.groupby('H').ERBB2.agg(['mean','std']).round(2).to_dict())
 for k,x in t.groupby(t.Z>=t.Z.median()):effect(x,name+' ERBB2 high='+str(k))
 for formula in ['Y ~ H*Z','Y ~ H*Z + ESR1 + cycle']:
  fit=smf.ols(formula,t).fit(cov_type='HC3');print(formula,'RD change/SD,CI,p',fit.params['H:Z'],fit.conf_int().loc['H:Z'].values,fit.pvalues['H:Z'])
 fit=smf.logit('Y ~ H*Z',t).fit(disp=0);print('logit interaction OR/SD,CI,p',np.exp(fit.params['H:Z']),np.exp(fit.conf_int().loc['H:Z'].values),fit.pvalues['H:Z'])
 return t

def trial():
 a=geo(50948,570); assert not a[['centerid','patid']].duplicated().any();print(pd.crosstab(a.arm,a.pcr));assert a.pcr.isin(['RD','pCR']).all()
 print(a.groupby('arm').ERBB2.agg(['median','mean','std'])); print('H vs - RNA',st.mannwhitneyu(a[a.her2=='HER2+'].ERBB2,a[a.her2=='HER2-'].ERBB2))
 b=a[a.her2=='HER2+'].copy();b['H']=b.treatment.str.contains('Trastuzumab').astype(int);assert (b.H==(b.arm=='HER2+ CT H')).all();b['Y']=(b.pcr=='pCR').astype(int)
 b['ER']=(b.er=='ER+').astype(int);b['age']=b.age.astype(int);b['purity']=b.percentage_tumor_cells.astype(float)
 print('baseline',b.groupby('H')[['ER','age','purity','cycle']].mean());effect(b,'GSE50948');interact(b,'GSE50948')
 fit=smf.ols('Y ~ H + ER + age + purity + cycle + ERBB2',b).fit(cov_type='HC3');print('adjusted RD,CI,p',fit.params['H'],fit.conf_int().loc['H'].values,fit.pvalues['H'])
 q=b[['her2.ct','bgus.ct']].astype(float);q=q[(q>0).all(axis=1)&(q<50).all(axis=1)];c=b.loc[q.index].copy();c['ERBB2']=q['bgus.ct']-q['her2.ct'];print('Ct vs array',st.spearmanr(c.ERBB2,b.loc[q.index,'ERBB2']));interact(c,'qPCR')
 a=geo(66305,570);print(pd.crosstab(a['arm description'],a['pcr (1=yes)']));b=a[a['arm description'].str.contains('lapatinib')].copy();b['H']=b['arm description'].str.contains('trastuzumab').astype(int);b['Y']=b['pcr (1=yes)'].astype(int); effect(b,'GSE66305 add H');interact(b,'GSE66305')
def paired(d,label):
 d=d.dropna();print(label,'N',len(d),'declines',sum(d<0),'increases',sum(d>0),'median',np.round(d.median(),4),'bootCI',np.round(np.quantile(np.median(rng.choice(d,(10000,len(d))),axis=1),[.025,.975]),4),'signed rank p %.4g'%st.wilcoxon(d).pvalue,'sign p %.4g'%st.binomtest(sum(d<0),sum(d!=0)).pvalue)
def mono():
 a=geo(114082,14951);fields=['clinical dimension','ki67 %','cycle','epit','cycle_adj','ERBB2','MKI67','house','immune'];p=a.set_index(['patient id','time'])[fields].apply(pd.to_numeric,errors='coerce');diff=p.xs('Post',level=1)-p.xs('Pre',level=1);diff.to_csv('out/single_changes.tsv',sep='\t');
 for k in fields:paired(diff[k],k)
 print('Ki67 and cycle changes',diff[['ki67 %','cycle']].corr('spearman'));print('clinical and cycle changes',diff[['clinical dimension','cycle']].corr('spearman'))
 print('baseline vs change',p.loc[(slice(None),'Pre'),'ERBB2'].droplevel(1).corr(diff.cycle,method='spearman'))
def runin():
 a=geo(130786,6480);b=geo(130787,6480);cols=['treatment group','drug response','ERBB2','cycle','epit','immune','house','cycle_adj','MKI67'];idx=lambda x:x.label.str.extract(r'(\d+)B BrTuB07',expand=False)
 for x in (a,b):x.index=idx(x);assert x.index.is_unique and x.index.notna().all()
 assert (a.loc[b.index,'treatment group']==b['treatment group']).all();print(pd.crosstab(a['treatment group'],a['drug response']));print(pd.crosstab(b['treatment group'],b['drug response']))
 c=a[a['treatment group']!='TCH'].copy();c['H']=(c['treatment group']=='TCHTy').astype(int);c['Y']=(c['drug response']=='PCR').astype(int);effect(c,'B07 add H');interact(c,'B07')
 for arm,x in b[cols].groupby('treatment group'):
  print('run-in',arm);print('baseline ERBB2 vs cycle change',st.spearmanr(a.loc[x.index,'ERBB2'],x.cycle));
  for k in cols[2:]:paired(x[k],k)
 for k in ['cycle','cycle_adj','ERBB2','immune']:
  print('add H effect on',k,st.mannwhitneyu(b[b['treatment group']=='TCHTy'][k],b[b['treatment group']=='TCTy'][k]))
if __name__=='__main__':trial();runin();mono()
