import csv,gzip,re
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import ttest_ind,spearmanr
import statsmodels.formula.api as smf
from bulk import reads,gpl
D=Path('/app/data');T=Path('/app/analysis/tables')
def reg(d,f,term):
 mod=smf.ols(f,d,eval_env=-1).fit(cov_type='HC3');print(term,'n',int(mod.nobs),*[round(v,6) for v in [mod.params[term],*mod.conf_int().loc[term],mod.pvalues[term]]]);
def metadata(name):return next(x for x in reads(D/(name+'.matrix.gz')) if isinstance(x,pd.DataFrame))
name='GSE199152'; m=metadata(name).reset_index().set_index('title'); C=pd.read_table(D/(name+'.counts.gz'),index_col='GeneID'); C=C.filter(regex='_GeneCount$'); C.columns=C.columns.str.replace('_GeneCount','',regex=False); assert set(C.columns)==set(m.index); print(name,m.diagnosis.value_counts().to_dict(), 'TNIK rows',sum(C.index=='TNIK')); m['tnik']=np.log2(1e6*C.loc['TNIK']/C.sum()+.5);m['dx']=m.diagnosis;m.to_csv(T/(name+'.tsv'),sep='\t');reg(m,'tnik~C(dx)','C(dx)[T.IPF_UIP]'); reg(m,'tnik~C(dx,Treatment(reference="RA-UIP"))','C(dx, Treatment(reference="RA-UIP"))[T.IPF_UIP]');
name='GSE53845'; rs={}; probes=gpl('GPL6480')['TNIK'];
for x in reads(D/(name+'.matrix.gz')):
 if isinstance(x,pd.DataFrame):m=x
 elif x[0] in probes:rs[x[0]]=np.array([float(v) if v not in ('','null','NA') else np.nan for v in x[1:]]);
print(name,m.source.value_counts().to_dict())
for p,values in rs.items():
 print('TNIK probe',p,'range',np.nanmin(values),np.nanmax(values));m['tnik']=values;m['dx']=m.diagnosis;
 reg(m,'tnik~C(dx)+C(gender)','C(dx)[T.control]');reg(m[m.dx=='IPF'],'tnik~C(source)+C(gender)','C(source)[T.transplant]');
 m[p]=values
m.to_csv(T/(name+'.tsv'),sep='\t');
name='GSE150910'; p=D/(name+'.counts.gz');
if p.exists() and p.stat().st_size==8117424:
 m=metadata(name).reset_index().set_index('title'); C=pd.read_csv(p,index_col=0); print(name,'columns',C.shape,'first row',C.iloc[0,:5].to_list(),'matched titles',len(m.index.intersection(C.columns)), 'TNIK rows',sum(C.index=='TNIK'));
 C=C.select_dtypes(include='number'); m=m.loc[m.index.intersection(C.columns)].copy(); m['dx']=m.diagnosis; m['age']=pd.to_numeric(m.age,errors='coerce'); m['race']=m[[k for k in m if k.startswith('race')][0]]; m['tnik']=np.log2(1e6*C.loc['TNIK']/C.sum()+.5); print(m.groupby(['dx','institution']).size());m.to_csv(T/(name+'.tsv'),sep='\t');cov='age + C(sex) + C(ever_smoked) + C(race)';reg(m,'tnik~C(dx)+'+cov,'C(dx)[T.ipf]');reg(m,'tnik~C(dx,Treatment(reference="control"))+'+cov,'C(dx, Treatment(reference="control"))[T.ipf]');
if p.exists() and p.stat().st_size==8117424:
 m=m[m.dx!='chp'].rename(columns={'sample type':'source'}); # Batch and CHP are confounded; never use CHP as an adjusted replication control here.
 m['inst']=m.institution.where(m.institution.isin(['LTRC','PT','UCSF']),'other'); m['batch2']=m.batch.where(m.batch!='2020-12-19','other');
 for tag,z in [('all',m),('no LTRC',m.query('institution != "LTRC"')),('LTRC only',m.query('institution == "LTRC"'))]:
  print('GSE150910 robustness',tag);reg(z,'tnik~C(dx)+age+C(sex)+C(ever_smoked)+C(race)+C(batch2)+C(inst)+C(source)','C(dx)[T.ipf]');
for name,platform in [('GSE24206','GPL570'),('GSE10667','GPL4133')]:
 probes=[]; f=D/(platform+'_full');
 for l in f.open():
  z=l.rstrip('\n').split('\t');
  if z[0]=='ID': ix=z.index('Gene Symbol' if platform=='GPL570' else 'GENE_SYMBOL');
  if 'TNIK' in z and z[ix]=='TNIK':probes.append(z[0]);
 rs={}
 for x in reads(D/(name+'.matrix.gz')):
  if isinstance(x,pd.DataFrame):m=x
  elif x[0] in probes:rs[x[0]]=np.array([float(v) if v not in ('','null','NA') else np.nan for v in x[1:]]);
 if name=='GSE24206':
  m['dx']=m.phenotype.str.split().str[0];m['id']=m.dx+m.title.str.extract(r'(\d+)$')[0];
 else:
  m['dx']=m.title.str.split(',').str[0];m['id']=m.index
 print(name,'donor counts',m.groupby('dx').id.nunique().to_dict(),'matched probes',probes)
 for pr,v in rs.items():
  m['tnik']=v; z=m.groupby(['dx','id']).tnik.mean().reset_index();print(pr,'range',np.nanmin(v),np.nanmax(v));
  if name=='GSE24206':
   reg(z,'tnik~C(dx,Treatment(reference="healthy"))','C(dx, Treatment(reference="healthy"))[T.early]');reg(z[z.dx!='healthy'],'tnik~C(dx,Treatment(reference="early"))','C(dx, Treatment(reference="early"))[T.advanced]');
  else:
   if np.nanmedian(v)>30:z['tnik']=np.log2(z.tnik.where(z.tnik>0))
   reg(z[z.dx!='AEx'],'tnik~C(dx,Treatment(reference="control"))','C(dx, Treatment(reference="control"))[T.UIP]'); reg(z[z.dx!='control'],'tnik~C(dx,Treatment(reference="UIP"))','C(dx, Treatment(reference="UIP"))[T.AEx]');
  m[pr]=v
 m.to_csv(T/(name+'.tsv'),sep='\t');
