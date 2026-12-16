import gzip,csv,re,collections
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
D=Path('/app/data'); T=Path('/app/analysis/tables')
markers=['TNIK','COL1A1','COL3A1','POSTN','ACTA2','CTHRC1','FN1','DCN','LUM','PDGFRA','EPCAM','PTPRC','PECAM1']

def reads(path):
 meta={}; first=True; ex={}
 with gzip.open(path,'rt') as f:
  for x in csv.reader(f,delimiter='\t'):
   if not x:continue
   if x[0]=='!Sample_geo_accession': samples=x[1:]; meta['sample']=samples
   if x[0]=='!Sample_title':meta['title']=x[1:]
   if x[0].startswith('!Sample_characteristics_ch1'):
    for i,y in enumerate(x[1:]):
     if ': ' in y:
      a,b=y.split(': ',1); a=a.lower(); meta.setdefault(a,['']*len(x[1:]))[i]=b
   if x[0]=='ID_REF': first=False; assert samples==x[1:];continue
   if not first:
    if x[0].startswith('!'):break
    yield x
 yield pd.DataFrame(meta).set_index('sample')

def gpl(p):
 f=(D/'geo_gpl').open() if p=='GPL14550' else gzip.open(D/(p+'.annot.gz'),'rt'); ann={g:[] for g in markers}; cols=None
 for l in f:
  x=l.rstrip('\n').split('\t');
  if x[0]=='ID':cols=x.index('Gene symbol' if p!='GPL14550' else 'GENE_SYMBOL');continue
  if cols is not None and len(x)>cols and x[cols] in ann:ann[x[cols]].append(x[0]);
 return ann

def analyze(name,p):
 ann=gpl(p); sel={probe:g for g,ps in ann.items() for probe in ps}; ex={}; allq=[]
 for x in reads(D/(name+'.gz')):
  if isinstance(x,pd.DataFrame): m=x;continue
  a=np.array([float(z) if z not in ('','null','NA') else np.nan for z in x[1:]]); allq.append(np.nanmedian(a));
  if x[0] in sel:ex[x[0]]=a
 print('\n',name,'matrix rows',len(allq),'distribution of row medians',np.nanpercentile(allq,[0,10,50,90,100]),'TNIK probes',[x for x in ann['TNIK'] if x in ex]);
 # Both series are on log2-like scales: verify the Agilent scale against raw probe intensity.
 E=pd.DataFrame(ex,index=m.index)
 for g in markers:
  ps=[x for x in ann[g] if x in E];
  if ps:
   z=E[ps].sub(E[ps].mean()); m[g]=z.mean(axis=1); print('probe map',g,ps) if g=='TNIK' else None
 if 'GSE47460' in name:
  m['dx']=np.select([m['ild subtype'].eq('2-UIP/IPF'),m['disease state'].eq('Control'), m['disease state'].str.startswith('Chronic')],['IPF','Control','COPD'], default='OtherILD'); m['fvc']=m['%predicted fvc (pre-bd)']; m['dlco']=m['%predicted dlco']; m['smoke']=m['smoker?'].replace('', 'unrecorded'); m['donor']=m.title.str.extract(r'^(LT\d{6})')[0].fillna(m.title)
 else:
  m['dx']=m['final diagnosis'].replace({'IPF/UIP':'IPF','control':'Control'}); m['sex']=m['gender'];m['fvc']=m['fvc pre-bronchodilator % predicted'];m['dlco']=m['dlco % predicted'];m['smoke']=m['smoking status'];m['donor']=m.index; m['rin']=pd.to_numeric(m.rin,errors='coerce');print('Repository/diagnosis\n',pd.crosstab(m.repository,m.dx))
 for col in ('age','fvc','dlco'):m[col]=pd.to_numeric(m[col],errors='coerce')
 tcols=['age','fvc','dlco']+list(set(markers)&set(m.columns))+(['rin'] if 'rin' in m else [])
 others=['dx','sex','smoke']+(['repository','preservative'] if 'repository' in m else [])
 print('diagnosis counts samples and unique donor labels',m.dx.value_counts().to_dict(),m.donor.nunique());assert (m.groupby('donor').dx.nunique()==1).all();
 for pr in ann['TNIK']:
  if pr in E:m['probe_'+pr]=E[pr];tcols.append('probe_'+pr)
 m['TNIK_z']=(m.TNIK-m.TNIK.mean())/m.TNIK.std();
 m=m.groupby('donor').agg({**{k:'mean' for k in tcols+['TNIK_z']},**{k:'first' for k in others}});
 avail=[g for g in ['COL1A1','COL3A1','POSTN','ACTA2','CTHRC1','FN1'] if g in m];print('ECM score markers',avail); m['ecm']=((m[avail]-m[avail].mean())/m[avail].std()).mean(axis=1);
 m.to_csv(T/(name+'.tsv'),sep='\t');
 def fit(data,form,term,desc):
  mod=smf.ols(form,data).fit(cov_type='HC3'); ci=mod.conf_int().loc[term].tolist(); print(desc,'n',int(mod.nobs),'b,CI,p',*(f'{x:.5g}' for x in [mod.params[term],*ci,mod.pvalues[term]]));return mod.pvalues[term]
 t='C(dx, Treatment(reference="Control"))[T.IPF]'; cov='age + C(sex) + C(smoke)'+(' + C(preservative) + rin' if 'repository' in m else '')
 sub=m[m.dx.isin(['IPF','Control'])].copy();
 for probe in ['TNIK']+[k for k in m if k.startswith('probe_')]:
  sub['y']=sub[probe];fit(sub,'y ~ C(dx, Treatment(reference="Control")) + '+cov,t,probe+' IPF-control');
  if probe=='TNIK': fit(sub,'y ~ C(dx, Treatment(reference="Control"))',t,'TNIK unadjusted IPF-control')
 if 'COPD' in m.dx.unique():
  for dx in ['COPD','OtherILD']:
   fit(m[m.dx.isin(['IPF',dx])],'TNIK ~ C(dx, Treatment(reference="'+dx+'")) + '+cov,'C(dx, Treatment(reference="'+dx+'"))[T.IPF]','TNIK IPF-'+dx)
 ip=m[m.dx=='IPF'].copy();p=[]
 for y in ['fvc','dlco','ecm']:
  q=ip[['TNIK',y]].dropna(); print('within IPF Spearman:',y,len(q),spearmanr(q.TNIK,q[y]));
  p.append(fit(ip,f'{y} ~ TNIK_z + '+cov,'TNIK_z','within-IPF '+y+' per TNIK SD'))
 print('Holm for three within-IPF outcomes:',multipletests(p,method='holm')[1]);
 return m

if __name__=='__main__':
 a=analyze('GSE47460-GPL14550','GPL14550'); b=analyze('GSE47460-GPL6480','GPL6480'); c=analyze('GSE32537','GPL6244');print('GSE47460 cross-platform donor IDs overlap',len(a.index.intersection(b.index)))
