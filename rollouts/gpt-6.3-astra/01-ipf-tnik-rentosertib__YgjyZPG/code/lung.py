import pandas as pd,numpy as np,gzip,csv,itertools
from scipy import stats as s
import statsmodels.formula.api as sm
from statsmodels.stats.multitest import multipletests
rows=[]
for r in csv.reader(gzip.open('150910.gz','rt'),delimiter='\t'):
 if not r:continue
 if r[0]=='!Sample_title':names=r[1:]
 if r[0]=='!Sample_characteristics_ch1':rows.append(r[1:])
d=pd.DataFrame([dict(x.split(': ',1) for x in r) for r in zip(*rows)],index=names).replace('NA',np.nan);x=pd.read_csv('counts.gz',index_col=0);print('unmatched',set(d.index)-set(x.columns),set(x.columns)-set(d.index));print(pd.crosstab(d.batch,d.diagnosis));print(pd.crosstab(d.institution,d.diagnosis));print(pd.crosstab(d['sample type'],d.diagnosis))
x=x[d.index.intersection(x.columns)];g=x.loc[(x>0).all(axis=1)];sf=g.div(np.exp(np.log(g).mean(axis=1)),axis=0).median();print('size factors',len(g),sf.min(),sf.max());d=d.join(np.log2(x.loc[['TNIK','COL3A1','ACTA2','POSTN','DCN','PTPRC','PECAM1','EPCAM','FN1','LUM']].div(sf)+.5).T);d['age']=pd.to_numeric(d.age);d['cpm']=np.log2(x.loc['TNIK']/x.sum()*1e6+.1);d.to_csv('150910.csv')
def fit(d,formula,var='case'):
 m=sm.ols(formula,d).fit(cov_type='HC3',use_t=True);return '%d %.3f [%.3f, %.3f] p=%.4g'%(m.nobs,m.params[var],*m.conf_int().loc[var],m.pvalues[var])
ps=[];prev=set()
for f in ['47460.14550','47460.6480','32537','150910','53845','110147','24206']:
 d=pd.read_csv(f+'.csv',index_col=0,na_values=['--','?']);cov='';print('\n',f)
 if f.startswith('474'):
  d['case']=np.select([d['ild subtype']=='2-UIP/IPF',d['disease state']=='Control'],[1,0],default=np.nan);d['sex']=d.Sex;d['smoke']=d['smoker?'];cov='age+C(sex)+C(smoke)';d['FVC']=d['%predicted fvc (pre-bd)'];d['DLCO']=d['%predicted dlco']
 if f=='32537':
  d['case']=d['final diagnosis'].map({'IPF/UIP':1,'control':0});d['sex']=d.gender;d['smoke']=d['smoking status'];cov='age+C(sex)+C(smoke)';d['FVC']=d['fvc pre-bronchodilator % predicted'];d['DLCO']=d['dlco % predicted']
 if f=='150910':d['case']=d.diagnosis.map({'ipf':1,'control':0});cov='age+C(Sex)+C(ever_smoked)+C(plate)'
 if f=='53845':d['case']=d.diagnosis.map({'IPF':1,'control':0})
 if f=='110147':d['case']=d['disease state'].map({'Idiopathic pulmonary fibrosis':1,'Normal control':0})
 if f=='24206':
  d['case']=(d.phenotype!='healthy').astype(int);d['adv']=d.phenotype.str.startswith('advanced').astype(int);d=d.groupby(d.title.str.extract(r'(\d+)$')[0]).mean(numeric_only=True);print('advanced',d.groupby(['case','adv']).TNIK.agg(['size','mean']),fit(d[d.case==1],'TNIK~adv','adv'))
 d=d.dropna(subset=['case','TNIK']).copy();print(d.groupby('case').TNIK.agg(['size','mean']));print('raw',fit(d,'TNIK~case'),'collagen',fit(d,'COL3A1~case'))
 if cov:print('adj',fit(d,'TNIK~case+'+cov),'composition',fit(d,'TNIK~case+'+cov+'+PTPRC+PECAM1+EPCAM+DCN'))
 if f=='150910':print('cpm',fit(d,'cpm~case+'+cov));print('batch',fit(d,'TNIK~case+age+C(Sex)+C(ever_smoked)+C(batch)'))
 if f in ('53845','24206'):
  for k in d.filter(regex='^P[0-9A_]').columns:print(k,fit(d,k+'~case'))
 if 'FVC' in d:
  ids=d.title.str[:8];print('dup',ids.duplicated().sum(),'overlap',ids.isin(prev).sum());new=d[~ids.isin(prev)];prev.update(ids)
  if len(new)<len(d):print('disjoint',new.case.value_counts().to_dict(),fit(new,'TNIK~case'))
  for k in ['FVC','DLCO']:
   z=d[d.case==1].dropna(subset=[k]).copy();z[k]=pd.to_numeric(z[k]);rho,p=s.spearmanr(z.TNIK,z[k]);ps.append(p);print(k,len(z),z[k].min(),z[k].max(),rho,p,fit(z,k+'~TNIK+'+cov,'TNIK'),'COL3A1',s.spearmanr(z.COL3A1,z[k]))
print('Holm',multipletests(ps,method='holm')[1])
