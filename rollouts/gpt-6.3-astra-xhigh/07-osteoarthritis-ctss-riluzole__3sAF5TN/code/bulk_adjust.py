from pathlib import Path
import re,gzip
import numpy as np,pandas as pd,statsmodels.formula.api as smf
from scipy.stats import spearmanr
R=Path(__file__).resolve().parent;D=R/'data';O=R/'results'
text=gzip.open(D/'GSE114007_family.soft.gz','rt').read();rows=[]
for s in text.split('^SAMPLE = ')[1:]:
 def pick(key):return re.search(re.escape(key)+r'([^\n]+)',s)[1].strip()
 rows.append([pick('!Sample_title = '),int(pick('age: ')),pick('Sex: '),int(pick('oa grade: ')),pick('!Sample_platform_id = ')])
t=pd.DataFrame(rows,columns=['sample','age','sex','grade','platform']).set_index('sample');t['OA']=(t.grade==4).astype(int)
x=pd.concat(pd.read_excel(D/'GSE114007_raw_counts.xlsx',sheet_name=None,index_col=0).values(),axis=1).loc[:,t.index];print(x.shape,'missing entries',x.isna().sum().sum());print(t.groupby(['platform','OA']).age.agg(['size','min','median','max']));print(t.groupby('OA').age.agg(['size','min','median','max']))
cat=['MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5'];immune=['PTPRC','LST1','TYROBP','AIF1','FCER1G'];cart=['ACAN','COL2A1','COMP','SOX9'];norm=pd.DataFrame()
for platform,ss in t.groupby('platform'):
 a=x[ss.index];valid=a.loc[a.min(axis=1)>0];sf=valid.div(np.exp(np.log(valid).mean(1)),axis=0).median();sf/=np.exp(np.log(sf).mean());norm=pd.concat([norm,np.log2(a.div(sf,axis=1)+.5)],axis=1)
t=t.join(norm.loc[['CTSS','MMP13','ADAMTS5']].T);print('CTSS raw range',x.loc['CTSS'].min(),x.loc['CTSS'].max());
for name,panel in [('immune',immune),('cat',cat),('cart',cart)]: t[name]=norm.loc[panel].mean(0)
t.to_csv(O/'bulk_samples.csv');
for target in ['CTSS','MMP13','ADAMTS5']:
 for design in ['OA+C(platform)','OA+C(platform)+age+C(sex)','OA+C(platform)+age+C(sex)+immune']:
  fit=smf.ols(target+'~'+design,t).fit(cov_type='HC3',use_t=True);print(target,design,'OA beta',round(fit.params.OA,4),'CI',fit.conf_int().loc['OA'].round(4).values,'p',round(fit.pvalues.OA,5))
for design in ['OA+C(platform)','OA+C(platform)+age+C(sex)','OA+C(platform)+age+C(sex)+immune']:
 for marker in ['cat','MMP13','ADAMTS5','cart','immune']:
  if marker in design:continue
  fit=smf.ols('CTSS~'+marker+'+'+design,t).fit(cov_type='HC3',use_t=True);print(design,marker,'beta',round(fit.params[marker],4),'CI',fit.conf_int().loc[marker].round(4).values,'p',round(fit.pvalues[marker],5))
for oa,ss in t.groupby('OA'):
 print('within OA=',oa,'Spearman correlations by platform:')
 for p,g in ss.groupby('platform'):print(p,g[['CTSS','cat','MMP13','ADAMTS5','cart','immune']].corr(method='spearman').CTSS.round(3).to_dict())
