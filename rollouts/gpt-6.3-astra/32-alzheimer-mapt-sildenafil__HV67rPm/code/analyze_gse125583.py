import gzip,glob,re,os
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
f='/app/data/raw/GSE125583.txt.gz'
lines=gzip.open(f,'rt').read().splitlines()
get=lambda prefix: next(x.split('\t')[1:] for x in lines if x.startswith(prefix))
sids=get('!Series_sample_id')[0].strip('"').split()
fields=['!Sample_characteristics_ch1','!Sample_characteristics_ch1','!Sample_characteristics_ch1','!Sample_characteristics_ch1','!Sample_characteristics_ch1','!Sample_characteristics_ch1']
# collect repeated characteristics lines in order
char=[x.split('\t')[1:] for x in lines if x.startswith('!Sample_characteristics_ch1')]
def val(c,key):
 for i,x in enumerate(c):
  x=x.strip('"')
  if x.lower().startswith(key.lower()+':'): return x.split(':',1)[1].strip()
 return ''
meta=[]
for i,s in enumerate(sids):
 c=[row[i] for row in char]
 meta.append({'gsm':s,'diagnosis':val(c,'diagnosis'),'age':float(val(c,'age')) if val(c,'age') not in ('','NA') else np.nan,'sex':val(c,'Sex'),'braak':val(c,'braak.score')})
m=pd.DataFrame(meta); m['ad']=(m.diagnosis=='Alzheimer\'s disease').astype(int); m['braak_num']=m.braak.map({'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6})
# load expression values, Entrez identifiers
ex=[]
for sid in sids:
 p=glob.glob('/app/data/raw/counts/'+sid+'_*')[0]
 d=pd.read_csv(p,sep='\t',comment='#').set_index('ID_REF')
 ex.append(d['VALUE'].rename(sid))
e=pd.concat(ex,axis=1).T
e.columns=e.columns.astype(str)
m=m.set_index('gsm').loc[sids]
cols={'MAPT':'4137','PDE5A':'8654','NEFL':'4747','NEFM':'4741','NEFH':'4744','UCHL1':'7345','GFAP':'2670','C1QA':'712','AIF1':'199'}
res=[]
for gene,eid in cols.items():
 y=np.log2(e[eid].astype(float)+0.1).rename('y')
 dat=m.join(y)
 fit=smf.ols('y ~ ad + age + C(sex)',data=dat).fit()
 res.append((gene,float(fit.params.get('ad',np.nan)),float(fit.pvalues.get('ad',np.nan)),float(dat.loc[dat.ad==1,'y'].mean()),float(dat.loc[dat.ad==0,'y'].mean())))
# Braak ordinal, evaluate all samples and among AD only, adjusted age/sex
with open('/app/analysis/gse125583_results.txt','w') as out:
 out.write(f'n={len(m)} AD={int(m.ad.sum())} control={int((1-m.ad).sum())}; Braak observed={m.braak_num.notna().sum()}\n')
 out.write('gene\tAD_coef_log2\tp\tAD_mean_log2\tcontrol_mean_log2\n')
 for r in res: out.write('\t'.join(map(str,r))+'\n')
 y=np.log2(e['4137'].astype(float)+.1).rename('y'); d=m.join(y).dropna(subset=['braak_num'])
 fit=smf.ols('y ~ braak_num + age + C(sex)',data=d).fit()
 out.write(f"\nMAPT~Braak+age+sex all: n={len(d)} beta={fit.params['braak_num']:.5f}, p={fit.pvalues['braak_num']:.5g}, r={stats.pearsonr(d.braak_num,d.y).statistic:.4f}\n")
 d=d[d.ad==1]; fit=smf.ols('y ~ braak_num + age + C(sex)',data=d).fit()
 out.write(f"MAPT~Braak+age+sex AD only: n={len(d)} beta={fit.params['braak_num']:.5f}, p={fit.pvalues['braak_num']:.5g}, r={stats.pearsonr(d.braak_num,d.y).statistic:.4f}\n")
print(open('/app/analysis/gse125583_results.txt').read())
