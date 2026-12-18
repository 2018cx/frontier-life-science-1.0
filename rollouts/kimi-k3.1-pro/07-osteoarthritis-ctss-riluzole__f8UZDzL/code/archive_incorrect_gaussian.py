from pathlib import Path
import re, json
import numpy as np
import pandas as pd
from scipy import sparse, stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

out=Path('/app/analysis/results'); out.mkdir(exist_ok=True)
raw='/app/data/geo/GSE114007_raw_counts.xlsx'
normal=pd.read_excel(raw,sheet_name='Normal').set_index('symbol')
oa=pd.read_excel(raw,sheet_name='OA').set_index('symbol')
shared=normal.index
normal=normal.loc[shared,[c for c in normal if c.startswith('Normal_') or c.startswith('normal_')]]
oa=oa.loc[shared,[c for c in oa if c.startswith('OA_') or c.startswith('OA') and c not in ['Average OA','Max']]]
counts=pd.concat([normal,oa],axis=1)
counts=counts.drop(columns=[c for c in counts if c.startswith('Average') or c=='Max'])
assert not counts.index.duplicated().any()
counts=counts[counts.sum(axis=1)>0]
meta=[]
for c in counts:
 meta.append({'id':c,'disease':'OA' if c in oa else 'Control'})
meta=pd.DataFrame(meta).set_index('id')
soft=open('/app/data/geo/GSE114007_family.soft').read()
found=False
for block in soft.split('^SAMPLE = ')[1:]:
 title=re.search(r'!Sample_title = (.*)',block).group(1)
 if title not in counts:continue
 found=True
 chars=dict(re.findall(r'!Sample_characteristics_ch1 = ([^:]+):\s*(.*)',block))
 meta.loc[title,'age']=int(chars['age'])
 meta.loc[title,'sex']=chars['Sex']
 meta.loc[title,'grade']=int(chars['oa grade'])
assert found and meta.notna().all().all()
meta['disease']=meta['disease'].astype('category')
meta['sex']=pd.Categorical(meta.sex,categories=['M','F'])
# Each gene receives an independent library size offset. Model log expected counts =
# log(size factor) + covariates. Restrict tests to >=10 CPM in >=5 samples.
sf=counts.sum(axis=0)/np.exp(np.log(counts.sum(axis=0)).mean())
cpm=counts.div(counts.sum(axis=0),axis=1)*1e6
keep=(cpm>=10).sum(axis=1)>=5
results=[]
for gene in counts.index[keep]:
 y=counts.loc[gene]
 model=smf.glm('y ~ disease + age + sex',data=pd.DataFrame({'y':y,'disease':meta.disease.values,'age':meta.age.values,'sex':meta.sex.values}),offset=np.log(sf)).fit()
 m0=smf.glm('y ~ disease',data=pd.DataFrame({'y':y,'disease':meta.disease.values}),offset=np.log(sf)).fit()
 results.append({'gene':gene,'coef_unadjusted':m0.params['disease[T.OA]'],'p_unadjusted':m0.pvalues['disease[T.OA]'],'coef_age_sex':model.params['disease[T.OA]'],'p_age_sex':model.pvalues['disease[T.OA]']})
res=pd.DataFrame(results).set_index('gene')
for col in ['p_unadjusted','p_age_sex']:res['BH_'+col[2:]]=multipletests(res[col],method='fdr_bh')[1]
res.to_csv(out/'GSE114007_glms.csv')
print('Counts shape',counts.shape,'genes tested',len(res),'metadata',meta.disease.value_counts().to_dict())
print('Age (mean, range) by disease')
print(meta.groupby('disease',observed=True).age.agg(['count','mean','min','max']))
print('Sex/grade',pd.crosstab(meta.disease,meta.sex).to_dict(),pd.crosstab(meta.disease,meta.grade).to_dict())
print(res.loc[['CTSS','MMP13','MMP3','ACAN','COL2A1']].assign(log2FC_unadjusted=lambda x:x.coef_unadjusted/np.log(2),log2FC_age_sex=lambda x:x.coef_age_sex/np.log(2)).to_string())
# CTSS Spearman correlations with selected degradation/phenotypic markers within disease strata.
logcpm=np.log2(cpm+0.5)
markers=['MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5','ACAN','COL2A1','COL1A1','COL10A1','PTH1R','SOX9']
rows=[]
for group in ['OA','Control']:
 ids=meta.index[meta.disease==group]
 for g in markers:
  r,p=stats.spearmanr(logcpm.loc['CTSS',ids],logcpm.loc[g,ids])
  rows.append({'group':group,'gene':g,'rho':r,'p':p})
cor=pd.DataFrame(rows)
cor['BH_p_within_gene']=np.nan
for g in markers:
 sub=cor[cor.gene==g]
 cor.loc[sub.index,'BH_p_within_gene']=multipletests(sub.p,method='fdr_bh')[1]
cor.to_csv(out/'GSE114007_marker_spearman.csv',index=False)
print(cor.to_string(index=False))
# Genome-wide disease-adjusted robustness for comparators
print('CTSS rank by |covariate coefficient|:',int((res.coef_age_sex.abs()>abs(res.loc['CTSS','coef_age_sex'])).sum()+1),'of',len(res))
meta.to_csv(out/'GSE114007_metadata.csv')
