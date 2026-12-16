import json,re,numpy as np,pandas as pd
from scipy.stats import spearmanr,kruskal
p='/app/analysis/gtex/'
expr=json.load(open(p+'Heart_Left_Ventricle_expression.json'))['data'][0]
meta=[x for x in json.load(open(p+'Heart_Left_Ventricle_samples.json'))['data'] if x.get('dataType')=='RNASEQ']
meta=sorted(meta,key=lambda x:x['sampleId'])
vals=np.array(expr['data'],float)
assert len(vals)==len(meta),(len(vals),len(meta))
D=pd.DataFrame({'sample':[x['sampleId'] for x in meta],'subject':[x['subjectId'] for x in meta],'age_bracket':[x['ageBracket'] for x in meta],'sex':[x['sex'] for x in meta],'tpm':vals})
D['age_mid']=D.age_bracket.str.extract(r'(\d+)').astype(float)+4.5
D.to_csv('/app/analysis/gtex_ttr_heart_lv_samples.tsv',sep='\t',index=False)
print('n',len(D),'subjects',D.subject.nunique(),'age brackets',D.age_bracket.value_counts().sort_index().to_dict())
print('TPM median',np.median(vals),'IQR',np.quantile(vals,[.25,.75]),'mean',vals.mean(),'zero',int((vals==0).sum()))
print('Spearman age vs TPM',spearmanr(D.age_mid,D.tpm))
groups=[g.tpm.values for _,g in D.groupby('age_bracket') if len(g)]
print('Kruskal age groups',kruskal(*groups))
print(D.groupby('age_bracket').tpm.agg(['count','median','mean']).to_string())
# simple rank by sex-adjusted OLS residual isn't meaningful; report stratified medians
print('by sex',D.groupby('sex').tpm.agg(['count','median','mean']).to_string())
