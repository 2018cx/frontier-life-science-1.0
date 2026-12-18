import requests,json,pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
# fetch 2025 CCLE ERBB2 profiles already in json
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json'))
def p(k): return pd.DataFrame(j[k]).set_index('sampleId').value
c=p('ccle_broad_2025_log2CNA').rename('l2cna'); t=p('ccle_broad_2025_rna_seq_mrna').rename('tpm')
cl=pd.DataFrame(j['ccle_broad_2025_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
d=cl.join(c).join(t)
b=d[d.ONCOTREE_PRIMARY_DISEASE.fillna('').str.contains('Breast',case=False)]
print('2025 breast n',len(b),'overlap',b[['l2cna','tpm']].dropna().shape[0])
print(b[['CELL_LINE_NAME','l2cna','tpm']].dropna().sort_values('tpm',ascending=False).head(20).to_string())
x=b.dropna(subset=['l2cna','tpm']); print('rho',stats.spearmanr(x.l2cna,x.tpm),'AUC log2CNA>0.8',roc_auc_score(x.l2cna>0.8,x.tpm),'threshold q90',x.tpm.quantile(.9))
# all lineages: distribution of ERBB2 TPM, breast high tail
print('all 2025 overlap',d[['l2cna','tpm']].dropna().shape,'all tpm q',d.tpm.quantile([.5,.9,.95,.99]).to_dict())
