import json,pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json'))
def df(k,n): return pd.DataFrame(j[k]).set_index('sampleId').value.rename(n)
cl=pd.DataFrame(j['ccle_broad_2019_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
d=cl[['CANCER_TYPE','CANCER_TYPE_DETAILED','LINEAGE','LINEAGE_SUBTYPE','SUBTYPE','DEPMAPID','NAME']].join(df('ccle_broad_2019_cna','cna')).join(df('ccle_broad_2019_rna_seq_mrna','mrna')).join(df('ccle_broad_2019_protein_quantification','prot'))
b=d[d.LINEAGE=='breast'].copy().dropna(subset=['cna','mrna'])
print('Breast CCLE 2019 n with CNA+mRNA:',len(b),'CNA:',b.cna.value_counts().to_dict())
print('CNA vs mRNA medians:'); print(b.groupby('cna').mrna.agg(['count','median','mean']).to_string())
print('Spearman',stats.spearmanr(b.cna,b.mrna),'AUC ERBB2 amp cna=2',roc_auc_score(b.cna==2,b.mrna))
# expected high mRNA = cancer lineages use z>2 or TPM top quartile
med=b.mrna.median(); tab=pd.crosstab(b.cna==2,b.mrna>med); print('2x2 amp x mRNA>median',tab.to_string(),'Fisher',stats.fisher_exact(tab))
print('\nAll breast cell lines:'); print(b[['NAME','CANCER_TYPE_DETAILED','LINEAGE_SUBTYPE','cna','mrna']].sort_values('mrna',ascending=False).to_string())
# Protein subset
bp=d[d.LINEAGE=='breast'].dropna(subset=['prot','mrna']).copy(); bp['prot_z']=(bp.prot-bp.prot.mean())/bp.prot.std()
print('\nBreast protein n',len(bp)); print(bp[['NAME','cna','mrna','prot','prot_z']].dropna(subset=['cna']).sort_values('prot',ascending=False).head(30).to_string())
print('corr mrna-prot breast',stats.spearmanr(bp.mrna,bp.prot,nan_policy='omit'))
# all-lineage protein / cna spearman
x=d.dropna(subset=['prot','mrna']); print('\nAll lineage mrna vs protein',len(x),stats.spearmanr(x.mrna,x.prot))
