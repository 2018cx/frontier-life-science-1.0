import json,pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json'))
def df(k,n): return pd.DataFrame(j[k]).set_index('sampleId').value.rename(n)
c=df('ccle_broad_2019_cna','cna'); r=df('ccle_broad_2019_rna_seq_mrna','mrna'); z=df('ccle_broad_2019_rna_seq_mrna_median_all_sample_Zscores','z'); p=df('ccle_broad_2019_protein_quantification','prot'); pz=df('ccle_broad_2019_protein_quantification_zscores','prot_z')
cl=pd.DataFrame(j['ccle_broad_2019_clinical']); cl=cl.pivot(index='sampleId',columns='clinicalAttributeId',values='value')
d=cl[['CANCER_TYPE','CANCER_TYPE_DETAILED','LINEAGE_SUBTYPE','LINEAGE','SUBTYPE','DEPMAPID','NAME']].join(c).join(r).join(z).join(p).join(pz)
print('CCLE 2019 n',len(d),'overlap cna+mrna',d[['cna','mrna']].dropna().shape[0],'cna+prot',d[['cna','prot']].dropna().shape[0],'mrna+prot',d[['mrna','prot']].dropna().shape[0])
print('\nCancer types breast-like:',d[d.CANCER_TYPE_DETAILED.fillna('').str.contains('Breast|Breast|Carcinoma',case=False)].head(60).to_string())
print('\nLINEAGE values top'); print(d.LINEAGE.value_counts().to_string())
breast=d[(d.CANCER_TYPE_DETAILED.fillna('').str.contains('Breast',case=False)) | (d.LINEAGE.fillna('').str.contains('Breast',case=False))]
print('\nBreast n',len(breast),'cna counts',breast.cna.value_counts(dropna=False).to_dict())
print(breast[['CANCER_TYPE_DETAILED','LINEAGE_SUBTYPE','SUBTYPE','cna','mrna','z','prot','prot_z','NAME']].sort_values('mrna',ascending=False).head(20).to_string())
print('\nAll CCLE CNA counts',d.cna.value_counts(dropna=False).sort_index().to_string())
x=d.dropna(subset=['cna','mrna']); print('\nCNA vs mRNA medians'); print(x.groupby('cna').mrna.agg(['count','median','mean']).to_string()); print('Spearman cna-mrna',stats.spearmanr(x.cna,x.mrna),'AUC cna>=1',roc_auc_score(x.cna>=1,x.mrna))
print('\nCNA vs protein');
if d.prot.notna().any():
 x=d.dropna(subset=['cna','prot']); print(x.groupby('cna').prot.agg(['count','median','mean']).to_string()); print('Spearman cna-prot',stats.spearmanr(x.cna,x.prot))
# identify which proteins are which: check protein value may actually HER2? Endpoint returned Entrez 2064 but perhaps antibody-level using gene mapping; print sample tests
# breast only stats cna>=1 vs rest
b=breast.dropna(subset=['cna','mrna']); print('\nBreast CNA>=1 vs rest mRNA',stats.ranksums(b.loc[b.cna>=1,'mrna'],b.loc[b.cna<1,'mrna']))
# 2025
c2=df('ccle_broad_2025_log2CNA','log2cna'); r2=df('ccle_broad_2025_rna_seq_mrna','tpm')
cl2=pd.DataFrame(j['ccle_broad_2025_clinical']); cl2=cl2.pivot(index='sampleId',columns='clinicalAttributeId',values='value')
print('\n2025 attrs',cl2.columns.tolist()[:30])
print('2025 n',len(cl2),'overlap',pd.concat([c2,r2],axis=1).dropna().shape[0])
print('samples breastish',cl2[cl2.apply(lambda col: col.astype(str).str.contains('breast',case=False)).any(axis=1)].shape[0])
print(cl2[cl2.apply(lambda col: col.astype(str).str.contains('breast',case=False)).any(axis=1)][['CELL_LINE_NAME','CANCER_TYPE','CANCER_TYPE_DETAILED','ONCOTREE_CODE']].head().to_string())
