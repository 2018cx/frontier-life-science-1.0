import json,pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
print('=== TCGA-BRCA ===')
j=json.load(open('/app/data/cbioportal_erbb2_tcga.json'))
def pr(k): return pd.DataFrame(j[k]).set_index('sampleId').value
cl=pd.DataFrame(j['clinical_gdc']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
g=pd.DataFrame({'cna':pr('brca_tcga_gdc_cna'),'tpm':pr('brca_tcga_gdc_mrna_seq_tpm'),'z':pr('brca_tcga_gdc_mrna_seq_tpm_Zscores')}).loc[cl.index]
g['sample_type']=cl.SAMPLE_TYPE; g=g[g.sample_type=='Primary Tumor']
print('primary tumors n',len(g),'CNA available',g.cna.notna().sum())
print(g.groupby('cna').tpm.agg(['count','median']).to_string())
print('Spearman CNA-TPM',stats.spearmanr(g.dropna(subset=['cna','tpm']).cna,g.dropna(subset=['cna','tpm']).tpm))
print('AUC amp cna2',roc_auc_score(g.dropna(subset=['cna','tpm']).cna==2,g.dropna(subset=['cna','tpm']).tpm))
x=g.dropna(subset=['cna']); tab=[[((x.cna==2)&(x.z>1)).sum(),((x.cna==2)&(x.z<=1)).sum()],[((x.cna!=2)&(x.z>1)).sum(),((x.cna!=2)&(x.z<=1)).sum()]]; print('Fishers z>1 cna2 vs rest',stats.fisher_exact(tab),tab)
pan=pd.DataFrame({'gistic':pr('brca_tcga_pan_can_atlas_2018_gistic'),'rppa':pr('brca_tcga_pan_can_atlas_2018_rppa'),'ms':pr('brca_tcga_pan_can_atlas_2018_protein_quantification'),'mrna':pr('brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna')}).reindex(cl.index)
for a,b in [('gistic','rppa'),('gistic','mrna'),('gistic','ms'),('mrna','rppa')]:
 q=pan[[a,b]].dropna(); print(a,b,'n',len(q),'rho',stats.spearmanr(q[a],q[b]))
print('RPPA gistic2 vs rest',pan.dropna(subset=['gistic','rppa']).groupby('gistic').rppa.agg(['count','median']).to_string())
print('MS gistic2 vs rest',pan.dropna(subset=['gistic','ms']).groupby('gistic').ms.agg(['count','median']).to_string())

print('\n=== CCLE breast ===')
j=json.load(open('/app/data/cbioportal_ccle_erbb2.json'))
cl=pd.DataFrame(j['ccle_broad_2019_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
def cp(k): return pd.DataFrame(j[k]).set_index('sampleId').value
cc=pd.DataFrame({'cna':cp('ccle_broad_2019_cna'),'mrna':cp('ccle_broad_2019_rna_seq_mrna'),'prot':cp('ccle_broad_2019_protein_quantification')}).reindex(cl.index)
cc['lineage']=cl.LINEAGE; b=cc[(cc.lineage=='breast')&cc.cna.notna()&cc.mrna.notna()]
print('breast n',len(b),b.cna.value_counts().sort_index().to_dict())
print(b.groupby('cna').mrna.agg(['count','median']).to_string())
print('rho cna-mrna',stats.spearmanr(b.cna,b.mrna),'AUC amp',roc_auc_score(b.cna==2,b.mrna))
bp=cc[(cc.lineage=='breast')].dropna(subset=['mrna','prot']); print('breast mrna-protein',len(bp),stats.spearmanr(bp.mrna,bp.prot))
print('\n=== GTEx breast ERBB2 ===')
gt=json.load(open('/app/data/gtex_erbb2_gene_expression.json'))['data']
br=[x for x in gt if x['tissueSiteDetailId']=='Breast_Mammary_Tissue'][0]['data']
allv=[v for x in gt for v in x['data']]
print('breast n',len(br),'median',np.median(br),'95%',np.quantile(br,.95),'max',max(br),'all tissues n',len(allv),'median',np.median(allv),'99%',np.quantile(allv,.99),'all max',max(allv))
