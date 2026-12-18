import json,pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
j=json.load(open('/app/data/cbioportal_erbb2_tcga.json'))
def prof(k): return pd.DataFrame(j[k]).set_index('sampleId').value.rename('v')
cl=pd.DataFrame(j['clinical_gdc']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
g=pd.DataFrame(index=cl.index); g['sample_type']=cl.SAMPLE_TYPE
for k,short in [('brca_tcga_gdc_cna','gdc_cna'),('brca_tcga_gdc_mrna_seq_tpm','gdc_tpm'),('brca_tcga_gdc_mrna_seq_tpm_Zscores','gdc_z'),
 ('brca_tcga_pan_can_atlas_2018_gistic','pan_gistic'),('brca_tcga_pan_can_atlas_2018_log2CNA','pan_log2'),('brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna','pan_mrna'),('brca_tcga_pan_can_atlas_2018_rppa','pan_rppa'),('brca_tcga_pan_can_atlas_2018_rppa_Zscores','pan_rppa_z'),('brca_tcga_pan_can_atlas_2018_protein_quantification','pan_ms')]: g[short]=prof(k)
print('GDC joined samples:',g.shape); print('Primary tumor:',(g.sample_type=='Primary Tumor').sum())
p=g[g.sample_type=='Primary Tumor'].copy()
print('\nGDC Primary tumor ERBB2 GISTIC counts:'); print(p.gdc_cna.value_counts(dropna=False).sort_index().to_string())
for val in [-1,0,1,2]:
 x=p[p.gdc_cna==val]
 if len(x): print(f'cna={val}: n={len(x)}, tpm median={x.gdc_tpm.median():.1f}, mean={x.gdc_tpm.mean():.1f}, IQR={x.gdc_tpm.quantile(.25):.1f}-{x.gdc_tpm.quantile(.75):.1f}, z median={x.gdc_z.median():.2f}')
ct=pd.crosstab(p.gdc_cna,p.gdc_z>1); print('\nGISTIC x mRNA z>1 (primary tumors):'); print(ct.to_string())
x=p.dropna(subset=['gdc_cna']).copy(); tab=[[((x.gdc_cna==2)&(x.gdc_z>1)).sum(),((x.gdc_cna==2)&(x.gdc_z<=1)).sum()],[((x.gdc_cna!=2)&(x.gdc_z>1)).sum(),((x.gdc_cna!=2)&(x.gdc_z<=1)).sum()]]; print('Fisher amp vs rest, z>1:',stats.fisher_exact(tab),tab)
a=p.dropna(subset=['gdc_cna','gdc_tpm']).copy(); a['amp']=a.gdc_cna==2; med=a.gdc_tpm.median(); tab2=[[((a.amp)&(a.gdc_tpm>med)).sum(),((a.amp)&(a.gdc_tpm<=med)).sum()],[((~a.amp)&(a.gdc_tpm>med)).sum(),((~a.amp)&(a.gdc_tpm<=med)).sum()]]; print('Fisher amp x above median mRNA:',stats.fisher_exact(tab2),tab2,'median',med)
print('AUC cna=2 from TPM:',roc_auc_score(a.amp,a.gdc_tpm))
# Pan
pan=pd.DataFrame(index=cl.index)
for k,short in [('brca_tcga_pan_can_atlas_2018_gistic','gistic'),('brca_tcga_pan_can_atlas_2018_log2CNA','log2'),('brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna','mrna'),('brca_tcga_pan_can_atlas_2018_rppa','rppa'),('brca_tcga_pan_can_atlas_2018_rppa_Zscores','rppa_z'),('brca_tcga_pan_can_atlas_2018_protein_quantification','ms')]: pan[short]=prof(k)
print('\nPan missingness:',pan.notna().sum().to_dict(),'n=',len(pan)); print('Pan GISTIC counts:'); print(pan.gistic.value_counts(dropna=False).sort_index().to_string())
for val in [-1,0,1,2]:
 x=pan[pan.gistic==val]
 if len(x): print(f'gistic={val}: n={len(x)}, mrna med={x.mrna.median():.0f}, rppa med={x.rppa.median():.2f}, rppa_z med={x.rppa_z.median():.2f}, ms med={x.ms.median():.2f} (ms n={x.ms.notna().sum()})')
print('\nPan Spearman correlations:')
for a1,b1 in [('gistic','mrna'),('gistic','rppa'),('gistic','rppa_z'),('gistic','ms'),('mrna','rppa'),('mrna','ms'),('rppa','ms')]:
 x=pan[[a1,b1]].dropna(); rho,pval=stats.spearmanr(x[a1],x[b1]); print(f'{a1} vs {b1}: n={len(x)} rho={rho:.3f} p={pval:.2e}')
# cross-platform GDC tpm vs pan rppa
x=g[['gdc_tpm','pan_rppa','pan_ms','gdc_cna','pan_gistic']].dropna(subset=['gdc_tpm','pan_rppa']); print('GDC TPM vs Pan RPPA',len(x),stats.spearmanr(x.gdc_tpm,x.pan_rppa))
# Quartiles RPPA by GISTIC
print('\nRPPA by GISTIC'); print(pan.groupby('gistic').rppa.agg(['count','median','mean']).to_string())
print('\nMS by GISTIC'); print(pan.groupby('gistic').ms.agg(['count','median','mean']).to_string())
