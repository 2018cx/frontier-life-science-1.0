import json,pandas as pd,numpy as np
j=json.load(open('/app/data/cbioportal_erbb2_tcga.json'))
for k,v in j.items():
 print(k,len(v), type(v[0]).__name__ if v else None)
 if k.startswith('clinical'):
  df=pd.DataFrame(v); print(df.clinicalAttributeId.value_counts().head(20).to_string())
# make per sample for gdc
cl=pd.DataFrame(j['clinical_gdc'])
cl_p=cl.pivot(index='sampleId',columns='clinicalAttributeId',values='value')
print('\nGDC sample types',cl_p['SAMPLE_TYPE'].value_counts(dropna=False).to_string())
for k in ['brca_tcga_gdc_cna','brca_tcga_gdc_mrna_seq_tpm','brca_tcga_gdc_mrna_seq_tpm_Zscores']:
 df=pd.DataFrame(j[k]); print('\n',k,df.value.describe().to_string(), df.value.min(),df.value.max())
# join tumor only and summarize
cna=pd.DataFrame(j['brca_tcga_gdc_cna']).set_index('sampleId').value.rename('cna')
tpm=pd.DataFrame(j['brca_tcga_gdc_mrna_seq_tpm']).set_index('sampleId').value.rename('tpm')
zs=pd.DataFrame(j['brca_tcga_gdc_mrna_seq_tpm_Zscores']).set_index('sampleId').value.rename('zscore')
d=cl_p[['SAMPLE_TYPE']].join(cna).join(tpm).join(zs)
print('\njoined',d.shape,d['SAMPLE_TYPE'].value_counts().to_string())
print(pd.crosstab(d.SAMPLE_TYPE,d.cna,dropna=False).to_string())
print('\nTumor cna tpm n by cna')
print(d[d.SAMPLE_TYPE=='Primary Tumor'].groupby('cna').tpm.agg(['count','median','mean']).to_string())
# PanCan
cl2=pd.DataFrame(j['clinical_pan']); cl2p=cl2.pivot(index='sampleId',columns='clinicalAttributeId',values='value')
print('\nPAN clinical sample types')
if 'SAMPLE_TYPE' in cl2p: print(cl2p.SAMPLE_TYPE.value_counts(dropna=False).to_string())
print('attributes',cl2p.columns.tolist())
for k in ['brca_tcga_pan_can_atlas_2018_rppa','brca_tcga_pan_can_atlas_2018_rppa_Zscores','brca_tcga_pan_can_atlas_2018_protein_quantification','brca_tcga_pan_can_atlas_2018_gistic','brca_tcga_pan_can_atlas_2018_log2CNA','brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna']:
 df=pd.DataFrame(j[k]); print('\n',k,df.value.describe().to_string())
print('\nPAN subtypes'); print(cl2p.SUBTYPE.value_counts(dropna=False).to_string())
pan=cl2p.join(pd.DataFrame(j['brca_tcga_pan_can_atlas_2018_rppa']).set_index('sampleId').value.rename('rppa')).join(pd.DataFrame(j['brca_tcga_pan_can_atlas_2018_gistic']).set_index('sampleId').value.rename('gistic')).join(pd.DataFrame(j['brca_tcga_pan_can_atlas_2018_protein_quantification']).set_index('sampleId').value.rename('ms')).join(pd.DataFrame(j['brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna']).set_index('sampleId').value.rename('mrna'))
print('\nRPPA by SUBTYPE'); print(pan.groupby('SUBTYPE').rppa.agg(['count','median','mean']).to_string())
print('\nMS by SUBTYPE'); print(pan.groupby('SUBTYPE').ms.agg(['count','median','mean']).to_string())
print('\nSpearman RPPA vs mRNA, CNA'); print(pan[['rppa','gistic','mrna','ms']].corr(method='spearman').to_string())
