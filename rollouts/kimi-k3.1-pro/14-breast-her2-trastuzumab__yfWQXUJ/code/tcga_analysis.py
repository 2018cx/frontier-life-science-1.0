import pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
D=pd.read_csv('/app/analysis/tables/TCGA_ERBB2_partial.csv').drop_duplicates('sample_id');D['log2TPM']=np.log2(D.ERBB2_tpm+1);t=D[D.sample_type=='Primary Tumor'];n=D[D.sample_type=='Solid Tissue Normal']
print('TCGA valid unique N',D.sample_type.value_counts().to_dict(),'files_with_ERBB2',D.ERBB2_tpm.notna().sum(),'filesize_result',((D.file_size-D.actual_size)==0).all())
print('tumour_normal_descriptive',D.groupby('sample_type').log2TPM.agg(['count','mean','median','std','min','max']))
print('TPM_quantiles',D.groupby('sample_type').ERBB2_tpm.quantile([0,.05,.25,.5,.75,.9,.95,1]).to_string())
print('LOG2TPM_WELCH',stats.ttest_ind(t.log2TPM,n.log2TPM,equal_var=False),'MW',stats.mannwhitneyu(t.log2TPM,n.log2TPM),'AUC',roc_auc_score(D.sample_type=='Primary Tumor',D.log2TPM))
for q in [.9,.95,.99]:
 threshold=n.ERBB2_tpm.quantile(q);h=t.ERBB2_tpm>=threshold;y=t.log2TPM>np.log2(threshold+1);print('threshold_normal_q',q,'TPM',threshold,'tumour_over',h.sum(),h.mean(),'specificity_normal',np.mean(n.ERBB2_tpm<threshold),'false positive',sum(n.ERBB2_tpm>=threshold))
print('N Paired with normals? sample IDs independent UUID no patient barcodes pulled: unpaired.')
D.sort_values(['sample_type','ERBB2_tpm']).to_csv('/app/analysis/tables/TCGA_ERBB2_final_cohort.csv',index=False)
