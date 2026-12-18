import numpy as np
import pandas as pd
from scipy import stats
out = '/app/analysis/tables/'
def normalize(counts):
    log = np.log(counts.replace(0, np.nan).astype(float))
    complete = log.notna().all(axis=1)
    factors = np.exp(log.loc[complete].sub(log.loc[complete].mean(axis=1), axis=0).median(axis=0))
    factors /= np.exp(np.log(factors).mean())
    return counts.div(factors, axis=1), factors
sets = [
 ('GSE121105', pd.read_csv(out+'GSE121105_raw_selected_counts.csv',index_col=0), ['Sample_BT474_10T_'+str(i) for i in (1,2,3)], ['Sample_BT474_'+str(i) for i in (1,2,3)]),
 ('GSE158969', pd.read_csv(out+'GSE158969_rounded_RSEM_counts.csv',index_col=0), [f'Herceptin {i}' for i in range(1,11)], [f'Control {i}' for i in range(1,11)])]
for dataset,counts,treated,control in sets:
    counts = counts.loc[counts.sum(axis=1)>=20]
    normalized,factors = normalize(counts)
    print('DATASET',dataset,'N_GENES',len(counts),'SIZE_FACTORS',factors.to_dict())
    log = np.log2(normalized + 1)
    result = pd.DataFrame(index=counts.index)
    result['control_mean_log2'] = log[control].mean(axis=1)
    result['treated_mean_log2'] = log[treated].mean(axis=1)
    result['delta_mean_log2'] = result.treated_mean_log2-result.control_mean_log2
    result['t_stat'] = stats.ttest_ind(log[treated],log[control],axis=1,equal_var=False).statistic
    result['p_nominal_Welch'] = stats.ttest_ind(log[treated],log[control],axis=1,equal_var=False).pvalue
    result['mannwhitney_p'] = stats.mannwhitneyu(normalized[treated],normalized[control],axis=1).pvalue
    result.to_csv(out+dataset+'_Herceptin_vs_Control_normalized_exploratory.tsv',sep='\t')
    print('NOMINAL_P_LT_.05',int((result.p_nominal_Welch<.05).sum()),'RANK_P_LT_.05',int((result.mannwhitney_p<.05).sum()))
    for gene in ['ERBB2','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1','EGFR']:
        if gene in result.index:
            print(gene, result.loc[gene].to_dict(),'normalized_treated',normalized.loc[gene,treated].to_dict(),'normalized_control',normalized.loc[gene,control].to_dict())
