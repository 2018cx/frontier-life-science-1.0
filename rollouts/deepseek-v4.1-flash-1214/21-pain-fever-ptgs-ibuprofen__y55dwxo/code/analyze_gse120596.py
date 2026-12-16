#!/usr/bin/env python3
import gzip,os,re,warnings
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
raw_p='/app/data/raw/geo/GSE120596_counts_unorm.txt.gz'
norm_p='/app/data/raw/geo/GSE120596_counts_norm.txt.gz'
with gzip.open(norm_p,'rt') as f: qc_cols=set(f.readline().rstrip().split('\t')[2:])
df=pd.read_csv(raw_p,sep='\t')
counts=df.set_index('geneSymbol').drop(columns=['geneID'])
counts=counts[[c for c in counts.columns if c in qc_cols]]
# Keep complete baseline/post-surgery_1 pairs
pairs=[]
for group in ['Partial_responder','Full_responder','Placebo']:
    subs=sorted({c.split('.')[1] for c in counts.columns if c.startswith(group+'.')})
    for s in subs:
        b=f'{group}.{s}.baseline'; p=f'{group}.{s}.post-surgery_1'
        if b in counts.columns and p in counts.columns:pairs.append((group,s,b,p))
lib=counts.sum(axis=0)
logcpm=np.log2(counts.div(lib,axis=1)*1e6+1)
base_cols=[x[2] for x in pairs]; post_cols=[x[3] for x in pairs]
groups=np.array([x[0] for x in pairs])
B=logcpm[base_cols].to_numpy(float).T; P=logcpm[post_cols].to_numpy(float).T; D=P-B
# Per-group paired t tests and one-way ANOVA/pairwise Welch tests on response deltas
masks={g:groups==g for g in sorted(set(groups))}
def paired_t(M):
    n=M.shape[0]; mean=M.mean(0); sd=M.std(0,ddof=1); se=sd/np.sqrt(n)
    stat=np.divide(mean,se,out=np.zeros_like(mean),where=se>0); p=2*stats.t.sf(np.abs(stat),df=n-1); p=np.where(se>0,p,1.)
    return mean,stat,p
res=pd.DataFrame({'gene':counts.index,'n_total_pairs':len(pairs)})
for g in ['Full_responder','Partial_responder','Placebo']:
    mean,t,p=paired_t(D[masks[g]])
    res[f'delta_{g}']=mean;res[f'paired_t_{g}']=t;res[f'paired_p_{g}']=p
    res[f'BH_within_{g}']=multipletests(np.nan_to_num(p,nan=1.0),method='fdr_bh')[1]
    res[f'baseline_{g}']=B[masks[g]].mean(0);res[f'post_{g}']=P[masks[g]].mean(0)
F,p_anova=stats.f_oneway(*[D[masks[g]] for g in ['Full_responder','Partial_responder','Placebo']],axis=0)
res['anova_F_group_delta']=F;res['anova_p_group_delta']=p_anova;res['BH_anova_group_delta']=multipletests(np.nan_to_num(p_anova,nan=1.0),method='fdr_bh')[1]
for a,b in [('Full_responder','Partial_responder'),('Full_responder','Placebo'),('Partial_responder','Placebo')]:
    t,p=stats.ttest_ind(D[masks[a]],D[masks[b]],axis=0,equal_var=False)
    res[f'welch_t_{a}_vs_{b}']=t;res[f'welch_p_{a}_vs_{b}']=p;res[f'BH_{a}_vs_{b}']=multipletests(np.nan_to_num(p,nan=1.0),method='fdr_bh')[1]
# Aggregate duplicate symbols for readability? Preserve rows; targeted symbols are unique.
os.makedirs('/app/analysis/tables',exist_ok=True)
res.to_csv('/app/analysis/tables/GSE120596_pbmc_response_results.csv',index=False)
pd.DataFrame(pairs,columns=['group','subject','baseline_col','post1_col']).to_csv('/app/analysis/tables/GSE120596_pairs.csv',index=False)
# Raw and normalized PTGS values per paired sample
out_samples=[]
for g,s,b,p in pairs:
    for gene in ['PTGS1','PTGS2','PTGES','PTGES2','PTGES3','HPGD','AKR1B1','PTGER1','PTGER2','PTGER4']:
        if gene in counts.index:
            out_samples.append({'gene':gene,'group':g,'subject':s,'baseline_raw':counts.loc[gene,b],'post1_raw':counts.loc[gene,p],'baseline_log2cpm':logcpm.loc[gene,b],'post1_log2cpm':logcpm.loc[gene,p],'delta_log2cpm':logcpm.loc[gene,p]-logcpm.loc[gene,b]})
pd.DataFrame(out_samples).to_csv('/app/analysis/tables/GSE120596_target_sample_values.csv',index=False)
sel=res.drop_duplicates('gene').set_index('gene')
genes=['PTGS1','PTGS2','PTGES','PTGES2','PTGES3','HPGD','AKR1B1','PTGER1','PTGER2','PTGER3','PTGER4','PTGFR','PTGIR','TBXA2R','SLCO2A1']
present=[g for g in genes if g in sel.index]
cols=['delta_Full_responder','delta_Partial_responder','delta_Placebo','paired_p_Full_responder','paired_p_Partial_responder','paired_p_Placebo','BH_within_Full_responder','BH_within_Partial_responder','BH_within_Placebo','anova_p_group_delta','BH_anova_group_delta','welch_p_Full_responder_vs_Partial_responder','BH_Full_responder_vs_Partial_responder','welch_p_Full_responder_vs_Placebo','BH_Full_responder_vs_Placebo']
print('counts shape',counts.shape,'pairs',len(pairs),'groups',pd.Series(groups).value_counts().to_dict())
print('library sizes paired',lib[base_cols+post_cols].describe().to_string())
print(sel.loc[present,cols].to_string())
print('FDR<.05 within groups', {g:int((res[f'BH_within_{g}']<.05).sum()) for g in ['Full_responder','Partial_responder','Placebo']})
print('FDR<.05 anova group delta',int((res.BH_anova_group_delta<.05).sum()),'nominal<.05',int((res.anova_p_group_delta<.05).sum()))
print('FDR<.05 Full-vs-Partial',int((res.BH_Full_responder_vs_Partial_responder<.05).sum()),'nominal<.05',int((res.welch_p_Full_responder_vs_Partial_responder<.05).sum()))
print('top ANOVA')
print(res.drop_duplicates('gene')[['gene','delta_Full_responder','delta_Partial_responder','delta_Placebo','anova_F_group_delta','anova_p_group_delta','BH_anova_group_delta']].sort_values('anova_p_group_delta').head(15).to_string(index=False))
