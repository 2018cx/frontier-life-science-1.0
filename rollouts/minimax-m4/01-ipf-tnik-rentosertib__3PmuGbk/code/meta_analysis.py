#!/usr/bin/env python3
"""Exploratory random-effects summaries across independent GEO cohorts.

Effects are log2 expression differences. DerSimonian-Laird random effects are used.
Cohorts are assumed independent by GEO accession; public metadata do not permit
cross-cohort patient deduplication. Repeated samples within a cohort were already
collapsed or modeled before this step.
"""
import json,math
import numpy as np
import pandas as pd
from scipy import stats
TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
rna=pd.read_csv(f'{TAB}/rnaseq_analysis_summary.tsv',sep='\t')
mic=pd.read_csv(f'{TAB}/microarray_analysis_summary.tsv',sep='\t')
g272=json.load(open(f'{LOG}/GSE272972_analysis_summary.json'))

def se_from_ci(row):
    return (row.ci95_high-row.ci95_low)/(2*stats.t.ppf(.975,row.df))
def rna_row(label): return rna[rna.label==label].iloc[0]
def mic_row(dataset,probe,contrast): return mic[(mic.dataset==dataset)&(mic.probe==probe)&(mic.contrast==contrast)].iloc[0]

def dl(rows):
    y=np.array([r['effect'] for r in rows],float); v=np.array([r['se']**2 for r in rows],float); k=len(y)
    w=1/v; fixed=(w*y).sum()/w.sum(); Q=(w*(y-fixed)**2).sum(); df=k-1
    c=w.sum()-(w**2).sum()/w.sum(); tau=max(0,(Q-df)/c) if k>1 else 0
    wr=1/(v+tau); re=(wr*y).sum()/wr.sum(); se=math.sqrt(1/wr.sum()); z=re/se; p=2*stats.norm.sf(abs(z))
    I2=max(0,(Q-df)/Q)*100 if Q>0 and k>1 else 0
    pred=stats.t.ppf(.975,k-2)*math.sqrt(tau+se**2) if k>2 else float('nan')
    return dict(k=k,random_effect=re,se=se,ci95_low=re-1.96*se,ci95_high=re+1.96*se,z=z,p=p,Q=Q,Q_p=stats.chi2.sf(Q,df) if k>1 else float('nan'),I2_percent=I2,tau2=tau,prediction_low=re-pred if k>2 else float('nan'),prediction_high=re+pred if k>2 else float('nan'))

def add(rows,dataset,contrast,effect,se,scale):
    rows.append(dict(dataset=dataset,contrast=contrast,effect=effect,se=se,scale=scale))

# Whole-lung IPF versus control: one prespecified contrast per cohort.
bulk=[]
x=rna_row('GSE92592_IPF_vs_Control'); add(bulk,'GSE92592','IPF_vs_Control',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
x=mic_row('GSE53845','A_24_P350576','IPF_vs_Control'); add(bulk,'GSE53845','IPF_vs_Control',x.difference,se_from_ci(x),'log2 intensity')
x=mic_row('GSE24206','211828_s_at','IPF_vs_healthy'); add(bulk,'GSE24206','IPF_vs_healthy',x.difference,se_from_ci(x),'patient-mean log2 RMA')
x=rna_row('GSE124685_donor_mean_IPF_vs_Control'); add(bulk,'GSE124685','IPF_vs_Control',x.log2_difference,se_from_ci(x),'donor-mean log2(FPKM+1)')
x=rna_row('GSE83717_FFPE_IPF_vs_Control'); add(bulk,'GSE83717','IPF_vs_Control',x.log2_difference,se_from_ci(x),'log2(FPKM+1)')
x=rna_row('GSE199949_lung_peripheral_IPF_vs_Control'); add(bulk,'GSE199949','peripheral_IPF_vs_Control',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
x=rna_row('GSE99621_donor_pseudobulk_IPF_scar_vs_HC'); add(bulk,'GSE99621','scarred_IPF_vs_Control',x.log2FoldChange,x.lfcSE,'donor pseudobulk DESeq2 log2FC')

# Primary fibroblast IPF/fibrosis versus control: one contrast per cohort.
fib=[]
x=rna_row('GSE301181_fibroblast_IPF_vs_Control'); add(fib,'GSE301181','IPF_vs_Control',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
x=rna_row('GSE185492_fibroblast_basal_IPF_vs_Control'); add(fib,'GSE185492','basal_IPF_vs_Control',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
x=mic_row('GSE44723','211828_s_at','fibrosis_vs_normal'); add(fib,'GSE44723','fibrosis_vs_normal',x.difference,se_from_ci(x),'log2 RMA')
x=mic_row('GSE71351','ILMN_1687442','IPF_vs_normal'); add(fib,'GSE71351','IPF_vs_normal',x.difference,se_from_ci(x),'log2 intensity')

# Severity proxies: advanced/explant, peripheral, scarred, rapid, or fibrotic-area contrasts.
sev=[]
x=mic_row('GSE24206','211828_s_at','advanced_vs_early_IPF'); add(sev,'GSE24206','advanced_vs_early',x.difference,se_from_ci(x),'patient-mean log2 RMA')
x=mic_row('GSE53845','A_24_P350576','IPF_transplant_vs_biopsy'); add(sev,'GSE53845','transplant_vs_biopsy',x.difference,se_from_ci(x),'log2 intensity')
x=rna_row('GSE199949_IPF_peripheral_vs_central_paired'); add(sev,'GSE199949','peripheral_vs_central',x.log2FoldChange,x.lfcSE,'paired DESeq2 log2FC')
x=rna_row('GSE99621_donor_pseudobulk_IPF_scar_vs_normal_paired'); add(sev,'GSE99621','scarred_vs_normal',x.log2FoldChange,x.lfcSE,'paired donor-pseudobulk DESeq2 log2FC')
x=mic_row('GSE44723','211828_s_at','fibrosis_rapid_vs_slow'); add(sev,'GSE44723','rapid_vs_slow',x.difference,se_from_ci(x),'log2 RMA')
x=mic_row('GSE71351','ILMN_1687442','IPF_rapid_vs_slow'); add(sev,'GSE71351','rapid_vs_slow',x.difference,se_from_ci(x),'log2 intensity')
x=mic_row('GSE209929','A_24_P350576','fibrotic_vs_nonfibrotic_area'); add(sev,'GSE209929','fibrotic_vs_nonfibrotic_area',x.difference,se_from_ci(x),'paired log2 intensity')

# TGF-beta perturbation: all available perturbation cohorts; time and donor context differ.
tgf=[]
x=rna_row('GSE102674_TGFb1_vs_No_treatment'); add(tgf,'GSE102674','24h_TGFb_vs_vehicle',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
x=rna_row('GSE178518_TGFb_vs_Media_vehicle'); add(tgf,'GSE178518','24h_TGFb_vs_media',x.log2FoldChange,x.lfcSE,'DESeq2 log2FC')
add(tgf,'GSE272972','24h_TGFb_vs_control',g272['log2FoldChange'],g272['lfcSE'],'DESeq2 log2FC')
x=mic_row('GSE1724','32680_at','TGFbeta_vs_medium_all_donors'); add(tgf,'GSE1724','4h_TGFb_vs_medium',x.difference,se_from_ci(x),'paired log2 intensity')

out=[]; detail=[]
for name,rows in [('whole_lung_IPF_vs_control',bulk),('primary_fibroblast_IPF_or_fibrosis_vs_control',fib),('fibrosis_severity_proxy',sev),('TGFbeta_perturbation',tgf)]:
    d=pd.DataFrame(rows); d.insert(0,'analysis',name); detail.append(d)
    out.append(dict(analysis=name,**dl(rows)))
sens=[]
for name,rows in [
    ('whole_lung_leave_out_GSE199949',[r for r in bulk if r['dataset']!='GSE199949']),
    ('whole_lung_leave_out_GSE53845',[r for r in bulk if r['dataset']!='GSE53845']),
    ('explicit_IPF_fibroblast_only',[r for r in fib if r['dataset']!='GSE44723']),
    ('severity_exclude_n3_GSE209929',[r for r in sev if r['dataset']!='GSE209929']),
    ('TGFbeta_24h_only',[r for r in tgf if r['dataset']!='GSE1724'])]:
    sens.append(dict(analysis=name,**dl(rows)))
pd.concat(detail,ignore_index=True).to_csv(f'{TAB}/meta_analysis_inputs.tsv',sep='\t',index=False)
pd.DataFrame(out).to_csv(f'{TAB}/meta_analysis_results.tsv',sep='\t',index=False)
pd.DataFrame(sens).to_csv(f'{TAB}/meta_analysis_sensitivity.tsv',sep='\t',index=False)
print(pd.concat(detail,ignore_index=True).to_string(index=False)); print('\nRANDOM EFFECTS'); print(pd.DataFrame(out).to_string(index=False)); print('\nSENSITIVITY'); print(pd.DataFrame(sens).to_string(index=False))
