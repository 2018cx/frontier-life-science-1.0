#!/usr/bin/env python3
"""Recalculate F312del workbook effects from raw, non-formula cells."""
from openpyxl import load_workbook
from pathlib import Path
import json, math, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.oneway import anova_oneway

ROOT=Path('/app/analysis')
WB=ROOT/'jci.insight.148841.sdd1.xlsx'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
wb=load_workbook(WB,data_only=False,read_only=False)

def raw(ws,coord):
    v=ws[coord].value
    if isinstance(v,str) and v.startswith('='):
        raise ValueError(f'Formula cell excluded: {ws.title}!{coord}')
    if v is None: return np.nan
    return float(v)

def rowvals(ws,row,start,end):
    return np.array([raw(ws,f'{chr(64+c)}{row}') for c in range(start,end+1)],float)

def desc(x):
    x=np.asarray(x,float); x=x[~np.isnan(x)]
    return dict(n=int(len(x)),mean=float(x.mean()),sd=float(x.std(ddof=1)) if len(x)>1 else None,
                sem=float(x.std(ddof=1)/np.sqrt(len(x))) if len(x)>1 else None,
                median=float(np.median(x)),q1=float(np.quantile(x,.25)),q3=float(np.quantile(x,.75)),
                min=float(x.min()),max=float(x.max()))

def welch(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); a=a[~np.isnan(a)]; b=b[~np.isnan(b)]
    res=stats.ttest_ind(a,b,equal_var=False)
    ci=res.confidence_interval(confidence_level=.95)
    ma,mb=a.mean(),b.mean()
    return dict(mean_a=float(ma),mean_b=float(mb),diff_a_minus_b=float(ma-mb),
                ci95_low=float(ci.low),ci95_high=float(ci.high),t=float(res.statistic),df=float(res.df),p=float(res.pvalue),
                ratio_a_over_b=float(ma/mb) if mb!=0 else None)

def student(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    res=stats.ttest_ind(a,b,equal_var=True)
    return dict(t=float(res.statistic),df=float(res.df),p=float(res.pvalue))

def holm(ps):
    ps=np.asarray(ps,float)
    return multipletests(ps,method='holm')[1]

# ---------- Figure 2: donor-level Delta Isc ----------
ws=wb['Source Data for Figure 2']
fig2={
 'F312del/F508del':rowvals(ws,7,2,2).tolist()+rowvals(ws,8,2,2).tolist()+rowvals(ws,9,2,2).tolist(),
 'F508del/WT':rowvals(ws,7,4,4).tolist()+rowvals(ws,8,4,4).tolist()+rowvals(ws,9,4,4).tolist(),
 'WT/WT':[raw(ws,f'F{r}') for r in range(7,19)],
}
fig2_rows=[]
for g,x in fig2.items(): fig2_rows.append({'group':g,**desc(x)})
pd.DataFrame(fig2_rows).to_csv(OUT/'figure2_donor_desc.csv',index=False)
fig2_contrasts=[]
for g in ['F508del/WT','WT/WT']:
    z=welch(fig2['F312del/F508del'],fig2[g]); z['comparison']='F312del/F508del vs '+g; fig2_contrasts.append(z)
for z in fig2_contrasts: z['p_holm']=float(holm([x['p'] for x in fig2_contrasts])[fig2_contrasts.index(z)])
pd.DataFrame(fig2_contrasts).to_csv(OUT/'figure2_donor_contrasts.csv',index=False)
fig2_overall={
 'oneway_anova_p':float(stats.f_oneway(*fig2.values()).pvalue),
 'welch_anova_p':float(anova_oneway(list(fig2.values()),use_var='unequal').pvalue),
 'observation_unit':'individual; each supplied value is stated to be mean of 4 technical replicates',
 'unit':'uA',
}

# ---------- Figure 4: single-channel metrics ----------
ws=wb['Source Data for Figure 4']
fig4={
 'current_amplitude':{'WT':rowvals(ws,6,2,9),'F312del':rowvals(ws,7,2,9)},
 'Po':{'WT':rowvals(ws,15,2,9),'F312del':rowvals(ws,16,2,9)},
 'MBD':{'WT':rowvals(ws,24,2,9),'F312del':rowvals(ws,25,2,9)},
 'IBI':{'WT':rowvals(ws,33,2,9),'F312del':rowvals(ws,34,2,9)},
}
fig4_rows=[]; fig4_contrasts=[]
for metric,g in fig4.items():
    for group,x in g.items():
        fig4_rows.append({'metric':metric,'group':group,**desc(x)})
    z=welch(g['F312del'],g['WT']); z['metric']=metric; z['comparison']='F312del minus WT'
    z['student_equal_var_p']=student(g['F312del'],g['WT'])['p']
    if metric=='current_amplitude':
        # all values are negative; positive magnitude is easier to interpret
        mag=welch(np.abs(g['F312del']),np.abs(g['WT']))
        z['magnitude_diff_F312del_minus_WT']=mag['diff_a_minus_b']; z['magnitude_ci95_low']=mag['ci95_low']; z['magnitude_ci95_high']=mag['ci95_high']; z['magnitude_ratio']=mag['ratio_a_over_b']
    fig4_contrasts.append(z)
for z in fig4_contrasts: z['p_holm_4_endpoints']=float(holm([x['p'] for x in fig4_contrasts])[fig4_contrasts.index(z)])
pd.DataFrame(fig4_rows).to_csv(OUT/'figure4_desc.csv',index=False)
pd.DataFrame(fig4_contrasts).to_csv(OUT/'figure4_contrasts.csv',index=False)

# ---------- Figure 5: VX-770 dose series ----------
ws=wb['Source Data for Figure 5']
doses=['Control','10 nM','100 nM','1 uM','10 uM']
fig5={
 'current_amplitude':{'Control':rowvals(ws,6,2,9),'10 nM':rowvals(ws,7,2,9),'100 nM':rowvals(ws,8,2,9),'1 uM':rowvals(ws,9,2,9),'10 uM':rowvals(ws,10,2,9)},
 'Po':{'Control':rowvals(ws,18,2,9),'10 nM':rowvals(ws,19,2,9),'100 nM':rowvals(ws,20,2,9),'1 uM':rowvals(ws,21,2,9),'10 uM':rowvals(ws,22,2,9)},
}
fig5_desc=[]; fig5_overall=[]; fig5_contrasts=[]
for metric,g in fig5.items():
    for dose,x in g.items(): fig5_desc.append({'metric':metric,'dose':dose,**desc(x)})
    arr=[g[d][~np.isnan(g[d])] for d in doses]
    fig5_overall.append({'metric':metric,'oneway_anova_p':float(stats.f_oneway(*arr).pvalue),
                         'welch_anova_p':float(anova_oneway(arr,use_var='unequal').pvalue)})
    cs=[]
    for d in doses[1:]:
        z=welch(g[d],g['Control']); z['metric']=metric; z['dose']=d; z['comparison']=d+' minus Control'; cs.append(z)
    adj=holm([z['p'] for z in cs])
    for z,q in zip(cs,adj): z['p_holm_4_doses']=float(q)
    fig5_contrasts.extend(cs)
pd.DataFrame(fig5_desc).to_csv(OUT/'figure5_desc.csv',index=False)
pd.DataFrame(fig5_overall).to_csv(OUT/'figure5_overall.csv',index=False)
pd.DataFrame(fig5_contrasts).to_csv(OUT/'figure5_contrasts.csv',index=False)

# ---------- Figure 6A: processing ratio ----------
ws=wb['Source Data for Figure 6A']
fig6a={
 'HEK293_transient':{'F312del':rowvals(ws,6,2,4),'F508del':rowvals(ws,7,2,4),'WT':rowvals(ws,8,2,4)},
 'CFBE_stable':{'WT':rowvals(ws,21,2,4),'F312del_C1':rowvals(ws,22,2,4),'F312del_C2':rowvals(ws,23,2,4)},
}
fig6a_desc=[]; fig6a_contrasts=[]
for system,g in fig6a.items():
    for group,x in g.items(): fig6a_desc.append({'system':system,'group':group,**desc(x)})
    cs=[]
    if system=='HEK293_transient':
        for other in ['WT','F508del']:
            z=welch(g['F312del'],g[other]); z['comparison']='F312del minus '+other; cs.append(z)
    else:
        for other in ['F312del_C1','F312del_C2']:
            z=welch(g[other],g['WT']); z['comparison']=other+' minus WT'; cs.append(z)
    adj=holm([z['p'] for z in cs])
    for z,q in zip(cs,adj): z['p_holm_within_system']=float(q)
    for z in cs: z['system']=system
    fig6a_contrasts.extend(cs)
pd.DataFrame(fig6a_desc).to_csv(OUT/'figure6a_desc.csv',index=False)
pd.DataFrame(fig6a_contrasts).to_csv(OUT/'figure6a_contrasts.csv',index=False)

# ---------- Figure 6B: raw Ct and raw Isc ----------
ws=wb['Source Data for Figure 6B']
ct={}
for name,rows in {'CFTR2':[4,5,6],'CFTR5':[7,8,9],'HPRT1':[10,11,12]}.items():
    ct[name]=np.array([[raw(ws,f'{chr(64+c)}{r}') for c in range(2,6)] for r in rows],float)
# Four columns are treated as biological samples because workbook later states QPCR N=4;
# three rows are technical replicates and are averaged within each column.
qpcr=[]
for primer in ['CFTR2','CFTR5']:
    delta=ct['HPRT1'].mean(axis=0)-ct[primer].mean(axis=0)
    rel=2**delta
    for sample,(dc,r) in enumerate(zip(delta,rel),1):
        qpcr.append({'primer_set':primer,'sample':sample,'deltaCt_HPRT1_minus_CFTR':float(dc),'relative_expression_2pow_deltaCt':float(r)})
qpcr_df=pd.DataFrame(qpcr); qpcr_df.to_csv(OUT/'figure6b_qpcr_by_sample.csv',index=False)
qpcr_summary=[]
for primer,g in qpcr_df.groupby('primer_set'):
    qpcr_summary.append({'primer_set':primer,**desc(g.relative_expression_2pow_deltaCt.values)})
pd.DataFrame(qpcr_summary).to_csv(OUT/'figure6b_qpcr_summary.csv',index=False)

isc={
 'F312del_C1':np.array([raw(ws,f'C{r}') for r in range(57,69)],float),
 'F312del_C2':np.array([raw(ws,f'C{r}') for r in range(70,74)],float),
 'F508del_C1':np.array([raw(ws,f'C{r}') for r in range(75,78)],float),
 'F508del_C2':np.array([raw(ws,f'C{r}') for r in range(79,83)],float),
 'WT_C1':np.array([raw(ws,f'C{r}') for r in range(84,88)],float),
}
isc_desc=[]
for group,x in isc.items(): isc_desc.append({'group':group,'unit':'uA/cm2',**desc(x)})
pd.DataFrame(isc_desc).to_csv(OUT/'figure6b_isc_desc.csv',index=False)
isc_ratio=[]
wt_mean=float(np.mean(isc['WT_C1']))
for group in ['F312del_C1','F312del_C2','F508del_C1','F508del_C2']:
    isc_ratio.append({'group':group,'reference':'WT_C1','raw_mean_ratio_to_WT_C1':float(np.mean(isc[group])/wt_mean),
                      'note':'Descriptive only; stable clones are not expression-matched and one WT clone is available'})
pd.DataFrame(isc_ratio).to_csv(OUT/'figure6b_isc_raw_ratios.csv',index=False)
# Conditional prediction for clone 2 only: raw qPCR + raw Isc + workbook-reported external factor.
import re
m=re.search(r'([0-9]+\.[0-9]+) is a factor',str(ws['A41'].value))
if not m:
    raise ValueError('External calibration factor not found in A41 metadata')
factor=float(m.group(1))
pred=[]
rng=np.random.default_rng(20261215)
for primer,g in qpcr_df.groupby('primer_set'):
    q=g.relative_expression_2pow_deltaCt.values
    y=isc['F312del_C2']
    point=float(y.mean()/(q.mean()*factor)*100)
    boots=[]
    for _ in range(100000):
        qb=rng.choice(q,size=len(q),replace=True).mean(); yb=rng.choice(y,size=len(y),replace=True).mean()
        boots.append(yb/(qb*factor)*100)
    lo,hi=np.quantile(boots,[.025,.975])
    pred.append({'construct':'F312del_C2','primer_set':primer,'external_factor_uA_cm2_per_relative_expression':factor,
                 'predicted_percent_WT_function_point':point,'bootstrap_ci95_low_conditional':float(lo),'bootstrap_ci95_high_conditional':float(hi),
                 'note':'Conditional on external factor; calibration uncertainty absent; not a direct measurement'})
pd.DataFrame(pred).to_csv(OUT/'figure6b_clone2_prediction.csv',index=False)

summary={
 'workbook':str(WB),'formula_policy':'data_only=False; formula cells rejected; workbook cached outputs and annotations not used',
 'figure2':{'groups':fig2,'desc':fig2_rows,'contrasts':fig2_contrasts,'overall':fig2_overall},
 'figure4':{'desc':fig4_rows,'contrasts':fig4_contrasts},
 'figure5':{'desc':fig5_desc,'overall':fig5_overall,'contrasts':fig5_contrasts},
 'figure6a':{'desc':fig6a_desc,'contrasts':fig6a_contrasts},
 'figure6b':{'qpcr_summary':qpcr_summary,'isc_desc':isc_desc,'isc_raw_ratios':isc_ratio,'clone2_prediction':pred},
}
(OUT/'workbook_reanalysis.json').write_text(json.dumps(summary,indent=1,allow_nan=True))
print(json.dumps(summary,indent=1,allow_nan=True))
