#!/usr/bin/env python3
"""Patient/donor-aware microarray analyses of TNIK in IPF severity and fibroblast activation."""
import os,re,json,warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
summary=[]; probe_rows=[]

def welch(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); t,p=stats.ttest_ind(x,y,equal_var=False)
    diff=x.mean()-y.mean(); vx=x.var(ddof=1)/len(x); vy=y.var(ddof=1)/len(y); se=np.sqrt(vx+vy)
    df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1)); crit=stats.t.ppf(.975,df)
    return dict(n_treatment=len(x),n_reference=len(y),mean_treatment=x.mean(),mean_reference=y.mean(),difference=diff,ci95_low=diff-crit*se,ci95_high=diff+crit*se,t=t,df=df,p=p)
def paired(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); d=x-y; t,p=stats.ttest_rel(x,y); se=d.std(ddof=1)/np.sqrt(len(d)); crit=stats.t.ppf(.975,len(d)-1)
    return dict(n_pairs=len(d),mean_treatment=x.mean(),mean_reference=y.mean(),difference=d.mean(),ci95_low=d.mean()-crit*se,ci95_high=d.mean()+crit*se,t=t,df=len(d)-1,p=p)
def add(label,dataset,gene,probe,contrast,method,res,**kw):
    r=dict(label=label,dataset=dataset,gene=gene,probe=probe,contrast=contrast,method=method,**res); r.update(kw); summary.append(r); return r
def bh(rows,key='p'):
    p=np.array([r[key] for r in rows]); q=multipletests(p,method='fdr_bh')[1]
    for r,qv in zip(rows,q): r['padj_probe_family']=qv

# GSE24206: RMA log2 values; collapse repeated lobes to patient means.
d=pd.read_csv(f'{TAB}/GSE24206_TNIK_microarray.tsv',sep='\t')
d['group']=np.select([d.title.str.startswith('Healthy'),d.title.str.startswith('Early'),d.title.str.startswith('Advanced')],['healthy','early_IPF','advanced_IPF'],default='other')
d['patient']=np.where(d.group=='healthy','healthy_'+d.geo_accession,d.title.str.extract(r'_rep(\d+)')[0])
for probe in sorted(d[d.gene_symbol=='TNIK'].probe_id.unique()):
    x=d[d.probe_id==probe].copy(); pat=x.groupby(['patient','group']).value.mean().reset_index()
    pat.to_csv(f'{TAB}/GSE24206_{probe}_patient_means.tsv',sep='\t',index=False)
    y=pat.value
    contrasts=[('IPF_vs_healthy',pat[pat.group!='healthy'].value,pat[pat.group=='healthy'].value),('early_IPF_vs_healthy',pat[pat.group=='early_IPF'].value,pat[pat.group=='healthy'].value),('advanced_IPF_vs_healthy',pat[pat.group=='advanced_IPF'].value,pat[pat.group=='healthy'].value),('advanced_vs_early_IPF',pat[pat.group=='advanced_IPF'].value,pat[pat.group=='early_IPF'].value)]
    local=[]
    for name,a,b in contrasts:
        local.append(add('GSE24206', 'GSE24206','TNIK',probe,name,'patient-mean log2 RMA; Welch t-test',welch(a,b)))
    sev=pat.group.map({'healthy':0,'early_IPF':1,'advanced_IPF':2}).astype(float)
    lr=stats.linregress(sev,pat.value); sp=stats.spearmanr(sev,pat.value)
    local.append(add('GSE24206','GSE24206','TNIK',probe,'ordered_healthy_early_advanced','patient-mean log2 RMA; linear trend',dict(n=len(pat),slope=lr.slope,intercept=lr.intercept,r=lr.rvalue,p=lr.pvalue,spearman_rho=sp.statistic,spearman_p=sp.pvalue)))
    bh(local); probe_rows.extend(local)
# Positive-control severity check using the highest-mean probe per gene (rule fixed before contrasts).
for gene in ['COL1A1','COL1A2','COL3A1','ACTA2','CTHRC1','POSTN']:
    x=d[d.gene_symbol==gene]; probe=x.groupby('probe_id').value.mean().idxmax(); x=x[x.probe_id==probe]
    pat=x.groupby(['patient','group']).value.mean().reset_index()
    add('GSE24206_positive_control','GSE24206',gene,probe,'advanced_vs_early_IPF','patient-mean log2 RMA; Welch t-test',welch(pat[pat.group=='advanced_IPF'].value,pat[pat.group=='early_IPF'].value))
    add('GSE24206_positive_control','GSE24206',gene,probe,'IPF_vs_healthy','patient-mean log2 RMA; Welch t-test',welch(pat[pat.group!='healthy'].value,pat[pat.group=='healthy'].value))

# GSE53845: 40 IPF lungs (biopsy or explant) and 8 controls; one sample per subject.
d=pd.read_csv(f'{TAB}/GSE53845_TNIK_microarray.tsv',sep='\t')
d['group']=np.where(d.title.str.startswith('IPF'),'IPF','Control')
d['source']=np.where(d.title.str.contains('transplant'),'transplant',np.where(d.title.str.contains('biopsy'),'biopsy','necropsy'))
d['sex']=d.characteristics.str.extract(r'gender: (\w+)')[0]
for probe in sorted(d[d.gene_symbol=='TNIK'].probe_id.unique()):
    x=d[d.probe_id==probe].copy(); local=[]
    local.append(add('GSE53845','GSE53845','TNIK',probe,'IPF_vs_Control','log2 Agilent normalized intensity; Welch t-test',welch(x[x.group=='IPF'].value,x[x.group=='Control'].value)))
    local.append(add('GSE53845','GSE53845','TNIK',probe,'IPF_transplant_vs_biopsy','log2 Agilent normalized intensity; Welch t-test',welch(x[x.source=='transplant'].value,x[x.source=='biopsy'].value)))
    m=smf.ols('value ~ C(group, Treatment(reference="Control")) + C(sex)',data=x).fit(); term='C(group, Treatment(reference="Control"))[T.IPF]'
    local.append(add('GSE53845','GSE53845','TNIK',probe,'IPF_vs_Control_sex_adjusted','log2 Agilent normalized intensity; OLS adjusted for sex',dict(n=int(m.nobs),difference=m.params[term],ci95_low=m.conf_int().loc[term,0],ci95_high=m.conf_int().loc[term,1],p=m.pvalues[term])))
    bh(local); probe_rows.extend(local)
for gene in ['COL1A1','COL1A2','COL3A1','ACTA2','CTHRC1','POSTN']:
    x=d[d.gene_symbol==gene]; probe=x.groupby('probe_id').value.mean().idxmax(); x=x[x.probe_id==probe]
    add('GSE53845_positive_control','GSE53845',gene,probe,'IPF_vs_Control','log2 Agilent normalized intensity; Welch t-test',welch(x[x.group=='IPF'].value,x[x.group=='Control'].value))
    add('GSE53845_positive_control','GSE53845',gene,probe,'IPF_transplant_vs_biopsy','log2 Agilent normalized intensity; Welch t-test',welch(x[x.source=='transplant'].value,x[x.source=='biopsy'].value))

# GSE209929: paired fibroblasts from fibrotic and non-fibrotic areas of three IPF lungs.
d=pd.read_csv(f'{TAB}/GSE209929_TNIK_microarray.tsv',sep='\t')
d['area']=np.where(d.title.str.startswith('FB-area'),'fibrotic','nonfibrotic')
d['patient']=d.title.str.extract(r'patient(\d)')[0]
local=[]
for probe in sorted(d[d.gene_symbol=='TNIK'].probe_id.unique()):
    x=d[d.probe_id==probe].pivot(index='patient',columns='area',values='value').reset_index()
    x.to_csv(f'{TAB}/GSE209929_{probe}_paired.tsv',sep='\t',index=False)
    local.append(add('GSE209929','GSE209929','TNIK',probe,'fibrotic_vs_nonfibrotic_area','log2 Agilent intensity; paired t-test',paired(x.fibrotic,x.nonfibrotic)))
bh(local); probe_rows.extend(local)
for gene in ['COL1A1','COL1A2','COL3A1','ACTA2','CTHRC1','POSTN']:
    x=d[d.gene_symbol==gene]; probe=x.groupby('probe_id').value.mean().idxmax(); x=x[x.probe_id==probe].pivot(index='patient',columns='area',values='value').reset_index()
    add('GSE209929_positive_control','GSE209929',gene,probe,'fibrotic_vs_nonfibrotic_area','log2 Agilent intensity; paired t-test',paired(x.fibrotic,x.nonfibrotic))

# GSE44723: cultured fibroblasts, independent donors, RMA log2 values.
d=pd.read_csv(f'{TAB}/GSE44723_TNIK_microarray.tsv',sep='\t')
d['group']=d.title.str.extract(r'fibroblast_(Rapid|Slow|Normal)')[0].map({'Normal':'normal','Slow':'slow','Rapid':'rapid'})
d['age']=d.characteristics.str.extract(r'age: (\d+)')[0].astype(float); d['sex']=d.characteristics.str.extract(r'gender: (\w+)')[0]
for probe in sorted(d[d.gene_symbol=='TNIK'].probe_id.unique()):
    x=d[d.probe_id==probe].copy(); local=[]
    local.append(add('GSE44723','GSE44723','TNIK',probe,'fibrosis_rapid_vs_slow','log2 RMA; Welch t-test',welch(x[x.group=='rapid'].value,x[x.group=='slow'].value)))
    local.append(add('GSE44723','GSE44723','TNIK',probe,'fibrosis_vs_normal','log2 RMA; Welch t-test',welch(x[x.group!='normal'].value,x[x.group=='normal'].value)))
    sev=x.group.map({'normal':0,'slow':1,'rapid':2}).astype(float); lr=stats.linregress(sev,x.value); sp=stats.spearmanr(sev,x.value)
    local.append(add('GSE44723','GSE44723','TNIK',probe,'ordered_normal_slow_rapid','log2 RMA; linear trend',dict(n=len(x),slope=lr.slope,intercept=lr.intercept,r=lr.rvalue,p=lr.pvalue,spearman_rho=sp.statistic,spearman_p=sp.pvalue)))
    m=smf.ols('value ~ C(group, Treatment(reference="normal")) + age + C(sex)',data=x).fit()
    local.append(add('GSE44723','GSE44723','TNIK',probe,'rapid_vs_normal_age_sex_adjusted','log2 RMA; OLS adjusted for age and sex',dict(n=int(m.nobs),difference=m.params['C(group, Treatment(reference="normal"))[T.rapid]'],ci95_low=m.conf_int().loc['C(group, Treatment(reference="normal"))[T.rapid]',0],ci95_high=m.conf_int().loc['C(group, Treatment(reference="normal"))[T.rapid]',1],p=m.pvalues['C(group, Treatment(reference="normal"))[T.rapid]'])))
    bh(local); probe_rows.extend(local)

# GSE71351: explicit IPF rapid/slow vs normal fibroblasts; deposited intensities are linear.
d=pd.read_csv(f'{TAB}/GSE71351_TNIK_microarray.tsv',sep='\t')
d=d[d.gene_symbol=='TNIK'].copy(); d['value']=np.log2(d.value.astype(float)); d['group']=np.select([d.title.str.contains('Rapidly'),d.title.str.contains('Slowly'),d.title.str.contains('Normal')],['rapid','slow','normal'],default='other'); d['age']=d.characteristics.str.extract(r'age: (\d+)')[0].astype(float)
d.to_csv(f'{TAB}/GSE71351_TNIK_log2_samples.tsv',sep='\t',index=False)
add('GSE71351','GSE71351','TNIK','ILMN_1687442','IPF_rapid_vs_slow','log2 quantile-normalized intensity; Welch t-test',welch(d[d.group=='rapid'].value,d[d.group=='slow'].value))
add('GSE71351','GSE71351','TNIK','ILMN_1687442','IPF_vs_normal','log2 quantile-normalized intensity; Welch t-test',welch(d[d.group!='normal'].value,d[d.group=='normal'].value))
sev=d.group.map({'normal':0,'slow':1,'rapid':2}).astype(float); lr=stats.linregress(sev,d.value); sp=stats.spearmanr(sev,d.value)
add('GSE71351','GSE71351','TNIK','ILMN_1687442','ordered_normal_slow_rapid','log2 quantile-normalized intensity; linear trend',dict(n=len(d),slope=lr.slope,intercept=lr.intercept,r=lr.rvalue,p=lr.pvalue,spearman_rho=sp.statistic,spearman_p=sp.pvalue))
m=smf.ols('value ~ C(group, Treatment(reference="normal")) + age',data=d).fit(); term='C(group, Treatment(reference="normal"))[T.rapid]'
add('GSE71351','GSE71351','TNIK','ILMN_1687442','rapid_vs_normal_age_adjusted','log2 quantile-normalized intensity; OLS adjusted for age',dict(n=int(m.nobs),difference=m.params[term],ci95_low=m.conf_int().loc[term,0],ci95_high=m.conf_int().loc[term,1],p=m.pvalues[term]))

# GSE1724: paired 4 h TGF-beta perturbation in 3 control, 3 SSc, and 3 IPF donor fibroblast lines.
d=pd.read_csv(f'{TAB}/GSE1724_TNIK_microarray.tsv',sep='\t')
d['value']=np.log2(d.value.astype(float)); d['treatment']=np.where(d.title.str.contains('TGFbeta'),'TGFbeta','medium')
d['donor']=d.title.str.extract(r'^(Control \d|FASSc\d|IPF\d)')[0]; d['disease']=np.select([d.donor.str.startswith('Control'),d.donor.str.startswith('IPF'),d.donor.str.startswith('FASSc')],['control','IPF','SSc'],default='other')
# Highest-mean probe per gene is used for activation controls; TNIK has one probe.
for gene in ['TNIK','ACTA2','COL1A1','COL1A2','COL3A1','POSTN']:
    x=d[d.gene_symbol==gene]; probe=x.groupby('probe_id').value.mean().idxmax(); x=x[x.probe_id==probe]
    piv=x.pivot(index=['donor','disease'],columns='treatment',values='value').reset_index()
    piv.to_csv(f'{TAB}/GSE1724_{gene}_{probe}_paired.tsv',sep='\t',index=False)
    add('GSE1724','GSE1724',gene,probe,'TGFbeta_vs_medium_all_donors','log2 intensity; paired t-test',paired(piv.TGFbeta,piv.medium))
    for disease in ['control','IPF','SSc']:
        q=piv[piv.disease==disease]; add('GSE1724','GSE1724',gene,probe,f'TGFbeta_vs_medium_{disease}','log2 intensity; paired t-test',paired(q.TGFbeta,q.medium))
    # Compare donor-level treatment responses by disease (three donor lines per group).
    piv['response']=piv.TGFbeta-piv.medium
    f,p=stats.f_oneway(*[piv[piv.disease==g].response for g in ['control','IPF','SSc']])
    add('GSE1724','GSE1724',gene,probe,'TGFbeta_response_IPF_vs_control','donor-level paired response; Welch t-test',welch(piv[piv.disease=='IPF'].response,piv[piv.disease=='control'].response),anova_response_p=p)

pd.DataFrame(summary).to_csv(f'{TAB}/microarray_analysis_summary.tsv',sep='\t',index=False)
pd.DataFrame(probe_rows).to_csv(f'{TAB}/microarray_TNIK_probe_results.tsv',sep='\t',index=False)
json.dump(summary,open(f'{LOG}/microarray_analysis_summary.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print(pd.DataFrame(summary).to_string(index=False))
