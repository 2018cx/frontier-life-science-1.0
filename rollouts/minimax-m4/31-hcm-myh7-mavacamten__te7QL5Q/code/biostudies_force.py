"""Analyze raw human-atrial force data from BioStudies S-EPMC9898377.

The archive contains GraphPad Prism .pzf projects.  We extract the embedded EMF
records, read the numeric table text, and analyze the replicate values.  No
abstract or publication conclusion is used.
"""
import os, re, json, glob, struct
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import curve_fit
from emf_parse import parse_emf
D='/app/data/biostudies'; OUT='/app/data'

def numeric_table(emf_path, value_x_min=150, value_x_max=1000):
    j=parse_emf(emf_path)
    vals=[]
    for t in j['texts']:
        s=t.get('text','').strip(); ref=t.get('ref')
        if not ref or not s: continue
        x,y=ref
        if value_x_min <= x <= value_x_max:
            s2=s.replace('*','').replace('#','').strip()
            if re.fullmatch(r'-?\d+(?:\.\d+)?',s2): vals.append((x,y,float(s2),s))
    return vals,j

def table_from_text(emf_path, xcols, yrows):
    vals,j=numeric_table(emf_path)
    d={}
    for x,y,v,s in vals:
        d[(x,y)]=v
    rows=[]
    for y in yrows:
        rows.append([d.get((x,y),np.nan) for x in xcols])
    return np.array(rows,float),j

# MOESM7: human right atrium MYK force, 10 replicate columns, 7 concentrations
f7=D+'/210_2022_2333_MOESM7_ESM.pzf.0.emf'
xcols=[209,290,371,452,533,614,695,776,857,938]
yrows=[64,85,106,127,148,169,190]
mat,j=table_from_text(f7,xcols,yrows)
xvals=[]
for t in j['texts']:
    s=t.get('text','').strip(); ref=t.get('ref')
    if ref and ref[0]==128 and re.fullmatch(r'\d+\.\d+e-\d+|\d+\.\d+',s): xvals.append((ref[1],float(s)))
xvals=sorted(xvals)
print('xvals',xvals)
print('matrix shape',mat.shape,'missing',np.isnan(mat).sum())
print(mat)
# paired statistics against the 100% row (each column is a preparation)
control=mat[0]
res=[]
for i,conc in enumerate([v for _,v in xvals]):
    row=mat[i]
    diff=row-control
    t,p=stats.ttest_1samp(diff,0) if np.any(diff!=0) else (np.nan,1.0)
    try: w,pw=stats.wilcoxon(diff) if np.any(diff!=0) else (np.nan,1.0)
    except Exception: pw=np.nan
    res.append({'concentration_M':conc,'n':int(np.isfinite(row).sum()),'mean_force_pct_control':float(np.mean(row)),'sd':float(np.std(row,ddof=1)),'sem':float(stats.sem(row)),'mean_difference_vs_100':float(np.mean(diff)),'paired_t':float(t),'paired_p':float(p),'wilcoxon_p':float(pw),'min':float(np.min(row)),'max':float(np.max(row))})
res=pd.DataFrame(res); res.to_csv(OUT+'/biostudies_MYH7_human_atrial_force.tsv',sep='\t',index=False)
print(res.to_string(index=False))
# repeated-measures trend: Spearman of concentration rank vs force, and paired linear slope on log concentration
long=[]
for i,conc in enumerate([v for _,v in xvals]):
    for jcol,v in enumerate(mat[i]): long.append({'preparation':jcol+1,'concentration_M':conc,'log10_M':np.log10(conc),'force_pct':v})
long=pd.DataFrame(long); long.to_csv(OUT+'/biostudies_MYH7_human_atrial_force_long.tsv',sep='\t',index=False)
rho,prho=stats.spearmanr(long.log10_M,long.force_pct)
# per-preparation slope
slopes=[]
for p,g in long.groupby('preparation'):
    sl=np.polyfit(g.log10_M,g.force_pct,1)[0]; slopes.append(sl)
slopes=np.array(slopes); ts,ps=stats.ttest_1samp(slopes,0)
print('spearman',rho,prho,'slope mean',slopes.mean(),'sd',slopes.std(ddof=1),'t',ts,'p',ps)
# 3-parameter Hill fit with top fixed at 100, bottom and hill free
concs=np.array([v for _,v in xvals]); means=mat.mean(axis=1)
def hill(c,ic50,hill,bottom): return bottom+(100-bottom)/(1+(c/ic50)**hill)
try:
    popt,pcov=curve_fit(hill,concs,means,p0=[1e-6,1,20],bounds=([1e-12,0.1,0],[1e-3,5,100]),maxfev=100000)
    pred=hill(concs,*popt); r2=1-((means-pred)**2).sum()/((means-means.mean())**2).sum()
    fit={'ic50_M':float(popt[0]),'hill':float(popt[1]),'bottom_pct':float(popt[2]),'r2':float(r2),'concentrations':concs.tolist(),'means':means.tolist(),'predicted':pred.tolist()}
except Exception as e: fit={'error':repr(e)}
print('fit',fit)
# MOESM5: human right atrium OME force, 10 replicate columns, 7 concentrations
f5=D+'/210_2022_2333_MOESM5_ESM.pzf.0.emf'
xcols5=[187,246,305,364,423,482,541,600,659,718]
mat5,j5=table_from_text(f5,xcols5,yrows)
res5=[]
for i,conc in enumerate([v for _,v in xvals]):
    row=mat5[i]; t5,p5=stats.ttest_1samp(row,100) if np.any(row!=100) else (np.nan,1.0)
    res5.append({'concentration_M':conc,'n':int(len(row)),'mean_force_pct_control':float(row.mean()),'sd':float(row.std(ddof=1)),'one_sample_t_vs_100':float(t5),'one_sample_p':float(p5)})
res5=pd.DataFrame(res5); res5.to_csv(OUT+'/biostudies_OME_human_atrial_force.tsv',sep='\t',index=False)
print('OME comparator'); print(res5.to_string(index=False))
# MOESM8: human right atrium force (mN) with MYK, 8 replicates, available Ca rows
f8=D+'/210_2022_2333_MOESM8_ESM.pzf.0.emf'
xcols8=[187,246,305,364,423,482,541,600]
yrows8=[64,106,127,148,169,190]  # the 1e-9 row is blank in this project
mat8,j8=table_from_text(f8,xcols8,yrows8)
x8=[]
for t in j8['texts']:
    s=t.get('text','').strip(); ref=t.get('ref')
    if ref and ref[0]==128 and re.fullmatch(r'\d+\.\d+e-\d+|\d+\.\d+',s): x8.append((ref[1],float(s)))
x8=sorted(x8)
print('MOESM8 x',x8,'shape',mat8.shape,'missing',np.isnan(mat8).sum()); print(mat8)
res8=[]
x8_available=[v for y,v in x8 if y in yrows8]
for i,conc in enumerate(x8_available):
    row=mat8[i]; res8.append({'calcium_M':conc,'n':int(np.isfinite(row).sum()),'mean_force_mN':float(np.nanmean(row)),'sd':float(np.nanstd(row,ddof=1)),'sem':float(stats.sem(row,nan_policy='omit'))})
res8=pd.DataFrame(res8); res8.to_csv(OUT+'/biostudies_MYH7_human_atrial_force_mN.tsv',sep='\t',index=False); print(res8.to_string(index=False))
def clean(o):
    if isinstance(o,float) and np.isnan(o): return None
    if isinstance(o,dict): return {k:clean(v) for k,v in o.items()}
    if isinstance(o,list): return [clean(v) for v in o]
    return o
summary=clean({'accession':'S-EPMC9898377','files':['210_2022_2333_MOESM7_ESM.pzf','210_2022_2333_MOESM8_ESM.pzf'],'myk_force_pct_control':res.to_dict('records'),'spearman_logdose_vs_force':{'rho':float(rho),'p':float(prho)},'per_preparation_slope_pct_per_log10M':{'mean':float(slopes.mean()),'sd':float(slopes.std(ddof=1)),'paired_t':float(ts),'p':float(ps)},'hill_fit':fit,'myk_force_mN_by_calcium':res8.to_dict('records'),'ome_force_pct_control':res5.to_dict('records')})
json.dump(summary,open(OUT+'/biostudies_human_atrial_function.json','w'),indent=2)
