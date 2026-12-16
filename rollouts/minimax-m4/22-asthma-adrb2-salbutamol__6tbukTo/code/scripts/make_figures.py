#!/usr/bin/env python3
import re, json
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
# Functional assays
fig,axes=plt.subplots(1,2,figsize=(11,4.4))
d=pd.read_csv('analysis/raw/pubchem_aid1963593_ADRB2_agonist.csv',low_memory=False)
pat=re.compile(r'^Ratio-Activity at ([0-9.]+) uM-Replicate_(\d+)$')
for cid,label,color in [(2083,'Salbutamol','#1f77b4'),(3779,'Isoproterenol control','#d62728')]:
 for _,r in d[d.PUBCHEM_CID.eq(cid)].iterrows():
  for rep in range(1,6):
   cols=[c for c in d.columns if pat.match(c) and int(pat.match(c).group(2))==rep]
   if not cols:continue
   x=np.array([float(pat.match(c).group(1)) for c in cols]);y=pd.to_numeric(r[cols],errors='coerce').to_numpy();ok=np.isfinite(y)
   if ok.sum(): axes[0].plot(x[ok],y[ok],color=color,alpha=.55,lw=1.2,marker='o',ms=2.5,label=label if (rep==1 and r.PUBCHEM_SID==d[d.PUBCHEM_CID.eq(cid)].PUBCHEM_SID.iloc[0]) else None)
axes[0].set_xscale('log');axes[0].set_xlabel('Nominal concentration (µM)');axes[0].set_ylabel('Normalized cAMP ratio response');axes[0].set_title('Tox21 human ADRB2 Gs/cAMP assay');axes[0].legend(frameon=False);axes[0].axhline(0,color='grey',lw=.5)
b=pd.read_csv('analysis/raw/pubchem_aid485366_ADRB2_beta_arrestin.csv',low_memory=False)
for cid,label,color in [(2083,'Salbutamol','#1f77b4'),(3779,'Isoproterenol control','#d62728')]:
 for _,r in b[b.PUBCHEM_CID.eq(cid)].iterrows():
  cols=[c for c in b.columns if c.startswith('Activity at')];x=np.array([float(re.search(r'([0-9.]+) uM',c).group(1)) for c in cols]);y=pd.to_numeric(r[cols],errors='coerce').to_numpy();axes[1].plot(x,y,color=color,alpha=.7,marker='o',ms=3,label=label)
  excluded=str(r.get('Excluded_Points','')).split()
  if len(excluded)==len(y):
   keep=np.array([v!='1' for v in excluded])
   axes[1].lines[-1].set_data(x[keep],y[keep])
handles,labels=axes[1].get_legend_handles_labels();seen={};h2=[];l2=[]
for h,l in zip(handles,labels):
 if l not in seen:seen[l]=1;h2.append(h);l2.append(l)
axes[1].legend(h2,l2,frameon=False);axes[1].set_xscale('log');axes[1].set_xlabel('Nominal concentration (µM)');axes[1].set_ylabel('Normalized β-arrestin response');axes[1].set_title('NCGC ADRB2 TANGO assay');axes[1].axhline(0,color='grey',lw=.5)
fig.tight_layout();fig.savefig('analysis/results/adrb2_functional_assays.png',dpi=180);plt.close(fig)
# Clinical exposure and FEV1
fig,axes=plt.subplots(1,2,figsize=(11,4.4))
pk=pd.read_csv('analysis/results/salbutamol_clinical_cmax.csv')
for dose,g in pk.groupby('dose_ug'):
 axes[0].scatter(np.repeat(dose,len(g)),g.cmax_nM,s=35,alpha=.8,label=f'{dose} µg')
axes[0].axhline(68.88498934701926,color='#d62728',ls='--',lw=1.5,label='ADRB2 assay EC50 (68.9 nM)')
axes[0].set_xscale('log');axes[0].set_yscale('log');axes[0].set_xlabel('Inhaled dose (µg)');axes[0].set_ylabel('Total plasma Cmax (nM)');axes[0].set_title('Systemic exposure vs cellular EC50');axes[0].legend(frameon=False,fontsize=8)
out=pd.read_csv('analysis/results/clinicaltrials_fev1_outcomes.csv')
x=out[(out.nct=='NCT03364608')&(out.outcome=='Change From Baseline in FEV1 AUC0-6')]
order=['Placebo MDI','Proventil 90 µg','Proventil 180 µg'];vals=[];lo=[];hi=[]
for g in order:
 r=x[x.group==g].iloc[0];vals.append(float(r.value));lo.append(float(r.lower));hi.append(float(r.upper))
axes[1].errorbar(range(3),vals,yerr=[np.array(vals)-np.array(lo),np.array(hi)-np.array(vals)],fmt='o',capsize=5,color='#1f77b4')
axes[1].set_xticks(range(3));axes[1].set_xticklabels(order,rotation=20,ha='right');axes[1].set_ylabel('FEV1 AUC0-6 change (L)');axes[1].set_title('NCT03364608 crossover LS means (95% CI)');axes[1].axhline(0,color='grey',lw=.5)
fig.tight_layout();fig.savefig('analysis/results/clinical_exposure_bronchodilation.png',dpi=180);plt.close(fig)
