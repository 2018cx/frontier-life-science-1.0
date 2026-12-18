from pathlib import Path
import json,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('/app'); out=ROOT/'analysis/figures';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,3,figsize=(10,3.8))
a=ax[0]
with open(ROOT/'data/raw/pubchem/AID1963593.csv',newline='') as f:
 import csv
 rows=[x for x in csv.DictReader(f) if x['PUBCHEM_CID']=='2083']
colors=['#007f8b','#756bb1']; styles=['-','--']
for n,row in enumerate(rows):
 for rep in range(1,4):
  c=[];y=[]
  for k,v in row.items():
   if k.startswith('Ratio-Activity at ') and k.endswith('Replicate_'+str(rep)) and v:
    c.append(float(k.split(' at ')[1].split(' uM')[0]));y.append(float(v))
  order=np.argsort(c);a.plot(np.array(c)[order],np.array(y)[order],marker='o',ms=2,alpha=.7,color=colors[n],ls=styles[rep%2],lw=.8)
a.set_xscale('log');a.set_xlabel('Salbutamol (µM; log scale)');a.set_ylabel('cAMP FRET response (normalized ratio-derived)')
a.set_title('A  Human ADRB2 activation\nAID 1963593, 2 substances × 3 replicates')
for y in [0,50,100]:a.axhline(y,color='#dddddd',lw=.6,zorder=0)
j=json.load(open(ROOT/'data/raw/NCT02584257.json'))
m=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
group=[g['title'] for g in m['groups']][1:];deltas=[float(x['paramValue']) for x in m['analyses'][:4]];ci=np.array([[float(x['ciLowerLimit']),float(x['ciUpperLimit'])] for x in m['analyses'][:4]],float)
for i,x in enumerate(deltas):ax[1].errorbar(i+1,2**x,yerr=[[2**x-2**ci[i,0]],[2**ci[i,1]-2**x]],marker='o',capsize=3,color='#007f8b',linestyle='none')
ax[1].set_xticks([1,2,3,4],['90 ProAir','180 ProAir','90 test','180 test'],rotation=25,ha='right');ax[1].set_ylabel('PC20 fold increase over placebo')
ax[1].set_title('B  Methacholine protection\nRandomized masked crossover; p < 0.0001')
j=json.load(open(ROOT/'data/raw/NCT03364608.json'))
m=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]; vals=[x for x in m['classes'][0]['categories'][0]['measurements']]
for i,x in enumerate(vals):
 title={'OG000':'AS 180','OG001':'AS 90','OG002':'Proventil 180','OG003':'Proventil 90','OG004':'Placebo'}[x['groupId']]
 lo=float(x['lowerLimit']);hi=float(x['upperLimit']);val=float(x['value'])
 ax[2].errorbar(i,val,yerr=[[val-lo],[hi-val]],fmt='o',capsize=3,color='#999999' if i==4 else '#e66101')
ax[2].set_xticks(range(5),['AS 180','AS 90','Prov. 180','Prov. 90','Placebo'],rotation=25,ha='right');ax[2].set_ylabel('FEV1 change from baseline, AUC0–6 (L)')
ax[2].set_title('C  Asthma bronchodilation\nLS means and 95% CIs, n=77–79/arm')
fig.tight_layout();fig.savefig(out/'evidence_summary.png',dpi=180);fig.savefig(out/'evidence_summary.svg')
