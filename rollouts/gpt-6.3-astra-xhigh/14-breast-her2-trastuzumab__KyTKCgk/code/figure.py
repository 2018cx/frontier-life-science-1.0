from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt, os
from statsmodels.stats.proportion import confint_proportions_2indep
os.chdir(Path(__file__).resolve().parent)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b5c2cc','axes.labelcolor':'#203946','xtick.color':'#385462','ytick.color':'#385462','text.color':'#203946'})
fig,ax=plt.subplots(1,3,figsize=(12.5,4.15),gridspec_kw={'width_ratios':[1,1,1.1]});fig.subplots_adjust(left=.055,right=.975,wspace=.48,bottom=.22,top=.79)
blue='#427695';red='#c14d2b';teal='#067567';rng=np.random.default_rng(53)
for a,title in zip(ax,['A   Primary tumours','B   CRISPR fitness','C   Adding trastuzumab']):
 a.set_title(title,loc='left',pad=24,fontweight='bold',fontsize=12);a.set_axisbelow(True);a.tick_params(length=3);a.grid(axis='y' if a!=ax[2] else 'x',alpha=.25)
x=pd.read_table('out/tcga.tsv').dropna(subset=['ERBB2']);a=ax[0];a.text(0,1.036,'ERBB2 RNA by gene copy call',transform=a.transAxes)
for j,(lab,d) in enumerate(x.groupby('call_ERBB2')):
 a.scatter(rng.normal(j,.082,len(d)),d.ERBB2,s=8,alpha=.46,color=red if lab==2 else blue,lw=0);a.plot([j-.23,j+.23],[d.ERBB2.median()]*2,lw=2,c='#142a34')
a.set_xticks(range(5),['−2','−1','0','+1','+2']);a.set_xlabel('GISTIC2 category');a.set_ylabel('ERBB2 RNA (HiSeqV2)');a.set_xlim(-.42,4.42)
a=ax[1];v=pd.read_table('out/raw_model.tsv').groupby('PatientID').median(numeric_only=True);a.text(0,1.036,'ERBB2 minus copy-matched cuts',transform=a.transAxes);a.axhline(0,color='#90a7b0',ls='--',lw=1)
for i,(k,d) in enumerate(v.groupby(v.relative>=2)):
 a.scatter(rng.normal(i,.074,len(d)),d.excess,s=23,c=red if k else blue,alpha=.85,lw=.45,edgecolors='white');a.plot([i-.24,i+.24],[d.excess.median()]*2,lw=2,c='#142a34')
a.set_ylabel('Excess depletion (log2)');a.set_xlim(-.48,1.48);a.set_xticks([0,1],['<2','≥2']);a.set_xlabel('ERBB2 segment copy ratio');a.text(.02,.025,'More fitness loss ↓',transform=a.transAxes,fontsize=8)
a=ax[2];a.text(0,1.036,'Pathological complete response',transform=a.transAxes);a.axvline(0,c='#90a7b0',lw=1,ls='--')
for j,(name,arm,ref) in enumerate([('50948','HER2+ CT H','HER2+ CT'),('66305','C','B'),('130786','TCHTy','TCTy')]):
 x=pd.read_table('out/GSE'+name+'.tsv');k,y,resp=[('arm','pcr','pCR'),('cher-lob arm','pcr (1=yes)',1),('treatment group','drug response','PCR')][j];p,q=[x[x[k]==m][y]==resp for m in [arm,ref]];ci=np.array(confint_proportions_2indep(p.sum(),len(p),q.sum(),len(q),method='newcomb'))*100;delta=100*(p.mean()-q.mean());a.plot(ci,[2-j]*2,color=teal,lw=2);a.scatter(delta,2-j,s=48,color=teal,zorder=3);a.text(delta,2-j+.16,f'{delta:+.1f}',ha='center',fontsize=9,color=teal)
a.set_yticks([0,1,2],['GSE130786','GSE66305','GSE50948']);a.set_xlabel('Risk difference (percentage points)');a.set_ylim(-.55,2.65);a.set_xlim(-15,48)
fig.text(.055,.035,'A: one dot per tumour.   B: one per donor, pooled across libraries.   Horizontal bars in A/B: medians.   C: estimates and 95% intervals, different treatment backgrounds.',fontsize=8,color='#385462')
fig.savefig('../proof/evidence.png',dpi=190);fig.savefig('out/figure_check.png',dpi=95)
