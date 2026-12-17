from fetch import *
import pandas as pd, numpy as np, json, re,sys,importlib.metadata as meta
from urllib.parse import urlencode
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

def background(ec):
    url='https://www.rhea-db.org/rhea?'+urlencode({'query':'ec:'+ec,'format':'tsv','columns':'rhea-id,equation,ec'})
    path=get(f'ec_{ec}.tsv',url);return path.read_text().splitlines()[:3]
for t in many(background,['2.7.1.40','5.4.2.4','4.2.1.11','3.1.3.13','5.4.2.11']):print(t)
# Keep a snapshot of the specific API searches and checksum each cached input including manually downloaded registry file.
with open(tab/'manifest.tsv','w') as out:
    print('file','bytes','sha256',sep='\t',file=out)
    for p in sorted(raw.glob('*')):
        if p.is_file():print(p.name,p.stat().st_size,sha256(p.read_bytes()).hexdigest(),sep='\t',file=out)
print('python',sys.version)
with open(base/'analysis/requirements.txt','w') as f:
    for pkg in 'requests numpy scipy pandas statsmodels biopython rdkit gemmi matplotlib pymupdf remotezip urllib3'.split():print(pkg+'=='+meta.version(pkg),file=f)
print((base/'analysis/requirements.txt').read_text());print('NCT02476916 URL https://clinicaltrials.gov/api/v2/studies/NCT02476916');
a=pd.read_csv(tab/'ex_vivo_ATP.tsv',sep='\t');d=pd.read_csv(tab/'contrasts.tsv',sep='\t');x=pd.read_csv(tab/'ex_vivo_DPG.tsv',sep='\t');
fig,axes=plt.subplots(1,3,figsize=(12,4.3),gridspec_kw={'width_ratios':[1,1.25,.92]});fig.subplots_adjust(bottom=.23,top=.8,wspace=.4,left=.07,right=.98)
navy='#174c75';red='#bc4c33';teal='#08796c'
for ax in axes:
    ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=9);ax.grid(axis='y',color='#e3e7ec',lw=.6);ax.set_axisbelow(True)
ax=axes[0]
for color,group,label in [(navy,'healthy','Healthy'),(red,'B-thal major','β-thalassemia major')]:
    z=a[(a.hour==2)&(a.dose>0)&(a.source==group)];ax.plot(z.dose,z.pct,'o-',color=color,label=label,lw=1.6,ms=5)
ax.set_xscale('log');ax.set_xticks([.5,1,3,10,50,100],['0.5','1','3','10','50','100']);ax.set_ylim(0,40);ax.set_ylabel('ATP vs 0 µM at same time (%)');ax.set_xlabel('AG-348 (µM, log scale)');ax.set_title('A   Red cells, 2 h ex vivo',loc='left',weight='bold',fontsize=11,pad=14);ax.legend(fontsize=8,loc='lower right',frameon=False)
ax=axes[1];ax.set_title('B   Randomized blood measurements',loc='left',weight='bold',fontsize=10,pad=14);ax.axvline(0,c='#677383',lw=1);labels=[]
for i,(study,tag) in enumerate([('NCT04770753','NT'),('NCT04770779','T')]):
    for j,term in enumerate(['Day 1','Week 12']):
        y=3-2*i-j;labels.append(tag+'  '+term)
        for col,an,v in [(teal,'ATP',.12),(red,'DPG',-.12)]:
            r=d[(d.study==study)&(d.analyte==an)&d.time.str.contains(term)].iloc[0];ax.errorbar(r['diff'],y+v,xerr=r.hi95-r['diff'],fmt='o',color=col,capsize=3,ms=5,lw=1.5,label=an if i==j==0 else None)
ax.set_yticks(range(3,-1,-1),labels);ax.set_xlabel('Drug − placebo (µg/mL; 95% CI)');ax.set_ylim(-.6,3.6);ax.set_xticks([-100,-50,0,50,100]);ax.legend(loc='lower center',bbox_to_anchor=(.5,-.43),ncol=2,frameon=False,fontsize=9)
ax=axes[2];ax.set_title('C   Red cell 2,3-DPG ex vivo',loc='left',weight='bold',fontsize=10,pad=14)
for i,group in enumerate(['healthy','sickle']):
    for j,(arm,col) in enumerate([('DMSO','#6e7982'),('AG-348',red)]):
        vals=x[(x.type==group)&(x.group==arm)].DPG;xc=i+.32*j;ax.scatter(xc+np.linspace(-.08,.08,len(vals)),vals,s=16,color=col,alpha=.8,label=arm if i==0 else None);ax.plot([xc-.12,xc+.12],[vals.mean()]*2,color='k',lw=1.5)
ax.set_ylim(-15,820);ax.set_ylabel('2,3-DPG (µg/mL)');ax.set_xticks([.16,1.16],['Healthy','Sickle']);ax.legend(fontsize=8,loc='upper right',frameon=False,ncol=2,handletextpad=.2,columnspacing=.5)
fig.savefig(base/'proof/metabolites.png',dpi=190,bbox_inches='tight');plt.close(fig)
