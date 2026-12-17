import os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
mpl.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':'#334258','xtick.color':'#334258','ytick.color':'#334258','axes.edgecolor':'#c2c8d1','axes.titleweight':'bold','text.color':'#152b46','axes.titlepad':12,'savefig.bbox':'tight'})
blue='#1263a2';red='#c54624';teal='#008379';purple='#813da1';ink='#1a2b46';gray='#8798ac'
A,S,M=[pd.read_csv('tables/'+x+'.csv') for x in ['ACT_TCx','SEA','memory10']]
rng=np.random.default_rng(42)
def prep(ax,title):
 ax.set_title(title,loc='left');ax.grid(axis='y',color='#e4e8f0',lw=.8);ax.set_axisbelow(True);ax.tick_params(length=0,pad=6)
f,axes=plt.subplots(1,3,figsize=(13.5,4.3),layout='constrained');
for ax,d,x,title,label in zip(axes,[A,S],['cerad','thal'],['A   ACT  ·  Temporal cortex','B   SEA-AD  ·  MTG grey matter'],['CERAD plaque score','Thal amyloid phase']):
 prep(ax,title);y=d.at8;ax.set_yscale('log');ax.scatter(d[x]+rng.uniform(-.21,.21,len(y)),y,c=np.where(d.dem,red,blue),s=21,alpha=.78,linewidths=.3,edgecolors='white');a=d.groupby(x).at8.median();ax.hlines(a,a.index-.32,a.index+.32,color=ink,lw=2.4);ax.set_xticks(a.index,[f'{i}\n({sum(d[x]==i)})' for i in a.index]);ax.set_xlabel(label+'  (donors)');ax.set_ylabel('AT8 area, as deposited' if x=='cerad' else 'AT8-positive area (%)');
ax=axes[2];prep(ax,'C   SEA-AD  ·  Prior memory change');ax.set_xscale('log');ax.axhline(0,c=gray,ls='--',lw=.9);ax.scatter(M.at8,M.slope,c=np.where(M.dem,red,blue),s=23,alpha=.8,linewidths=.3,edgecolors='white');ax.set_xlabel('MTG AT8-positive area (%)');ax.set_ylabel('Memory score change per year');ax.set_yticks([-.4,-.3,-.2,-.1,0,.1]);
f.legend(handles=[Line2D([],[],color=c,marker='o',lw=0,label=l) for c,l in [(blue,'No dementia'),(red,'Dementia')]]+[Line2D([],[],color=ink,lw=2.4,label='Stage median (A, B)')],ncol=3,frameon=False,loc='outside lower center');f.savefig('figures/tissue.png',dpi=165);plt.close(f)
Q=pd.read_csv('tables/qhts.csv');f,axes=plt.subplots(2,2,figsize=(11,7.5),layout='constrained');
for ax,i,ttl in zip(axes.ravel(),[1460,1468,1463],['A   Fibril dye fluorescence  ·  1460','B   Tau fluorescence polarization  ·  1468','C   Total fluorescence control  ·  1463']):
 prep(ax,ttl);u=Q[Q.AID==i];a=u.iloc[:6];ax.fill_between(a.uM,a.p05,a.p95,color='#e2e8f0');ax.plot(a.uM,a['median'],ls='--',c=gray,label='Library median');ax.axhline(0,c=ink,lw=.6);ax.set_xscale('log');ax.set_ylim(-48,22);ax.set_ylabel('Normalized activity (%)');ax.set_xlabel('Concentration (µM)');
 for (sid,v),col in zip(u.groupby('SID'),[blue,red]):ax.plot(v.uM,v.value,'o-',color=col,ms=4.5,label=str(sid))
 if i==1460:ax.legend(ncol=3,loc='lower left',fontsize=8,frameon=False)
ax=axes[1,1];prep(ax,'D   AD-derived neurons  ·  RNA, day 5');r=pd.read_csv('tables/drugfull.csv.gz');ax.axhline(0,c=gray,lw=.8,ls='--');
for name,col,off in [('MAPT',blue,-2.5),('PDE5A',purple,0),('DDIT3',red,2.5)]:
 u=r[r.gene==name];ax.errorbar(u.dose+off,u.log2FoldChange,yerr=u.lfcSE*1.96,c=col,fmt='o-',ms=4.5,capsize=3,label=name)
ax.set_ylabel('log₂ fold change vs DMSO');ax.set_xlabel('Sildenafil (µM)');ax.set_xticks([10,25,50,75,100]);ax.legend(loc='upper left',ncol=3,frameon=False,fontsize=8);f.savefig('figures/drug.png',dpi=160)
