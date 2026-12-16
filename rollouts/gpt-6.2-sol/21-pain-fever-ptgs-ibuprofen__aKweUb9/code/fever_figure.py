from pathlib import Path
import numpy as np
from openpyxl import load_workbook
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
P=Path('/app'); r=list(load_workbook(P/'data/raw/fever-pge2.xlsx',read_only=True,data_only=True)['Fig1C'].values)
time=r[1][2:]; colors=['#00777A','#A23B20']; fig,axes=plt.subplots(1,2,figsize=(8.2,3.2),sharey=True,layout='constrained')
for ax,n,label in zip(axes,(2,14),('Brown adipose tissue','Rectal temperature')):
    ax.axhline(0,color='#a7a7a7',lw=.7);ax.axvline(0,color='#4A4A4A',lw=.8,ls=':')
    for start,col in zip((n,n+6),colors):
        v=np.array([row[2:] for row in r[start:start+6]],dtype=float); ax.plot(time,v.T,color=col,alpha=.22,lw=.9);ax.plot(time,v.mean(axis=0),color=col,lw=2.2)
    ax.set(title=label,xlabel='Minutes after injection',xlim=(-5,20));ax.spines[['right','top']].set_visible(False)
axes[0].set_ylabel('Change from injection temperature (°C)')
fig.legend([Line2D([],[],color=c,lw=2) for c in colors],['Saline','PGE₂'],loc='outside upper center',ncol=2,frameon=False)
fig.savefig(P/'analysis/figures/fever-timeseries.png',dpi=200)
