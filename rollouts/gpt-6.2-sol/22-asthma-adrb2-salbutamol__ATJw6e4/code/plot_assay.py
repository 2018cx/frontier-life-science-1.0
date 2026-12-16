from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
root=Path('analysis'); df=pd.read_csv(root/'tables/tox21_points.csv'); fits=pd.read_csv(root/'tables/tox21_fits.csv'); colors=['#146f83','#98712d','#834c85']; names=['Salbutamol SID 144207998','Salbutamol SID 170465034','Isoproterenol control','Colchicine comparator']; fig,axs=plt.subplots(2,2,figsize=(9.1,6.3),sharey=True,sharex=True,layout='constrained')
for (sid,x),ax,name in zip(df.groupby('SID',sort=False),axs.flat,names):
    for num,d in x.groupby('replicate'):
        c=colors[num-1]; ax.scatter(d.uM,d.ratio_response,color=c,s=18,label=f'Run {num}',zorder=2)
        f=fits[(fits.SID==sid)&(fits.replicate==num)]
        if len(f):
            f=f.iloc[0]; xx=np.geomspace(d.uM.min(),d.uM.max(),200); yy=f.bottom+(f.top-f.bottom)/(1+(f.AC50_uM/xx)**f.Hill); ax.plot(xx,yy,c=c,lw=1.3,zorder=1)
    ax.set_title(name,loc='left',fontsize=11,fontweight='bold');ax.set_xscale('log');ax.axhline(0,color='#d0d0d0',lw=.7,zorder=0);ax.spines[['top','right']].set_visible(False)
axs[0,0].legend(loc='upper left',fontsize=8,frameon=False,ncol=3)
fig.supxlabel('Nominal bath concentration (µM)',fontsize=11);fig.supylabel('Deposited ratio activity (%)',fontsize=11);fig.suptitle('Human ADRB2 cAMP assay: raw response points and independent fits',fontsize=14)
fig.savefig(root/'figures/tox21_response.png',dpi=180)
