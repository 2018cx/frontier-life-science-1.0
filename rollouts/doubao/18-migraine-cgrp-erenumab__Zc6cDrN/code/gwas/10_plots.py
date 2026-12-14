import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
G='/app/analysis/gwas'
m=pd.read_csv(f'{G}/meta_windows.tsv',sep='\t',dtype={'chr':str})
genes={'CALCA_CALCB':(14904997,15083701,['CALCA','CALCB']),
       'CALCRL':(187341946,187448506,['CALCRL']),
       'RAMP1':(237858893,237923438,['RAMP1'])}
fig,axes=plt.subplots(3,1,figsize=(10,11))
for ax,(locus,(glo,ghi,gn)) in zip(axes,genes.items()):
    d=m[m.locus==locus].copy()
    ax.scatter(d.pos/1e6,-np.log10(d.p),s=8,alpha=.45,label='FinnGen',color='#888')
    ax.scatter(d.pos/1e6,-np.log10(d.p_uk),s=8,alpha=.45,label='UKB',color='#1f77b4')
    ax.scatter(d.pos/1e6,-np.log10(d.meta_p),s=7,alpha=.55,label='IVW meta (2 cohorts)',color='#d62728')
    ax.axhline(-np.log10(5e-8),ls='--',c='k',lw=.8)
    ax.axvspan(glo/1e6,ghi/1e6,color='green',alpha=.12)
    ax.text((glo/1e6+ghi/1e6)/2,ax.get_ylim()[1]*0.95,'/'.join(gn),ha='center',color='green',fontsize=9)
    ax.set_title(locus); ax.set_ylabel('-log10 p'); ax.legend(fontsize=7,loc='upper right')
axes[-1].set_xlabel('GRCh38 position (Mb)')
plt.tight_layout(); plt.savefig('/app/analysis/figures/regional_association.png',dpi=130)
print('saved regional plot; variants per locus:')
print(m.groupby('locus').size())
