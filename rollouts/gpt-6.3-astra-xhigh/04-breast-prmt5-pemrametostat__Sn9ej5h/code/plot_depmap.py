from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
D=Path('/app/analysis')
b=pd.read_table(D/'depmap_breast_models.tsv')
fig,axes=plt.subplots(1,2,figsize=(10.3,4.4),layout='constrained')
for ax in axes:
 ax.axvspan(0,1,color='#f3f3f3',zorder=0,label='RB1-low range');ax.axvline(1,c='gray',ls=':',lw=1)
 ax.spines[['top','right']].set_visible(False)
 ax.set_xlabel('RB1 expression, log₂(TPM + 1)')
for hi,c,n in [(False,'#797b7f','ESR1 < 2'),(True,'#026a83','ESR1 ≥ 2')]:
 g=b[(b.ESR1_rna.ge(2)==hi)&b.ESR1_rna.notna()]
 for ax,gene in zip(axes,['PRMT5','CDK4']):
  ax.scatter(g.RB1_rna,g[gene],facecolor=c,edgecolor='white',lw=.6,s=38,label=n,alpha=.85,zorder=2)
  ax.axhline(0,c='gray',ls='--',lw=.8,zorder=1)
  ax.set_ylabel(f'{gene} CRISPR gene effect')
  ax.set_title(gene,fontweight='bold',loc='left')
axes[0].legend(frameon=False,loc='lower left',fontsize=8)
fig.suptitle('DepMap 24Q4: fitness after gene knockout in breast cancer models',ha='left',x=.02)
fig.savefig(D/'depmap_rb1_effects.png',dpi=180)
