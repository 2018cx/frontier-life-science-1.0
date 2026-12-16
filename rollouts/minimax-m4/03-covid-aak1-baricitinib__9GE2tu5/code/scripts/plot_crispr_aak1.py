import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
ROOT=Path('/app/analysis')
g=pd.read_csv(ROOT/'tables/crispr/aak1_guide_details.tsv',sep='\t')
g=g[g.baseMean>=10].copy()
s=pd.read_csv(ROOT/'tables/crispr/focus_genes.tsv',sep='\t')
order=['GSE178699_VERO','GSE178699_HUH7','GSE178699_CALU3','GSE178699_CACO2','GSE178699_HEK293','GSE162038_HUH75','GSE197962_CALU3_WT','GSE197962_CALU3_Alpha','GSE197962_CALU3_Beta','GSE197962_CALU3_POOLED','GSE209750_A549','GSE335103_H23']
labels={'GSE178699_VERO':'Vero E6','GSE178699_HUH7':'Huh-7','GSE178699_CALU3':'Calu-3','GSE178699_CACO2':'Caco-2','GSE178699_HEK293':'HEK293+ACE2/TMPRSS2','GSE162038_HUH75':'Huh-7.5','GSE197962_CALU3_WT':'Calu-3 WT','GSE197962_CALU3_Alpha':'Calu-3 Alpha','GSE197962_CALU3_Beta':'Calu-3 Beta','GSE197962_CALU3_POOLED':'Calu-3 pooled variants','GSE209750_A549':'A549-ACE2','GSE335103_H23':'NCI-H23-ACE2'}
fig,ax=plt.subplots(figsize=(8.2,6.4))
rng=np.random.default_rng(7)
for y,c in enumerate(order):
 x=g[g.contrast==c].log2FoldChange.to_numpy()
 jitter=rng.uniform(-0.16,0.16,len(x))
 ax.scatter(x,y+jitter,s=20,color='#546e7a',alpha=.75,zorder=2)
 row=s[(s.contrast==c)&(s.gene=='AAK1')].iloc[0]
 ax.plot([row.median_log2fc],[y],marker='D',color='#d84315',ms=7,zorder=3)
 ax.text(4.9,y,f"q={row.q_positive:.3g}",va='center',ha='left',fontsize=8)
ax.axvline(0,color='black',lw=1)
ax.set_yticks(range(len(order))); ax.set_yticklabels([labels[c] for c in order])
ax.invert_yaxis(); ax.set_xlim(-5.3,6.2)
ax.set_xlabel('AAK1 guide log2 fold-change, infected / time-matched control')
ax.set_title('AAK1 knockout does not show reproducible enrichment')
ax.grid(axis='x',alpha=.25)
fig.tight_layout(); fig.savefig(ROOT/'figures/aak1_crispr_contrasts.png',dpi=180)
