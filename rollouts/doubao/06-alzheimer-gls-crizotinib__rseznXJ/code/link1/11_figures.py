import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Fig 1: GLS vs Braak in two bulk cohorts + astrocyte pseudobulk
d1=pd.read_csv('/app/analysis/link1/results/sample_gls_values.csv')
d2=pd.read_csv('/app/analysis/link1/results/gse48350_sample_gls.csv')
pb=pd.read_csv('/app/analysis/link1/results/seaad_donor_labeled.csv')
fig,ax=plt.subplots(1,3,figsize=(15,4.2))
a=ax[0]
d1=d1[d1.braak<=6]; g=d1.groupby('braak')['GLS'].agg(['mean','sem','count'])
a.errorbar(g.index,g['mean'],yerr=g['sem'].fillna(0),fmt='o-',color='#c0392b',capsize=3)
a.set_title('GSE84422 bulk (17 regions, n=951 arrays)'); a.set_xlabel('Braak NFT stage'); a.set_ylabel('GLS expression (log2, RMA)')
a2=ax[1]
dd=d2.dropna(subset=['braak'])
g=dd.groupby('braak')['GLS'].agg(['mean','sem','count'])
a2.errorbar(g.index,g['mean'],yerr=g['sem'].fillna(0),fmt='s-',color='#2471a3',capsize=3)
a2.set_title('GSE48350 bulk, within AD (n=77 arrays)'); a2.set_xlabel('Braak stage'); a2.set_ylabel('GLS expression (log2)')
a3=ax[2]
g=pb.groupby('braak_num')['GLS'].agg(['mean','sem','count'])
a3.errorbar(g.index,g['mean'],yerr=g['sem'].fillna(0),fmt='^-',color='#1e8449',capsize=3)
a3.set_title('SEA-AD astrocyte pseudobulk (n=84 donors)'); a3.set_xlabel('Braak stage'); a3.set_ylabel('GLS mean log-norm in astrocytes')
for x in ax: x.grid(alpha=.3)
plt.tight_layout(); plt.savefig('/app/analysis/link1/results/fig1_gls_braak.png',dpi=130); plt.close()

# Fig 2: co-expression identity (bulk) and astrocyte donor-level
co=pd.read_csv('/app/analysis/link2/../link1/results/gls_coexpression.csv')
fig,ax=plt.subplots(1,2,figsize=(13,5))
top=pd.concat([co.head(12),co.tail(12)])
colors=top['group'].map({'neuron':'#2471a3','glutamate_signaling':'#7d3c98','astrocyte_reactive':'#c0392b','astrocyte_homeostatic':'#1e8449','microglia':'#7e5109','oligodendrocyte':'#566573','ad_core':'#117864'})
ax[0].barh(range(len(top)),top['spearman'],color=colors.values)
ax[0].set_yticks(range(len(top))); ax[0].set_yticklabels(top['gene']); ax[0].invert_yaxis()
ax[0].set_title('Bulk GLS co-expression (GSE84422, n=951)'); ax[0].set_xlabel('Spearman rho with GLS'); ax[0].axvline(0,color='k',lw=.8); ax[0].grid(alpha=.3)
sc=pd.read_csv('/app/analysis/link1/results/seaad_gls_coexpression_astrocytes.csv').sort_values('rho')
ax[1].barh(range(len(sc)),sc['rho'],color=['#c0392b' if p<.05 else '#95a5a6' for p in sc['p']])
ax[1].set_yticks(range(len(sc))); ax[1].set_yticklabels(sc['gene']); ax[1].set_title('Astrocyte GLS co-expression (SEA-AD donors)')
ax[1].set_xlabel('donor-level Spearman rho'); ax[1].axvline(0,color='k',lw=.8); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig('/app/analysis/link1/results/fig2_coexpression.png',dpi=130); plt.close()

# Fig 3: docking score comparison
dk=pd.read_csv('/app/analysis/link2/results/docking_summary.csv')
piv=dk.pivot_table(index='ligand',columns=['receptor','site'],values='top_affinity')
fig,ax=plt.subplots(figsize=(9,4.5))
piv.plot(kind='bar',ax=ax,width=.8)
ax.set_ylabel('Vina top affinity (kcal/mol)'); ax.set_title('Docking scores across GLS sites (lower = better predicted fit)')
ax.grid(axis='y',alpha=.3); ax.set_xlabel(''); plt.xticks(rotation=0)
plt.tight_layout(); plt.savefig('/app/analysis/link2/results/fig3_docking.png',dpi=130); plt.close()
print('figures written')
