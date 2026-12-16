import os
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
OUT='/app/analysis/figures'; os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.size':9,'figure.dpi':160})
# 1 pTau vs Braak and MAPT expression
m=pd.read_csv('/app/analysis/tables/GSE160936_metadata.tsv',sep='\t')
D=m.groupby('donor').agg(ptau=('ptau_pct','mean'),braak=('braak','mean'),disease=('disease_state','first')).reset_index()
fig,ax=plt.subplots(1,2,figsize=(8,3.2))
for disease,g in D.groupby('disease'):
 ax[0].scatter(g.braak,g.ptau,label=disease,s=35,alpha=.8)
ax[0].set_xlabel('Braak tangle stage'); ax[0].set_ylabel('pTau-positive cells (%)'); ax[0].legend(frameon=False,fontsize=7); ax[0].set_title('GSE160936: direct pTau pathology')
r=pd.read_csv('/app/analysis/tables/GSE160936_donor_celltype.tsv',sep='\t')
for ct,color in [('all','black'),('neuron','tab:blue')]:
 z=r[(r.celltype==ct)&(r.gene=='MAPT')]
 ax[1].scatter(z.ptau_pct,z.log2cpm,label=ct,s=35,alpha=.8,c=color)
ax[1].set_xlabel('Mean pTau-positive cells (%)'); ax[1].set_ylabel('MAPT log2(CPM+1)'); ax[1].legend(frameon=False,fontsize=7); ax[1].set_title('MAPT mRNA is not a strong pTau proxy')
fig.tight_layout(); fig.savefig(f'{OUT}/disease_ptau_mapt.png'); plt.close(fig)
# 2 AT8 paired
x=pd.read_csv('/app/analysis/tables/GSE129308_selected_expression.tsv',sep='\t')
x=x[x.is_primary & (x.group=='AD') & x.sort.isin(['MAP2','AT8'])]
fig,ax=plt.subplots(figsize=(4.2,3.2))
for d,g in x.groupby('donor'):
 a=g[g.sort=='AT8'].MAPT.iloc[0]; b=g[g.sort=='MAP2'].MAPT.iloc[0]
 ax.plot([0,1],[b,a],marker='o',alpha=.7)
ax.set_xticks([0,1]); ax.set_xticklabels(['MAP2+ NFT-free','AT8+ NFT-bearing']); ax.set_ylabel('MAPT log2(CPM+1)'); ax.set_title('GSE129308 paired AD donors')
fig.tight_layout(); fig.savefig(f'{OUT}/at8_mapt.png'); plt.close(fig)
# 3 drug assay contrast
p=pd.read_csv('/app/analysis/tables/pubchem_pde5a_sildenafil.tsv',sep='\t'); p['val_uM']=pd.to_numeric(p['Activity Value [uM]'],errors='coerce'); y=p[(p['Activity Outcome']=='Active')&p.val_uM.notna()]
t=pd.read_csv('/app/analysis/tables/pubchem_tau_full_sildenafil.tsv',sep='\t')
fig,ax=plt.subplots(1,2,figsize=(8,3.2))
ax[0].scatter(np.log10(y.val_uM),np.arange(len(y)),s=18,c='tab:green'); ax[0].set_xlabel('log10 PDE5A IC50 (µM)'); ax[0].set_ylabel('Active assay record'); ax[0].set_title('Sildenafil–PDE5A raw assays')
# tau max response by record
vals=pd.to_numeric(t['Max_Response'],errors='coerce'); ax[1].scatter(np.arange(len(vals)),vals,c='tab:red',s=30); ax[1].axhline(0,c='gray',lw=.8); ax[1].set_xlabel('Tau assay SID record'); ax[1].set_ylabel('Max response (% control)'); ax[1].set_title('Sildenafil–tau fibrillization assays')
fig.tight_layout(); fig.savefig(f'{OUT}/drug_assay_contrast.png'); plt.close(fig)
# 4 sildenafil dose response
r=pd.read_csv('/app/analysis/tables/GSE254742_dose_differences.tsv',sep='\t'); z=r[r.gene=='MAPT']
fig,ax=plt.subplots(figsize=(4.4,3.2)); ax.plot(z.dose,z.mean_diff,marker='o'); ax.fill_between(z.dose,z.diff_rep1,z.diff_rep2,alpha=.2); ax.axhline(0,c='gray',lw=.8); ax.set_xlabel('Sildenafil (µM)'); ax.set_ylabel('MAPT log2(CPM+1) vs DMSO'); ax.set_title('GSE254742 AD iPSC neurons (n=2 replicates)')
fig.tight_layout(); fig.savefig(f'{OUT}/sildenafil_mapt_dose.png'); plt.close(fig)
print('figures',os.listdir(OUT))
