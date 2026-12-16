import numpy as np,pandas as pd,matplotlib.pyplot as plt,seaborn as sns
from pathlib import Path
out=Path('/app/analysis/figures');out.mkdir(exist_ok=True)
sns.set_theme(style='whitegrid',font_scale=1.0)
# TCGA driver landscape
c=pd.read_csv('/app/analysis/outputs/tcga_skcm_case_driver_status.tsv',sep='\t')
labels=['BRAF V600E','BRAF V600K','BRAF V600R','RAS hotspot','Neither']
vals=[int(c.BRAF_V600E.sum()),int(c.BRAF_V600K.sum()),int(c.BRAF_V600R.sum()),int(c.RAS_hotspot.sum()),int((~c.BRAF_V600 & ~c.RAS_hotspot).sum())]
fig,ax=plt.subplots(figsize=(7,4));ax.bar(labels,vals,color=['#b2182b','#ef8a62','#fddbc7','#2166ac','#bdbdbd']);ax.set_ylabel('TCGA-SKCM cases');ax.set_title('Codon-reconstructed BRAF V600 and RAS hotspot status')
for i,v in enumerate(vals):ax.text(i,v+4,str(v),ha='center')
ax.tick_params(axis='x',rotation=20);fig.tight_layout();fig.savefig(out/'tcga_driver_landscape.png',dpi=180);plt.close(fig)
# DepMap processed and raw BRAF dependency
p=pd.read_csv('/app/analysis/outputs/depmap24q4_cutaneous_melanoma_crispr.tsv',sep='\t')
p=p[p.has_DNA_profile & p['BRAF (673)'].notna()].copy();p['group']=np.where(p.BRAF_V600E,'BRAF V600E','BRAF V600 WT')
r=pd.read_csv('/app/analysis/outputs/depmap24q4_melanoma_rawcount_model_scores.tsv',sep='\t');r['group']=np.where(r.BRAF_V600E,'BRAF V600E','BRAF V600 WT')
fig,axs=plt.subplots(1,2,figsize=(10,4.2))
sns.boxplot(data=p,x='group',y='BRAF (673)',hue='group',legend=False,showfliers=False,ax=axs[0],palette=['#b2182b','#2166ac'])
sns.stripplot(data=p,x='group',y='BRAF (673)',color='black',alpha=.45,size=3,ax=axs[0]);axs[0].axhline(-0.5,ls='--',c='grey',lw=1);axs[0].set_title('Chronos BRAF gene effect');axs[0].set_xlabel('');axs[0].set_ylabel('Gene effect (more negative = stronger dependency)')
sns.boxplot(data=r,x='group',y='BRAF_depletion',hue='group',legend=False,showfliers=False,ax=axs[1],palette=['#b2182b','#2166ac'])
sns.stripplot(data=r,x='group',y='BRAF_depletion',color='black',alpha=.45,size=3,ax=axs[1]);axs[1].set_title('Raw Avana read-count BRAF depletion');axs[1].set_xlabel('');axs[1].set_ylabel('log2 depletion vs nonessential guides')
fig.suptitle('BRAF dependency in cutaneous melanoma models');fig.tight_layout();fig.savefig(out/'depmap_braf_dependency.png',dpi=180);plt.close(fig)
# Vemurafenib cellular selectivity
v=pd.read_csv('/app/analysis/outputs/GSE188469_vemurafenib_contrasts.tsv',sep='\t')
v=v[(v.hours==24)&v.cell_line.isin(['MaMel21','MaMel63a','SBcl2','WM3438'])].copy();v['group']=np.where(v.cell_line.isin(['MaMel21','MaMel63a']),'BRAF V600E','BRAF WT')
fig,axs=plt.subplots(1,2,figsize=(10,4.2))
sns.barplot(data=v,x='cell_line',y='signature_score_delta',hue='group',legend=False,ax=axs[0],palette=['#b2182b','#2166ac']);axs[0].axhline(0,c='black',lw=.8);axs[0].set_title('Independent A375 response score');axs[0].set_ylabel('Vemurafenib - DMSO');axs[0].set_xlabel('')
sns.barplot(data=v,x='cell_line',y='MAPK_panel_mean_log2FC',hue='group',legend=False,ax=axs[1],palette=['#b2182b','#2166ac']);axs[1].axhline(0,c='black',lw=.8);axs[1].set_title('Prespecified MAPK output panel');axs[1].set_ylabel('Mean log2 fold change');axs[1].set_xlabel('')
fig.suptitle('2 µM vemurafenib, 24 h (GSE188469)');fig.tight_layout();fig.savefig(out/'vemurafenib_cellular_selectivity.png',dpi=180);plt.close(fig)
print('wrote',sorted(x.name for x in out.glob('*.png')))
