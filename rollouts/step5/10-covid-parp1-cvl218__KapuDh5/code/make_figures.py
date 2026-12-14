from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

OUT=Path('analysis/results'); FIG=OUT/'figures'; FIG.mkdir(exist_ok=True)
sns.set_theme(style='whitegrid',context='notebook')
primary=['parp1_machinery','parthanatos_associated','regulated_cell_death','antiviral_interferon','inflammation','ifn_gamma']
labels={'parp1_machinery':'PARP1 machinery','parthanatos_associated':'Parthanatos-associated','regulated_cell_death':'Regulated cell death','antiviral_interferon':'Antiviral interferon','inflammation':'Inflammation','ifn_gamma':'IFN-gamma','housekeeping_control':'Housekeeping control'}

lethal=pd.read_csv(OUT/'lethal_module_effects.csv')
mat=lethal[lethal.feature.isin(primary)].pivot(index='cell_type',columns='feature',values='mean_difference_a_minus_b').reindex(columns=primary)
sig=lethal[lethal.feature.isin(primary)].pivot(index='cell_type',columns='feature',values='q_permutation').reindex(index=mat.index,columns=primary)
fig,ax=plt.subplots(figsize=(10,10))
sns.heatmap(mat,cmap='vlag',center=0,annot=True,fmt='.2f',linewidths=.5,ax=ax,cbar_kws={'label':'COVID - normal (mean log1p CPM module score)'})
for i in range(mat.shape[0]):
 for j in range(mat.shape[1]):
  if pd.notna(sig.iloc[i,j]) and sig.iloc[i,j]<.05: ax.text(j,i-.68,'*',ha='center',va='center',color='black',fontsize=14,fontweight='bold')
ax.set_xticklabels([labels[x] for x in primary],rotation=35,ha='right');ax.set_ylabel('');ax.set_title('Lethal COVID-19 lung versus control lung\n* donor-level permutation q < 0.05')
fig.tight_layout();fig.savefig(FIG/'lethal_module_effects.png',dpi=180);plt.close(fig)

pbmc=pd.read_csv(OUT/'pbmc_severity_module_correlations.csv')
mat=pbmc[pbmc.feature.isin(primary)].pivot(index='cell_type',columns='feature',values='spearman_rho').reindex(columns=primary)
fig,ax=plt.subplots(figsize=(10,7))
sns.heatmap(mat,cmap='vlag',center=0,annot=True,fmt='.2f',linewidths=.5,ax=ax,cbar_kws={'label':'Spearman rho with donor WHO-max category'})
ax.set_xticklabels([labels[x] for x in primary],rotation=35,ha='right');ax.set_ylabel('');ax.set_title('PBMC severity gradient, 14 COVID-19 donors\nNo module survived FDR q < 0.05')
fig.tight_layout();fig.savefig(FIG/'pbmc_severity_correlations.png',dpi=180);plt.close(fig)

infection=pd.read_csv(OUT/'infection_module_effects.csv')
mat=infection[infection.feature.isin(primary)].pivot(index='cell_type',columns='feature',values='wa1_minus_mock').reindex(columns=primary)
fig,ax=plt.subplots(figsize=(10,9))
sns.heatmap(mat,cmap='vlag',center=0,annot=True,fmt='.2f',linewidths=.5,ax=ax,cbar_kws={'label':'WA1 - Mock (mean log1p CPM module score)'})
ax.set_xticklabels([labels[x] for x in primary],rotation=35,ha='right');ax.set_ylabel('');ax.set_title('SARS-CoV-2 WA1 versus mock, infection 1\nOne donor; descriptive contrasts only')
fig.tight_layout();fig.savefig(FIG/'infection_module_effects.png',dpi=180);plt.close(fig)
print('wrote',list(FIG.glob('*.png')))
