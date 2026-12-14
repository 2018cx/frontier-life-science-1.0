from pathlib import Path
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
out=Path('analysis/results')
plt.rcParams.update({'font.size':9})
# AD association forest
study=pd.read_csv(out/'GLS_AD_study_effects.tsv',sep='\t');meta=pd.read_csv(out/'GLS_AD_meta.tsv',sep='\t').iloc[0]
fig,ax=plt.subplots(figsize=(7,3.6));y=np.arange(len(study))[::-1]
ax.errorbar(study['effect'],y,xerr=1.96*study['se'],fmt='o',color='#3182bd',capsize=3,label='Cohort contrast')
ax.axvline(0,color='grey',lw=.8);ax.axvline(meta['effect'],color='#e6550d',ls='--',lw=1,label='Exploratory fixed-effect meta')
ax.set_yticks(y,study['study']);ax.set_xlabel('GLS log2 expression contrast (positive = higher in AD/high pathology)');ax.legend(frameon=False,loc='lower right');fig.tight_layout();fig.savefig(out/'GLS_AD_association_forest.png',dpi=180);plt.close(fig)
# crizotinib GLS perturbation
study=pd.read_csv(out/'crizotinib_GLS_study_effects.tsv',sep='\t');meta=pd.read_csv(out/'crizotinib_GLS_meta.tsv',sep='\t').iloc[1]
fig,ax=plt.subplots(figsize=(7,2.8));y=np.arange(len(study))[::-1]
ax.errorbar(study['effect'],y,xerr=1.96*study['se'],fmt='o',color='#756bb1',capsize=3,label='Crizotinib - control')
ax.axvline(0,color='grey',lw=.8);ax.axvline(meta['effect'],color='#e6550d',ls='--',lw=1,label='Random-effects meta')
ax.set_yticks(y,study['dataset']);ax.set_xlabel('GLS log2 mRNA change (negative = lower after crizotinib)');ax.legend(frameon=False,loc='lower right');fig.tight_layout();fig.savefig(out/'crizotinib_GLS_perturbation_forest.png',dpi=180);plt.close(fig)
print('figures written')
