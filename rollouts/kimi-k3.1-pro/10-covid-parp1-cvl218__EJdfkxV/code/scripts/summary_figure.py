import json
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
O=Path('/app/analysis/tables'); F=Path('/app/analysis/figures')
plt.rcParams.update({'figure.dpi':150,'font.size':9})
fig,axes=plt.subplots(1,3,figsize=(12,4.5))
meta=pd.read_csv(O/'blood_sample_scores.tsv',sep='\t',index_col=0)
for ax,score,title in zip(axes[:2],['PARP1_log2TPM','inflammation'],['PARP1 log2TPM','Inflammation log2TPM']):
 x=meta.loc[meta.case,score].values;groups=[list(meta.loc[meta.case & meta.icu.eq(i),score]) for i in [0,1]]
 ax.boxplot(groups,tick_labels=['nonICU','ICU'],showfliers=False)
 for i,g in enumerate(groups,1):ax.scatter(np.random.default_rng(i).normal(i,.035,len(g)),g,alpha=.22,s=7,color='black')
 ax.set_ylabel('log2(TPM+0.1)');ax.set_title(title);ax.grid(axis='y',alpha=.3)
prof=pd.read_csv(O/'BALF_mild_healthy_pseudobulk.tsv',sep='\t')
prof=prof.sort_values('log2_ratio_median')
colors=['#0070A0' if g in ['PARP1','PARP14'] else '#a3a3a3' for g in prof.gene]
axes[2].barh(prof.gene,prof.log2_ratio_median,color=colors)
axes[2].set_xlabel('macrophage mild/healthy median log2 ratio');axes[2].set_title('Raw BALF pseudobulk (n=3/group)')
fig.tight_layout();fig.savefig(F/'omics_contrasts.svg');fig.savefig(F/'omics_contrasts.png')
