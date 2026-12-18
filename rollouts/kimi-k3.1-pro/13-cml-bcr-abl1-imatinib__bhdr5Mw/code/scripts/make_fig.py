import pandas as pd,matplotlib.pyplot as plt
import numpy as np
from scipy.stats import mannwhitneyu
m=pd.read_csv('analysis/data/DepMap23Q2_Model.csv').set_index('ModelID')
f=pd.read_csv('analysis/data/DepMap23Q2_OmicsFusionFiltered.csv');pos=set(f.loc[f.FusionName=='BCR--ABL1','ModelID'])
e=pd.read_csv('analysis/data/DepMap23Q2_CRISPRGeneEffect.csv',usecols=['ModelID','ABL1 (25)','BCR (613)','ABL2 (27)']).set_index('ModelID').join(m[['OncotreeLineage']])
e=e[e.OncotreeLineage=='Myeloid']
fig,axs=plt.subplots(1,3,figsize=(9.5,4.5))
for ax,g in zip(axs,['ABL1 (25)','BCR (613)','ABL2 (27)']):
 neg=e.loc[~e.index.isin(pos),g].dropna();pp=e.loc[e.index.isin(pos),g].dropna()
 for x,d,cols in [(0,neg,'#888888'),(1,pp,'#bf3b38')]:
  rng=np.random.default_rng(42);ax.scatter(x+rng.uniform(-0.15,.15,len(d)),d,s=11,c=cols,alpha=.55,edgecolors='none')
  ax.scatter([x],[d.mean()],marker='D',s=55,color=cols,edgecolors='black',linewidth=.5)
 ax.set_xticks([0,1]);ax.set_xticklabels(['other myeloid\nn='+str(neg.shape[0]),'BCR::ABL1+\nn='+str(pp.shape[0])]);ax.set_ylabel('CRISPR gene effect (Chronos)');ax.set_title(g.split(' ')[0]);ax.axhline(0,color='#999',lw=.5)
 ax.text(.95,.96,f'P = {mannwhitneyu(pp,neg).pvalue:.1e}',transform=ax.transAxes,ha='right',va='top',fontsize=9)
fig.suptitle('Fusion-specific ABL1/BCR dependency, DepMap 23Q2')
fig.tight_layout();fig.savefig('analysis/figures/fusion_dependency.png',dpi=160)
# Interaction expression dots with clone identifiers not gene assertions
D=pd.read_csv('analysis/data/valid_drug_deltas_all_ph_lines.csv',index_col=0)
ps=['K562','KU812','JK1','LAMA84','Meg01'];ng=[x for x in D.columns if x not in ps]
fig,ax=plt.subplots(figsize=(8,4.5));sums=pd.DataFrame({'Ph+':D[ps].median(axis=1),'Ph−':D[ng].median(axis=1)})
ax.axhline(0,c='grey',lw=.5);ax.axvline(0,c='grey',lw=.5)
ax.scatter(sums.loc[sorted(D.abs().mean(axis=1).nlargest(350).index),'Ph−'],sums.loc[sorted(D.abs().mean(axis=1).nlargest(350).index),'Ph+'],s=9,color='#5c708e',alpha=.5)
ax.set(xlabel='Median imatinib response, five Ph− lines',ylabel='Median imatinib response, five Ph+ lines',title='Dye-corrected drug response differs by genotype context')
fig.tight_layout();fig.savefig('analysis/figures/Ph_drug_response.png',dpi=160)
