import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, statsmodels.api as sm
from scipy import stats
fig,ax=plt.subplots(2,2,figsize=(11,9))
# A: Allen donor-level GLS vs Braak with GFAP control
s=pd.read_pickle('/app/data/raw/allen_samples.pkl'); L=pd.read_pickle('/app/data/raw/allen_logcpm.pkl')
d=s.groupby('donor_id').braak.first(); 
for g,c in [('GLS','#1f77b4'),('GFAP','#d62728')]:
    y=L.loc[g].groupby(s.donor_id).mean().reindex(d.index); x=d.values+np.random.default_rng(1).normal(0,0.08,len(y))
    ax[0,0].scatter(x,y,s=18,alpha=0.6,color=c,label=f'{g} (Spearman rho={stats.spearmanr(y,d.values)[0]:.2f})')
    b=np.polyfit(d.values,y.values,1); xx=np.array([0,6]); ax[0,0].plot(xx,np.polyval(b,xx),color=c,lw=2)
ax[0,0].set_xlabel('Braak stage (jittered)'); ax[0,0].set_ylabel('bulk log2 CPM (mean of 4 regions)'); ax[0,0].set_title('A  Allen Aging/Dementia/TBI cohort (107 donors)'); ax[0,0].legend(fontsize=8)
# B: GSE131617 by Braak group
X=pd.read_pickle('/app/data/raw/geo/GSE131617_expr.pkl'); S=pd.read_pickle('/app/data/raw/geo/GSE131617_samples.pkl')
for g,c,dy in [('GLS','#1f77b4',0),('GFAP','#d62728',0)]:
    y=X.loc[g].reindex(S.index).groupby(S.subject.values).mean(); dm=S.groupby('subject').braak.first().reindex(y.index)
    m=dm.groupby(dm.values).mean(); grp=[y[dm.values==k].values for k in sorted(dm.unique())]
    ax[0,1].boxplot(grp,positions=range(len(grp)),widths=0.6,showfliers=False,medianprops=dict(color=c),boxprops=dict(color=c),whiskerprops=dict(color=c),capprops=dict(color=c))
    ax[0,1].plot(range(len(grp)),[g_.mean() for g_ in grp],'o-',color=c,label=f'{g} (rho={stats.spearmanr(y,dm.values)[0]:.2f})')
ax[0,1].set_xticks(range(4)); ax[0,1].set_xticklabels(['0','I-II','III-IV','V-VI']); ax[0,1].set_xlabel('Braak NFT stage'); ax[0,1].set_ylabel('expression (log2, donor mean)'); ax[0,1].set_title('B  GSE131617 independent cohort (71 subjects)'); ax[0,1].legend(fontsize=8)
# C: crizotinib vs GLS-KD signature by dose
R=pd.read_csv('/app/analysis/tables/criz_vs_GLSKD_by_dose.csv'); R=R.dropna(subset=['criz_mean'])
ax[1,0].errorbar(R.dose_uM,R.criz_mean,yerr=None,marker='o',color='#9467bd',label='crizotinib')
ax[1,0].plot(R.dose_uM,R.other_mean,'s--',color='gray',label='all other compounds (mean)')
ax[1,0].fill_between(R.dose_uM,R.other_mean-R.other_sd,R.other_mean+R.other_sd,color='gray',alpha=0.2,label='other compounds ± 1 SD')
ax[1,0].axhline(0,color='k',lw=0.5); ax[1,0].set_xscale('log'); ax[1,0].set_xlabel('crizotinib concentration (uM), 24 h'); ax[1,0].set_ylabel('similarity to siGLS signature (Pearson r)'); ax[1,0].set_title('C  L1000: crizotinib vs GLS knockdown (GSE75793)'); ax[1,0].legend(fontsize=8)
# D: docking
D=pd.read_csv('/app/analysis/tables/docking_scores.csv').pivot(index='ligand',columns='receptor',values='vina_kcal')
im=ax[1,1].imshow(D.values,cmap='RdYlGn_r',vmin=-11,vmax=-5)
ax[1,1].set_xticks(range(D.shape[1])); ax[1,1].set_xticklabels(D.columns,rotation=30,ha='right',fontsize=8); ax[1,1].set_yticks(range(D.shape[0])); ax[1,1].set_yticklabels(D.index,fontsize=8)
for i in range(D.shape[0]):
    for j in range(D.shape[1]): ax[1,1].text(j,i,f'{D.values[i,j]:.1f}',ha='center',va='center',fontsize=8)
ax[1,1].set_title('D  Vina scores (kcal/mol)'); fig.colorbar(im,ax=ax[1,1],fraction=0.04)
plt.tight_layout(); plt.savefig('/app/analysis/figures/summary.png',dpi=130); print('saved')
