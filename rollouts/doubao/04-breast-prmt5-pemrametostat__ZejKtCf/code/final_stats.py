import pandas as pd, numpy as np, json, warnings
from scipy import stats
warnings.filterwarnings('ignore')
D='/app/data/depmap'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
dep24=pd.read_csv(f'{D}/CRISPRGeneDependency_24q4.csv', index_col=0)
qc=pd.read_csv(f'{D}/AchillesScreenQCReport_24q4.csv')
pcol=lambda d,g: d.columns[d.columns.str.startswith(g+' ')][0]
br=pd.read_csv('inputs/breast_screened.csv').dropna(subset=['prmt5_chronos'])
rng=np.random.default_rng(7)

# bootstrap CI for breast RB1 contrast (Chronos)
a=br.loc[br.rb1_loss_strict,'prmt5_chronos'].values; b=br.loc[~br.rb1_loss_strict,'prmt5_chronos'].values
boots=[rng.choice(a,len(a)).mean()-rng.choice(b,len(b)).mean() for _ in range(10000)]
print('Breast RB1loss-WT mean diff %.4f, bootstrap 95%% CI [%.3f, %.3f]'%(a.mean()-b.mean(), *np.percentile(boots,[2.5,97.5])))
# ER contrast
e1=br.loc[br.ER_pos,'prmt5_chronos'].values; e0=br.loc[~br.ER_pos,'prmt5_chronos'].values
bootE=[rng.choice(e1,len(e1)).mean()-rng.choice(e0,len(e0)).mean() for _ in range(10000)]
print('Breast ER+ - ER- mean diff %.4f, CI [%.3f, %.3f]'%(e1.mean()-e0.mean(), *np.percentile(bootE,[2.5,97.5])))

# pan-cancer CI for RB1 beta
pan=pd.read_csv('inputs/pan2019_master.csv').dropna(subset=['prmt5_chronos'])
L=pd.get_dummies(pan.LINEAGE.fillna('NA'),drop_first=True).astype(float)
X=np.column_stack([np.ones(len(pan)),pan.rb1_loss_strict.astype(float),L.values]); y=pan.prmt5_chronos.values
B=np.linalg.pinv(X.T@X)@X.T@y; resid=y-X@B
se=np.sqrt((resid**2).sum()/(len(y)-X.shape[1])*np.linalg.pinv(X.T@X)[1,1])
print('Pan-cancer RB1 beta %.4f, 95%% CI [%.3f, %.3f]'%(B[1], B[1]-1.96*se, B[1]+1.96*se))

# dependency probability context
pp=dep24[pcol(dep24,'PRMT5')]
print('\nPRMT5 dependency prob >0.5 in %.1f%% of all %d screened lines'%(100*(pp>0.5).mean(), len(pp)))
print('breast RB1-loss dep prob mean %.3f vs WT %.3f'%(br.loc[br.rb1_loss_strict,'prmt5_dep24'].mean(), br.loc[~br.rb1_loss_strict,'prmt5_dep24'].mean()))

# QC balance
q=qc.drop_duplicates('ModelID').set_index('ModelID')
pan=pan.set_index('DepMapID')
pan['nnmd']=q['ScreenNNMD'].reindex(pan.index); pan['auc']=q['ScreenROCAUC'].reindex(pan.index)
print('\nQC NNMD: RB1-loss %.2f vs WT %.2f (MW p=%.3f); ROC-AUC %.3f vs %.3f'%(
 pan.loc[pan.rb1_loss_strict,'nnmd'].mean(), pan.loc[~pan.rb1_loss_strict,'nnmd'].mean(),
 stats.mannwhitneyu(pan.loc[pan.rb1_loss_strict,'nnmd'].dropna(), pan.loc[~pan.rb1_loss_strict,'nnmd'].dropna()).pvalue,
 pan.loc[pan.rb1_loss_strict,'auc'].mean(), pan.loc[~pan.rb1_loss_strict,'auc'].mean()))

# detectable effect: SD and n
sd=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
print('\nbreast pooled SD %.3f; n loss/wt=%d/%d; 80%%-power detectable d ~ %.2f'%(sd,len(a),len(b), (2.8/np.sqrt(len(a))+2.8/np.sqrt(len(b)))))

# CERES breast contrast CI
br21=br.dropna(subset=['prmt5_ceres'])
c1=br21.loc[br21.rb1_loss_strict,'prmt5_ceres'].values; c0=br21.loc[~br21.rb1_loss_strict,'prmt5_ceres'].values
bootc=[rng.choice(c1,len(c1)).mean()-rng.choice(c0,len(c0)).mean() for _ in range(10000)]
print('CERES breast RB1 diff %.4f CI [%.3f, %.3f] (n %d/%d)'%(c1.mean()-c0.mean(), *np.percentile(bootc,[2.5,97.5]), len(c1),len(c0)))

# genome-wide rank lookup saved earlier
gw=pd.read_csv('outputs/genomewide_pancancer.csv'); gb=pd.read_csv('outputs/genomewide_breast.csv')
print('\nGenome-wide pan-cancer: genes with negative RB1 beta (stronger dep in RB1 loss):', (gw.beta_rb1_pan<0).sum(), 'of', len(gw))
print('PRMT5 pan rank:', int(gw[gw.gene.str.startswith("PRMT5 ")].rank_pan.iloc[0]))
print('PRMT5 breast rank:', int(gb[gb.gene.str.startswith("PRMT5 ")].rank_breast.iloc[0]))
