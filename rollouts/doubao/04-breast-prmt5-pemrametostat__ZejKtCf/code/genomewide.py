import pandas as pd, numpy as np, warnings
from scipy import stats
warnings.filterwarnings('ignore')
D='/app/data/depmap'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
df=pd.read_csv('inputs/pan2019_master.csv').dropna(subset=['prmt5_chronos']).set_index('DepMapID')
Y=eff24.loc[df.index].copy()                 # n x genes, aligned
genes=Y.columns
# clean: drop all-NaN columns, fill remaining NaN column means
Y=Y.dropna(axis=1, how='all')
Y=Y.apply(lambda c: c.fillna(c.mean()))
print('matrix', Y.shape)

rb=df['rb1_loss_strict'].astype(float).values
lineage=df['LINEAGE'].fillna('NA').values
# ---- pan-cancer OLS with lineage fixed effects ----
L=pd.get_dummies(pd.Series(lineage), drop_first=True).astype(float)
X=np.column_stack([np.ones(len(rb)), rb, L.values])
XtX_inv=np.linalg.pinv(X.T@X)
B=XtX_inv@X.T@Y.values
resid=Y.values-X@B
sigma2=(resid**2).sum(0)/(len(rb)-X.shape[1])
se=np.sqrt(sigma2*XtX_inv[1,1])
t=B[1]/se
p=2*stats.t.sf(np.abs(t), len(rb)-X.shape[1])
d_pan=B[1]  # mean Chronos-point shift attributable to RB1 loss (lineage-adjusted)
res=pd.DataFrame({'gene':Y.columns,'beta_rb1_pan':d_pan,'t_pan':t,'p_pan':p})
res['p_adj']=stats.false_discovery_control(res['p_pan'].values, method='bh')
res=res.sort_values('beta_rb1_pan')
res['rank_pan']=np.arange(1,len(res)+1)
print('\nPAN-CANCER lineage-adjusted RB1-loss shift (negative = stronger dependency in RB1 loss)')
print('total genes:', len(res))
prmt=res[res.gene.str.contains('PRMT|CARM')]
print(prmt[['gene','beta_rb1_pan','t_pan','p_adj','rank_pan']].to_string(index=False))
g=res[res.gene.str.startswith('PRMT5 ')].iloc[0]
print(f"PRMT5 pan-cancer: beta={g.beta_rb1_pan:.4f} t={g.t_pan:.2f} p_adj={g.p_adj:.3f} rank {g.rank_pan}/{len(res)} (percentile {100*g.rank_pan/len(res):.1f}%)")

# ---- breast-only contrast (n=42): mean diff + MW per gene ----
brmask=(lineage=='breast')
yb=Y.values[brmask]; rb_b=rb[brmask]
loss=yb[rb_b==1]; wt=yb[rb_b==0]
md=loss.mean(0)-wt.mean(0)
pooled=np.sqrt(((len(loss)-1)*loss.var(0,ddof=1)+(len(wt)-1)*wt.var(0,ddof=1))/(len(loss)+len(wt)-2))
cohend=md/pooled
mw_p=np.array([stats.mannwhitneyu(loss[:,j],wt[:,j]).pvalue for j in range(yb.shape[1])])
brres=pd.DataFrame({'gene':Y.columns,'mean_diff_breast':md,'cohend_breast':cohend,'mw_p':mw_p}).sort_values('mean_diff_breast')
brres['rank_breast']=np.arange(1,len(brres)+1)
g2=brres[brres.gene.str.startswith('PRMT5 ')].iloc[0]
print(f"\nBREAST-ONLY RB1 loss(n=8) vs WT(n=34): PRMT5 mean diff={g2.mean_diff_breast:.4f} Cohen d={g2.cohend_breast:.2f} MW p={g2.mw_p:.3f} rank {g2.rank_breast}/{len(brres)} (percentile {100*g2.rank_breast/len(brres):.1f}%)")
print(brres[brres.gene.str.contains('PRMT|CARM')][['gene','mean_diff_breast','cohend_breast','mw_p','rank_breast']].to_string(index=False))
print('\nTop 15 breast RB1-loss dependencies:')
print(brres.head(15)[['gene','mean_diff_breast','cohend_breast','mw_p']].to_string(index=False))

# controls: common essential / nonessential lists
ce=set(pd.read_csv(f'{D}/AchillesCommonEssentialControls.csv').iloc[:,0].str.replace(r' \(.*\)','',regex=True))
ne=set(pd.read_csv(f'{D}/AchillesNonessentialControls.csv').iloc[:,0].str.replace(r' \(.*\)','',regex=True))
gn=res.gene.str.replace(r' \(.*\)','',regex=True)
res['gname']=gn
print('\ncontrol-set mean beta (pan-cancer): common ess %.4f, noness %.4f, PRMT5 %.4f'%(
    res.loc[res.gname.isin(ce),'beta_rb1_pan'].mean(), res.loc[res.gname.isin(ne),'beta_rb1_pan'].mean(), g.beta_rb1_pan))
res.to_csv('outputs/genomewide_pancancer.csv',index=False)
brres.to_csv('outputs/genomewide_breast.csv',index=False)
