import pandas as pd, numpy as np
from scipy import stats

D='/app/data/'
eff = pd.read_csv(D+'CRISPRGeneEffect.csv', index_col=0)
eff.columns = [c.split(' (')[0] for c in eff.columns]
model = pd.read_csv(D+'Model.csv')
ce = pd.read_csv(D+'CRISPRInferredCommonEssentials.csv')
ce_genes = set(ce.iloc[:,0].astype(str).str.split(' (', regex=False).str[0])
noness = set(pd.read_csv(D+'AchillesNonessentialControls.csv').iloc[:,0].astype(str).str.split(' (', regex=False).str[0])
ess_ctrl = set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').iloc[:,0].astype(str).str.split(' (', regex=False).str[0])

mm = model.set_index('ModelID')
mm = mm[mm.index.isin(eff.index)]
meso_ids = mm[mm['OncotreePrimaryDisease'].str.contains('Mesothelioma', case=False, na=False)].index
print('models with CRISPR effect:', eff.shape[0], '| MPM with CRISPR:', len(meso_ids))
print('lineage values containing normal/non-cancer:')
print(mm[mm['OncotreeLineage'].str.contains('Normal|Non', case=False, na=False)]['OncotreeLineage'].value_counts())

bub = eff['BUB1'].dropna()
meso_bub = bub[bub.index.isin(meso_ids)]
other_bub = bub[~bub.index.isin(meso_ids)]
print('\n=== BUB1 Chronos gene effect (more negative = stronger dependency) ===')
print(f'MPM  n={len(meso_bub)} mean={meso_bub.mean():.3f} median={meso_bub.median():.3f} sd={meso_bub.std():.3f} min={meso_bub.min():.3f} max={meso_bub.max():.3f}')
print(f'other n={len(other_bub)} mean={other_bub.mean():.3f} median={other_bub.median():.3f} sd={other_bub.std():.3f}')
print('fraction MPM < -0.5:', (meso_bub < -0.5).mean().round(3), '| fraction other < -0.5:', (other_bub < -0.5).mean().round(3))
u,p = stats.mannwhitneyu(meso_bub, other_bub, alternative='less')
t,pt = stats.ttest_ind(meso_bub, other_bub, equal_var=False)
d = (meso_bub.mean()-other_bub.mean())/np.sqrt((meso_bub.var()+other_bub.var())/2)
print(f'Mann-Whitney one-sided(less) U={u:.0f} p={p:.2e}; Welch t p={pt:.2e}; Cohen d={d:.3f}')

# lineage-level means and rank
lin = mm['OncotreeLineage'].reindex(bub.index)
lin_mean = bub.groupby(lin).agg(['mean','count'])
lin_mean = lin_mean[lin_mean['count']>=8].sort_values('mean')
print('\nlineages with strongest mean BUB1 dependency (n>=8):')
print(lin_mean.head(8).round(3).to_string())
print('\nMPM rank among', len(lin_mean), 'lineages (1=most dependent):', int((lin_mean['mean'] < meso_bub.mean()).sum())+1)

# within-MPM gene rank of BUB1
meso_eff = eff.loc[eff.index.isin(meso_ids)]
gmean = meso_eff.mean().sort_values()
print('\nBUB1 rank among', len(gmean), 'genes in MPM mean effect:', int((gmean < meso_bub.mean()).sum())+1,
      ' percentile:', round(100*(gmean < meso_bub.mean()).sum()/len(gmean),1))
print('BUB1 common-essential (DepMap inferred):', 'BUB1' in ce_genes)
print('BUB1 in nonessential controls:', 'BUB1' in noness)

# per-MPM-line listing
tbl = pd.DataFrame({'ModelID':meso_bub.index})
tbl['CellLine'] = tbl['ModelID'].map(mm['CellLineName'])
tbl['subtype'] = tbl['ModelID'].map(mm['OncotreeCode'])
tbl['BUB1_effect'] = meso_bub.values
tbl = tbl.sort_values('BUB1_effect')
tbl.to_csv('/app/analysis/mpm_bub1_effects.csv', index=False)
print('\nper-line BUB1 effects:\n', tbl.round(3).to_string(index=False))

# co-dependency with SAC module and controls (all models with data)
sac = ['BUB1B','BUB3','MAD2L1','MAD1L1','CDC20','TTK','AURKB','PLK1','KNTC1','ZWINT']
ctrl_genes = [g for g in list(noness)[:10]]
rows=[]
for g in sac+ctrl_genes:
    if g in eff.columns:
        sub = eff[['BUB1',g]].dropna()
        r,pp = stats.pearsonr(sub['BUB1'], sub[g])
        rs,_ = stats.spearmanr(sub['BUB1'], sub[g])
        rows.append((g, len(sub), r, rs, pp))
codep = pd.DataFrame(rows, columns=['gene','n','pearson_r','spearman_r','p']).sort_values('pearson_r', ascending=False)
codep.to_csv('/app/analysis/bub1_codependency.csv', index=False)
print('\nBUB1 co-dependency (SAC module vs nonessential controls):')
print(codep.round(3).to_string(index=False))
