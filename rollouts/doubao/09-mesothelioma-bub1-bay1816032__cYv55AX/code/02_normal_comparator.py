import pandas as pd, numpy as np
from scipy import stats
D='/app/data/'
se = pd.read_csv(D+'ScreenGeneEffect.csv', index_col=0)
se.columns=[c.split(' (')[0] for c in se.columns]
sm = pd.read_csv(D+'CRISPRScreenMap.csv')
model = pd.read_csv(D+'Model.csv').set_index('ModelID')
sid2mid = dict(zip(sm['ScreenID'], sm['ModelID']))
se['ModelID'] = se.index.map(sid2mid)
se = se.dropna(subset=['ModelID'])
se['lineage'] = se['ModelID'].map(model['OncotreeLineage'])
se['disease'] = se['ModelID'].map(model['OncotreePrimaryDisease'])
se['name'] = se['ModelID'].map(model['CellLineName'])
se['lib'] = se.index.str.split('.').str[1]
gene_cols=[c for c in se.columns if c not in ('ModelID','lineage','disease','name','lib')]

# within-screen percentile rank of BUB1 (low effect = strong dependency => low percentile)
ranks = se[gene_cols].rank(axis=1, pct=True)
print('dup index:', se.index.duplicated().sum())
se['BUB1_pctile'] = ranks['BUB1'].to_numpy()

meso = se[se['disease'].str.contains('Mesothelioma',na=False)]
nc = se[se['disease']=='Non-Cancerous']
print('screens total:', len(se), '| MPM:', len(meso), '| non-cancer:', len(nc))
print(nc[['name','lib','BUB1']].to_string())
print('non-cancer libraries:', nc['lib'].value_counts().to_dict())
nc_av = nc[nc['lib']=='AV01']
meso_av = meso[meso['lib']=='AV01']
oth = se[(se['lib']=='AV01') & (se['disease']!='Non-Cancerous') & (~se.index.isin(meso.index))]

for g in ['BUB1','BUB1B','MAD2L1','CDC20','TTK']:
    print(f'\n== {g}')
    for label,grp in [('MPM',meso_av),('non-cancer',nc_av),('other-cancer',oth)]:
        v=grp[g].dropna()
        print(f'  {label:12s} n={len(v):4d} mean={v.mean():.3f} median={v.median():.3f} sd={v.std():.3f}')
    u,p=stats.mannwhitneyu(meso_av[g].dropna(), nc_av[g].dropna(), alternative='two-sided')
    t,pt=stats.ttest_ind(meso_av[g].dropna(), nc_av[g].dropna(), equal_var=False)
    print(f'  MPM vs non-cancer: MW p={p:.3e}  Welch p={pt:.3e}')

print('\nwithin-screen BUB1 percentile (lower = more dependent):')
for label,grp in [('MPM',meso_av),('non-cancer',nc_av),('other-cancer',oth)]:
    v=grp['BUB1_pctile'].dropna()
    print(f'  {label:12s} mean pctile={v.mean():.3f} median={v.median():.3f}')
u,p=stats.mannwhitneyu(meso_av['BUB1_pctile'], nc_av['BUB1_pctile'])
print('  MW MPM vs non-cancer p =', f'{p:.3e}')

# genome-wide reference: mean effect of common-essential vs nonessential controls in each group
ce = set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').iloc[:,0].str.split(' (',regex=False).str[0]) & set(gene_cols)
ne = set(pd.read_csv(D+'AchillesNonessentialControls.csv').iloc[:,0].str.split(' (',regex=False).str[0]) & set(gene_cols)
print('\ngroup mean effects: BUB1 | common-essential controls mean | nonessential controls mean')
for label,grp in [('MPM',meso_av),('non-cancer',nc_av),('other-cancer',oth)]:
    print(f"  {label:12s} {grp['BUB1'].mean():.3f} | {grp[list(ce)].mean(axis=1).mean():.3f} | {grp[list(ne)].mean(axis=1).mean():.3f}")
se[['ModelID','name','lineage','disease','lib','BUB1','BUB1B','MAD2L1','CDC20','BUB1_pctile']].to_csv('/app/analysis/screen_bub1_table.csv')
