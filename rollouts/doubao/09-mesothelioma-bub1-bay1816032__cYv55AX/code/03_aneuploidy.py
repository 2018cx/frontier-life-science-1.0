import pandas as pd, numpy as np
from scipy import stats
D='/app/data/'
abseg = pd.read_csv(D+'OmicsAbsoluteCNSegmentsProfile.csv')
dmp = pd.read_csv(D+'OmicsDefaultModelProfiles.csv')
dmp = dmp[dmp['ProfileType']=='dna'][['ModelID','ProfileID']]
abseg = abseg.merge(dmp, on='ProfileID', how='inner')
auto = [str(i) for i in range(1,23)]
abseg = abseg[abseg['Chromosome'].astype(str).isin(auto)].copy()
abseg['len'] = abseg['End']-abseg['Start']
abseg['aneu'] = abseg['SegmentAbsoluteCN'] != 2
abseg['loh'] = abseg['LoHStatus'].fillna('').astype(str).str.contains('LOH')
abseg['dev'] = (abseg['SegmentAbsoluteCN']-2).abs()
agg = abseg.groupby('ModelID').apply(lambda g: pd.Series({
    'aneuploidy_frac': np.average(g['aneu'].astype(float), weights=g['len']),
    'loh_frac': np.average(g['loh'].astype(float), weights=g['len']),
    'mean_cn_dev': np.average(g['dev'], weights=g['len']),
    'n_segments_abs': len(g)}), include_groups=False)
relseg = pd.read_csv(D+'OmicsCNSegmentsProfile.csv').merge(dmp, on='ProfileID', how='inner')
relseg = relseg[relseg['Chromosome'].astype(str).isin(auto)]
nseg = relseg.groupby('ModelID').size().rename('n_segments_rel')
agg = agg.join(nseg, how='left')
agg.to_csv('/app/analysis/model_aneuploidy.csv')
print('models with absolute CN profiles:', len(agg))

eff = pd.read_csv(D+'CRISPRGeneEffect.csv', index_col=0,
                  usecols=lambda c: c=='BUB1 (699)' or c=='Unnamed: 0')
eff.columns=['BUB1']
model = pd.read_csv(D+'Model.csv').set_index('ModelID')
df = agg.join(eff, how='inner').dropna(subset=['BUB1'])
df['lineage'] = model['OncotreeLineage']
df['disease'] = model['OncotreePrimaryDisease']
df['name'] = model['CellLineName']
print('models with aneuploidy + BUB1 effect:', len(df))
meso = df[df['disease'].str.contains('Mesothelioma',na=False)]
oth = df[~df.index.isin(meso.index)]
print(f"\nMPM aneuploidy fraction: n={len(meso)} median={meso['aneuploidy_frac'].median():.3f} mean={meso['aneuploidy_frac'].mean():.3f}")
print(f"other cancers:           n={len(oth)} median={oth['aneuploidy_frac'].median():.3f} mean={oth['aneuploidy_frac'].mean():.3f}")
u,p=stats.mannwhitneyu(meso['aneuploidy_frac'], oth['aneuploidy_frac'], alternative='greater')
print('MPM > others MW p =', f'{p:.3e}')
lin = df.groupby('lineage')['aneuploidy_frac'].agg(['median','mean','count'])
lin = lin[lin['count']>=8].sort_values('median', ascending=False)
print('\nlineage aneuploidy (top 12 by median):'); print(lin.head(12).round(3).to_string())
print('MPM median rank:', int((lin['median'] > meso['aneuploidy_frac'].median()).sum())+1, 'of', len(lin))

print('\n=== BUB1 Chronos effect vs aneuploidy fraction ===')
r,pv = stats.spearmanr(df['aneuploidy_frac'], df['BUB1'])
print(f'all models: Spearman r={r:.3f} p={pv:.3e} n={len(df)}')
r2,p2 = stats.spearmanr(meso['aneuploidy_frac'], meso['BUB1'])
print(f'MPM only:   Spearman r={r2:.3f} p={p2:.3f} n={len(meso)}')
rs=[]
for ln, g in df.groupby('lineage'):
    if len(g)>=15 and g['aneuploidy_frac'].nunique()>3:
        rr,_=stats.spearmanr(g['aneuploidy_frac'], g['BUB1'])
        if not np.isnan(rr): rs.append((ln,len(g),rr))
rdf=pd.DataFrame(rs,columns=['lineage','n','rho']).sort_values('rho')
print('\nwithin-lineage rho (n>=15):'); print(rdf.round(3).to_string(index=False))
z=np.mean([np.arctanh(np.clip(x,-0.999,0.999)) for x in rdf['rho']])
print('Fisher-combined r =', round(np.tanh(z),3), '| median rho =', round(rdf['rho'].median(),3))
for metric in ['loh_frac','mean_cn_dev','n_segments_rel']:
    rr,pp=stats.spearmanr(df[metric], df['BUB1'])
    rr2,pp2=stats.spearmanr(meso[metric], meso['BUB1'])
    print(f'{metric:15s} all: r={rr:+.3f} p={pp:.2e} | MPM: r={rr2:+.3f} p={pp2:.3f}')
meso[['name','aneuploidy_frac','loh_frac','mean_cn_dev','n_segments_rel','BUB1']].sort_values('aneuploidy_frac',ascending=False).to_csv('/app/analysis/mpm_aneuploidy.csv')
print('\nMPM table:\n', meso[['name','aneuploidy_frac','loh_frac','BUB1']].round(3).sort_values('aneuploidy_frac',ascending=False).to_string(index=False))
