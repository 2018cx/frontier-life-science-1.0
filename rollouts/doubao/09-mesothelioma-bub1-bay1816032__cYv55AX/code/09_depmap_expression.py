import pandas as pd, numpy as np
from scipy import stats
D='/app/data/'
ex = pd.read_csv(D+'OmicsExpressionProteinCodingGenesTPMLogp1.csv', index_col=0)
ex.columns=[c.split(' (')[0] for c in ex.columns]
model = pd.read_csv(D+'Model.csv').set_index('ModelID')
ex = ex[ex.index.isin(model.index)]
ex['disease']=model['OncotreePrimaryDisease']; ex['lineage']=model['OncotreeLineage']; ex['name']=model['CellLineName']; ex['type']=model['DepmapModelType']
meso=ex[ex['disease'].str.contains('Mesothelioma',na=False)]
nc=ex[ex['disease']=='Non-Cancerous']
meso_nc=nc[nc['type'].str.contains('MES',na=False) | nc['name'].str.contains('MES|mesot',case=False,na=False)]
print('expression models:',len(ex),'| MPM:',len(meso),'| non-cancer:',len(nc),'| mesothelial normal:',len(meso_nc))
print(meso_nc[['name','type','BUB1']].to_string())
g='BUB1'
for label,grp in [('MPM',meso),('all non-cancer',nc),('mesothelial normal',meso_nc)]:
    v=grp[g].dropna(); print(f'{label:20s} n={len(v):3d} BUB1 log2(TPM+1) mean={v.mean():.2f} median={v.median():.2f} sd={v.std():.2f}')
u,p=stats.mannwhitneyu(meso[g],nc[g]); print('MW MPM vs all non-cancer p=%.2e (two-sided)'%p)
# background gene difference: MPM upregulation rank of BUB1
genes=[c for c in ex.columns if c not in ('disease','lineage','name','type')]
diff=meso[genes].mean()-nc[genes].mean()
print('BUB1 MPM-vs-normal delta=%.2f, percentile of all genes: %.1f' % (diff[g], 100*(diff<diff[g]).mean()))
# BUB1 expression vs aneuploidy (replicate) within cell lines
an=pd.read_csv('/app/analysis/model_aneuploidy.csv', index_col=0)
j=ex[genes].join(an[['aneuploidy_frac','loh_frac']], how='inner').dropna(subset=[g,'aneuploidy_frac'])
r,pv=stats.spearmanr(j[g],j['aneuploidy_frac']); print(f'\nBUB1 expression vs aneuploidy (all cell lines): r={r:.3f} p={pv:.2e} n={len(j)}')
jm=j[j.index.isin(meso.index)]
r2,p2=stats.spearmanr(jm[g],jm['aneuploidy_frac']); print(f'BUB1 expression vs aneuploidy (MPM only): r={r2:.3f} p={p2:.3f} n={len(jm)}')
# SAC co-expression in DepMap cell lines, background-percentile
bg=np.array([stats.spearmanr(j[g],j[x]).statistic for x in genes if x!=g and j[x].nunique()>5])
for x in ['BUB1B','BUB3','MAD2L1','MAD1L1','CDC20','TTK','AURKB','PLK1']:
    rr=stats.spearmanr(j[g],j[x]).statistic
    print(f'coexpr {x:7s} r={rr:+.3f} pct={100*(bg<rr).mean():.1f}')
# BUB1 expression vs BUB1 dependency
eff = pd.read_csv(D+'CRISPRGeneEffect.csv', index_col=0, usecols=lambda c: c=='BUB1 (699)' or c=='Unnamed: 0'); eff.columns=['BUB1_eff']
k=ex[[g]].join(eff,how='inner').dropna()
r3,p3=stats.spearmanr(k[g],k['BUB1_eff']); print(f'\nBUB1 expression vs BUB1 Chronos effect: r={r3:.3f} p={p3:.2e} n={len(k)}')
