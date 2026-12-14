import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
D='/app/data/'
fig,ax=plt.subplots(2,2,figsize=(13,9))

# A: Chronos BUB1 effect MPM vs other cancers
eff=pd.read_csv(D+'CRISPRGeneEffect.csv', index_col=0); eff.columns=[c.split(' (')[0] for c in eff.columns]
model=pd.read_csv(D+'Model.csv').set_index('ModelID')
meso=model[model['OncotreePrimaryDisease'].str.contains('Mesothelioma',na=False)].index
b=eff['BUB1'].dropna()
g1=b[b.index.isin(meso)]; g0=b[~b.index.isin(meso)]
ax[0,0].hist(g0,bins=50,color='0.7',label='other cancers n=%d'%len(g0),density=True)
ax[0,0].hist(g1,bins=12,color='crimson',alpha=0.75,label='MPM n=%d'%len(g1),density=True)
ax[0,0].axvline(g0.mean(),color='k',ls='--',lw=1); ax[0,0].axvline(-0.5,color='blue',ls=':',lw=1,label='-0.5 threshold')
ax[0,0].set_title('A. BUB1 Chronos gene effect (DepMap 24Q4)'); ax[0,0].set_xlabel('gene effect (more negative = dependency)'); ax[0,0].legend(fontsize=8)
ax[0,0].text(0.03,0.95,'MW p=0.56, d=0.02\nBUB1 = DepMap common essential',transform=ax[0,0].transAxes,va='top',fontsize=8)

# B: screen-level MPM vs non-cancer
se=pd.read_csv(D+'ScreenGeneEffect.csv', index_col=0); se.columns=[c.split(' (')[0] for c in se.columns]
sm=pd.read_csv(D+'CRISPRScreenMap.csv'); sid=dict(zip(sm.ScreenID,sm.ModelID))
se['mid']=se.index.map(sid); se=se.dropna(subset=['mid'])
se['dis']=se['mid'].map(model['OncotreePrimaryDisease']); se['lib']=se.index.str.split('.').str[1]
av=se[se['lib']=='AV01']
data=[av[av['dis'].str.contains('Mesothelioma',na=False)]['BUB1'].dropna(),
      av[av['dis']=='Non-Cancerous']['BUB1'].dropna(),
      av[(av['dis']!='Non-Cancerous') & ~av['dis'].str.contains('Mesothelioma',na=False)]['BUB1'].dropna()]
bp=ax[0,1].boxplot(data,labels=['MPM\nn=19','non-cancer\nn=12','other cancer\nn=988'],showfliers=False)
for i,d in enumerate(data,1):
    ax[0,1].scatter(np.random.default_rng(i).normal(i,0.05,len(d)),d,s=12,alpha=0.6,color='steelblue')
ax[0,1].set_title('B. BUB1 effect vs non-cancer cell screens'); ax[0,1].set_ylabel('screen-level gene effect')
ax[0,1].text(0.5,0.05,'MW MPM vs non-cancer p=0.20',transform=ax[0,1].transAxes,ha='center',fontsize=8)

# C: TCGA MESO BUB1 expression vs aneuploidy
t=pd.read_csv('/app/analysis/tcga_meso_table.csv', index_col=0)
r,p=stats.spearmanr(t['BUB1'],t['aneuploidy_frac_genes'])
ax[1,0].scatter(t['aneuploidy_frac_genes'],t['BUB1'],c='darkgreen',s=22,alpha=0.7)
ax[1,0].set_xlabel('aneuploidy proxy: fraction of genes |GISTIC CNA|>=1'); ax[1,0].set_ylabel('BUB1 expression log2(norm+1)')
ax[1,0].set_title('C. TCGA MESO tumors (n=87): BUB1 vs aneuploidy')
ax[1,0].text(0.05,0.92,f'Spearman r={r:.2f}, p={p:.2e}\npartial (prolif. controlled) r=0.33',transform=ax[1,1].transAxes if False else ax[1,0].transAxes,va='top',fontsize=8)

# D: map values
import gemmi
mp=gemmi.read_ccp4_map('/app/data/maps/6f7b.ccp4'); mp.setup(0.0); grid=mp.grid
st=gemmi.read_pdb('/tmp/6f7b.pdb')
cvq=np.array([grid.interpolate_value(a.pos) for mdl in st for ch in mdl for res in ch if res.name=='CVQ' for a in res])
prot=[a.pos for mdl in st for ch in mdl for res in ch if res.het_flag=='A' for a in res]
rng=np.random.default_rng(5); uc=grid.unit_cell; sol=[]
while len(sol)<2000:
    p0=gemmi.Position(*[rng.random()*d for d in (uc.a,uc.b,uc.c)])
    if all(p0.dist(q)>5 for q in prot): sol.append(grid.interpolate_value(p0))
ax[1,1].hist(np.array(sol),bins=60,color='0.8',density=True,label='solvent (n=2000)')
ax[1,1].hist(cvq,bins=15,color='purple',alpha=0.75,density=True,label='CVQ/BAY-1816032 atoms (n=39)')
ax[1,1].axvline(np.mean(sol)+np.std(sol),color='k',ls='--',lw=1,label='solvent +1 sigma')
ax[1,1].set_title('D. 6F7B 2mFo-DFc density at ligand'); ax[1,1].set_xlabel('map value'); ax[1,1].legend(fontsize=8)
ax[1,1].text(0.05,0.95,'100% ligand atoms >1 sigma; z=3.61; p<0.002',transform=ax[1,1].transAxes,va='top',fontsize=8)

plt.tight_layout(); plt.savefig('/app/analysis/summary_figure.png',dpi=130)
print('saved figure')
