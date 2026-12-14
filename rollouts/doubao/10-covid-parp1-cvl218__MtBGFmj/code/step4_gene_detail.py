import numpy as np, pandas as pd, gzip
from scipy import stats
PANEL = ['PARP1','PARP2','PARP9','PARP12','PARP14','PARG','ADPRHL2','HPF1','NAMPT','OARD1',
 'RIPK1','RIPK3','MLKL','NLRP3','GSDMD','GSDME','CASP1','CASP3','CASP8','AIFM1','ZBP1',
 'IFIT1','ISG15','MX1','OAS1','CXCL10','IL6','IL1B','STAT1','IRF7',
 'CD3D','CD3E','MS4A1','CD14','S100A8','S100A9','FCGR3B','EPCAM']
contrasts = ['157103_covid_vs_ctrl','157103_ICU_vs_nonICU_COVID','157103_vent_vs_nonvent_COVID',
 '171110_severe_vs_healthy','152418_covid_vs_healthy','152418_severeICU_vs_moderate','152075_pos_vs_neg']
rows=[]
for c in contrasts:
    de = pd.read_csv(f'out/de_{c}.csv', index_col=0)
    n=len(de); de['rank_pct']=(de['p_t'].rank().astype(int))/n
    for g in PANEL:
        if g in de.index:
            r=de.loc[g]
            rows.append([c,g,round(r['log2FC'],3),f"{r['p_t']:.2e}",f"{r['fdr_t']:.2e}",round(r['rank_pct'],4)])
        else:
            rows.append([c,g,np.nan,'filtered','',''])
df=pd.DataFrame(rows,columns=['contrast','gene','log2FC','p','FDR','rank_pct(top)'])
df.to_csv('out/panel_gene_detail.csv',index=False)
print(df.pivot(index='gene',columns='contrast',values='log2FC').round(2).to_string())
print('\nFDRs:')
print(df.pivot(index='gene',columns='contrast',values='FDR').to_string())
# TPM sensitivity for PARP1 in GSE157103
tpm = pd.read_csv('geo/GSE157103_genes.tpm.tsv.gz', sep='\t', index_col=0); tpm.index=tpm.index.str.strip('"')
meta=pd.read_csv('out/GSE157103_meta.csv',index_col=0)
x=np.log2(tpm.loc['PARP1']+0.1)
cv=meta['disease state'].values=='COVID-19'
print('\n[157103 TPM] PARP1 COVID vs nonCOVID: median', round(x[cv].median(),3), 'vs', round(x[~cv].median(),3),
      'MW p=', f"{stats.mannwhitneyu(x[cv],x[~cv]).pvalue:.2e}",
      '| mean log2 diff=', round(x[cv].mean()-x[~cv].mean(),3))
icu=meta['icu'].values=='yes'
print('[157103 TPM] PARP1 ICU vs nonICU (all): MW p=', f"{stats.mannwhitneyu(x[icu],x[~icu]).pvalue:.2e}",
      'mean diff=', round(x[icu].mean()-x[~icu].mean(),3))
# composition: PARP1 vs markers (157103 EC logCPM recompute quick)
ec=pd.read_csv('geo/GSE157103_genes.ec.tsv.gz',sep='\t',index_col=0); ec.index=ec.index.str.strip('"')
lc=np.log2(ec.div(ec.sum(),axis=1)*1e6+0.5)
for mk in ['CD3D','MS4A1','CD14','S100A8','EPCAM']:
    if mk in lc.index:
        r,p=stats.spearmanr(lc.loc['PARP1'],lc.loc[mk]); print(f'[157103] PARP1 vs {mk}: rho={r:.3f} p={p:.1e}')
