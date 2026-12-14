import pandas as pd, numpy as np, json
from scipy import stats
from pathlib import Path
D=Path('/app/data/depmap'); R=Path('/app/analysis/results')
models=pd.read_csv(D/'Model.csv')
qc=pd.read_csv(D/'AchillesScreenQCReport.csv')
genes=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','AURKA','AURKB','PLK1','CENPE','KIF2C','CDC20','PSRC1','ZWINT','SKA1','NDC80']
header=pd.read_csv(D/'CRISPRGeneEffect.csv',nrows=0)
colmap={}
for g in genes:
 hits=[c for c in header.columns if c.startswith(g+' (')]
 if len(hits)!=1: raise ValueError((g,hits))
 colmap[g]=hits[0]
idcol=header.columns[0]
ge=pd.read_csv(D/'CRISPRGeneEffect.csv',usecols=[idcol]+list(colmap.values()))
ge=ge.rename(columns={idcol:'DepMap_ID',**{v:k for k,v in colmap.items()}})
df=models.merge(ge,left_on='ModelID',right_on='DepMap_ID',how='inner')
df['is_MPM']=df.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
print('gene effect shape',ge.shape,'metadata matched',df.shape,'MPM',df.is_MPM.sum())
print('MPM subtype counts',df.loc[df.is_MPM,'OncotreeCode'].value_counts().to_dict())
print('MPM cell lines')
print(df.loc[df.is_MPM,['ModelID','CellLineName','OncotreeCode']+genes].to_string(index=False))
mpm=df.loc[df.is_MPM,'BUB1'].dropna().to_numpy(); other=df.loc[~df.is_MPM,'BUB1'].dropna().to_numpy()
mw=stats.mannwhitneyu(mpm,other,alternative='two-sided',method='asymptotic')
# Cliff's delta: P(MPM>other)-P(MPM<other), computed with ranks
u=mw.statistic; delta=2*u/(len(mpm)*len(other))-1
# Welch comparison of means and medians
welch=stats.ttest_ind(mpm,other,equal_var=False)
rng=np.random.default_rng(1816032)
boot=np.array([np.median(rng.choice(mpm,len(mpm),replace=True))-np.median(rng.choice(other,len(other),replace=True)) for _ in range(10000)])
# Lineage medians and number of lineages with more negative median than MPM
lin=df.groupby('OncotreeLineage').BUB1.agg(['count','median','mean']).sort_values('median')
summary={
 'n_gene_effect_rows':int(len(ge)), 'n_mpm':int(len(mpm)), 'n_nonmpm':int(len(other)),
 'mpm_median':float(np.median(mpm)), 'nonmpm_median':float(np.median(other)),
 'median_difference_mpm_minus_nonmpm':float(np.median(mpm)-np.median(other)),
 'median_difference_bootstrap_95ci':[float(x) for x in np.quantile(boot,[.025,.975])],
 'mannwhitney_u':float(mw.statistic),'mannwhitney_p':float(mw.pvalue),'cliffs_delta_mpm_vs_nonmpm':float(delta),
 'welch_t':float(welch.statistic),'welch_p':float(welch.pvalue),
 'mpm_mean':float(np.mean(mpm)),'nonmpm_mean':float(np.mean(other)),
 'mpm_iqr':[float(x) for x in np.quantile(mpm,[.25,.75])],
 'nonmpm_iqr':[float(x) for x in np.quantile(other,[.25,.75])],
 'n_lineages':int(len(lin)), 'n_lineages_median_more_negative_than_mpm':int((lin['median']<np.median(mpm)).sum()),
 'mpm_percentile_among_lineages':float((lin['median']<np.median(mpm)).mean()),
 'n_mpm_below_minus_0_5':int((mpm<-.5).sum()),'n_mpm_below_minus_0_8':int((mpm<-.8).sum()),
 'n_nonmpm_below_minus_0_5':int((other<-.5).sum()),'n_nonmpm_below_minus_0_8':int((other<-.8).sum()),
}
print('SUMMARY',json.dumps(summary,indent=2))
print('LINEAGE MEDIANS',lin.to_string())
# SAC correlations within MPM and across all models; partial controls for proliferation proxy not available here.
corr={}
for g in genes[1:]:
 pair=df.loc[df.is_MPM,['BUB1',g]].dropna()
 if len(pair)>2 and pair[g].nunique()>1:
  sp=stats.spearmanr(pair.BUB1,pair[g]); pear=stats.pearsonr(pair.BUB1,pair[g])
  corr[g]={'n':len(pair),'spearman_rho':float(sp.statistic),'spearman_p':float(sp.pvalue),'pearson_r':float(pear.statistic),'pearson_p':float(pear.pvalue)}
print('MPM SAC correlations',json.dumps(corr,indent=2))
# Subtype comparison
sub=df[df.is_MPM].groupby('OncotreeCode').BUB1.agg(['count','median','mean','min','max'])
print('SUBTYPES',sub.to_string())
# MPM vs lung adenocarcinoma and other solid lineages as sensitivity analyses
for lineage in ['Lung','Breast','Ovary/Fallopian Tube','Bowel','Soft Tissue','Pancreas']:
 a=df.loc[df.is_MPM,'BUB1'].dropna(); b=df.loc[(~df.is_MPM)&(df.OncotreeLineage==lineage),'BUB1'].dropna()
 if len(b):
  test=stats.mannwhitneyu(a,b,alternative='two-sided')
  print('SENSITIVITY',lineage,len(b),np.median(b),test.pvalue)
summary['sac_correlations_mpm']=corr
(R/'depmap_gene_effect_summary.json').write_text(json.dumps(summary,indent=2))
df.to_csv(R/'depmap_selected_gene_effects.csv',index=False)
lin.to_csv(R/'depmap_lineage_bub1_medians.csv')
sub.to_csv(R/'depmap_mpm_subtype_bub1.csv')
