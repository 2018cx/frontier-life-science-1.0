import anndata as ad, pandas as pd, numpy as np, statsmodels.formula.api as smf, statsmodels.api as sm
from scipy import stats
x=ad.read_h5ad('/app/analysis/results/GSE104782_tpm.h5ad')
qc=x[x.obs.n_genes>=1000].copy()
qc.layers['log']=qc.X.copy(); qc.layers['log'].data=np.log1p(qc.layers['log'].data)
def mean_gene(g):
    return np.asarray(qc[:,g].layers['log'].toarray()).ravel()
def score(genes):
    vals=np.column_stack([mean_gene(g) for g in genes])
    # standardize each gene over QC cells, then average; avoids one abundant gene dominating
    z=(vals-vals.mean(0))/vals.std(0,ddof=1)
    return z.mean(1)
cat_genes=['MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2']
ecm_genes=['COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','FMOD','PRELP']
qc.obs['CTSS_log1p']=mean_gene('CTSS'); qc.obs['CTSS_tpm']=np.asarray(qc[:,'CTSS'].X.toarray()).ravel()
qc.obs['catabolic_score']=score(cat_genes); qc.obs['ecm_score']=score(ecm_genes)
# donor-stage pseudobulk summaries
pb=qc.obs.groupby(['donor','stage'],observed=True).agg(
 n_cells=('CTSS_log1p','size'), CTSS_mean_log1p=('CTSS_log1p','mean'), CTSS_mean_tpm=('CTSS_tpm','mean'),
 CTSS_detect=('CTSS_tpm',lambda s:(s>0).mean()), catabolic_score=('catabolic_score','mean'), ecm_score=('ecm_score','mean'), n_genes=('n_genes','mean')).reset_index()
pb.to_csv('/app/analysis/results/GSE104782_donor_stage_pseudobulk.tsv',sep='\t',index=False)
print('QC cells',qc.n_obs,'donor-stage groups',len(pb)); print(pb.groupby('stage')[['CTSS_mean_log1p','CTSS_mean_tpm','CTSS_detect','catabolic_score','ecm_score']].agg(['mean','median']).to_string())
results=[]
for outcome in ['CTSS_mean_log1p','CTSS_detect','catabolic_score','ecm_score']:
    trend=smf.ols(f'{outcome} ~ stage + C(donor)',data=pb).fit(cov_type='HC3')
    cat=smf.ols(f'{outcome} ~ C(stage) + C(donor)',data=pb).fit(cov_type='HC3')
    # joint stage test from categorical model
    terms=[t for t in cat.params.index if t.startswith('C(stage)')]
    R=np.zeros((len(terms),len(cat.params))); 
    for i,t in enumerate(terms): R[i,list(cat.params.index).index(t)]=1
    wt=cat.wald_test(R,scalar=True)
    fried=stats.friedmanchisquare(*[pb.loc[pb.stage==s,outcome].values for s in sorted(pb.stage.unique())])
    results.append({'outcome':outcome,'trend_coef_per_stage':trend.params['stage'],'trend_se':trend.bse['stage'],'trend_p':trend.pvalues['stage'],'categorical_stage_wald_p':float(wt.pvalue),'friedman_p':fried.pvalue})
print('\nStage tests (donor fixed effects; HC3; Friedman across donor-stage summaries)')
print(pd.DataFrame(results).to_string(index=False))
pd.DataFrame(results).to_csv('/app/analysis/results/GSE104782_stage_tests.tsv',sep='\t',index=False)
# within-donor association CTSS and catabolic / ECM scores, removing donor means
for other in ['catabolic_score','ecm_score']:
    a=pb.CTSS_mean_log1p-pb.groupby('donor').CTSS_mean_log1p.transform('mean')
    b=pb[other]-pb.groupby('donor')[other].transform('mean')
    print(f'within-donor {other}: Pearson r={stats.pearsonr(a,b).statistic:.4f} p={stats.pearsonr(a,b).pvalue:.4g}; Spearman rho={stats.spearmanr(a,b).statistic:.4f} p={stats.spearmanr(a,b).pvalue:.4g}')
# cell-level donor-specific correlations, meta-analysis of Fisher z
rows=[]
for d,g in qc.obs.groupby('donor',observed=True):
    for other in ['catabolic_score','ecm_score']:
        r,p=stats.spearmanr(g.CTSS_log1p,g[other]); rows.append((d,other,r,p,len(g)))
cellcorr=pd.DataFrame(rows,columns=['donor','other','rho','p','n'])
print('\ncell-level within-donor Spearman')
print(cellcorr.groupby('other').rho.agg(['mean','median','min','max']).to_string())
for other,g in cellcorr.groupby('other'):
    z=np.arctanh(g.rho.clip(-.999,.999)); se=1/np.sqrt(g.n-3); zmeta=z.sum()/np.sqrt((se**2).sum()); print(other,'meta z',zmeta,'two-sided p',2*stats.norm.sf(abs(zmeta)))
cellcorr.to_csv('/app/analysis/results/GSE104782_within_donor_cell_correlations.tsv',sep='\t',index=False)
# sensitivity QC >=2000
qc2=x[x.obs.n_genes>=2000].copy(); qc2.layers['log']=qc2.X.copy(); qc2.layers['log'].data=np.log1p(qc2.layers['log'].data)
vals=np.asarray(qc2[:,'CTSS'].layers['log'].toarray()).ravel(); qc2.obs['CTSS_log1p']=vals
pb2=qc2.obs.groupby(['donor','stage'],observed=True).CTSS_log1p.mean().reset_index()
fit2=smf.ols('CTSS_log1p ~ stage + C(donor)',data=pb2).fit(cov_type='HC3')
print('\nSensitivity n_genes>=2000: cells',qc2.n_obs,'slope',fit2.params['stage'],'p',fit2.pvalues['stage'])
# detection threshold sensitivity via donor-stage means
for ng in [300,500,1000,1500,2000]:
    q=x[x.obs.n_genes>=ng].copy(); q.layers['log']=q.X.copy(); q.layers['log'].data=np.log1p(q.layers['log'].data); q.obs['y']=np.asarray(q[:,'CTSS'].layers['log'].toarray()).ravel(); q.obs['det']=np.asarray(q[:,'CTSS'].X.toarray()).ravel()>0
    p=q.obs.groupby(['donor','stage'],observed=True).agg(y=('y','mean'),det=('det','mean')).reset_index()
    f=smf.ols('y ~ stage + C(donor)',data=p).fit(cov_type='HC3'); fd=smf.ols('det ~ stage + C(donor)',data=p).fit(cov_type='HC3')
    print('QC',ng,'cells',q.n_obs,'expr slope',f.params['stage'],'p',f.pvalues['stage'],'detect slope',fd.params['stage'],'p',fd.pvalues['stage'])
