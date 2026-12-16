import scanpy as sc, numpy as np, pandas as pd, gzip, os
from scipy import sparse
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
os.makedirs('/app/analysis/GSE104782',exist_ok=True)
f='/app/data/GSE104782_allcells_UMI_count.txt.gz'
df=pd.read_csv(f,sep='\t',index_col=0)
X=sparse.csr_matrix(df.values.T)
adata=sc.AnnData(X=X,obs=pd.DataFrame(index=df.columns),var=pd.DataFrame(index=df.index))
adata.obs['patient']=[x.split('_')[0] for x in adata.obs_names]
adata.obs['sample']=[x.rsplit('.',1)[0] for x in adata.obs_names]
adata.layers['counts']=adata.X.copy()
adata.var['mt']=adata.var_names.str.startswith(('MT-','MT.'))
sc.pp.calculate_qc_metrics(adata,qc_vars=['mt'],inplace=True,percent_top=None,log1p=False)
print('RAW',adata.shape)
print(adata.obs[['n_genes_by_counts','total_counts','pct_counts_mt']].describe().to_string())
sc.pp.filter_cells(adata,min_genes=200)
sc.pp.filter_genes(adata,min_cells=3)
adata.obs['log_umi']=np.log10(adata.obs.total_counts)
sc.pp.normalize_total(adata,target_sum=1e4)
sc.pp.log1p(adata)
adata.raw=adata
# Scores must be calculated on log-normalized expression, before gene centering.
catabolic=['MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2']
homeostatic=['ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD']
assert 'CTSS' not in catabolic and 'CTSS' not in homeostatic
for name,genes in [('catabolic',catabolic),('homeostatic',homeostatic)]:
 sc.tl.score_genes(adata,[g for g in genes if g in adata.var_names],score_name=name,ctrl_size=100,n_bins=50,random_state=17)
sc.pp.highly_variable_genes(adata,n_top_genes=2000,batch_key='patient',flavor='seurat')
sc.pp.scale(adata,max_value=10)
sc.tl.pca(adata,n_comps=30,svd_solver='arpack',random_state=17)
sc.pp.neighbors(adata,n_neighbors=20,n_pcs=30,random_state=17)
sc.tl.umap(adata,random_state=17)
sc.tl.leiden(adata,resolution=0.6,key_added='leiden',random_state=17,n_iterations=2,flavor='igraph')
adata.write('/app/analysis/GSE104782/processed.h5ad')
print('FILTERED',adata.shape)
print(adata.obs.groupby(['patient','leiden'],observed=True).size().unstack(fill_value=0).to_string())
# Differential expression without covariates is used only for annotation.
sc.tl.rank_genes_groups(adata,'leiden',method='wilcoxon',pts=True)
sc.get.rank_genes_groups_df(adata,group=None).to_csv('/app/analysis/GSE104782/cluster_markers.csv',index=False)
markers=['ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL1A1','COL3A1','CHI3L1','MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','CTSS','CTSK','CTSB','IL1B','CXCL8','CCL2','PTGS2','S100A8','S100A9','CD68','PTPRC','COL10A1','IBSP','RUNX2']
markers=[g for g in markers if g in adata.raw.var_names]
expr=pd.DataFrame(adata.raw[:,markers].X.toarray(),columns=markers,index=adata.obs_names)
expr['leiden']=adata.obs.leiden.values
cluster_means=expr.groupby('leiden').mean()
cluster_means.to_csv('/app/analysis/GSE104782/cluster_marker_means.csv')
print('CLUSTER MEANS\n',cluster_means.round(2).to_string())
# Save single-cell expression/covariate table.
out=pd.DataFrame({'patient':adata.obs.patient,'leiden':adata.obs.leiden,'n_genes':adata.obs.n_genes_by_counts,'total_counts':adata.obs.total_counts,'pct_mt':adata.obs.pct_counts_mt,'log_umi':adata.obs.log_umi,'catabolic':adata.obs.catabolic,'homeostatic':adata.obs.homeostatic},index=adata.obs_names)
for g in ['CTSS','CTSK','CTSB','MMP3','MMP13','ADAMTS4','ADAMTS5','ACAN','COL2A1']:
 out[g]=np.asarray(adata.raw[:,g].X.todense()).ravel()
out.to_csv('/app/analysis/GSE104782/cell_scores_expression.csv.gz',compression='gzip')
summary=out.groupby('leiden').agg(n=('CTSS','size'),patients=('patient','nunique'),CTSS_mean=('CTSS','mean'),CTSS_detected=('CTSS',lambda x:(x>0).mean()),catabolic_mean=('catabolic','mean'),homeostatic_mean=('homeostatic','mean'),MMP13_mean=('MMP13','mean'),ADAMTS5_mean=('ADAMTS5','mean'))
summary.to_csv('/app/analysis/GSE104782/cluster_summary.csv')
print('CLUSTER SUMMARY\n',summary.round(3).to_string())
# Patient-random-intercept models avoid treating cells from one patient as independent.
out['leiden']=pd.Categorical(out.leiden)
for score in ['catabolic','homeostatic']:
 d=out.copy();d['score']=d[score]
 form='CTSS ~ score + log_umi + C(leiden)'
 m=smf.mixedlm(form,d,groups='patient').fit(reml=True,method='lbfgs')
 print('MIXED',score,m.summary())
 pd.DataFrame({'coef':m.params,'se':m.bse,'p':m.pvalues}).to_csv(f'/app/analysis/GSE104782/CTSS_mixed_{score}.csv')
# ECM marker associations, one model per pre-specified marker with CTSS as predictor.
rows=[]
for g in ['MMP3','MMP13','ADAMTS4','ADAMTS5']:
 d=out.copy();d['outcome']=d[g]
 try:
  m=smf.mixedlm('outcome ~ CTSS + log_umi + C(leiden)',d,groups='patient').fit(reml=True,method='lbfgs')
  rows.append({'gene':g,'coef_CTSS':m.params['CTSS'],'se':m.bse['CTSS'],'p':m.pvalues['CTSS']})
 except Exception as e:rows.append({'gene':g,'error':str(e)})
res=pd.DataFrame(rows)
if 'p' in res:
 res['q_BH']=multipletests(res.p.dropna(),method='fdr_bh')[1].tolist()+[np.nan]*(res.p.isna().sum())
res.to_csv('/app/analysis/GSE104782/ECM_marker_mixed_models.csv',index=False)
print('ECM MODELS\n',res.to_string(index=False))
# UMAP and score figures
sc.settings.figdir='/app/analysis/GSE104782'
sc.pl.umap(adata,color=['leiden','patient','CTSS','catabolic','homeostatic','MMP13','ADAMTS5'],ncols=3,show=False,save='_overview.png')
