import scanpy as sc, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io, glob, os, re
import statsmodels.formula.api as smf
import harmonypy
from statsmodels.stats.multitest import multipletests
os.makedirs('/app/analysis/GSE152805',exist_ok=True)
adatas=[]
for mtx in sorted(glob.glob('/app/data/GSE152805_raw/*.matrix.mtx.gz')):
 base=mtx.replace('.matrix.mtx.gz','')
 sample=os.path.basename(base).split('_',1)[1].replace('.matrix.mtx.gz','')
 title=os.path.basename(base).split('_')[1]
 sample=os.path.basename(base).split('_',1)[1]
 region='MT' if '_MT_' in base else ('oLT' if '_oLT_' in base else 'SY')
 patient=base.rsplit('_',1)[-1].split('.')[0]
 tissue='synovium' if region=='SY' else 'cartilage'
 genes=pd.read_csv(base+'.genes.tsv.gz',sep='\t',header=None)
 barcodes=pd.read_csv(base+'.barcodes.tsv.gz',sep='\t',header=None)[0].astype(str)
 X=scipy.io.mmread(mtx).tocsc().T.tocsr().astype(np.float32)
 a=sc.AnnData(X=X,obs=pd.DataFrame(index=pd.Index(barcodes,name='barcode')),var=pd.DataFrame(index=pd.Index(genes[1].astype(str),name='gene')))
 a.obs_names=[sample+'_'+str(i) for i in range(a.n_obs)];a.var_names_make_unique()
 a.var['gene_id']=genes[0].astype(str).values
 a.obs['sample']=sample;a.obs['patient']=patient;a.obs['region']=region;a.obs['tissue']=tissue
 a.obs['CTSS_counts']=np.asarray(a[:,a.var_names=='CTSS'].X.sum(axis=1)).ravel()
 a.var['mt']=a.var_names.str.startswith(('MT-','MT.'))
 sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],inplace=True,percent_top=None,log1p=False)
 a.obs['log_umi']=np.log10(a.obs.total_counts)
 sc.pp.filter_cells(a,min_genes=200)
 if a.obs.pct_counts_mt.max()>0: a=a[a.obs.pct_counts_mt<20].copy()
 sc.pp.filter_genes(a,min_cells=3)
 print('LOADED',sample,a.shape,'median genes',np.median(a.obs.n_genes_by_counts),flush=True)
 adatas.append(a)
a=sc.concat(adatas,join='outer',fill_value=0,index_unique=None,merge='same')
del adatas
sc.pp.filter_genes(a,min_cells=10)
a.obs['log_umi']=np.log10(a.obs.total_counts)
print('CONCAT',a.shape,flush=True)
sc.pp.normalize_total(a,target_sum=1e4);sc.pp.log1p(a)
sc.pp.highly_variable_genes(a,n_top_genes=1500,batch_key='sample',flavor='seurat')
pca_a=a[:,a.var.highly_variable].copy()
sc.pp.scale(pca_a,max_value=10);sc.tl.pca(pca_a,n_comps=40,svd_solver='arpack',random_state=29)
a.obsm['X_pca']=pca_a.obsm['X_pca'];del pca_a
ho=harmonypy.run_harmony(a.obsm['X_pca'],a.obs,'sample',random_state=29)
Z=np.asarray(ho.Z_corr);print('HARMONY SHAPE',Z.shape,flush=True);a.obsm['X_pca_harmony']=Z.T if Z.shape[0]==40 else Z
a.write('/app/analysis/GSE152805/all_cells_precluster.h5ad',compression='gzip')
sc.pp.neighbors(a,n_neighbors=15,n_pcs=25,use_rep='X_pca_harmony',random_state=29)
sc.tl.leiden(a,resolution=1.0,key_added='leiden',random_state=29,n_iterations=2,flavor='igraph')
a.write('/app/analysis/GSE152805/all_cells_clustered.h5ad',compression='gzip')
sc.tl.rank_genes_groups(a,'leiden',method='wilcoxon')
sc.get.rank_genes_groups_df(a,group=None).to_csv('/app/analysis/GSE152805/all_cluster_markers.csv',index=False)
markers=['PTPRC','CD68','CD14','LYZ','AIF1','FCGR3A','CD3D','CD3E','NKG7','GNLY','MS4A1','CD79A','IGKC','JCHAIN','COL1A1','COL3A1','LUM','DCN','PDGFRA','PECAM1','VWF','CDH5','RGS5','ACTA2','ACAN','COL2A1','SOX9','PRG4','COMP','CHI3L1','CTSS','CTSK','MMP3','MMP13','ADAMTS5']
markers=[g for g in markers if g in a.var_names]
e=pd.DataFrame(a[:,markers].X.toarray(),columns=markers,index=a.obs_names);e['leiden']=a.obs.leiden.values;e['sample']=a.obs['sample'].values;e['tissue']=a.obs.tissue.values
cm=e.groupby('leiden').mean(numeric_only=True)
counts=e.groupby('leiden').size();cartfrac=e.groupby('leiden').tissue.apply(lambda x:(x=='cartilage').mean())
cm.insert(0,'cartilage_fraction',cartfrac);cm.insert(0,'n',counts)
cm.to_csv('/app/analysis/GSE152805/all_cluster_marker_means.csv')
print('ALL CLUSTERS\n',cm.round(2).to_string(),flush=True)
# Chondrocyte clusters require canonical matrix markers and a cartilage origin.
chondro_clusters=cm.index[(cm.cartilage_fraction>0.5)&(cm.ACAN>1)&(cm.COL2A1>1)].tolist()
print('CHONDRO CLUSTERS',chondro_clusters,flush=True)
# Assign broad lineages using the same measured markers.
def lineage(r):
 if r.name in chondro_clusters:return 'chondrocyte'
 if r.get('CD68',0)>0.5 or r.get('LYZ',0)>0.5:return 'myeloid'
 if r.get('CD3D',0)>0.5 or r.get('CD3E',0)>0.5 or r.get('NKG7',0)>1:return 'T_NK'
 if r.get('MS4A1',0)>0.5 or r.get('CD79A',0)>0.5 or r.get('JCHAIN',0)>1:return 'B_plasma'
 if r.get('PECAM1',0)>0.5 or r.get('VWF',0)>0.5:return 'endothelial'
 if r.get('RGS5',0)>0.5:return 'pericyte'
 if r.get('COL1A1',0)>1 or r.get('COL3A1',0)>1:return 'fibroblast'
 return 'other'
linemap={c:lineage(r) for c,r in cm.iterrows()}
a.obs['lineage']=a.obs.leiden.map(linemap)
a.obs[['sample','patient','region','tissue','leiden','lineage','n_genes_by_counts','total_counts','pct_counts_mt','log_umi']].to_csv('/app/analysis/GSE152805/all_cell_metadata.csv.gz',compression='gzip')
# Cell-type expression table from log-normalized data.
ct=e.copy();ct['lineage']=a.obs.lineage.values
ct_mean=ct.groupby('lineage').mean(numeric_only=True);ct_n=ct.groupby('lineage').size();ct_mean.insert(0,'n',ct_n)
ct_mean.to_csv('/app/analysis/GSE152805/lineage_marker_means.csv')
print('LINEAGES\n',ct_mean.round(3).to_string(),flush=True)
ctdet=pd.DataFrame({g:ct.groupby('lineage')[g].apply(lambda x:(x>0).mean()) for g in ['CTSS','CTSK','ACAN','COL2A1','CD68']})
ctdet.to_csv('/app/analysis/GSE152805/lineage_detection_fractions.csv')
sc.settings.figdir='/app/analysis/GSE152805'
# Rebuild chondrocyte object from raw counts.
c=a[(a.obs.lineage=='chondrocyte')&(a.obs.tissue=='cartilage')].copy()
catabolic=['MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2']
homeostatic=['ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD']
assert 'CTSS' not in catabolic and 'CTSS' not in homeostatic
for name,genes in [('catabolic',catabolic),('homeostatic',homeostatic)]:
 sc.tl.score_genes(c,[g for g in genes if g in c.var_names],score_name=name,ctrl_size=100,n_bins=50,random_state=29)
sc.pp.highly_variable_genes(c,n_top_genes=1800,batch_key='sample',flavor='seurat')
pca_c=c[:,c.var.highly_variable].copy()
sc.pp.scale(pca_c,max_value=10);sc.tl.pca(pca_c,n_comps=35,svd_solver='arpack',random_state=29)
c.obsm['X_pca']=pca_c.obsm['X_pca'];del pca_c
ho=harmonypy.run_harmony(c.obsm['X_pca'],c.obs,'sample',random_state=29)
Z=np.asarray(ho.Z_corr);c.obsm['X_pca_harmony']=Z.T if Z.shape[0]==35 else Z
sc.pp.neighbors(c,n_neighbors=15,n_pcs=25,use_rep='X_pca_harmony',random_state=29)
sc.tl.umap(c,random_state=29);sc.tl.leiden(c,resolution=0.7,key_added='state',random_state=29,n_iterations=2,flavor='igraph')
c.write('/app/analysis/GSE152805/chondrocytes_clustered.h5ad',compression='gzip')
sc.tl.rank_genes_groups(c,'state',method='wilcoxon');sc.get.rank_genes_groups_df(c,group=None).to_csv('/app/analysis/GSE152805/state_markers.csv',index=False)
markers2=['ACAN','COL2A1','SOX9','PRG4','COMP','COL1A1','COL3A1','CHI3L1','MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5','CTSS','CTSK','CTSB','IL1B','CXCL8','CCL2','PTGS2','CD68','PTPRC','COL10A1','IBSP','RUNX2']
markers2=[g for g in markers2 if g in c.var_names]
e2=pd.DataFrame(c[:,markers2].X.toarray(),columns=markers2,index=c.obs_names);e2['state']=c.obs.state.values
sm=e2.groupby('state').mean();sm.insert(0,'n',e2.groupby('state').size());sm.insert(1,'patients',pd.DataFrame({'state':c.obs.state.values,'patient':c.obs.patient.values}).groupby('state').patient.nunique())
sm.to_csv('/app/analysis/GSE152805/state_marker_means.csv')
print('STATES\n',sm.round(3).to_string(),flush=True)
# Cell-level table for patient-aware models.
out=pd.DataFrame({'patient':c.obs.patient.values,'region':c.obs.region.values,'state':c.obs.state.values,'log_umi':c.obs.log_umi.values,'pct_mt':c.obs.pct_counts_mt.values,'catabolic':c.obs.catabolic.values,'homeostatic':c.obs.homeostatic.values},index=c.obs_names)
for g in ['CTSS','CTSK','CTSB','MMP3','MMP13','ADAMTS4','ADAMTS5','ACAN','COL2A1']:
 out[g]=np.asarray(c[:,g].X.todense()).ravel()
out.to_csv('/app/analysis/GSE152805/chondrocyte_cells.csv.gz',compression='gzip')
summ=out.groupby('state').agg(n=('CTSS','size'),patients=('patient','nunique'),CTSS_mean=('CTSS','mean'),CTSS_detected=('CTSS',lambda x:(x>0).mean()),catabolic_mean=('catabolic','mean'),homeostatic_mean=('homeostatic','mean'),MMP13_mean=('MMP13','mean'),ADAMTS5_mean=('ADAMTS5','mean'))
summ.to_csv('/app/analysis/GSE152805/state_summary.csv');print('STATE SUMMARY\n',summ.round(3).to_string(),flush=True)
# Patient-random-intercept models.
out['state']=pd.Categorical(out.state)
def mixed(form,data,outfile):
 try:
  m=smf.mixedlm(form,data,groups='patient').fit(reml=True,method='lbfgs')
  print('MODEL',form,m.summary(),flush=True)
  pd.DataFrame({'coef':m.params,'se':m.bse,'p':m.pvalues}).to_csv(outfile)
  return m
 except Exception as e:print('MODEL FAILED',form,e,flush=True)
mixed('CTSS ~ catabolic + log_umi + C(state)',out,'/app/analysis/GSE152805/CTSS_catabolic_mixed.csv')
mixed('CTSS ~ region + log_umi + C(state)',out,'/app/analysis/GSE152805/CTSS_region_mixed.csv')
mixed('CTSS ~ region + log_umi',out,'/app/analysis/GSE152805/CTSS_region_no_state_mixed.csv')
# Pre-specified ECM association models.
rows=[]
for g in ['MMP3','MMP13','ADAMTS4','ADAMTS5']:
 d=out.copy();d['outcome']=d[g]
 try:
  m=smf.mixedlm('outcome ~ CTSS + log_umi + C(state)',d,groups='patient').fit(reml=True,method='lbfgs')
  rows.append({'gene':g,'coef_CTSS':m.params['CTSS'],'se':m.bse['CTSS'],'p':m.pvalues['CTSS']})
 except Exception as e:rows.append({'gene':g,'error':str(e)})
r=pd.DataFrame(rows)
if 'p' in r:
 good=r.p.notna();r.loc[good,'q_BH']=multipletests(r.loc[good,'p'],method='fdr_bh')[1]
r.to_csv('/app/analysis/GSE152805/ECM_marker_mixed_models.csv',index=False);print('ECM MODELS\n',r.to_string(index=False),flush=True)
# Paired pseudobulk library-normalized expression.
c.obs['patient_region']=c.obs.patient.astype(str)+'_'+c.obs.region.astype(str)
c.obs['patient_region_state']=c.obs.patient_region+'_'+c.obs.state.astype(str)
def pseudobulk(groupcol):
 rows=[]
 for grp,idx in c.obs.groupby(groupcol).groups.items():
  sub=c[idx]
  counts=sub.obs.CTSS_counts.sum()
  lib=sub.obs.total_counts.sum()
  rows.append({groupcol:grp,'patient':sub.obs.patient.iloc[0],'region':sub.obs.region.iloc[0],'n':len(sub),'CTSS_counts':counts,'library_counts':lib,'CTSS_log1p_CPM':np.log1p(counts/lib*1e6)})
 return pd.DataFrame(rows)
pb=pseudobulk('patient_region');pb.to_csv('/app/analysis/GSE152805/pseudobulk_region.csv',index=False)
wide=pb.pivot(index='patient',columns='region',values='CTSS_log1p_CPM');wide['MT_minus_oLT']=wide.MT-wide.oLT
wide.to_csv('/app/analysis/GSE152805/pseudobulk_region_paired.csv');print('PAIRED PSEUDOBULK\n',wide.to_string(),flush=True)
pbs=pseudobulk('patient_region_state');pbs.to_csv('/app/analysis/GSE152805/pseudobulk_region_state.csv',index=False)
# State and region summary for visualization.
reg=out.groupby(['region','state']).agg(n=('CTSS','size'),patients=('patient','nunique'),CTSS_mean=('CTSS','mean'),CTSS_detected=('CTSS',lambda x:(x>0).mean()),catabolic_mean=('catabolic','mean'))
reg.to_csv('/app/analysis/GSE152805/state_region_summary.csv')
sc.pl.umap(c,color=['state','region','CTSS','catabolic','homeostatic','MMP13','ADAMTS5'],ncols=3,show=False,save='_chondrocytes.png')
c.write('/app/analysis/GSE152805/chondrocytes.h5ad',compression='gzip')
