import json, numpy as np, pandas as pd
from scipy import stats
P='/app/data/prism/'
tm=pd.read_csv(P+'Treatment_Meta_Data.csv',low_memory=False)
cm=pd.read_csv(P+'Cell_Line_Meta_Data.csv',low_memory=False)
qc=pd.read_csv(P+'QC_table.csv',low_memory=False)
lfc=pd.read_csv(P+'Repurposing_Public_24Q2_LFC.csv',low_memory=False)
broad='BRD-K00003421-001-01-9'
treat=tm[(tm.broad_id==broad)&(tm.perturbation_type=='trt_cp')].copy()
print('treatment profiles',len(treat));print(treat.to_string(index=False))
# all rows for these profiles; long table is already in memory
x=lfc[lfc.profile_id.isin(treat.profile_id)].merge(treat,on='profile_id',how='left')
x=x.merge(cm,on='row_id',how='left',suffixes=('','_cell'))
x=x[x.PASS.astype(str).str.upper().eq('TRUE')].copy()
print('all cell rows',len(x),'models',x.depmap_id.nunique(),'profiles',x.profile_id.nunique())
# replicate summary per model
summ=x.groupby('depmap_id').agg(n_profiles=('profile_id','nunique'),median_LFC=('LFC_cb','median'),mean_LFC=('LFC_cb','mean'),sd_LFC=('LFC_cb','std'),mad_LFC=('LFC_cb',lambda s:np.median(np.abs(s-np.median(s)))),median_raw_LFC=('LFC','median'),n_raw=('LFC','count')).reset_index()
# QC join: profile -> prism_replicate + culture; row_id exact
q=qc.merge(treat[['profile_id','prism_replicate','culture','compound_plate']],on=['prism_replicate','culture','compound_plate'],how='inner')
q=q[q.row_id.isin(x.row_id)]
qsum=q.groupby('row_id').agg(n_qc=('PASS','size'),n_pass=('PASS','sum'),min_nPASS=('n.PASS','min'),median_DR=('DR','median'),max_error_rate=('error_rate','max'),median_SSMD=('SSMD','median')).reset_index()
qsum=qsum.merge(cm[['row_id','depmap_id']],on='row_id',how='left').groupby('depmap_id').agg(n_qc=('n_qc','sum'),n_pass=('n_pass','sum'),min_nPASS=('min_nPASS','min'),median_DR=('median_DR','median'),max_error_rate=('max_error_rate','max'),median_SSMD=('median_SSMD','median')).reset_index()
summ=summ.merge(qsum,on='depmap_id',how='left')
summ.to_csv('/app/analysis/results/prism_pemrametostat_replicate_summary.csv',index=False)
x.to_csv('/app/analysis/results/prism_pemrametostat_replicates_long.csv',index=False)
print('models',len(summ),'profiles/model',summ.n_profiles.describe().to_dict())
print('QC',summ[['n_pass','n_qc','min_nPASS','median_DR','max_error_rate','median_SSMD']].describe().to_string())
print('min n.PASS value counts',summ.min_nPASS.value_counts().sort_index().to_dict())
# matrix concordance
mat=pd.read_csv(P+'Extended_Primary_Data_Matrix.csv',index_col=0).loc['BRD:BRD-K00003421-001-01-9'].rename('matrix_LFC')
c=summ.merge(mat,left_on='depmap_id',right_index=True,how='inner')
print('matrix concordance n',len(c),'max abs diff',np.abs(c.median_LFC-c.matrix_LFC).max(),'pearson',stats.pearsonr(c.median_LFC,c.matrix_LFC))
# replicate reliability: pairwise correlations among six profiles across shared models
piv=x.pivot_table(index='depmap_id',columns='profile_id',values='LFC_cb',aggfunc='median')
corr=piv.corr(method='spearman');print('profile pairwise Spearman min/median/max',corr.values[np.triu_indices_from(corr.values,1)].min(),np.median(corr.values[np.triu_indices_from(corr.values,1)]),corr.values[np.triu_indices_from(corr.values,1)].max())
print('n complete profiles',piv.dropna().shape[0])
# merge DepMap
master=pd.read_pickle('/app/analysis/results/depmap_master.pkl')
z=master.merge(summ,left_on='ModelID',right_on='depmap_id',how='inner')
for col in ['median_LFC','median_raw_LFC']:
 y=z[['PRMT5_gene_effect',col]].dropna();print(col,'n',len(y),'pearson',stats.pearsonr(y.PRMT5_gene_effect,y[col]),'spearman',stats.spearmanr(y.PRMT5_gene_effect,y[col]))
b=z[z.is_cancer_breast]
print('breast models',len(b),'ER labels',b.ER_label.value_counts().to_dict())
print(b.groupby('ER_label')['median_LFC'].agg(['count','mean','median']).to_string())
# genome-wide correlation ranks
ge=pd.read_csv('/app/data/depmap/CRISPRGeneEffect.csv',index_col=0,low_memory=False).astype(np.float32)
for col in ['median_LFC','median_raw_LFC']:
 ids=[i for i in z[['ModelID',col]].dropna().ModelID.tolist() if i in ge.index]; yy=z.set_index('ModelID').loc[ids,col].to_numpy(float); A=ge.loc[ids].to_numpy(float)
 out=[]
 for j,gene in enumerate(ge.columns):
  v=A[:,j];ok=np.isfinite(v)
  if ok.sum()<30:out.append((gene,np.nan,np.nan,ok.sum()));continue
  r,p=stats.pearsonr(v[ok],yy[ok]);out.append((gene,r,p,ok.sum()))
 o=pd.DataFrame(out,columns=['gene','r','p','n']);
 # BH
 pv=o.p.to_numpy();ok=np.isfinite(pv);q=pv[ok];order=np.argsort(q);ranked=q[order]*len(q)/np.arange(1,len(q)+1);ranked=np.minimum.accumulate(ranked[::-1])[::-1];ranked=np.clip(ranked,0,1);tmp=np.empty(len(q));tmp[order]=ranked;f=np.full(len(pv),np.nan);f[ok]=tmp;o['fdr']=f
 o.to_csv(f'/app/analysis/results/prism_genomewide_correlation_{col}.csv',index=False)
 r=o[o.gene.eq('PRMT5 (10419)')].iloc[0];print('genomewide',col,'PRMT5',r.to_dict(),'rank by p',(o.p<r.p).sum()+1,'positive r rank',(o.r>r.r).sum()+1,'FDR<.05',(o.fdr<.05).sum())
