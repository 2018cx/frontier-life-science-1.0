import anndata as ad,pandas as pd,numpy as np,scanpy as sc
p='/app/analysis/results/GSE255460_clustered_subsample.h5ad'; a=ad.read_h5ad(p)
a.obs['sample_id']=a.obs['sample'].astype(str)
print('cluster x sample')
print(pd.crosstab(a.obs['leiden'],a.obs['sample_id']).to_string())
print('\ncluster x condition/site')
print(pd.crosstab(a.obs['leiden'],[a.obs['condition'],a.obs['site']]).to_string())
symbols=a.var['symbol'].astype(str).values; idx={s:i for i,s in enumerate(symbols)}
markers=['CTSS','COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','FMOD','PRELP','COL1A1','COL1A2','COL3A1','DCN','LUM','VCAN','COL10A1','ALPL','IBSP','SPP1','VEGFA','MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2','LST1','TYROBP','FCER1G','CTSD','LILRB1','CD68','C1QA','C1QB','C1QC','CD3D','CD3E','CD3G','TRBC1','TRBC2','IL7R','CD79A','MS4A1','IGKC','JCHAIN','MZB1','PECAM1','VWF','EMCN','KDR','RGS5','CSPG4','MCAM','ACTA2','TPSAB1','TPSB2','CPA3','KIT','HBB','HBA1','HBA2','PDGFRA','THY1','PDPN','MKI67','TOP2A']
rows=[]
for cl,g in a.obs.groupby('leiden',observed=True):
 r={'cluster':cl,'n':len(g)}
 for m in markers:
  if m not in idx: r[m]=np.nan; continue
  vals=np.asarray(a[g.index,idx[m]].X.toarray()).ravel(); r[m]=vals.mean()
 rows.append(r)
tab=pd.DataFrame(rows).set_index('cluster'); tab.to_csv('/app/analysis/results/GSE255460_cluster_marker_means.tsv',sep='\t')
pd.set_option('display.width',300); pd.set_option('display.max_columns',200)
print('\nselected marker means')
print(tab[['n','CTSS','COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','COL1A1','DCN','LUM','COL10A1','MMP13','ADAMTS5','MMP3','IL1B','CXCL8','PTGS2','LST1','TYROBP','FCER1G','C1QA','CD3D','CD79A','PECAM1','RGS5','TPSAB1','HBB','MKI67']].round(2).to_string())
# top differential genes per cluster
sc.tl.rank_genes_groups(a,groupby='leiden',method='wilcoxon',n_genes=30,use_raw=False)
tops=[]
for cl in a.obs['leiden'].cat.categories:
 df=sc.get.rank_genes_groups_df(a,group=cl).head(30); df['cluster']=cl; tops.append(df)
tops=pd.concat(tops,ignore_index=True); tops.to_csv('/app/analysis/results/GSE255460_cluster_top_genes.tsv',sep='\t',index=False)
for cl in a.obs['leiden'].cat.categories:
 print('\ncluster',cl,', '.join(tops[tops.cluster==cl].names.head(20)))
