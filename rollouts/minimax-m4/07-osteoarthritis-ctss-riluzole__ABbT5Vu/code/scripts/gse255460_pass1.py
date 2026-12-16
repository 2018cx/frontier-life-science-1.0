import glob, os, re, json, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, anndata as ad, scanpy as sc
base='/app/analysis/data/GSE255460'; out='/app/analysis/results'
matrices=sorted(glob.glob(base+'/*_matrix.mtx.gz'))
assert len(matrices)==19, len(matrices)
features={}
for m in matrices:
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 f=pd.read_csv(stem+'_features.tsv.gz',sep='\t',header=None,names=['id','symbol','type'])
 features[sample]=f
common=set.intersection(*[set(f.id) for f in features.values()])
common=sorted(common); print('common ensembl ids',len(common))
# choose a symbol per common ID by majority vote across references
votes={i:{} for i in common}
for f in features.values():
 for i,s in f[f.id.isin(common)][['id','symbol']].itertuples(index=False): votes[i][s]=votes[i].get(s,0)+1
symbol={i:max(v.items(),key=lambda kv:(kv[1],kv[0]))[0] for i,v in votes.items()}
disagree=[i for i,v in votes.items() if len(v)>1]
print('symbol disagreements',len(disagree),disagree[:10])
pd.DataFrame({'id':common,'symbol':[symbol[i] for i in common]}).to_csv(out+'/GSE255460_common_features.tsv',sep='\t',index=False)
target_symbols=['CTSS','MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2',
'COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','FMOD','PRELP','COL1A1','COL1A2','COL3A1','DCN','LUM','VCAN','FNI1','COL10A1','ALPL','IBSP','SPP1','VEGFA',
'LST1','TYROBP','FCER1G','CTSD','LILRB1','CD68','C1QA','C1QB','C1QC','CD3D','CD3E','CD3G','TRBC1','TRBC2','IL7R','CD79A','MS4A1','IGKC','JCHAIN','MZB1',
'PECAM1','VWF','EMCN','KDR','RGS5','CSPG4','MCAM','ACTA2','TPSAB1','TPSB2','CPA3','KIT','HBB','HBA1','HBA2','PDGFRA','THY1','PDPN','MKI67','TOP2A']
target_ids={symbol[i] for i in common if symbol[i] in set(target_symbols)}
print('target symbols found',len(target_ids),'of',len(set(target_symbols)),'missing',sorted(set(target_symbols)-{symbol[i] for i in common}))
obs=[]; hvgs=[]
for m in matrices:
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 f=features[sample].set_index('id').loc[common]
 mt=np.array([str(s).startswith('MT-') for s in f.symbol])
 X=scipy.io.mmread(m).tocsr()[np.array([features[sample].set_index('id').index.get_loc(i) for i in common]),:].T.tocsr()
 totals=np.asarray(X.sum(1)).ravel(); ngenes=np.asarray((X>0).sum(1)).ravel(); pctmt=np.asarray(X[:,mt].sum(1)).ravel()/np.maximum(totals,1)*100
 bar=pd.read_csv(stem+'_barcodes.tsv.gz',header=None)[0].astype(str).values
 keep=(ngenes>=300)&(totals>=500)&(pctmt<20)
 donor=sample.split('-')[0]; condition='Control' if sample.startswith('C') else 'OA'; site='Control' if condition=='Control' else ('NWB' if sample.endswith('-1') else 'WB')
 o=pd.DataFrame({'cell_id':[f'{sample}__{b}' for b in bar],'barcode':bar,'sample':sample,'donor':donor,'condition':condition,'site':site,'total_counts':totals,'n_genes':ngenes,'pct_mt':pctmt,'pass_qc':keep})
 obs.append(o)
 print(sample,X.shape,'cells',X.shape[0],'QC pass',keep.sum(),'median genes',np.median(ngenes),'median mt',np.median(pctmt),flush=True)
 # per-sample HVG selection on full-library-normalized log expression
 a=ad.AnnData(X=X[keep].astype(np.float32)); a.var_names=common; a.obs_names=o.cell_id[keep].values
 a.obs['total_counts']=totals[keep]
 sc.pp.normalize_total(a,target_sum=1e4); sc.pp.log1p(a)
 sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat')
 top=a.var_names[a.var.highly_variable].tolist(); hvgs.append(top)
 del a,X
obs=pd.concat(obs,ignore_index=True); obs.to_csv(out+'/GSE255460_cell_qc.tsv.gz',sep='\t',index=False,compression='gzip')
union=sorted(set().union(*hvgs)|target_ids)
pd.DataFrame({'id':union,'symbol':[symbol[i] for i in union],'is_target':[i in target_ids for i in union]}).to_csv(out+'/GSE255460_selected_features.tsv',sep='\t',index=False)
print('cells total',len(obs),'QC pass',obs.pass_qc.sum(),'HVG union',len(set().union(*hvgs)),'selected incl targets',len(union))
print(obs.groupby(['condition','site']).size().to_string())
