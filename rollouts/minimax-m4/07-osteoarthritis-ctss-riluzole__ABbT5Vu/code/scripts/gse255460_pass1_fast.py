import glob, os, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
base='/app/analysis/data/GSE255460'; out='/app/analysis/results'
matrices=sorted(glob.glob(base+'/*_matrix.mtx.gz')); assert len(matrices)==19,len(matrices)
features={}
for m in matrices:
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 features[sample]=pd.read_csv(stem+'_features.tsv.gz',sep='\t',header=None,names=['id','symbol','type'])
common=sorted(set.intersection(*[set(f.id) for f in features.values()]))
votes={i:{} for i in common}
for f in features.values():
 for i,s in f[f.id.isin(common)][['id','symbol']].itertuples(index=False): votes[i][s]=votes[i].get(s,0)+1
symbol={i:max(v.items(),key=lambda kv:(kv[1],kv[0]))[0] for i,v in votes.items()}
pd.DataFrame({'id':common,'symbol':[symbol[i] for i in common]}).to_csv(out+'/GSE255460_common_features.tsv',sep='\t',index=False)
target_symbols=['CTSS','MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2','COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','FMOD','PRELP','COL1A1','COL1A2','COL3A1','DCN','LUM','VCAN','COL10A1','ALPL','IBSP','SPP1','VEGFA','LST1','TYROBP','FCER1G','CTSD','LILRB1','CD68','C1QA','C1QB','C1QC','CD3D','CD3E','CD3G','TRBC1','TRBC2','IL7R','CD79A','MS4A1','IGKC','JCHAIN','MZB1','PECAM1','VWF','EMCN','KDR','RGS5','CSPG4','MCAM','ACTA2','TPSAB1','TPSB2','CPA3','KIT','HBB','HBA1','HBA2','PDGFRA','THY1','PDPN','MKI67','TOP2A']
target_ids={i for i in common if symbol[i] in set(target_symbols)}
print('common IDs',len(common),'symbol disagreements',sum(len(v)>1 for v in votes.values()),'targets',len(target_ids),'missing',sorted(set(target_symbols)-{symbol[i] for i in common}),flush=True)
obs=[]; sum_l=np.zeros(len(common),dtype=np.float64); sum_l2=np.zeros(len(common),dtype=np.float64); n_total=0
for m in matrices:
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 f=features[sample].set_index('id'); rowidx=f.index.get_indexer(common); f=f.iloc[rowidx]
 mt=f.symbol.astype(str).str.startswith('MT-').to_numpy()
 X=scipy.io.mmread(m).tocsr()[rowidx,:].T.tocsr()
 totals=np.asarray(X.sum(1)).ravel(); ngenes=np.asarray((X>0).sum(1)).ravel(); pctmt=np.asarray(X[:,mt].sum(1)).ravel()/np.maximum(totals,1)*100
 bar=pd.read_csv(stem+'_barcodes.tsv.gz',header=None)[0].astype(str).values
 keep=(ngenes>=300)&(totals>=500)&(pctmt<20)
 donor=sample.split('-')[0]; condition='Control' if sample.startswith('C') else 'OA'; site='Control' if condition=='Control' else ('NWB' if sample.endswith('-1') else 'WB')
 o=pd.DataFrame({'cell_id':[f'{sample}__{b}' for b in bar],'barcode':bar,'sample':sample,'donor':donor,'condition':condition,'site':site,'total_counts':totals,'n_genes':ngenes,'pct_mt':pctmt,'pass_qc':keep})
 obs.append(o)
 # Full-library-normalized log1p expression, accumulated only as sufficient statistics.
 L=X[keep].astype(np.float32); rows=np.repeat(np.arange(L.shape[0]),np.diff(L.indptr)); L.data=np.log1p(L.data*(1e4/np.maximum(totals[keep][rows],1))).astype(np.float32)
 sum_l+=np.asarray(L.sum(0)).ravel(); sum_l2+=np.asarray(L.power(2).sum(0)).ravel(); n_total+=L.shape[0]
 print(sample,X.shape,'QC',int(keep.sum()),'median genes',np.median(ngenes),'median mt',round(float(np.median(pctmt)),3),flush=True)
 del L,X
obs=pd.concat(obs,ignore_index=True); obs.to_csv(out+'/GSE255460_cell_qc.tsv.gz',sep='\t',index=False,compression='gzip')
mean=sum_l/n_total; var=sum_l2/n_total-mean**2
order=np.argsort(-var); hvg=[common[i] for i in order[:5000]]
union=sorted(set(hvg)|target_ids)
pd.DataFrame({'id':union,'symbol':[symbol[i] for i in union],'is_target':[i in target_ids for i in union],'global_log_variance':[var[common.index(i)] for i in union]}).to_csv(out+'/GSE255460_selected_features.tsv',sep='\t',index=False)
np.save(out+'/GSE255460_global_log_variance.npy',var)
print('cells',len(obs),'QC',int(obs.pass_qc.sum()),'HVGs',len(hvg),'selected',len(union),flush=True)
print(obs.groupby(['condition','site']).size().to_string())
