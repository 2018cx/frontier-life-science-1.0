import os,glob,re
import numpy as np,pandas as pd
from scipy import io as sio,sparse,stats
from geo_extract import clean
from geo_meta import sample_table
D='/app/data/raw/GSE350921'; OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE350921_series_matrix.txt.gz'))
meta['file_matrix']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*_matrix.mtx.gz')[0])
meta['file_genes']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*_genes.tsv.gz')[0])
meta['file_barcodes']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*_barcodes.tsv.gz')[0])
meta['group_simple']=meta['group'].replace({'AD/A152T':'AD_A152T','PSP/A152T':'PSP_A152T'})
meta.to_csv(f'{OUT}/GSE350921_sample_metadata.tsv',sep='\t',index=False)
markers={
 'neuron':['RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM'],
 'excitatory':['SLC17A7','CAMK2A','SATB2','RORB','CUX2','TBR1'],
 'inhibitory':['GAD1','GAD2','SLC6A1','VIP','PVALB','SST','LAMP5'],
 'astrocyte':['AQP4','GFAP','SLC1A2','ALDH1L1'],
 'oligodendrocyte':['MBP','PLP1','MOG','OLIG2'],
 'microglia':['AIF1','CSF1R','C3','TREM2'],
 'opc':['PDGFRA','CSPG4','VCAN'],
 'endothelial':['CLDN5','VWF','KDR','FLT1'],
}
allmark=sorted(set(sum(markers.values(),[])))
rows=[]; qc=[]; names0=None
for _,m in meta.iterrows():
    genes=pd.read_csv(m['file_genes'],sep='\t',header=None,names=['id','gene','type'])
    names=genes.gene.astype(str).values
    if names0 is None: names0=names
    elif not np.array_equal(names,names0): print('feature mismatch',m['gsm'])
    X=sio.mmread(m['file_matrix']).tocsr() # genes x cells
    if X.shape[0]!=len(names): raise RuntimeError((m['gsm'],X.shape,len(names)))
    idx={g:i for i,g in enumerate(names)}
    tot=np.asarray(X.sum(axis=0)).ravel().astype(float); scale=1e4/np.maximum(tot,1)
    # module scores
    scores={}
    for k,gs in markers.items():
        rr=[idx[g] for g in gs if g in idx]
        if not rr: scores[k]=np.zeros(X.shape[1]); continue
        sub=X[rr,:].T.toarray().astype(float)*scale[:,None]
        scores[k]=np.log1p(sub).mean(axis=1)
    score_mat=np.vstack([scores[k] for k in markers]).T
    labels=list(markers.keys()); cls=np.array(labels)[score_mat.argmax(axis=1)]
    # require a minimal score to avoid low-quality nuclei
    maxscore=score_mat.max(axis=1); cls=np.where(maxscore<0.15,'unassigned',cls)
    # aggregate selected genes by class
    selgenes=['MAPT','RBFOX3','SNAP25','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','MBP']
    for c in sorted(set(cls)):
        s=cls==c
        sums=np.asarray(X[:,s].sum(axis=1)).ravel()
        for g in selgenes:
            if g not in idx: continue
            rows.append({'gsm':m['gsm'],'title':m['title'],'group':m['group'],'group_simple':m['group_simple'],'celltype':c,'gene':g,'count':int(sums[idx[g]]),'total_umi':int(sums.sum()),'n_cells':int(s.sum())})
    qc.append({'gsm':m['gsm'],'group':m['group'],'n_cells':X.shape[1],'total_umi':int(tot.sum()),'median_umi':float(np.median(tot)),'n_neuron':int((cls=='neuron').sum()),'n_excitatory':int((cls=='excitatory').sum()),'n_inhibitory':int((cls=='inhibitory').sum()),'n_unassigned':int((cls=='unassigned').sum())})
r=pd.DataFrame(rows); r['cpm']=r['count']/r['total_umi']*1e6; r['log2cpm']=np.log2(r['cpm']+1)
r.to_csv(f'{OUT}/GSE350921_celltype_pseudobulk.tsv',sep='\t',index=False)
q=pd.DataFrame(qc); q.to_csv(f'{OUT}/GSE350921_sample_qc.tsv',sep='\t',index=False)
print('QC by group'); print(q.groupby('group').agg(n=('gsm','size'),cells=('n_cells','sum'),median_umi=('median_umi','median'),neurons=('n_neuron','sum')).to_string())
# group comparisons in neuron / excitatory / inhibitory for MAPT
out=[]
for ct in ['neuron','excitatory','inhibitory','astrocyte','microglia']:
 for gene in ['MAPT','RBFOX3','SNAP25','SLC17A7','GAD1','PDE5A']:
  x=r[(r.celltype==ct)&(r.gene==gene)]
  if x.empty: continue
  # exclude variant groups for primary disease comparison
  y=x[x.group.isin(['Control','Sporadic AD','Sporadic PSP'])]
  groups=[g for g in ['Control','Sporadic AD','Sporadic PSP'] if (y.group==g).sum()>1]
  if len(groups)<2: continue
  vals=[y[y.group==g].log2cpm.values for g in groups]
  f,p=stats.f_oneway(*vals)
  kw,pk=stats.kruskal(*vals)
  means={g:y[y.group==g].log2cpm.mean() for g in groups}
  out.append({'celltype':ct,'gene':gene,'groups':','.join(groups),'n':','.join(str((y.group==g).sum()) for g in groups),'means':','.join(f'{means[g]:.4f}' for g in groups),'anova_p':p,'kruskal_p':pk})
o=pd.DataFrame(out); o.to_csv(f'{OUT}/GSE350921_group_tests.tsv',sep='\t',index=False)
print('\nGroup tests'); print(o.to_string(index=False))
print('\nMAPT neuron values'); print(r[(r.celltype=='neuron')&(r.gene=='MAPT')][['gsm','group','n_cells','total_umi','cpm','log2cpm']].to_string(index=False))
