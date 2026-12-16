import gzip,glob,os
import numpy as np,pandas as pd
from scipy.io import mmread
from scipy import sparse
base='/app/analysis/raw/geo/GSE310000'
markers={
 'neuronal':['SNAP25','SYT1','RBFOX3','ELAVL3','ELAVL4'],
 'nociceptor':['SCN10A','TRPV1','P2RX3','CALCA','TAC1'],
 'satellite_glia':['SLC1A3','FABP7','GLUL','S100B','SOX10'],
 'schwann':['SOX10','PLP1','S100B','MPZ','PMP22'],
 'immune':['PTPRC','C1QA','C1QB','TYROBP','AIF1'],
 'endothelial':['PECAM1','VWF','EMCN','KDR','CDH5'],
 'pericyte_smooth_muscle':['RGS5','PDGFRB','CSPG4','ACTA2','MCAM'],
 'fibroblast':['COL1A1','COL1A2','DCN','LUM','PDGFRA'],
}
target=['PTGS1','PTGS2','PTGER1','PTGER2','PTGER3','PTGER4']
all_genes=sorted(set(sum(markers.values(),[])+target))
rows=[]
for sample in ['N_1','N_2']:
    pref=glob.glob(f'{base}/*_{sample}_features.tsv.gz')[0][:-len('features.tsv.gz')]
    feat=pd.read_csv(pref+'features.tsv.gz',sep='\t',header=None,names=['gene_id','gene','feature_type'])
    bar=pd.read_csv(pref+'barcodes.tsv.gz',sep='\t',header=None,names=['barcode'])['barcode'].astype(str).to_numpy()
    X=mmread(pref+'matrix.mtx.gz').tocsr()
    assert X.shape==(len(feat),len(bar)),(X.shape,len(feat),len(bar))
    lib=np.asarray(X.sum(axis=0)).ravel().astype(float)
    idx={g:np.where(feat.gene.to_numpy()==g)[0] for g in all_genes}
    missing=[g for g,v in idx.items() if len(v)==0]
    print(sample,'shape',X.shape,'nnz',X.nnz,'missing',missing,flush=True)
    counts={g:np.asarray(X[idx[g][0],:].todense()).ravel() if len(idx[g]) else np.zeros(len(bar)) for g in all_genes}
    # module score: fraction of marker genes detected in each nucleus.
    scores={}
    for typ,gs in markers.items():
        scores[typ]=np.mean(np.vstack([counts[g]>0 for g in gs]),axis=0)
    score_df=pd.DataFrame(scores)
    best=score_df.idxmax(axis=1).to_numpy(); bestscore=score_df.max(axis=1).to_numpy()
    # require at least two detected markers; ties are left ambiguous.
    n_detect=pd.DataFrame({typ:np.sum(np.vstack([counts[g]>0 for g in gs]),axis=0) for typ,gs in markers.items()})
    maxn=n_detect.max(axis=1).to_numpy()
    tied=(n_detect.eq(n_detect.max(axis=1),axis=0).sum(axis=1)>1).to_numpy()
    celltype=np.where((maxn>=2)&~tied,best,'ambiguous')
    for i,b in enumerate(bar):
        row={'sample':sample,'barcode':b,'library_size':lib[i],'cell_type':celltype[i],'best_score':bestscore[i],'best_marker_count':maxn[i]}
        for typ in markers: row[f'score_{typ}']=scores[typ][i]
        for g in target: row[g]=int(counts[g][i])
        rows.append(row)
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/out/gse310000_marker_classified_nuclei.csv.gz',index=False,compression='gzip')
# pseudobulk by donor and marker-defined class
pb=[]
for (s,ct),sub in df.groupby(['sample','cell_type']):
    libsum=sub.library_size.sum()
    r={'sample':s,'cell_type':ct,'n_nuclei':len(sub),'library_size_sum':libsum}
    for g in target:
        r[f'{g}_count']=int(sub[g].sum()); r[f'{g}_cpm']=1e6*sub[g].sum()/libsum if libsum else np.nan; r[f'{g}_detected_fraction']=float((sub[g]>0).mean())
    pb.append(r)
pb=pd.DataFrame(pb).sort_values(['cell_type','sample'])
pb.to_csv('/app/analysis/out/gse310000_celltype_pseudobulk.csv',index=False)
print('\nCELL TYPES')
print(df.groupby(['sample','cell_type']).size().to_string())
print('\nPSEUDOBULK')
print(pb[['sample','cell_type','n_nuclei']+[f'{g}_detected_fraction' for g in target]+[f'{g}_cpm' for g in target]].to_string(index=False,float_format=lambda x:f'{x:.4g}'))
