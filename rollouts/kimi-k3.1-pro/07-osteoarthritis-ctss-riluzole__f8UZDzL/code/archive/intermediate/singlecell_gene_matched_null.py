"""Sparse, abundance-matched gene null for donor-zone CTSS-marker correlations."""
from pathlib import Path
from scipy import sparse,stats
from scipy.io import mmread
import numpy as np,pandas as pd,gzip
ROOT=Path('/app/data/singlecell');OUT=Path('/app/analysis/results')
NAMES=['C1','C2','C3']+[f'OA{i}-{j}' for i in range(1,9) for j in range(1,3)]
TARGETS=['RegC','preFC','FC']
GENES=['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5']
TAU=.03

def summarize(celltype):
 meta=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
 meta=meta[meta.celltype==celltype]
 frames=[];rows=[];depthrows=[]
 for name in NAMES:
    obs=meta[meta.new_ID==name]
    with gzip.open(ROOT/name/f'{name}_barcodes.tsv.gz','rt') as f:codes=[x.strip() for x in f if x.strip()]
    features=pd.read_csv(ROOT/name/f'{name}_features.tsv.gz',sep='\t',header=None,names=['ENSG','gene','kind'])
    order=pd.Index(pd.Series(codes).str.replace(r'-1$','',regex=True)).get_indexer(
        obs.X.str.split('.',n=1).str[-1].str.rsplit('-',n=1).str[0])
    matrix=mmread(ROOT/name/f'{name}_matrix_verified.mtx.gz').tocsc()[:,order].tocsr()
    assert matrix.shape==(len(features),len(obs))
    depth=np.asarray(matrix.sum(axis=0)).ravel()
    # mmread gene x cell. Compute column depth then selected gene rows.
    genes=features.gene.to_numpy()
    idx=pd.Index(genes).get_indexer(GENES)
    assert (idx>=0).all()
    total=depth.sum();cur=matrix[idx,:].toarray().T
    express=pd.DataFrame(cur/depth[:,None]*1e4,columns=GENES)
    norm=np.log1p(express)-TAU*np.log(depth[:,None])
    norm.columns=GENES+'_norm'
    newid=name
    rows.append({'new_ID':newid,'n_cells':len(obs),'mean_depth':np.mean(depth),'celltype':celltype})
    print(celltype,name,len(obs),'CTSS cp10k',express.CTSS.mean(),flush=True)
    f=express.join(norm).join(obs[['X','sample','group','trait']].reset_index(drop=True))
    f['new_ID']=newid;frames.append(f)
 all=pd.concat(frames,ignore_index=True)
 all.insert(len(all.columns),'mean_count',all['sample'])
 all=all.groupby('new_ID').agg(sample=('sample','first'),group=('group','first'),trait=('trait','first'),
        **{gene:(gene,'mean') for gene in GENES},**{gene+'_norm':(gene+'_norm','mean') for gene in GENES})
 all=all.reset_index()
 all.to_csv(OUT/f'singlecell_{celltype}_targeted_pseudobulk.csv',index=False)
 for gene in GENES[1:]:
   for trait in ['OA','Control']:
    sub=all[all.trait==trait]
    if sub[gene].nunique()>1:
     a=stats.spearmanr(sub.CTSS,sub[gene]);b=stats.spearmanr(sub.CTSS_norm,sub[gene+'_norm'])
     print('ASSOCIATION',celltype,trait,gene,'n',len(sub),'raw',a,'depth',b,flush=True)

for celltype in TARGETS:summarize(celltype)
