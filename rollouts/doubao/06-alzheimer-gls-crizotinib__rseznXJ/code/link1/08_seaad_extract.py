import h5py, numpy as np, pandas as pd, gc

f=h5py.File('/app/data/raw/cellxgene/seaad_astro_mtg.h5ad','r')
names=np.load('/app/analysis/link1/seaad_gene_names.npy', allow_native=True) if False else np.load('/app/analysis/link1/seaad_gene_names.npy', allow_pickle=True)
targets=['GLS','GLS2','GFAP','VIM','AQP4','S100B','CD44','C3','SERPINA3','CLU','LCN2','C4A','CHI3L1','OSMR',
         'ALDH1L1','SLC1A2','SLC1A3','GLUL','GJA1','SLC7A10','SLC1A1','GRIN2B','APOE','SNAP25','TREM2',
         'ACTB','GAPDH','RPLP0','B2M','SLC1A7','GAD1','GRIA2']
idx={}
for g in targets:
    hit=np.where(names==g)[0]
    if len(hit): idx[g]=int(hit[0])
print('found', len(idx), 'of', len(targets), 'missing:', set(targets)-set(idx))
col2gene={v:k for k,v in idx.items()}
sel_cols=np.array(sorted(idx.values()))
n=f['X/indptr'].shape[0]-1
indptr=f['X/indptr'][:]
out=np.zeros((n,len(sel_cols)),dtype=np.float32)
colpos={c:i for i,c in enumerate(sel_cols)}
B=2048
for s in range(0,n,B):
    e=min(s+B,n)
    a,b=int(indptr[s]),int(indptr[e])
    ix=f['X/indices'][a:b]; da=f['X/data'][a:b]
    mask=np.isin(ix, sel_cols)
    ix2, da2=ix[mask], da[mask]
    # local row offsets
    rel=np.searchsorted(indptr[s:e+1], np.arange(a,b)[mask], side='r')-1
    for c,val,r in zip(ix2,da2,rel):
        out[s+r, colpos[int(c)]]=val
    if s%(B*10)==0: print(s,'/',n)
genes=[col2gene[c] for c in sel_cols]
pd.DataFrame(out, columns=genes).to_pickle('/app/analysis/link1/seaad_target_expr.pkl')

# obs table (decode categories)
def catcol(name):
    g=f['obs/'+name]; cats=[x.decode() if isinstance(x,bytes) else x for x in g['categories'][:]]
    codes=g['codes'][:]
    return pd.Categorical.from_codes(codes, categories=cats)
obs=pd.DataFrame({
 'donor':catcol('donor_id'),'braak':catcol('Braak stage'),'cerad':catcol('CERAD score'),
 'disease':catcol('disease'),'cog':catcol('Cognitive status'),'adnc':catcol('ADNC'),
 'sex':catcol('sex'),'age':catcol('Age at death'),'pmi':catcol('PMI'),'edu':catcol('Years of education'),
 'apoe4':catcol('APOE4 status'),'supertype':catcol('Supertype')})
obs['n_umi']=f['obs/Number of UMIs'][:]
obs.to_pickle('/app/analysis/link1/seaad_obs.pkl')
print(obs.shape)
print('GLS nonzero fraction in astrocytes:', float((out[:,genes.index('GLS')]>0).mean()))
print('GFAP nonzero fraction:', float((out[:,genes.index('GFAP')]>0).mean()))
print('SNAP25 nonzero fraction:', float((out[:,genes.index('SNAP25')]>0).mean()))
print('X value range sample:', out[out>0][:5])
