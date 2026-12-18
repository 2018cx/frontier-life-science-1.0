import sys,requests,io,h5py,pandas as pd,numpy as np,time,json,os
sys.path.insert(0,'/app/analysis/scripts')
from remote_hdf5 import HTTPRange
u='https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level4/level4_beta_trt_cp_n1805898x12328.gctx'
f=HTTPRange(u)
with h5py.File(f,'r') as h:
 print('columns',list(h['/0/META/COL'].keys()),'rows',list(h['/0/META/ROW'].keys()),flush=True)
 ids=[x.decode() for x in h['/0/META/COL/id'][:]]
 genes=[x.decode() for x in h['/0/META/ROW/id'][:]]
 print('dim',len(ids),len(genes),'fields',{k:h['/0/META/COL/'+k].shape for k in h['/0/META/COL'].keys()},flush=True)
 print('head ids',ids[:10],'genes',genes[:3],flush=True)
 idx={v:i for i,v in enumerate(genes)};
 gidx=[idx.get(g,-1) for g in ['GLS','GFAP','SLC1A2','GLUL']];print('target gene indices',gidx,flush=True)
 print('row id lookup', [(idx.get(g),g) for g in genes if g in ['GLS','2744']][:20],flush=True)
 # Writing IDs for independent metadata join; underlying sorted instance IDs supply random access row reads.
 pd.DataFrame({'index':range(len(ids)),'id':ids}).to_csv('/app/analysis/outputs/LINCS2020_cp_col_ids.tsv.gz',sep='\t',index=False,compression='gzip')
 pd.DataFrame({'index':range(len(genes)),'id':genes}).to_csv('/app/analysis/outputs/LINCS2020_gene_ids.tsv',sep='\t',index=False)
 print('transfer requests',f.nreq,'MB',f.bytes/1e6,'cacheblocks',len(f.cache),flush=True)
 # Read broad exact numeric key desired by CRIZ externally (gene ID not symbol). Data fits 6 column groups in local metadata.
 mat=h['0/DATA/0/matrix']
 ridx=[i for i,g in enumerate(genes) if g in ['2744']]
 print('GLS numeric ids',ridx,flush=True)
 if ridx:print('will slice GLS once targeted metadata matched',flush=True)
 print('end transfer requests',f.nreq,'MB',f.bytes/1e6,flush=True)
