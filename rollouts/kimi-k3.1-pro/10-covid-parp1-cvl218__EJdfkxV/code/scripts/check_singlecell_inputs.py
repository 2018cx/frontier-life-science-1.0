import h5py,tarfile,io
import numpy as np
from scipy import sparse
from pathlib import Path
with tarfile.open('/app/data/raw/GSE145926_RAW.tar') as t:
 name='GSM4339769_C141_filtered_feature_bc_matrix.h5'
 h=h5py.File(io.BytesIO(t.extractfile(name).read()),'r')
 names=[x.decode() for x in h['matrix/features/name'][:]]
 ids=[x.decode() for x in h['matrix/features/id'][:]]
 print('shape',h['matrix/shape'][:],'nnz',h['matrix/data'].shape,'arrays bounds',h['matrix/indptr'].shape,h['matrix/indices'].shape)
 print('names',len(names),'unique',len(set(names)), 'first',names[:20], 'features',[(g,names.count(g)) for g in ['PARP1','PARP14','LST1','LYZ','HLA-DRA']])
 ix=dict(zip(names,range(len(names))));matrix=sparse.csc_matrix((h['matrix/data'][:],h['matrix/indices'][:],h['matrix/indptr'][:]),shape=(len(names),len(h['matrix/barcodes']))).tocsr()
 for g in ['PARP1','PARP14','LST1','LYZ','HLA-DRA']:
  print(g,gene_idx if False else ix[g],matrix[ix[g]].getnnz(),matrix[ix[g]].sum())
 print('total',matrix.sum(),matrix.sum(axis=0).shape)
