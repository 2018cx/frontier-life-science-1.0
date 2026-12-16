import sys

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, csc_matrix


def strings(node):
    if isinstance(node, h5py.Dataset):
        return node.asstr()[:]
    categories = node['categories'].asstr()[:]
    codes = node['codes'][:]
    return np.append(categories,'(missing)')[codes]


for name in sys.argv[1:]:
    with h5py.File(name) as f:
        obs = f['obs']; print(name, 'obs keys', list(obs))
        assert 'raw/X' in f
        genes = strings(f['raw/var/feature_name'])
        raw = f['raw/X']; mat_type = raw.attrs['encoding-type']; print('raw',mat_type,raw.attrs['shape'])
        assert mat_type in ['csr_matrix','csc_matrix']
        cls = csr_matrix if mat_type=='csr_matrix' else csc_matrix
        counts = cls((raw['data'][:],raw['indices'][:],raw['indptr'][:]),shape=raw.attrs['shape'])
        assert np.all(counts.data>=0) and np.allclose(counts.data,np.round(counts.data))
        data = pd.DataFrame({'donor': strings(obs['donor_id']), 'cell_type': strings(obs['cell_type'])})
        markercols=[]
        for g in ['HRH1','HRH2','HRH3','HRH4','SNAP25','SCN10A','TRPV1','NPPB','PECAM1','VWF','HDC']:
            i = np.flatnonzero(np.char.upper(genes.astype(str))==g)
            if not len(i):
                print(g,'feature missing')
                continue
            data[g]=np.asarray(counts[:,i].sum(axis=1)).ravel()>0
            markercols.append(g)
        data['cells']=1
        print('All:',data[['cells',*markercols]].sum().to_dict())
        for key in ['cell_type','donor_id','clusters','Source','Conditions','subtype']:
            if key in obs:
                data[key]=strings(obs[key]); result=data.groupby(key)[['cells',*markercols]].sum()
                if key in ['donor_id','Source','Conditions','subtype']:
                    print(result[['cells','HRH1','HRH3','SNAP25']].to_string(max_rows=60))
                elif key == 'clusters':
                    print(result.to_string(max_rows=60))
        subset = data['SNAP25']
        if 'Conditions' in data:
            subset = subset & data['Conditions'].eq('Naive') & data['subtype'].isin(['NF1','NF2','NF3','NP','PEP','SST','TRPM8','cLTMR'])
        print('Marker-positive sensitivity analysis:',data.loc[subset,['cells','HRH1','HRH3','SCN10A','TRPV1']].sum().to_dict())
        print('Marker-positive by donor:',data[subset].groupby('donor')[['cells','HRH1']].sum().to_string(max_rows=40))
        if 'Source' in data:
            print('Marker-positive by source:',data[subset].groupby('Source')[['cells','HRH1']].sum().to_string())
        data.to_csv(name+'.detection.csv',index=False)
