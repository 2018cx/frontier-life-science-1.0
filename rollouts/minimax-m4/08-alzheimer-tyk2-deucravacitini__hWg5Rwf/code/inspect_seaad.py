import sys,glob,os
sys.path.insert(0,'/app/analysis');from h5ad_lite import read_h5ad
for p in sorted(glob.glob('/app/data/raw/seaad/*.h5ad')):
 X,o,v,f=read_h5ad(p,x=False)
 print(os.path.basename(p),X if X is not None else '',o.shape,'regions',o['Brain Region'].value_counts().to_dict(),'donors',o['Donor ID'].nunique(),'supertypes',o['Supertype'].nunique(),'nuclei',o['Number of nuclei'].sum())
 print('  vars',v['_index'].head(3).tolist(),'LATE',o['LATE'].value_counts().to_dict())
