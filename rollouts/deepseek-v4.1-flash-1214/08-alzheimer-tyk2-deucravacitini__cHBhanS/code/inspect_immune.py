import h5py, numpy as np, pandas as pd

def cat(f,k):
 g=f['obs'][k]
 if isinstance(g,h5py.Group):
  cats=[x.decode() if isinstance(x,bytes) else x for x in g['categories'][:]]
  codes=g['codes'][:]
  return np.array([cats[x] if x>=0 else None for x in codes], dtype=object)
 return g[:]

p='/app/data/raw/seasad/pseudobulk/Immune.h5ad'
with h5py.File(p,'r') as f:
 keys=['Donor ID','Brain Region','Supertype','Overall AD neuropathological Change','LATE','Age at Death','Sex','PMI','APOE Genotype','Braak','Thal','CERAD score','Cognitive Status','Number of nuclei','method','library_prep']
 d={k:cat(f,k) for k in keys}
for k,v in d.items():
 if k in ['Age at Death','PMI','Number of nuclei']:
  # stored numeric maybe category objects
  d[k]=pd.to_numeric(v,errors='coerce')
df=pd.DataFrame(d)
print(df.shape)
print(df[['Donor ID','Brain Region','Supertype','Overall AD neuropathological Change','LATE','Age at Death','Sex','PMI','APOE Genotype','Number of nuclei']].head())
print('\nRegions',df['Brain Region'].value_counts().to_dict())
print('Supertypes',df['Supertype'].value_counts().to_dict())
don=df.drop_duplicates('Donor ID')
print('\nUnique donors',len(don))
print('\nADNC x LATE donor counts')
print(pd.crosstab(don['Overall AD neuropathological Change'],don['LATE'],margins=True))
print('\nNumeric missing',df[['Age at Death','PMI','Number of nuclei']].isna().sum().to_dict())
print('Sex',don['Sex'].value_counts().to_dict())
print('APOE',don['APOE Genotype'].value_counts().to_dict())
df.to_csv('/app/analysis/tables/immune_pseudobulk_obs.csv',index=False)
